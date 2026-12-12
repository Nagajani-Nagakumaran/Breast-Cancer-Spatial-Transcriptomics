#!/usr/bin/env python3
"""Internal Reed scVI; uses saved PCA sample and folds, never reads H5AD."""
import argparse
import gc
import hashlib
import importlib.metadata as im
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

os.environ.setdefault('OMP_NUM_THREADS', '2')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
os.environ.setdefault('MKL_NUM_THREADS', '2')
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import r2_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import KNeighborsRegressor
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[2]
LOCAL=ROOT/'part-b/local'
PCA=LOCAL/'06_aim2_pca'
OUT=LOCAL/'07_aim2_scvi'
SEED=20261212
EPOCHS=40

def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def require(ok,msg):
    if not ok: raise ValueError(msg)

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def git(*args): return subprocess.check_output(['git','-C',str(ROOT),*args])

def versions():
    return {'python':sys.version.split()[0], **{k:im.version(k) for k in ['scvi-tools','torch','anndata','scanpy','lightning','numpy','pandas','scipy','h5py','scikit-learn']}}

def gate():
    require(git('branch','--show-current').decode().strip()=='part-b-development','Wrong branch')
    for tag,commit in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(git('rev-parse',tag+'^{commit}').decode().strip()==commit,'Freeze mismatch')
        require(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',commit,'HEAD']).returncode==0,'Freeze is not ancestor')
    require(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(ROOT/'part-b/PROTOCOL.md').read_bytes(),'Protocol changed')
    for rel in ['part-b/AIM2_SPEC.md','part-b/AIM2_SCVI_SPEC.md','part-b/scripts/06_aim2_pca.py','part-b/scripts/07_aim2_scvi.py','part-b/envs/aim2_scvi.yml']:
        require(git('show','HEAD:'+rel)==(ROOT/rel).read_bytes(),'Commit code/spec first: '+rel)
    require(subprocess.run(['git','-C',str(ROOT),'check-ignore','-q','part-b/local/07_aim2_scvi/SUMMARY.json']).returncode==0,'Output not ignored')
    require(not (OUT/'SUMMARY.json').exists(),'Completed outputs exist; no overwrite')

def fit_latent(a,b,genes,seed,epochs=EPOCHS):
    import anndata as ad
    import scvi
    import torch
    require(scvi.__version__=='1.4.2','Unexpected scvi-tools version')
    torch.set_num_threads(2)
    scvi.settings.seed=seed
    scvi.settings.dl_num_workers=0
    # Only training counts are registered and passed to train(). No labels/covariates.
    def make(x,prefix):
        return ad.AnnData(X=x.astype(np.float32).tocsr(),obs=pd.DataFrame(index=[f'{prefix}{i}' for i in range(x.shape[0])]),var=pd.DataFrame(index=genes))
    require((np.asarray(a.sum(axis=1)).ravel()>0).all() and (np.asarray(b.sum(axis=1)).ravel()>0).all(),'Zero selected-feature library; stop and document')
    train=make(a,'train'); test=make(b,'test')
    scvi.model.SCVI.setup_anndata(train)
    model=scvi.model.SCVI(train,n_hidden=128,n_latent=20,n_layers=2,dropout_rate=.1,dispersion='gene',gene_likelihood='nb',latent_distribution='normal',use_observed_lib_size=True)
    model.train(max_epochs=epochs,accelerator='cpu',devices=1,train_size=1.0,validation_size=0.0,batch_size=256,early_stopping=False,plan_kwargs={'lr':.001,'n_epochs_kl_warmup':20},deterministic=True,enable_progress_bar=False,enable_checkpointing=False,logger=None,benchmark=False,default_root_dir=str(LOCAL))
    # query validation transfers registry, not model fitting
    za=model.get_latent_representation(give_mean=True)
    zb=model.get_latent_representation(adata=test,give_mean=True)
    require(za.shape==(a.shape[0],20) and zb.shape==(b.shape[0],20) and np.isfinite(za).all() and np.isfinite(zb).all(),'Invalid latent')
    history=model.history['elbo_train']; losses=np.asarray(history,dtype=float).ravel()
    require(len(losses)==epochs and np.isfinite(losses).all(),'Incomplete or nonfinite training ELBO')
    del model,train,test; gc.collect()
    return za,zb,losses

def evaluate(za,zb,sa,sb,donor_a,donor_b,labels,train,test):
    mu=sa.mean(axis=0); sd=sa.std(axis=0); valid=sd>1e-8
    require(valid.sum()>=40,'Insufficient scorable signature genes')
    ta=((sa[:,valid]-mu[valid])/sd[valid]).mean(axis=1)
    tb=((sb[:,valid]-mu[valid])/sd[valid]).mean(axis=1)
    _,inv,n=np.unique(donor_b,return_inverse=True,return_counts=True)
    with threadpool_limits(limits=2):
        scale=StandardScaler().fit(za)
        knn=KNeighborsRegressor(n_neighbors=30,n_jobs=1,algorithm='brute').fit(scale.transform(za),ta)
        r2=r2_score(tb,knn.predict(scale.transform(zb)),sample_weight=1/n[inv])
        da=np.vstack([za[donor_a==j].mean(axis=0) for j in train]); db=np.vstack([zb[donor_b==j].mean(axis=0) for j in test])
        ds=StandardScaler().fit(da)
        clf=LogisticRegression(C=1,solver='lbfgs',class_weight='balanced',max_iter=2000).fit(ds.transform(da),labels[train])
        prob=clf.predict_proba(ds.transform(db))[:,1]
    require(np.isfinite(r2) and np.isfinite(prob).all(),'Nonfinite evaluation')
    return float(r2),prob,int(valid.sum()),da,db

def smoke():
    rng=np.random.default_rng(SEED)
    a=sparse.csr_matrix(rng.poisson(2,size=(300,60)).astype(np.int32)); b=sparse.csr_matrix(rng.poisson(2,size=(70,60)).astype(np.int32))
    za,zb,loss=fit_latent(a,b,np.array([f'g{i}' for i in range(60)]),SEED,epochs=2)
    print('SYNTHETIC SMOKE PASS',za.shape,zb.shape,loss.tolist(),versions())

def main():
    gate()
    base=load_module('pca_base',ROOT/'part-b/scripts/06_aim2_pca.py')
    p=load_module('primary',ROOT/'part-b/scripts/01_reed_pseudobulk.py')
    s=json.loads((PCA/'SUMMARY.json').read_text())
    require(s['head']=='9550fe0631f77e835f9c2766e8885fae777e35b7' and s['spec_sha256']==sha(ROOT/'part-b/AIM2_SPEC.md'),'PCA specification mismatch')
    require(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',s['head'],'HEAD']).returncode==0,'PCA commit not ancestor')
    for rel,h in s['input_sha256'].items(): require(sha(ROOT/rel)==h,'PCA input changed: '+rel)
    for k in ['numpy','pandas','scipy','h5py','sklearn']:
        require(im.version('scikit-learn' if k=='sklearn' else k)==s['versions'][k],'Version mismatch: '+k)
    d=p.read_eligibility(p.TABLE); labels=d.group.eq('BRCA1').to_numpy(dtype=int); ids=np.arange(len(d))
    cell=pd.read_csv(PCA/'sampled_cells_LOCAL.tsv',sep='\t'); donor=pd.Index(d.donor_id).get_indexer(cell.donor_id)
    genes=pd.read_csv(PCA/'genes.tsv',sep='\t').ensembl_id.astype(str).to_numpy()
    original=pd.read_csv(LOCAL/'01_reed_primary/genes.tsv',sep='\t').ensembl_id.astype(str).to_numpy()
    x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr()
    require(x.shape==(15553,23296) and np.array_equal(genes,original) and len(cell)==x.shape[0] and cell.row_index.is_unique and cell.row_index.is_monotonic_increasing,'Saved sample mismatch')
    require((donor>=0).all() and np.array_equal(np.bincount(donor),np.minimum(d.fib.to_numpy(),500)),'Donor sample counts differ')
    require(np.isfinite(x.data).all() and (x.data>=0).all() and (x.data==np.floor(x.data)).all(),'Invalid raw counts')
    y=base.lognorm(x)
    mapping=pd.read_csv(LOCAL/'03_reed_precaf/gene_mapping.tsv',sep='\t').sort_values('rank'); sig=pd.Index(genes).get_indexer(mapping.ensembl_id.iloc[:50]); require((sig>=0).all(),'Missing signature')
    features=pd.read_csv(PCA/'fold_features.tsv',sep='\t'); fm=pd.read_csv(PCA/'fold_metrics.tsv',sep='\t'); pp=pd.read_csv(PCA/'predictions_LOCAL.tsv',sep='\t')
    require(len(features)==30000 and len(fm)==15 and len(pp)==96,'Incomplete PCA outputs')
    require(abs(fm.r2.mean()-s['r2_mean'])<1e-10,'PCA metric mismatch')
    paths=[PCA/k for k in ['SUMMARY.json','sampled_cells_LOCAL.tsv','sampled_counts_LOCAL.npz','genes.tsv','fold_features.tsv','fold_metrics.tsv','predictions_LOCAL.tsv']]+[ROOT/'part-b'/k for k in ['AIM2_SPEC.md','AIM2_SCVI_SPEC.md','scripts/06_aim2_pca.py','scripts/07_aim2_scvi.py','envs/aim2_scvi.yml']]
    manifest={'input_sha256':{str(q.relative_to(ROOT)):sha(q) for q in paths},'versions':versions(),'pip_freeze':subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines()}
    OUT.mkdir(exist_ok=True)
    mf=OUT/'manifest_LOCAL.json'
    if mf.exists(): require(json.loads(mf.read_text())==manifest,'Resume manifest mismatch')
    else:
        require(not any(OUT.iterdir()),'Unexpected incomplete output folder'); mf.write_text(json.dumps(manifest,indent=2)+'\n')
    metrics=[]; preds=[]; probs=np.full((3,32),np.nan); pcaprobs=np.full((3,32),np.nan)
    for rep in range(3):
        cv=StratifiedKFold(n_splits=5,shuffle=True,random_state=SEED+rep)
        for fold,(train,test) in enumerate(cv.split(ids,labels),1):
            require(not np.intersect1d(train,test).size,'Donor leakage')
            tr=np.flatnonzero(np.isin(donor,train)); te=np.flatnonzero(np.isin(donor,test))
            ff=features[(features['repeat']==rep+1)&(features.fold==fold)]
            ix=pd.Index(genes).get_indexer(ff.ensembl_id)
            require(len(ix)==2000 and len(set(ix))==2000 and (ix>=0).all(),'Invalid features')
            a=y[tr]; mean=np.asarray(a.mean(axis=0)).ravel().astype(np.float64); var=np.asarray(a.power(2).mean(axis=0)).ravel().astype(np.float64)-mean**2
            require(np.array_equal(ix,np.lexsort((genes,-var))[:2000]),'PCA training feature ranking differs')
            row=fm[(fm['repeat']==rep+1)&(fm.fold==fold)].iloc[0]
            require((len(tr),len(te),len(train),len(test))==(row.train_cells,row.test_cells,row.train_donors,row.test_donors),'Fold sizes differ')
            require(np.intersect1d(ix,sig).size==row.signature_feature_overlap,'Signature overlap differs')
            pr=pp[(pp['repeat']==rep+1)&(pp.fold==fold)].set_index('donor_id')
            require(pr.index.is_unique and set(pr.index)==set(d.donor_id.iloc[test]),'PCA held-out donor mismatch')
            pr=pr.loc[d.donor_id.iloc[test]]
            require(np.array_equal(pr.group.to_numpy(),d.group.iloc[test].to_numpy()),'PCA labels differ')
            pcaprobs[rep,test]=pr.probability.to_numpy()
            cp=OUT/f'fold_{rep+1}_{fold}_LOCAL.npz'
            if cp.exists():
                with np.load(cp,allow_pickle=False) as saved:
                    require(np.array_equal(saved['train'],train) and np.array_equal(saved['test'],test),'Resume fold mismatch')
                    za=saved['za']; zb=saved['zb']; losses=saved['losses']
                print(f'Repeat {rep+1} fold {fold}: resumed',flush=True)
            else:
                print(f'Repeat {rep+1} fold {fold}: training scVI',flush=True)
                za,zb,losses=fit_latent(x[tr][:,ix],x[te][:,ix],genes[ix],SEED+rep*5+fold)
                tmp=cp.with_suffix('.tmp.npz'); np.savez_compressed(tmp,train=train,test=test,za=za,zb=zb,losses=losses); tmp.replace(cp)
            require(za.shape==(len(tr),20) and zb.shape==(len(te),20) and np.isfinite(za).all() and np.isfinite(zb).all() and len(losses)==EPOCHS and np.isfinite(losses).all(),'Invalid checkpoint')
            r2,prob,scorable,_,_=evaluate(za,zb,a[:,sig].toarray().astype(np.float64),y[te][:,sig].toarray().astype(np.float64),donor[tr],donor[te],labels,train,test)
            require(scorable==row.scorable,'Signature coverage differs')
            probs[rep,test]=prob
            metrics.append(dict(repeat=rep+1,fold=fold,train_donors=len(train),test_donors=len(test),train_cells=len(tr),test_cells=len(te),r2=r2,pca_r2=float(row.r2),delta_r2=r2-float(row.r2),scorable=scorable,signature_feature_overlap=int(row.signature_feature_overlap),epochs=len(losses),elbo_start=float(losses[0]),elbo_end=float(losses[-1])))
            preds.extend(dict(repeat=rep+1,fold=fold,donor_id=d.donor_id.iloc[j],group=d.group.iloc[j],probability=float(v)) for j,v in zip(test,prob))
            print(f'Repeat {rep+1} fold {fold}: R2={r2:.4f}; PCA={row.r2:.4f}; ELBO {losses[0]:.2f} -> {losses[-1]:.2f}',flush=True)
    require(np.isfinite(probs).all() and np.isfinite(pcaprobs).all(),'Incomplete predictions')
    auc=[float(roc_auc_score(labels,v)) for v in probs]; pa=[float(roc_auc_score(labels,v)) for v in pcaprobs]
    require(np.allclose(pa,s['auc_by_repeat']),'PCA AUROC mismatch')
    md=pd.DataFrame(metrics)
    out={'head':git('rev-parse','HEAD').decode().strip(),'n_donors':32,'sampled_cells':15553,'folds':15,'epochs_per_fold':EPOCHS,'r2_mean':float(md.r2.mean()),'r2_median':float(md.r2.median()),'r2_range':[float(md.r2.min()),float(md.r2.max())],'pca_r2_mean':float(md.pca_r2.mean()),'mean_delta_r2':float(md.delta_r2.mean()),'auc_by_repeat':auc,'mean_auc':float(np.mean(auc)),'auc_conditional_bootstrap_95ci':base.conditional_ci(labels,probs),'pca_auc_by_repeat':pa,'mean_delta_auc':float(np.mean(auc)-np.mean(pa)),'nee_expression_accessed':False,'study_mixing':'not applicable: Reed only','versions':manifest['versions'],'spec_sha256':sha(ROOT/'part-b/AIM2_SCVI_SPEC.md')}
    md.to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False); pd.DataFrame(preds).to_csv(OUT/'predictions_LOCAL.tsv',sep='\t',index=False)
    tmp=OUT/'SUMMARY.tmp'; tmp.write_text(json.dumps(out,indent=2)+'\n'); tmp.replace(OUT/'SUMMARY.json')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--smoke',action='store_true'); args=parser.parse_args()
    if args.smoke: smoke()
    else: main()
