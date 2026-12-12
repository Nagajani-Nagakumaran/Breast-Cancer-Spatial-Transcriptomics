#!/usr/bin/env python3
"""Matched internal FinVAE: prepare/evaluate in PCA env, train in FinVAE env."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ.setdefault(k,'2')
import argparse, gc, hashlib, importlib.util, importlib.metadata as im, json, random, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[2]; LOCAL=ROOT/'part-b/local'; PCA=LOCAL/'06_aim2_pca'; SCVI=LOCAL/'07_aim2_scvi'; OUT=LOCAL/'10_aim2_invae'
SEED=20261212; EPOCHS=40; REV='6264e24701f9921bdb9830358aff801770f82ea1'
SCRIPT=ROOT/'part-b/scripts/10_aim2_invae.py'; SPEC=ROOT/'part-b/AIM2_INVAE_SPEC.md'

def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def git(*a): return subprocess.check_output(['git','-C',str(ROOT),*a],text=True).strip()
def load(name, p):
    spec=importlib.util.spec_from_file_location(name,p); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
def dump(path,obj):
    tmp=path.with_suffix('.tmp'); tmp.write_text(json.dumps(obj,indent=2)+'\n'); tmp.replace(path)
def save(path,**kw):
    tmp=path.with_suffix('.tmp.npz'); np.savez_compressed(tmp,**kw); tmp.replace(path)
def gate():
    require(git('branch','--show-current')=='part-b-development','Wrong branch')
    for tag,commit in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(git('rev-parse',tag+'^{commit}')==commit,'Freeze mismatch')
        subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',commit,'HEAD'],check=True)
    require(subprocess.check_output(['git','-C',str(ROOT),'show','part-b-freeze-1:part-b/PROTOCOL.md'])==(ROOT/'part-b/PROTOCOL.md').read_bytes(),'Protocol changed')
    for path in [SCRIPT,SPEC,*[ROOT/'part-b'/r for r in ['AIM2_SPEC.md','AIM2_SCVI_SPEC.md','AIM2_INVAE_FEASIBILITY.md','scripts/06_aim2_pca.py','scripts/07_aim2_scvi.py','scripts/08_invae_metadata_gate.py','scripts/09_invae_smoke.py','envs/invae_requirements.txt']]]:
        require(subprocess.check_output(['git','-C',str(ROOT),'show','HEAD:'+str(path.relative_to(ROOT))])==path.read_bytes(),'Commit unchanged file: '+str(path))
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q',str(OUT.relative_to(ROOT)/'SUMMARY.json')],check=True)
    require(not (OUT/'SUMMARY.json').exists(),'Completed outputs exist; no overwrite')
def pca_env():
    s=json.loads((PCA/'SUMMARY.json').read_text())
    for k in ['numpy','pandas','scipy','h5py','sklearn']:
        require(im.version('scikit-learn' if k=='sklearn' else k)==s['versions'][k],'Use original PCA environment: '+k)
    return s

def prepare():
    import h5py
    from sklearn.model_selection import StratifiedKFold
    base=load('base',ROOT/'part-b/scripts/06_aim2_pca.py'); p=load('primary',ROOT/'part-b/scripts/01_reed_pseudobulk.py')
    s=pca_env(); sc=json.loads((SCVI/'SUMMARY.json').read_text())
    require(s['spec_sha256']==sha(ROOT/'part-b/AIM2_SPEC.md') and sc['spec_sha256']==sha(ROOT/'part-b/AIM2_SCVI_SPEC.md'),'Previous spec mismatch')
    for rel,h in s['input_sha256'].items(): require(sha(ROOT/rel)==h,'PCA input changed: '+rel)
    # Check the actual cached data against scVI manifest, not just summary metrics.
    scm=json.loads((SCVI/'manifest_LOCAL.json').read_text())
    for rel,h in scm['input_sha256'].items(): require(sha(ROOT/rel)==h,'scVI input changed: '+rel)
    d=p.read_eligibility(p.TABLE); labels=d.group.eq('BRCA1').to_numpy(dtype=int); ids=np.arange(len(d))
    cell=pd.read_csv(PCA/'sampled_cells_LOCAL.tsv',sep='\t'); donor=pd.Index(d.donor_id).get_indexer(cell.donor_id); rows=cell.row_index.to_numpy(dtype=np.int64)
    genes=pd.read_csv(PCA/'genes.tsv',sep='\t').ensembl_id.astype(str).to_numpy(); x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr()
    require(x.shape==(15553,23296) and len(d)==32 and (donor>=0).all() and np.all(np.diff(rows)>0),'Saved sample mismatch')
    require(np.array_equal(np.bincount(donor),np.minimum(d.fib.to_numpy(),500)),'Donor counts mismatch')
    require(np.isfinite(x.data).all() and (x.data>=0).all() and (x.data==np.floor(x.data)).all(),'Invalid raw counts')
    age=pd.read_csv(p.TABLE).set_index('donor_id').loc[d.donor_id,'age_continuous'].to_numpy(dtype=float)
    require(np.isfinite(age).all(),'Missing age'); ageband=np.where(age[donor]<40,'under40','40plus')
    with h5py.File(p.REED,'r') as f:
        def obs(col): return p.audit.read_column(f['obs'],col).astype('string').fillna('').to_numpy(dtype=str)[rows]
        require(np.array_equal(obs('donor_id'),cell.donor_id.to_numpy(dtype=str)) and (obs('level1')=='Fibroblast').all(),'Cell metadata mismatch')
        raw=obs('sample_type_coarse')
    fmap={'Stroma enriched':'stroma','Epithelial enriched':'epithelial','Epithelial enriched - LASP-sorted':'epithelial'}
    require(set(raw).issubset(fmap),'Unknown fraction'); fraction=np.array([fmap[v] for v in raw])
    features=pd.read_csv(PCA/'fold_features.tsv',sep='\t'); pm=pd.read_csv(PCA/'fold_metrics.tsv',sep='\t'); pp=pd.read_csv(PCA/'predictions_LOCAL.tsv',sep='\t'); sm=pd.read_csv(SCVI/'fold_metrics.tsv',sep='\t')
    require(len(features)==30000 and len(pm)==len(sm)==15 and len(pp)==96,'Missing comparator data')
    paths=[SCRIPT,SPEC,p.TABLE,LOCAL/'03_reed_precaf/gene_mapping.tsv',*(PCA/k for k in ['SUMMARY.json','sampled_cells_LOCAL.tsv','sampled_counts_LOCAL.npz','genes.tsv','fold_features.tsv','fold_metrics.tsv','predictions_LOCAL.tsv']),*(SCVI/k for k in ['SUMMARY.json','manifest_LOCAL.json','fold_metrics.tsv','predictions_LOCAL.tsv'])]
    arrays={'donor':donor,'labels':labels,'donor_ids':d.donor_id.to_numpy(dtype=str),'genes':genes.astype(str),'ageband':ageband,'fraction':fraction}
    y=base.lognorm(x)
    for rep in range(3):
        for f,(tr,te) in enumerate(StratifiedKFold(5,shuffle=True,random_state=SEED+rep).split(ids,labels),1):
            key=f'{rep+1}_{f}'; a=np.flatnonzero(np.isin(donor,tr)); b=np.flatnonzero(np.isin(donor,te)); ff=features[(features['repeat']==rep+1)&(features.fold==f)]; ix=pd.Index(genes).get_indexer(ff.ensembl_id)
            require(len(ix)==2000 and len(set(ix))==2000 and (ix>=0).all(),'Bad features')
            yy=y[a]; mu=np.asarray(yy.mean(0)).ravel().astype(np.float64); var=np.asarray(yy.power(2).mean(0)).ravel().astype(np.float64)-mu**2
            require(np.array_equal(ix,np.lexsort((genes,-var))[:2000]),'Feature selection differs')
            pr=pp[(pp['repeat']==rep+1)&(pp.fold==f)]; require(set(pr.donor_id)==set(d.donor_id.iloc[te]),'Held-out donor mismatch')
            row=pm[(pm['repeat']==rep+1)&(pm.fold==f)].iloc[0]; require((len(a),len(b),len(tr),len(te))==(row.train_cells,row.test_cells,row.train_donors,row.test_donors),'Fold sizes differ')
            for agecat in ('under40','40plus'):
                for frac in ('stroma','epithelial'):
                    require(len(np.unique(donor[a][(ageband[a]==agecat)&(fraction[a]==frac)]))>=9,'Insufficient joint support')
            cp=SCVI/f'fold_{key}_LOCAL.npz'; paths.append(cp)
            with np.load(cp,allow_pickle=False) as z: require(np.array_equal(z['train'],tr) and np.array_equal(z['test'],te),'scVI fold differs')
            arrays.update({f'tr_{key}':tr,f'te_{key}':te,f'a_{key}':a,f'b_{key}':b,f'ix_{key}':ix})
    OUT.mkdir(exist_ok=True); manifest={'inputs':{str(q.relative_to(ROOT)):sha(q) for q in paths}}
    mf=OUT/'prepare_manifest_LOCAL.json'; fp=OUT/'prepared_LOCAL.npz'
    if mf.exists():
        old=json.loads(mf.read_text()); require(old['inputs']==manifest['inputs'] and old['prepared_sha256']==sha(fp),'Preparation changed'); print('Existing prepared inputs verified'); return
    require(not any(OUT.iterdir()),'Incomplete preparation directory; inspect before retry')
    save(fp,**arrays); manifest['prepared_sha256']=sha(fp); dump(mf,manifest); print('PREPARE PASS: 15 matched folds, known categories, no Nee expression')

def prepared():
    m=json.loads((OUT/'prepare_manifest_LOCAL.json').read_text()); fp=OUT/'prepared_LOCAL.npz'
    require(sha(fp)==m['prepared_sha256'],'Prepared input changed')
    for rel,h in m['inputs'].items(): require(sha(ROOT/rel)==h,'Input changed: '+rel)
    return dict(np.load(fp,allow_pickle=False))

def train():
    from anndata import AnnData
    from inVAE import FinVAE
    import torch
    require(im.version('inVAE')=='0.1.dev1+g6264e2470' and im.version('torch')=='2.0.1','Wrong inVAE environment')
    source=LOCAL/'reference/invae_source'; require(subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()==REV,'Source revision differs')
    require(not subprocess.check_output(['git','-C',str(source),'status','--porcelain','--untracked-files=no'],text=True).strip(),'Source tracked files modified')
    q=prepared(); x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr(); torch.set_num_threads(2)
    man={'prepared_sha256':sha(OUT/'prepared_LOCAL.npz'),'source_revision':REV,'python':sys.version.split()[0],'pip_freeze':subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines(),'epochs':EPOCHS,'pip_check_warning_observed':'torch 2.0.1 is not supported on this platform; CPU smoke passed'}
    mf=OUT/'train_manifest_LOCAL.json'
    if mf.exists(): require(json.loads(mf.read_text())==man,'Training manifest differs')
    else: dump(mf,man)
    def make(rows,ix):
        mat=x[rows][:,ix].toarray().astype(np.float32); require((mat.sum(1)>0).all(),'Zero selected-feature library')
        obs=pd.DataFrame({'age_band':pd.Categorical(q['ageband'][rows],categories=['40plus','under40']),'fraction':pd.Categorical(q['fraction'][rows],categories=['epithelial','stroma'])},index=[f'cell{i}' for i in rows])
        return AnnData(X=mat,obs=obs,var=pd.DataFrame(index=q['genes'][ix]))
    def enc(model,data):
        z=model.get_latent_representation(data,latent_type='full',verbose=False)
        if hasattr(z,'detach'): z=z.detach().cpu().numpy()
        z=np.asarray(z); require(z.shape==(data.n_obs,20) and np.isfinite(z).all(),'Invalid latent'); return z
    for rep in range(1,4):
        for f in range(1,6):
            key=f'{rep}_{f}'; a=q['a_'+key]; b=q['b_'+key]; ix=q['ix_'+key]; cp=OUT/f'fold_{key}_LOCAL.npz'
            if cp.exists():
                with np.load(cp,allow_pickle=False) as z: require(np.array_equal(z['a'],a) and np.array_equal(z['b'],b) and z['za'].shape==(len(a),20) and z['zb'].shape==(len(b),20) and np.isfinite(z['za']).all() and np.isfinite(z['zb']).all(),'Invalid checkpoint')
                print(key,'resumed',flush=True); continue
            seed=SEED+(rep-1)*5+f; random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)
            aa=make(a,ix); print(key,'training FinVAE',flush=True)
            model=FinVAE(adata=aa,layer=None,inv_covar_keys={'cont':[],'cat':['age_band']},spur_covar_keys={'cont':[],'cat':['fraction']},latent_dim_inv=15,latent_dim_spur=5,n_layers=2,hidden_dim=128,device='cpu',decoder_dist='nb',dropout_rate=.1,batch_size=256,inject_covar_in_latent=False)
            model.train(n_epochs=EPOCHS,lr_train=.001,weight_decay=.0001,print_every_n_epochs=10,early_stopping=False,use_lr_schedule=False)
            za=enc(model,aa.copy()); bb=make(b,ix); zb=enc(model,bb)
            save(cp,a=a,b=b,za=za,zb=zb); print(key,'saved embeddings',flush=True); del model,aa,bb,za,zb; gc.collect()
    print('TRAIN PASS: 15 FinVAE folds')

def evaluate():
    from sklearn.decomposition import PCA as PCAModel
    from sklearn.metrics import roc_auc_score, balanced_accuracy_score
    from sklearn.preprocessing import StandardScaler
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.linear_model import LogisticRegression
    from threadpoolctl import threadpool_limits
    s=pca_env(); base=load('base',ROOT/'part-b/scripts/06_aim2_pca.py'); sv=load('scvi_eval',ROOT/'part-b/scripts/07_aim2_scvi.py'); q=prepared()
    require((OUT/'train_manifest_LOCAL.json').exists(),'Train first'); tm=json.loads((OUT/'train_manifest_LOCAL.json').read_text()); require(tm['prepared_sha256']==sha(OUT/'prepared_LOCAL.npz'),'Training input mismatch')
    donor=q['donor']; labels=q['labels']; genes=q['genes']; x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr(); y=base.lognorm(x)
    mapping=pd.read_csv(LOCAL/'03_reed_precaf/gene_mapping.tsv',sep='\t').sort_values('rank'); sig=pd.Index(genes).get_indexer(mapping.ensembl_id.iloc[:50]); require(len(sig)==50 and (sig>=0).all(),'Missing signature')
    pm=pd.read_csv(PCA/'fold_metrics.tsv',sep='\t'); sm=pd.read_csv(SCVI/'fold_metrics.tsv',sep='\t')
    types=['PCA','scVI','inVAE_full','inVAE_invariant','inVAE_spurious','covariates_only']; probs={k:np.full((3,32),np.nan) for k in types}; metrics=[]; preds=[]
    def fraction_ba(za,zb,a,b):
        require(len(np.unique(q['fraction'][a]))==len(np.unique(q['fraction'][b]))==2,'Both fraction categories required')
        scaler=StandardScaler().fit(za); model=KNeighborsClassifier(n_neighbors=30,n_jobs=1,algorithm='brute').fit(scaler.transform(za),q['fraction'][a]); pred=model.predict(scaler.transform(zb)); return float(balanced_accuracy_score(q['fraction'][b],pred,sample_weight=base.cell_weights(donor[b])))
    with threadpool_limits(limits=2):
        for rep in range(1,4):
            for f in range(1,6):
                key=f'{rep}_{f}'; a=q['a_'+key]; b=q['b_'+key]; ix=q['ix_'+key]; tr=q['tr_'+key]; te=q['te_'+key]
                require(not np.intersect1d(tr,te).size,'Donor leakage')
                pca=PCAModel(n_components=20,svd_solver='randomized',random_state=SEED+(rep-1)*5+f)
                # The original PCA seed is checked against the baseline below.
                # See 06_aim2_pca.py: fit_fold uses SEED + rep*FOLDS + fold.
                za=pca.fit_transform(y[a][:,ix].toarray()); zb=pca.transform(y[b][:,ix].toarray())
                with np.load(SCVI/f'fold_{key}_LOCAL.npz',allow_pickle=False) as v: sa=v['za']; sb=v['zb']
                with np.load(OUT/f'fold_{key}_LOCAL.npz',allow_pickle=False) as v:
                    require(np.array_equal(v['a'],a) and np.array_equal(v['b'],b),'FinVAE checkpoint mismatch'); ia=v['za']; ib=v['zb']
                ta=y[a][:,sig].toarray().astype(np.float64); tb=y[b][:,sig].toarray().astype(np.float64)
                for name,la,lb in [('PCA',za,zb),('scVI',sa,sb),('inVAE_full',ia,ib),('inVAE_invariant',ia[:,:15],ib[:,:15]),('inVAE_spurious',ia[:,15:],ib[:,15:])]:
                    require(la.shape[0]==len(a) and lb.shape[0]==len(b) and np.isfinite(la).all() and np.isfinite(lb).all(),'Bad embeddings')
                    r2,pr,scorable,_,_=sv.evaluate(la,lb,ta,tb,donor[a],donor[b],labels,tr,te)
                    if name in ('PCA','scVI'):
                        ref=(pm if name=='PCA' else sm); expected=float(ref[(ref['repeat']==rep)&(ref.fold==f)].iloc[0].r2)
                        require(abs(r2-expected)<1e-5,f'{name} R2 differs: {r2} vs {expected}')
                    ba=fraction_ba(la,lb,a,b); probs[name][rep-1,te]=pr
                    metrics.append(dict(model=name,repeat=rep,fold=f,latent_dim=la.shape[1],r2=r2,scorable=scorable,fraction_balanced_accuracy=ba,train_donors=len(tr),test_donors=len(te)))
                    preds.extend(dict(model=name,repeat=rep,fold=f,donor_id=q['donor_ids'][j],probability=float(v)) for j,v in zip(te,pr))
                cv=np.column_stack((q['ageband']=='40plus',q['fraction']=='epithelial')).astype(float); da=base.donor_means(cv[a],donor[a],tr); db=base.donor_means(cv[b],donor[b],te); scale=StandardScaler().fit(da); clf=LogisticRegression(C=1,solver='lbfgs',class_weight='balanced',max_iter=2000).fit(scale.transform(da),labels[tr]); pr=clf.predict_proba(scale.transform(db))[:,1]; probs['covariates_only'][rep-1,te]=pr
                preds.extend(dict(model='covariates_only',repeat=rep,fold=f,donor_id=q['donor_ids'][j],probability=float(v)) for j,v in zip(te,pr))
                print(key,'evaluation complete',flush=True)
    md=pd.DataFrame(metrics); out={}
    for name in types:
        require(np.isfinite(probs[name]).all(),'Incomplete predictions: '+name); auc=[float(roc_auc_score(labels,v)) for v in probs[name]]
        if name in ('PCA','scVI'):
            ref=json.loads(((PCA if name=='PCA' else SCVI)/'SUMMARY.json').read_text()); require(np.allclose(auc,ref['auc_by_repeat']),'Original AUROC mismatch: '+name)
        z=md[md.model==name]; out[name]={'auc_by_repeat':auc,'mean_auc':float(np.mean(auc)),'auc_conditional_bootstrap_95ci':base.conditional_ci(labels,probs[name])}
        if len(z): out[name].update(r2_mean=float(z.r2.mean()),r2_median=float(z.r2.median()),r2_range=[float(z.r2.min()),float(z.r2.max())],fraction_balanced_accuracy_mean=float(z.fraction_balanced_accuracy.mean()))
    md.to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False); pd.DataFrame(preds).to_csv(OUT/'predictions_LOCAL.tsv',sep='\t',index=False)
    result={'head':git('rev-parse','HEAD'),'spec_sha256':sha(SPEC),'source_revision':REV,'sampled_cells':15553,'donors':32,'folds':15,'epochs_per_fold':EPOCHS,'nee_expression_accessed':False,'models':out,'training_environment':tm,'evaluation_versions':s['versions']}; dump(OUT/'SUMMARY.json',result); print(json.dumps(result,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('stage',choices=['prepare','train','evaluate']); args=ap.parse_args(); gate(); {'prepare':prepare,'train':train,'evaluate':evaluate}[args.stage]()
