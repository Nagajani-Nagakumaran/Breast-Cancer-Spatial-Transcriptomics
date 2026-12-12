#!/usr/bin/env python3
"""External comparison: prepare/PCA/evaluate in PCA env; neural fits in existing envs."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(k,'2')
import argparse, importlib.util, importlib.metadata as im, json, random, subprocess, sys, hashlib, gc
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[2]; B=ROOT/'part-b'; L=B/'local'; OUT=L/'11_aim2_external'; PCA=L/'06_aim2_pca'; INV=L/'10_aim2_invae'
SEED=20261227; SAMPLE_SEED=20261215; REV='6264e24701f9921bdb9830358aff801770f82ea1'
SCRIPT=Path(__file__).resolve(); SPEC=B/'AIM2_EXTERNAL_SPEC.md'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for a in iter(lambda:f.read(1024*1024),b''): h.update(a)
    return h.hexdigest()
def git(*a): return subprocess.check_output(['git','-C',str(ROOT),*a])
def load(file):
    s=importlib.util.spec_from_file_location('m'+file[:2],B/'scripts'/file); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
def dump(p,v):
    t=p.with_suffix('.tmp'); t.write_text(json.dumps(v,indent=2)+'\n'); t.replace(p)
def save(p,**kw):
    t=p.with_suffix('.tmp.npz'); np.savez_compressed(t,**kw); t.replace(p)
def gate():
    require(git('branch','--show-current').decode().strip()=='part-b-development','Wrong branch')
    for tag,c in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(git('rev-parse',tag+'^{commit}').decode().strip()==c,'Freeze mismatch'); subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    require(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(B/'PROTOCOL.md').read_bytes(),'Protocol changed')
    for p in [SCRIPT,SPEC,*[B/k for k in ['AIM2_SPEC.md','AIM2_SCVI_SPEC.md','AIM2_INVAE_SPEC.md','scripts/01_reed_pseudobulk.py','scripts/06_aim2_pca.py','scripts/07_aim2_scvi.py','scripts/10_aim2_invae.py']]]:
        require(git('show','HEAD:'+str(p.relative_to(ROOT)))==p.read_bytes(),'Commit unchanged file '+str(p))
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q',str(OUT.relative_to(ROOT)/'SUMMARY.json')],check=True)
    require(not (OUT/'SUMMARY.json').exists(),'Completed outputs exist; do not overwrite')
def pca_env():
    s=json.loads((PCA/'SUMMARY.json').read_text())
    for k in ['numpy','pandas','scipy','h5py','sklearn']:
        require(im.version('scikit-learn' if k=='sklearn' else k)==s['versions'][k],'Use PCA environment: '+k)
    return s
def prepare():
    import h5py
    base=load('06_aim2_pca.py'); p=load('01_reed_pseudobulk.py'); iv=load('10_aim2_invae.py'); pca_env()
    require(not OUT.exists(),'Preparation folder exists; do not overwrite; use next stage if complete')
    q=iv.prepared(); s=json.loads((INV/'SUMMARY.json').read_text()); require(s['spec_sha256']==sha(B/'AIM2_INVAE_SPEC.md') and s['source_revision']==REV,'Internal inVAE result mismatch')
    require(len(q['donor_ids'])==32 and len(q['donor'])==15553,'Reed sample changed')
    x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr(); genes=q['genes']; require(x.shape==(15553,23296),'Reed count shape mismatch')
    mapping=pd.read_csv(L/'03_reed_precaf/gene_mapping.tsv',sep='\t').sort_values('rank'); sig=pd.Index(genes).get_indexer(mapping.ensembl_id.iloc[:50]); require(len(sig)==50 and (sig>=0).all(),'Signature mismatch')
    y=base.lognorm(x); mu=np.asarray(y.mean(0)).ravel().astype(np.float64); var=np.asarray(y.power(2).mean(0)).ravel().astype(np.float64)-mu**2; ix=np.lexsort((genes,-var))[:2000]
    nt=L/'nee_donor_reconciliation_LOCAL.csv'; d=pd.read_csv(nt); require(len(d)==22 and d.donor_id.is_unique,'Nee donor table invalid'); d=d[d.primary.astype(str).str.lower().eq('true')].sort_values('donor_id').reset_index(drop=True)
    require(d.groupby('group').size().to_dict()=={'carrier':9,'noncarrier':10} and d.groupby('group').fib.sum().to_dict()=={'carrier':17641,'noncarrier':37512},'Nee eligibility changed'); require(d.Age.notna().all(),'Missing reconciled age')
    with h5py.File(p.NEE,'r') as f:
        raw=p.gene_metadata(f); require(len(raw)==23974,'Nee gene count mismatch'); fi=raw.index.get_indexer(genes); require((fi>=0).all(),'Missing shared gene')
        donor=p.audit.read_column(f['obs'],'donor_id').astype('string').fillna('').to_numpy(dtype=str); broad=p.audit.read_column(f['obs'],'author_cell_type').astype('string').eq('Fibroblasts').fillna(False).to_numpy(dtype=bool)
        require(len(donor)==230100,'Nee row count changed'); rows,codes=base.sample_rows(donor,broad,d,seed=SAMPLE_SEED)
        require(len(rows)==9375 and np.array_equal(np.bincount(codes),np.minimum(d.fib.to_numpy(),500)),'Nee sample mismatch')
        # Selection and feature ranking are fixed before the first raw count read.
        print('Nee metadata sample fixed: 9375 cells; opening selected raw counts',flush=True)
        xn,checked=base.read_sparse(f['raw/X'],rows,fi,len(raw))
    require((np.asarray(xn.sum(1)).ravel()>0).all(),'Zero shared library')
    require((np.asarray(x[:,ix].sum(1)).ravel()>0).all() and (np.asarray(xn[:,ix].sum(1)).ravel()>0).all(),'Zero selected-feature library; stop without posthoc dropping cells')
    OUT.mkdir(); sparse.save_npz(OUT/'nee_counts_LOCAL.npz',xn)
    save(OUT/'design_LOCAL.npz',genes=genes,ix=ix,sig=sig,rd=q['donor'],nd=codes,rl=q['labels'],nl=d.group.eq('carrier').to_numpy(dtype=int),ra=q['ageband'],rf=q['fraction'],na=np.where(d.Age.to_numpy()[codes]<40,'under40','40plus'),nee_rows=rows,reed_ids=q['donor_ids'],nee_ids=d.donor_id.to_numpy(dtype=str))
    paths=[SCRIPT,SPEC,nt,PCA/'sampled_counts_LOCAL.npz',INV/'prepared_LOCAL.npz',L/'03_reed_precaf/gene_mapping.tsv',OUT/'nee_counts_LOCAL.npz',OUT/'design_LOCAL.npz']
    dump(OUT/'manifest_LOCAL.json',{'inputs':{str(k.relative_to(ROOT)):sha(k) for k in paths},'nee_stored_values_checked':checked,'seed':SEED,'sample_seed':SAMPLE_SEED,'head':git('rev-parse','HEAD').decode().strip()}); print('PREPARE PASS: 15553 Reed and 9375 Nee cells; raw validation complete',flush=True)
def inputs():
    m=json.loads((OUT/'manifest_LOCAL.json').read_text())
    for k,h in m['inputs'].items(): require(sha(ROOT/k)==h,'Input changed '+k)
    q=dict(np.load(OUT/'design_LOCAL.npz',allow_pickle=False)); x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr(); n=sparse.load_npz(OUT/'nee_counts_LOCAL.npz').tocsr(); return q,x,n

def checkpoint(name,regime,za,zb):
    za=np.asarray(za); zb=np.asarray(zb); require(za.shape==(15553,20) and zb.shape==(9375,20) and np.isfinite(za).all() and np.isfinite(zb).all(),'Invalid latent')
    save(OUT/f'{name}_{regime}_LOCAL.npz',za=za,zb=zb); print(name,regime,'PASS',flush=True)
def train_pca():
    from sklearn.decomposition import PCA as Model
    from threadpoolctl import threadpool_limits
    pca_env(); q,x,n=inputs(); base=load('06_aim2_pca.py'); a=base.lognorm(x)[:,q['ix']].toarray(); b=base.lognorm(n)[:,q['ix']].toarray()
    for regime in ['zero','joint']:
        if (OUT/f'PCA_{regime}_LOCAL.npz').exists(): continue
        with threadpool_limits(limits=2):
            model=Model(n_components=20,svd_solver='randomized',random_state=SEED)
            if regime=='zero': za=model.fit_transform(a); zb=model.transform(b)
            else: z=model.fit_transform(np.concatenate([a,b],axis=0)); za=z[:len(a)]; zb=z[len(a):]
        checkpoint('PCA',regime,za,zb)
def train_scvi():
    sv=load('07_aim2_scvi.py'); q,x,n=inputs(); a=x[:,q['ix']]; b=n[:,q['ix']]; genes=q['genes'][q['ix']]
    for regime in ['zero','joint']:
        if (OUT/f'scVI_{regime}_LOCAL.npz').exists(): continue
        fit=a if regime=='zero' else sparse.vstack([a,b],format='csr')
        z,zb,loss=sv.fit_latent(fit,b,genes,SEED,epochs=40)
        if regime=='joint': zb=z[a.shape[0]:]; z=z[:a.shape[0]]
        checkpoint('scVI',regime,z,zb); dump(OUT/f'scVI_{regime}_loss.json',{'elbo_train':loss.tolist(),'versions':sv.versions()})
def train_invae():
    from anndata import AnnData
    from inVAE import FinVAE
    import torch
    require(im.version('inVAE')=='0.1.dev1+g6264e2470' and im.version('torch')=='2.0.1','Wrong inVAE environment')
    source=L/'reference/invae_source'; require(subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()==REV,'Source revision differs'); require(not subprocess.check_output(['git','-C',str(source),'status','--porcelain','--untracked-files=no'],text=True).strip(),'Source modified')
    q,x,n=inputs(); a=x[:,q['ix']]; b=n[:,q['ix']]; genes=q['genes'][q['ix']]; torch.set_num_threads(2)
    def make(mat,age,spur,key,prefix):
        obs=pd.DataFrame({'age_band':pd.Categorical(age,categories=['40plus','under40'])},index=[f'{prefix}{i}' for i in range(mat.shape[0])])
        if spur is not None: obs[key]=pd.Categorical(spur,categories=['epithelial','stroma'] if key=='fraction' else ['Nee','Reed'])
        return AnnData(X=mat.toarray().astype(np.float32),obs=obs,var=pd.DataFrame(index=genes))
    def enc(model,ad):
        z=model.get_latent_representation(ad,latent_type='full',verbose=False); return z.detach().cpu().numpy() if hasattr(z,'detach') else np.asarray(z)
    for regime in ['zero','joint']:
        if (OUT/f'inVAE_{regime}_LOCAL.npz').exists(): continue
        random.seed(SEED); np.random.seed(SEED); torch.manual_seed(SEED)
        key='fraction' if regime=='zero' else 'study'
        if regime=='zero': tr=make(a,q['ra'],q['rf'],key,'r')
        else: tr=make(sparse.vstack([a,b],format='csr'),np.r_[q['ra'],q['na']],np.repeat(['Reed','Nee'],[a.shape[0],b.shape[0]]),key,'j')
        model=FinVAE(adata=tr,layer=None,inv_covar_keys={'cont':[],'cat':['age_band']},spur_covar_keys={'cont':[],'cat':[key]},latent_dim_inv=15,latent_dim_spur=5,n_layers=2,hidden_dim=128,device='cpu',decoder_dist='nb',dropout_rate=.1,batch_size=256,inject_covar_in_latent=False)
        model.train(n_epochs=40,lr_train=.001,weight_decay=.0001,print_every_n_epochs=10,early_stopping=False,use_lr_schedule=False)
        z=enc(model,tr.copy())
        if regime=='zero':
            # Upstream supports missing covariates via zero input. No arbitrary remapping.
            te=make(b,q['na'],None,key,'n'); zb=enc(model,te); za=z
        else: za=z[:a.shape[0]]; zb=z[a.shape[0]:]
        checkpoint('inVAE',regime,za,zb); del model,tr,z,za,zb; gc.collect()
def evaluate():
    from sklearn.metrics import roc_auc_score
    pca_env(); q,x,n=inputs(); base=load('06_aim2_pca.py'); sv=load('07_aim2_scvi.py'); ya=base.lognorm(x)[:,q['sig']].toarray().astype(np.float64); yb=base.lognorm(n)[:,q['sig']].toarray().astype(np.float64)
    for model in ['PCA','scVI','inVAE']:
        for regime in ['zero','joint']: require((OUT/f'{model}_{regime}_LOCAL.npz').exists(),'Finish all representation fits before evaluation: '+model+' '+regime)
    labels=np.r_[q['rl'],q['nl']]; tr=np.arange(32); te=np.arange(32,51); rows=[]; preds=[]
    for regime in ['zero','joint']:
        for model in ['PCA','scVI','inVAE']:
            with np.load(OUT/f'{model}_{regime}_LOCAL.npz',allow_pickle=False) as v: za=v['za']; zb=v['zb']
            parts=[(model,za,zb)] if model!='inVAE' else [('inVAE_full',za,zb),('inVAE_invariant',za[:,:15],zb[:,:15]),('inVAE_spurious',za[:,15:],zb[:,15:])]
            for name,a,b in parts:
                r2,prob,scorable,_,_=sv.evaluate(a,b,ya,yb,q['rd'],q['nd']+32,labels,tr,te); auc=float(roc_auc_score(q['nl'],prob)); ci=base.conditional_ci(q['nl'],np.asarray([prob]),seed=SEED)
                rows.append(dict(regime=regime,model=name,latent_dim=a.shape[1],r2=r2,scorable=scorable,auc=auc,auc_lo=ci[0],auc_hi=ci[1],policy=('missing_fraction_probe' if regime=='zero' and model=='inVAE' else 'Reed_only' if regime=='zero' else 'joint_unlabelled_study_covariate' if model=='inVAE' else 'joint_unconditioned')))
                preds.extend(dict(regime=regime,model=name,donor_id=j,probability=float(p)) for j,p in zip(q['nee_ids'],prob))
    df=pd.DataFrame(rows); df.to_csv(OUT/'external_metrics.tsv',sep='\t',index=False); pd.DataFrame(preds).to_csv(OUT/'predictions_LOCAL.tsv',sep='\t',index=False)
    summary={'spec_sha256':sha(SPEC),'head':git('rev-parse','HEAD').decode().strip(),'reed_cells':len(q['rd']),'nee_cells':len(q['nd']),'reed_donors':32,'nee_donors':19,'nee_expression_accessed':True,'signature_feature_overlap':int(np.intersect1d(q['ix'],q['sig']).size),'metrics':rows,'study_mixing':'separate donor-held-out experiment not performed here'}; dump(OUT/'SUMMARY.json',summary); print(df.to_string(index=False)); print('EXTERNAL EVALUATION PASS')
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('stage',choices=['prepare','pca','scvi','invae','evaluate']); stage=a.parse_args().stage; gate(); {'prepare':prepare,'pca':train_pca,'scvi':train_scvi,'invae':train_invae,'evaluate':evaluate}[stage]()
