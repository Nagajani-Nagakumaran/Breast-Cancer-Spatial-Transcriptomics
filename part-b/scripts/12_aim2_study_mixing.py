#!/usr/bin/env python3
"""Donor-held-out study predictability, following AIM2_EXTERNAL_SPEC.md."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(k,'2')
import argparse, importlib.util, importlib.metadata as im, json, random, subprocess, sys, gc
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[2]; B=ROOT/'part-b'; L=B/'local'; OUT=L/'12_aim2_study_mixing'; SCRIPT=Path(__file__).resolve(); SPEC=B/'AIM2_STUDY_SPEC.md'; SEED=20261228
s=importlib.util.spec_from_file_location('external',B/'scripts/11_aim2_external.py'); ext=importlib.util.module_from_spec(s); s.loader.exec_module(ext)
require=ext.require; sha=ext.sha; dump=ext.dump; save=ext.save; git=ext.git

def gate():
    require(git('branch','--show-current').decode().strip()=='part-b-development','Wrong branch')
    for tag,c in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(git('rev-parse',tag+'^{commit}').decode().strip()==c,'Freeze mismatch'); subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    require(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(B/'PROTOCOL.md').read_bytes(),'Protocol changed')
    for p in [SCRIPT,SPEC,*[B/k for k in ['AIM2_EXTERNAL_SPEC.md','scripts/11_aim2_external.py','scripts/06_aim2_pca.py','scripts/07_aim2_scvi.py','scripts/10_aim2_invae.py']]]:
        require(git('show','HEAD:'+str(p.relative_to(ROOT)))==p.read_bytes(),'Commit unchanged file: '+str(p))
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q',str(OUT.relative_to(ROOT)/'SUMMARY.json')],check=True)
    require(not (OUT/'SUMMARY.json').exists(),'Completed results exist; do not overwrite')

def split_design(q,y):
    from sklearn.model_selection import StratifiedKFold
    rd=q['rd']; nd=q['nd']+32; donor=np.r_[rd,nd]; labels=np.r_[q['rl'],q['nl']]; study=np.r_[np.zeros(len(rd),int),np.ones(len(nd),int)]
    folds_r=list(StratifiedKFold(5,shuffle=True,random_state=SEED).split(np.arange(32),q['rl']))
    folds_n=list(StratifiedKFold(5,shuffle=True,random_state=SEED).split(np.arange(19),q['nl']))
    aout={}; seen=[]
    for i,((rtr,rte),(ntr,nte)) in enumerate(zip(folds_r,folds_n),1):
        tr=np.r_[rtr,ntr+32]; te=np.r_[rte,nte+32]; a=np.flatnonzero(np.isin(donor,tr)); b=np.flatnonzero(np.isin(donor,te)); seen.extend(te.tolist())
        require(not np.intersect1d(tr,te).size and len(a)+len(b)==len(donor),'Donor overlap or missing cells')
        ya=y[np.flatnonzero(np.isin(donor,rtr))]; mu=np.asarray(ya.mean(0)).ravel().astype(np.float64); var=np.asarray(ya.power(2).mean(0)).ravel().astype(np.float64)-mu**2
        ix=np.lexsort((q['genes'],-var))[:2000]; require(len(ix)==2000,'Too few features')
        aout.update({f'a{i}':a,f'b{i}':b,f'ix{i}':ix,f'tr{i}':tr,f'te{i}':te})
    require(sorted(seen)==list(range(51)),'Held-out donor partition incomplete')
    return dict(donor=donor,study=study,age=np.r_[q['ra'],q['na']],genes=q['genes'],sig=q['sig'],**aout)

def prepare():
    ext.pca_env(); q,x,n=ext.inputs(); base=ext.load('06_aim2_pca.py'); z=json.loads((ext.OUT/'SUMMARY.json').read_text()); require(z['spec_sha256']==sha(ext.SPEC) and z['reed_donors']==32 and z['nee_donors']==19,'External result mismatch')
    require(not OUT.exists(),'Preparation exists; use next stage or inspect incomplete outputs')
    raw=sparse.vstack([x,n],format='csr'); d=split_design(q,base.lognorm(raw))
    for i in range(1,6):
        ix=d[f'ix{i}']; require((np.asarray(raw[:,ix].sum(1)).ravel()>0).all(),'Zero selected-feature library; stop, no dropping cells')
    OUT.mkdir(); save(OUT/'design_LOCAL.npz',**d)
    files=[SCRIPT,SPEC,ext.SPEC,ext.SCRIPT,ext.OUT/'manifest_LOCAL.json',ext.OUT/'SUMMARY.json',OUT/'design_LOCAL.npz',B/'scripts/06_aim2_pca.py',B/'scripts/07_aim2_scvi.py',B/'scripts/10_aim2_invae.py']
    dump(OUT/'manifest_LOCAL.json',{'inputs':{str(p.relative_to(ROOT)):sha(p) for p in files},'seed':SEED})
    print('PREPARE PASS: 5 folds, 51 donors, 24928 cells; feature selection training Reed only',flush=True)

def inputs():
    m=json.loads((OUT/'manifest_LOCAL.json').read_text()); require(m['seed']==SEED,'Seed mismatch')
    for k,h in m['inputs'].items(): require(sha(ROOT/k)==h,'Input changed: '+k)
    _,x,n=ext.inputs(); d=dict(np.load(OUT/'design_LOCAL.npz',allow_pickle=False)); return d,sparse.vstack([x,n],format='csr')

def check_latent(d,i,za,zb):
    require(za.shape==(len(d[f'a{i}']),20) and zb.shape==(len(d[f'b{i}']),20) and np.isfinite(za).all() and np.isfinite(zb).all(),'Invalid latent')

def train(kind):
    d,x=inputs(); base=ext.load('06_aim2_pca.py'); mf=OUT/f'{kind}_environment_LOCAL.json'
    versions={'python':sys.version.split()[0],'packages':subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines(),'design_sha256':sha(OUT/'design_LOCAL.npz')}
    if mf.exists(): require(json.loads(mf.read_text())==versions,'Training environment changed')
    else: dump(mf,versions)
    if kind=='PCA':
        ext.pca_env(); from sklearn.decomposition import PCA; from threadpoolctl import threadpool_limits
        y=base.lognorm(x)
    elif kind=='scVI': sv=ext.load('07_aim2_scvi.py')
    else:
        from anndata import AnnData
        from inVAE import FinVAE
        import torch
        require(im.version('inVAE')=='0.1.dev1+g6264e2470' and im.version('torch')=='2.0.1','Wrong inVAE environment')
        source=L/'reference/invae_source'; require(subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()==ext.REV,'Source revision differs'); require(not subprocess.check_output(['git','-C',str(source),'status','--porcelain','--untracked-files=no'],text=True).strip(),'Source modified'); torch.set_num_threads(2)
    for i in range(1,6):
        a=d[f'a{i}']; b=d[f'b{i}']; ix=d[f'ix{i}']; seed=SEED+i; cp=OUT/f'{kind}_fold{i}_LOCAL.npz'
        if cp.exists():
            with np.load(cp,allow_pickle=False) as v:
                require(np.array_equal(v['a'],a) and np.array_equal(v['b'],b),'Checkpoint row mismatch'); check_latent(d,i,v['za'],v['zb'])
            print(kind,i,'resumed',flush=True); continue
        print(kind,i,'training',flush=True)
        if kind=='PCA':
            with threadpool_limits(limits=2):
                model=PCA(n_components=20,svd_solver='randomized',random_state=seed); za=model.fit_transform(y[a][:,ix].toarray()); zb=model.transform(y[b][:,ix].toarray())
        elif kind=='scVI': za,zb,loss=sv.fit_latent(x[a][:,ix],x[b][:,ix],d['genes'][ix],seed,epochs=40)
        else:
            random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)
            def make(rows):
                obs=pd.DataFrame({'age_band':pd.Categorical(d['age'][rows],categories=['40plus','under40']),'study':pd.Categorical(np.where(d['study'][rows]==0,'Reed','Nee'),categories=['Nee','Reed'])},index=[f'cell{j}' for j in rows]); return AnnData(X=x[rows][:,ix].toarray().astype(np.float32),obs=obs,var=pd.DataFrame(index=d['genes'][ix]))
            aa=make(a); bb=make(b); model=FinVAE(adata=aa,layer=None,inv_covar_keys={'cont':[],'cat':['age_band']},spur_covar_keys={'cont':[],'cat':['study']},latent_dim_inv=15,latent_dim_spur=5,n_layers=2,hidden_dim=128,device='cpu',decoder_dist='nb',dropout_rate=.1,batch_size=256,inject_covar_in_latent=False)
            model.train(n_epochs=40,lr_train=.001,weight_decay=.0001,print_every_n_epochs=10,early_stopping=False,use_lr_schedule=False)
            def enc(ad):
                z=model.get_latent_representation(ad,latent_type='full',verbose=False); return z.detach().cpu().numpy() if hasattr(z,'detach') else np.asarray(z)
            za=enc(aa.copy()); zb=enc(bb); del model,aa,bb; gc.collect()
        check_latent(d,i,za,zb); save(cp,a=a,b=b,za=za,zb=zb); print(kind,i,'PASS',flush=True)

def metrics(za,zb,sa,sb,study_a,study_b,donor_b):
    from sklearn.preprocessing import StandardScaler
    from sklearn.neighbors import KNeighborsClassifier,KNeighborsRegressor
    from sklearn.metrics import balanced_accuracy_score,r2_score
    from threadpoolctl import threadpool_limits
    r=study_a==0; mu=sa[r].mean(0); sd=sa[r].std(0); valid=sd>1e-8; require(valid.sum()>=40,'Insufficient signature coverage')
    ta=((sa[r][:,valid]-mu[valid])/sd[valid]).mean(1); tb=((sb[:,valid]-mu[valid])/sd[valid]).mean(1)
    _,inv,n=np.unique(donor_b,return_inverse=True,return_counts=True); w=1/n[inv]
    with threadpool_limits(limits=2):
        sc=StandardScaler().fit(za); clf=KNeighborsClassifier(n_neighbors=30,algorithm='brute',n_jobs=1).fit(sc.transform(za),study_a); pred=clf.predict(sc.transform(zb))
        sc_r=StandardScaler().fit(za[r]); reg=KNeighborsRegressor(n_neighbors=30,algorithm='brute',n_jobs=1).fit(sc_r.transform(za[r]),ta); yp=reg.predict(sc_r.transform(zb))
    out={'study_ba':float(balanced_accuracy_score(study_b,pred,sample_weight=w)),'signature_r2_pooled':float(r2_score(tb,yp,sample_weight=w)),'scorable':int(valid.sum())}
    for st,name in [(0,'reed'),(1,'nee')]:
        m=study_b==st; out[f'study_recall_{name}']=float(np.average(pred[m]==st,weights=w[m])); out[f'signature_r2_{name}']=float(r2_score(tb[m],yp[m],sample_weight=w[m]))
    require(all(np.isfinite(v) for v in out.values()),'Nonfinite metric'); return out

def evaluate():
    ext.pca_env(); d,x=inputs(); base=ext.load('06_aim2_pca.py'); y=base.lognorm(x)[:,d['sig']].toarray().astype(np.float64); rows=[]
    for i in range(1,6):
        a=d[f'a{i}']; b=d[f'b{i}']; study=d['study']; donor=d['donor']
        for kind in ('PCA','scVI','inVAE'):
            with np.load(OUT/f'{kind}_fold{i}_LOCAL.npz',allow_pickle=False) as v:
                require(np.array_equal(v['a'],a) and np.array_equal(v['b'],b),'Checkpoint row mismatch'); za=v['za']; zb=v['zb']; check_latent(d,i,za,zb)
            parts=[(kind,za,zb)] if kind!='inVAE' else [('inVAE_full',za,zb),('inVAE_invariant',za[:,:15],zb[:,:15]),('inVAE_spurious',za[:,15:],zb[:,15:])]
            for name,u,v in parts:
                rows.append(dict(fold=i,model=name,latent_dim=u.shape[1],train_donors=len(d[f'tr{i}']),test_donors=len(d[f'te{i}']),feature_overlap=int(np.intersect1d(d[f'ix{i}'],d['sig']).size),**metrics(u,v,y[a],y[b],study[a],study[b],donor[b])))
        print('Fold',i,'evaluated',flush=True)
    df=pd.DataFrame(rows); require(len(df)==25,'Incomplete results'); df.to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False)
    cols=['study_ba','study_recall_reed','study_recall_nee','signature_r2_pooled','signature_r2_reed','signature_r2_nee']; summary=df.groupby('model',sort=False)[cols].mean().reset_index(); summary.to_csv(OUT/'model_summary.tsv',sep='\t',index=False)
    dump(OUT/'SUMMARY.json',{'spec_sha256':sha(SPEC),'head':git('rev-parse','HEAD').decode().strip(),'folds':5,'donors':51,'cells':24928,'models':summary.to_dict(orient='records'),'study_chance':.5,'interpretation':'Descriptive donor-held-out predictability; study is not purely technical; no independent causal disentanglement claim'}); print(summary.to_string(index=False)); print('STUDY MIXING PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('stage',choices=['prepare','pca','scvi','invae','evaluate']); stage=p.parse_args().stage; gate(); {'prepare':prepare,'pca':lambda:train('PCA'),'scvi':lambda:train('scVI'),'invae':lambda:train('inVAE'),'evaluate':evaluate}[stage]()
