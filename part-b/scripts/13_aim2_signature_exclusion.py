#!/usr/bin/env python3
"""Exploratory internal sensitivity, using original sampled Reed cells and folds."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ.setdefault(k,'2')
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
import importlib.util
ROOT=Path(__file__).resolve().parents[2]; B=ROOT/'part-b'; L=B/'local'; OUT=L/'13_aim2_signature_exclusion'
OLD=L/'10_aim2_invae'; PCA=L/'06_aim2_pca'; SCVI=L/'07_aim2_scvi'; SCRIPT=Path(__file__).resolve(); SPEC=B/'AIM2_EXCLUSION_SPEC.md'
def load(name,file):
    s=importlib.util.spec_from_file_location(name,B/'scripts'/file); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
iv=load('original_invae','10_aim2_invae.py'); base=load('original_pca','06_aim2_pca.py')
require=iv.require; sha=iv.sha; save=iv.save; dump=iv.dump

def gate():
    require(iv.git('branch','--show-current')=='part-b-development','Wrong branch')
    for tag,c in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(iv.git('rev-parse',tag+'^{commit}')==c,'Freeze mismatch')
        subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    require(subprocess.check_output(['git','-C',str(ROOT),'show','part-b-freeze-1:part-b/PROTOCOL.md'])==(B/'PROTOCOL.md').read_bytes(),'Protocol changed')
    for p in [SCRIPT,SPEC,*[B/k for k in ['AIM2_SPEC.md','AIM2_SCVI_SPEC.md','AIM2_INVAE_SPEC.md','AIM2_EXTERNAL_SPEC.md','scripts/06_aim2_pca.py','scripts/07_aim2_scvi.py','scripts/10_aim2_invae.py','reference/nee_precaf_top100.tsv']]]:
        require(subprocess.check_output(['git','-C',str(ROOT),'show','HEAD:'+str(p.relative_to(ROOT))])==p.read_bytes(),'Commit unchanged file '+str(p))
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q',str((OUT/'SUMMARY.json').relative_to(ROOT))],check=True)
    require(not (OUT/'SUMMARY.json').exists(),'Completed sensitivity exists; no overwrite')

def keys():
    return [(r,f,f'{r}_{f}') for r in range(1,4) for f in range(1,6)]

def rank_features(y,genes,excluded,n=2000):
    mu=np.asarray(y.mean(0)).ravel().astype(np.float64); var=np.asarray(y.power(2).mean(0)).ravel().astype(np.float64)-mu**2
    order=np.lexsort((genes,-var)); ix=order[~np.isin(order,excluded)][:n]
    require(len(ix)==n and not np.intersect1d(ix,excluded).size,'Exclusion failed')
    return ix,order

def prepare():
    iv.pca_env(); q=iv.prepared(); require(iv.OUT==OLD,'Original input location changed')
    old=json.loads((OLD/'SUMMARY.json').read_text()); require(old['spec_sha256']==sha(B/'AIM2_INVAE_SPEC.md') and old['folds']==15,'Baseline mismatch')
    mapping=L/'03_reed_precaf/gene_mapping.tsv'; source=B/'reference/nee_precaf_top100.tsv'
    require(sha(mapping)=='6639e5a7eb8f8160d566af9ab96078fd9513b66a9341c77ba1e43eb08c11b508' and sha(source)=='0406f09f67402ef3e6adb97f97e563817c2f3603e3318dccd2c8e841a4d1b1e0','Reviewed signature changed')
    m=pd.read_csv(mapping,sep='\t').sort_values('rank'); genes=q['genes']; excluded=pd.Index(genes).get_indexer(m.ensembl_id)
    require(len(excluded)==100 and len(set(excluded))==100 and (excluded>=0).all() and np.array_equal(m['rank'],np.arange(1,101)),'Missing signature genes')
    x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr(); require(x.shape==(15553,23296) and len(q['donor_ids'])==32,'Sample changed'); y=base.lognorm(x)
    records=[]
    for r,f,k in keys():
        a,b=q['a_'+k],q['b_'+k]; tr,te=q['tr_'+k],q['te_'+k]
        require(not np.intersect1d(tr,te).size and np.array_equal(a,np.flatnonzero(np.isin(q['donor'],tr))) and np.array_equal(b,np.flatnonzero(np.isin(q['donor'],te))),'Donor split changed')
        ix,order=rank_features(y[a],genes,excluded); orig=q['ix_'+k]; require(np.array_equal(orig,order[:2000]),'Original feature ranking mismatch')
        require((np.asarray(x[a][:,ix].sum(1)).ravel()>0).all() and (np.asarray(x[b][:,ix].sum(1)).ravel()>0).all(),'Zero selected-feature library; stop, no cell dropping')
        q['ix_'+k]=ix
        records.append(dict(repeat=r,fold=f,original_top100_overlap=int(np.intersect1d(orig,excluded).size),new_top100_overlap=int(np.intersect1d(ix,excluded).size),n_features=len(ix)))
    q['excluded']=excluded; q['sig']=excluded[:50]
    paths=[SCRIPT,SPEC,mapping,source,OLD/'prepared_LOCAL.npz',OLD/'prepare_manifest_LOCAL.json',OLD/'SUMMARY.json',OLD/'fold_metrics.tsv',PCA/'sampled_counts_LOCAL.npz',PCA/'SUMMARY.json',SCVI/'SUMMARY.json',*[B/'scripts'/f for f in ['06_aim2_pca.py','07_aim2_scvi.py','10_aim2_invae.py']]]
    manifest={'inputs':{str(p.relative_to(ROOT)):sha(p) for p in paths}}
    OUT.mkdir(exist_ok=True); fp=OUT/'prepared_LOCAL.npz'; mp=OUT/'prepare_manifest_LOCAL.json'
    if mp.exists():
        prior=json.loads(mp.read_text()); require(prior['inputs']==manifest['inputs'] and prior['prepared_sha256']==sha(fp),'Preparation changed'); print('Existing sensitivity preparation verified'); return
    require(not any(OUT.iterdir()),'Incomplete preparation directory; inspect before retry')
    save(fp,**q); manifest['prepared_sha256']=sha(fp); dump(mp,manifest)
    pd.DataFrame(records).to_csv(OUT/'feature_exclusion.tsv',sep='\t',index=False)
    print('PREPARE PASS: 15 matched Reed folds; all 100 signature genes excluded from every input feature set',flush=True)

def inputs():
    iv.OUT=OUT; q=iv.prepared(); x=sparse.load_npz(PCA/'sampled_counts_LOCAL.npz').tocsr()
    for r,f,k in keys(): require(not np.intersect1d(q['ix_'+k],q['excluded']).size,'Signature in inputs')
    return q,x

def get_checkpoint(p,a,b,ix=None):
    with np.load(p,allow_pickle=False) as z:
        require(np.array_equal(z['a'],a) and np.array_equal(z['b'],b),'Checkpoint row mismatch')
        if ix is not None: require(np.array_equal(z['ix'],ix),'Checkpoint feature mismatch')
        za,zb=z['za'],z['zb']; require(za.shape==(len(a),20) and zb.shape==(len(b),20) and np.isfinite(za).all() and np.isfinite(zb).all(),'Bad checkpoint embeddings')
        return za,zb

def fit_scvi():
    sv=load('original_scvi','07_aim2_scvi.py'); q,x=inputs(); prior=json.loads((SCVI/'SUMMARY.json').read_text())
    require(sv.versions()==prior['versions'],'scVI environment differs from original')
    man={'versions':sv.versions(),'prepared_sha256':sha(OUT/'prepared_LOCAL.npz')}; mp=OUT/'scvi_manifest_LOCAL.json'
    if mp.exists(): require(json.loads(mp.read_text())==man,'scVI resume mismatch')
    else: dump(mp,man)
    for r,f,k in keys():
        a,b,ix=q['a_'+k],q['b_'+k],q['ix_'+k]; cp=OUT/f'scvi_{k}_LOCAL.npz'
        if cp.exists(): get_checkpoint(cp,a,b,ix); print(k,'scVI resumed',flush=True); continue
        print(k,'scVI training',flush=True); za,zb,loss=sv.fit_latent(x[a][:,ix],x[b][:,ix],q['genes'][ix],iv.SEED+(r-1)*5+f,epochs=40)
        save(cp,a=a,b=b,ix=ix,za=za,zb=zb,loss=loss)
    print('SCVI PASS: 15 folds',flush=True)

def fit_invae():
    q,_=inputs(); iv.train()

def evaluate():
    from sklearn.decomposition import PCA as Model
    from sklearn.metrics import roc_auc_score,balanced_accuracy_score
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.preprocessing import StandardScaler
    from threadpoolctl import threadpool_limits
    iv.pca_env(); q,x=inputs(); sv=load('scvi_eval','07_aim2_scvi.py'); y=base.lognorm(x)
    old=pd.read_csv(OLD/'fold_metrics.tsv',sep='\t'); require(len(old)==75,'Baseline fold table changed')
    names=['PCA','scVI','inVAE_full','inVAE_invariant','inVAE_spurious']; probs={n:np.full((3,32),np.nan) for n in names}; rows=[]
    require(json.loads((OUT/'train_manifest_LOCAL.json').read_text())['prepared_sha256']==sha(OUT/'prepared_LOCAL.npz'),'inVAE manifest mismatch')
    require(json.loads((OUT/'scvi_manifest_LOCAL.json').read_text())['prepared_sha256']==sha(OUT/'prepared_LOCAL.npz'),'scVI manifest mismatch')
    with threadpool_limits(limits=2):
        for r,f,k in keys():
            a,b,ix=q['a_'+k],q['b_'+k],q['ix_'+k]; tr,te=q['tr_'+k],q['te_'+k]; seed=iv.SEED+(r-1)*5+f
            p=Model(n_components=20,svd_solver='randomized',random_state=seed); pa=p.fit_transform(y[a][:,ix].toarray()); pb=p.transform(y[b][:,ix].toarray())
            sa,sb=get_checkpoint(OUT/f'scvi_{k}_LOCAL.npz',a,b,ix); ia,ib=get_checkpoint(OUT/f'fold_{k}_LOCAL.npz',a,b)
            ta=y[a][:,q['sig']].toarray().astype(np.float64); tb=y[b][:,q['sig']].toarray().astype(np.float64)
            for name,za,zb in [('PCA',pa,pb),('scVI',sa,sb),('inVAE_full',ia,ib),('inVAE_invariant',ia[:,:15],ib[:,:15]),('inVAE_spurious',ia[:,15:],ib[:,15:])]:
                r2,pr,scorable,_,_=sv.evaluate(za,zb,ta,tb,q['donor'][a],q['donor'][b],q['labels'],tr,te); probs[name][r-1,te]=pr
                scale=StandardScaler().fit(za); kn=KNeighborsClassifier(n_neighbors=30,n_jobs=1,algorithm='brute').fit(scale.transform(za),q['fraction'][a]); ba=float(balanced_accuracy_score(q['fraction'][b],kn.predict(scale.transform(zb)),sample_weight=base.cell_weights(q['donor'][b])))
                ref=old[(old.model==name)&(old['repeat']==r)&(old.fold==f)]; require(len(ref)==1,'Missing matched baseline')
                original=float(ref.iloc[0].r2); rows.append(dict(model=name,repeat=r,fold=f,r2=r2,original_r2=original,delta_r2=r2-original,scorable=scorable,fraction_balanced_accuracy=ba,signature_feature_overlap=0))
            print(k,'evaluation complete',flush=True)
    df=pd.DataFrame(rows); orig=json.loads((OLD/'SUMMARY.json').read_text())['models']; summary=[]
    for name in names:
        require(np.isfinite(probs[name]).all(),'Missing predictions'); sub=df[df.model==name]; auc=[float(roc_auc_score(q['labels'],v)) for v in probs[name]]; ci=base.conditional_ci(q['labels'],probs[name]); summary.append(dict(model=name,original_r2=float(sub.original_r2.mean()),excluded_r2=float(sub.r2.mean()),delta_r2=float(sub.delta_r2.mean()),original_auc=orig[name]['mean_auc'],excluded_auc=float(np.mean(auc)),auc_lo=ci[0],auc_hi=ci[1],excluded_fraction_ba=float(sub.fraction_balanced_accuracy.mean())))
    df.to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False); table=pd.DataFrame(summary); table.to_csv(OUT/'model_summary.tsv',sep='\t',index=False)
    dump(OUT/'SUMMARY.json',{'spec_sha256':sha(SPEC),'head':iv.git('rev-parse','HEAD'),'folds':15,'donors':32,'cells':15553,'excluded_genes':100,'target_genes':50,'nee_expression_accessed_in_this_analysis':False,'models':summary,'interpretation':'Exploratory direct-feature exclusion; shared library-size normalization unchanged, no independent disease signature validation.'})
    print(table.to_string(index=False)); print('SIGNATURE EXCLUSION PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('stage',choices=['prepare','scvi','invae','evaluate']); args=p.parse_args(); gate(); {'prepare':prepare,'scvi':fit_scvi,'invae':fit_invae,'evaluate':evaluate}[args.stage]()
