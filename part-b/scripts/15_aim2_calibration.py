#!/usr/bin/env python3
"""Post-audit internal score calibration; no deep model fitting."""
from pathlib import Path
import hashlib, json, subprocess, importlib.util, tempfile
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsRegressor
from sklearn.metrics import r2_score
from threadpoolctl import threadpool_limits
R=Path(__file__).resolve().parents[2]; L=R/'part-b/local'; P=L/'06_aim2_pca'; I=L/'10_aim2_invae'; O=L/'15_aim2_calibration'
def check(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def git(*args): return subprocess.check_output(['git','-C',str(R),*args])
def read(p): return json.loads(p.read_text())
def evaluate(z,sa,sb,a,b,d):
    mu=sa.mean(0); sd=sa.std(0); v=sd>1e-8
    check(v.sum()>=40,'Insufficient target coverage')
    ta=((sa[:,v]-mu[v])/sd[v]).mean(1); tb=((sb[:,v]-mu[v])/sd[v]).mean(1)
    _,idx,n=np.unique(d[b],return_inverse=True,return_counts=True); weights=1/n[idx]
    with threadpool_limits(limits=2):
        sc=StandardScaler().fit(z[a]); model=KNeighborsRegressor(n_neighbors=30,n_jobs=1,algorithm='brute').fit(sc.transform(z[a]),ta)
        pred=model.predict(sc.transform(z[b]))
    return float(r2_score(tb,pred,sample_weight=weights)),float(r2_score(tb,np.full(len(b),ta.mean()),sample_weight=weights)),int(v.sum())
def main():
    for tag,c in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        check(git('rev-parse',tag+'^{commit}').decode().strip()==c,'Freeze mismatch'); subprocess.run(['git','-C',str(R),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    check(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(R/'part-b/PROTOCOL.md').read_bytes(),'Protocol changed')
    spec=R/'part-b/AIM2_CALIBRATION_SPEC.md'
    for f in [spec,Path(__file__).resolve()]: check(git('show','HEAD:'+str(f.relative_to(R)))==f.read_bytes(),'Commit specification and script first')
    check(not O.exists(),'Output exists; no overwrite')
    subprocess.run(['git','-C',str(R),'check-ignore','-q',str((O/'SUMMARY.json').relative_to(R))],check=True)
    orig=read(P/'SUMMARY.json'); m=read(I/'prepare_manifest_LOCAL.json'); qpath=I/'prepared_LOCAL.npz'
    for rel,h in {**orig['input_sha256'],**m['inputs']}.items(): check(sha(R/rel)==h,'Original input mismatch: '+rel)
    check(sha(qpath)==m['prepared_sha256'],'Prepared fold file mismatch')
    import importlib.metadata as im
    for k in ['numpy','pandas','scipy','h5py','sklearn']: check(im.version('scikit-learn' if k=='sklearn' else k)==orig['versions'][k],'Use original PCA environment: '+k)
    loc=importlib.util.spec_from_file_location('pca',R/'part-b/scripts/06_aim2_pca.py'); base=importlib.util.module_from_spec(loc); loc.loader.exec_module(base)
    q=dict(np.load(qpath,allow_pickle=False)); x=sparse.load_npz(P/'sampled_counts_LOCAL.npz').tocsr(); d=q['donor']; genes=pd.read_csv(P/'genes.tsv',sep='\t').ensembl_id.to_numpy(dtype=str)
    check(x.shape==(15553,23296) and len(d)==15553 and np.array_equal(genes,q['genes']) and len(np.unique(d))==32,'Sample mismatch')
    x.eliminate_zeros(); z=np.column_stack([np.log1p(np.asarray(x.sum(1)).ravel()),np.log1p(x.getnnz(axis=1))]); y=base.lognorm(x)
    mapping=pd.read_csv(L/'03_reed_precaf/gene_mapping.tsv',sep='\t').sort_values('rank'); sig=pd.Index(genes).get_indexer(mapping.ensembl_id.iloc[:50]); check(len(sig)==50 and (sig>=0).all(),'Signature mismatch')
    s=y[:,sig].toarray().astype(np.float64); rows=[]
    for rep in range(1,4):
        for f in range(1,6):
            k=f'{rep}_{f}'; a=q['a_'+k]; b=q['b_'+k]; check(not np.intersect1d(d[a],d[b]).size,'Donor leakage'); check(len(a)+len(b)==len(d),'Fold accounting')
            r,c,n=evaluate(z,s[a],s[b],a,b,d); rows.append(dict(repeat=rep,fold=f,qc_knn_r2=r,constant_train_mean_r2=c,scorable=n)); print(k,r,c,flush=True)
    df=pd.DataFrame(rows); summary=dict(head=git('rev-parse','HEAD').decode().strip(),spec_sha256=sha(spec),folds=15,donors=32,cells=15553,qc_knn_mean_r2=float(df.qc_knn_r2.mean()),constant_mean_r2=float(df.constant_train_mean_r2.mean()),nee_expression_accessed=False)
    with tempfile.TemporaryDirectory(dir=L) as t:
        p=Path(t); df.to_csv(p/'fold_metrics.tsv',sep='\t',index=False); (p/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n'); check(not O.exists(),'Output appeared'); p.rename(O)
    print(json.dumps(summary,indent=2)); print('CALIBRATION PASS')
if __name__=='__main__': main()
