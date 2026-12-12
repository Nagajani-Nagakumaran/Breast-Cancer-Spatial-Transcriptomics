#!/usr/bin/env python3
"""Prospective Aim 2 internal Reed PCA. No Nee H5AD access."""
from pathlib import Path
import hashlib, importlib.util, json, subprocess, tempfile, sys
import h5py
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
import sklearn
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsRegressor
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, r2_score
from threadpoolctl import threadpool_limits

SEED=20261212
CAP=500
N_FEATURES=2000
N_LATENT=20
K=30
REPEATS=3
FOLDS=5
BOOT=2000
ROOT=Path(__file__).resolve().parents[2]
LOCAL=ROOT/'part-b/local'
OUT=LOCAL/'06_aim2_pca'

def require(ok,msg):
    if not ok: raise ValueError(msg)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def git(*a):
    return subprocess.check_output(['git','-C',str(ROOT),*a])

def gate():
    require(git('branch','--show-current').decode().strip()=='part-b-development','Wrong branch')
    for tag,commit in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(git('rev-parse',tag+'^{commit}').decode().strip()==commit,'Freeze mismatch')
        require(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',commit,'HEAD']).returncode==0,'Freeze is not ancestor')
    require(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(ROOT/'part-b/PROTOCOL.md').read_bytes(),'Protocol changed')
    for rel in ['part-b/AIM2_SPEC.md','part-b/scripts/06_aim2_pca.py','part-b/envs/aim2_pca.yml']:
        require(git('show','HEAD:'+rel)==(ROOT/rel).read_bytes(),'Commit specification and code before training: '+rel)
    require(subprocess.run(['git','-C',str(ROOT),'check-ignore','-q','part-b/local/06_aim2_pca/SUMMARY.json']).returncode==0,'Output not ignored')
    require(not OUT.exists(),'Output exists; do not overwrite')

def sample_rows(donor,broad,table,cap=CAP,seed=SEED):
    rng=np.random.default_rng(seed)
    rows=[]; ids=[]
    for j,r in enumerate(table.itertuples(index=False)):
        ix=np.flatnonzero((donor==r.donor_id)&broad)
        require(len(ix)==r.fib,'Fibroblast count mismatch')
        picked=np.sort(rng.choice(ix,min(cap,len(ix)),replace=False))
        rows.extend(picked); ids.extend([j]*len(picked))
    order=np.argsort(rows)
    return np.asarray(rows,dtype=np.int64)[order],np.asarray(ids,dtype=np.int64)[order]

def read_sparse(matrix,rows,feature_idx,n_raw,block_rows=512):
    """Read only selected rows from bounded CSR blocks; validate original stored values."""
    enc=matrix.attrs.get('encoding-type','')
    if isinstance(enc,bytes): enc=enc.decode()
    require(enc=='csr_matrix','Expected CSR raw/X')
    shape=tuple(matrix.attrs['shape'])
    ptr=matrix['indptr'][()].astype(np.int64)
    require(shape[1]==n_raw and len(ptr)==shape[0]+1 and ptr[0]==0 and np.all(np.diff(ptr)>=0) and ptr[-1]==len(matrix['data'])==len(matrix['indices']),'Invalid sparse shape')
    require(len(rows)>0 and np.all(np.diff(rows)>0) and rows[0]>=0 and rows[-1]<shape[0],'Bad row selection')
    reverse=np.full(n_raw,-1,dtype=np.int32); reverse[feature_idx]=np.arange(len(feature_idx),dtype=np.int32)
    chunks=[]; checked=0
    blocks=np.unique(rows//block_rows)
    for i,b in enumerate(blocks):
        lo=int(b*block_rows); hi=min(lo+block_rows,shape[0]); selected=rows[(rows>=lo)&(rows<hi)]-lo
        offsets=ptr[lo:hi+1]-ptr[lo]
        data=matrix['data'][ptr[lo]:ptr[hi]]; indices=matrix['indices'][ptr[lo]:ptr[hi]]
        # Use row pointers without treating sparse data as dense.
        positions=np.concatenate([np.arange(offsets[r],offsets[r+1],dtype=np.int64) for r in selected])
        v=data[positions]; ix=indices[positions]
        require(np.isfinite(v).all() and (v>=0).all() and (v==np.floor(v)).all() and (v<2**31).all(),'Invalid selected UMI count')
        require((ix>=0).all() and (ix<n_raw).all(),'Invalid selected gene index')
        checked+=len(v)
        rr=np.repeat(np.arange(len(selected)),np.diff(offsets)[selected]); cc=reverse[ix]; keep=cc>=0
        block=sparse.csr_matrix((v[keep].astype(np.int64),(rr[keep],cc[keep])),shape=(len(selected),len(feature_idx)))
        block.sum_duplicates(); block.eliminate_zeros(); require((block.data<2**31).all(),'Count overflow'); chunks.append(block.astype(np.int32))
        if (i+1)%200==0 or i+1==len(blocks): print(f'Reed sample extraction: {i+1}/{len(blocks)} blocks',flush=True)
    x=sparse.vstack(chunks,format='csr'); require(x.shape[0]==len(rows),'Row accounting mismatch')
    require(checked==int(np.diff(ptr)[rows].sum()),'Stored entry accounting mismatch')
    return x,checked

def lognorm(x):
    totals=np.asarray(x.sum(axis=1)).ravel(); require((totals>0).all(),'Zero shared gene library')
    y=x.astype(np.float32).multiply((1e4/totals).astype(np.float32)[:,None]).tocsr(); y.data=np.log1p(y.data); return y

def cell_weights(d):
    _,inv,n=np.unique(d,return_inverse=True,return_counts=True); return 1/n[inv]

def donor_means(z,d,ids):
    return np.vstack([z[d==j].mean(axis=0) for j in ids])

def fit_fold(y,donor,labels,genes,sig,train_ids,test_ids,seed,n_features=N_FEATURES,n_latent=N_LATENT,k=K):
    require(len(np.intersect1d(train_ids,test_ids))==0,'Donor leakage')
    tr=np.flatnonzero(np.isin(donor,train_ids)); te=np.flatnonzero(np.isin(donor,test_ids))
    a=y[tr]; b=y[te]
    mean=np.asarray(a.mean(axis=0)).ravel().astype(np.float64)
    var=np.asarray(a.power(2).mean(axis=0)).ravel().astype(np.float64)-mean**2
    ix=np.lexsort((genes,-var))[:n_features]; require(len(ix)==n_features,'Insufficient features')
    # Train-only signature normalization; no genotype input.
    sa=a[:,sig].toarray().astype(np.float64); sb=b[:,sig].toarray().astype(np.float64)
    mu=sa.mean(axis=0); sd=sa.std(axis=0); valid=sd>1e-8
    require(valid.sum()>=int(np.ceil(.8*len(sig))) and valid.sum()>=5,'Insufficient signature variance')
    target_a=((sa[:,valid]-mu[valid])/sd[valid]).mean(axis=1)
    target_b=((sb[:,valid]-mu[valid])/sd[valid]).mean(axis=1)
    with threadpool_limits(limits=2):
        pca=PCA(n_components=n_latent,svd_solver='randomized',random_state=seed)
        za=pca.fit_transform(a[:,ix].toarray()); zb=pca.transform(b[:,ix].toarray())
        scaler=StandardScaler().fit(za)
        knn=KNeighborsRegressor(n_neighbors=k,n_jobs=1,algorithm='brute').fit(scaler.transform(za),target_a)
        pred=knn.predict(scaler.transform(zb))
        r2=r2_score(target_b,pred,sample_weight=cell_weights(donor[te])) if np.var(target_b)>0 else np.nan
        da=donor_means(za,donor[tr],train_ids); db=donor_means(zb,donor[te],test_ids)
        ds=StandardScaler().fit(da)
        clf=LogisticRegression(C=1,solver='lbfgs',class_weight='balanced',max_iter=2000).fit(ds.transform(da),labels[train_ids])
        prob=clf.predict_proba(ds.transform(db))[:,1]
    require(np.isfinite(r2) and np.isfinite(prob).all(),'Nonfinite evaluation metric')
    metrics=dict(r2=float(r2),scorable=int(valid.sum()),signature_feature_overlap=int(np.intersect1d(ix,sig).size),explained_variance=float(pca.explained_variance_ratio_.sum()),train_cells=len(tr),test_cells=len(te))
    return metrics,prob,ix

def conditional_ci(labels,probs,seed=SEED,boot=BOOT):
    # Donor resampling is shared across repeats. No refitting.
    rng=np.random.default_rng(seed); a=np.flatnonzero(labels==0); b=np.flatnonzero(labels==1); vals=[]
    for _ in range(boot):
        j=np.r_[rng.choice(a,len(a),replace=True),rng.choice(b,len(b),replace=True)]
        vals.append(np.mean([roc_auc_score(labels[j],p[j]) for p in probs]))
    return [float(x) for x in np.quantile(vals,[.025,.975])]

def main():
    gate()
    spec=importlib.util.spec_from_file_location('primary',Path(__file__).with_name('01_reed_pseudobulk.py'))
    p=importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
    d=p.read_eligibility(p.TABLE)
    gfile=LOCAL/'01_reed_primary/genes.tsv'; mfile=LOCAL/'03_reed_precaf/gene_mapping.tsv'; source=ROOT/'part-b/reference/nee_precaf_top100.tsv'
    require(sha(mfile)=='6639e5a7eb8f8160d566af9ab96078fd9513b66a9341c77ba1e43eb08c11b508' and sha(source)=='0406f09f67402ef3e6adb97f97e563817c2f3603e3318dccd2c8e841a4d1b1e0','Reviewed external mapping or source list changed')
    genes=pd.read_csv(gfile,sep='\t').ensembl_id.astype(str).to_numpy()
    mapping=pd.read_csv(mfile,sep='\t').sort_values('rank'); src=pd.read_csv(source,sep='\t').sort_values('rank')
    require(len(genes)==23296 and len(set(genes))==len(genes),'Unexpected shared gene universe')
    require(len(mapping)==len(src)==100 and np.array_equal(mapping['rank'],np.arange(1,101)) and np.array_equal(mapping.source_symbol,src.source_symbol),'External mapping changed')
    require(mapping.ensembl_id.is_unique and mapping.scorable.astype(str).str.lower().eq('true').all(),'External mapping invalid')
    sig=pd.Index(genes).get_indexer(mapping.ensembl_id.iloc[:50]); require((sig>=0).all(),'Signature genes not in universe')
    with h5py.File(p.REED,'r') as f:
        raw=p.gene_metadata(f); require(len(raw)==33582,'Reed gene universe changed')
        feature_idx=raw.index.get_indexer(genes); require((feature_idx>=0).all(),'Gene ID mismatch')
        donor=p.audit.read_column(f['obs'],'donor_id').astype('string').fillna('').to_numpy(dtype=str)
        broad=p.audit.read_column(f['obs'],'level1').astype('string').eq('Fibroblast').fillna(False).to_numpy(dtype=bool)
        require(len(donor)==803283,'Unexpected Reed row count')
        rows,codes=sample_rows(donor,broad,d)
        require(len(rows)==15553,'Unexpected fixed sample size')
        x,checked=read_sparse(f['raw/X'],rows,feature_idx,len(raw))
    y=lognorm(x); labels=d.group.eq('BRCA1').to_numpy(dtype=int)
    print(f'Sampled {len(rows):,} cells from {len(d)} Reed donors; {checked:,} stored count values checked',flush=True)
    metrics=[]; predictions=[]; feature_lists=[]; probs=np.full((REPEATS,len(d)),np.nan); all_ids=np.arange(len(d))
    for rep in range(REPEATS):
        cv=StratifiedKFold(n_splits=FOLDS,shuffle=True,random_state=SEED+rep)
        for fold,(train,test) in enumerate(cv.split(all_ids,labels),1):
            met,prob,ix=fit_fold(y,codes,labels,genes,sig,train,test,SEED+rep*FOLDS+fold)
            require(np.isnan(probs[rep,test]).all(),'Duplicate held-out prediction'); probs[rep,test]=prob
            metrics.append(dict(repeat=rep+1,fold=fold,train_donors=len(train),test_donors=len(test),**met))
            predictions.extend(dict(repeat=rep+1,fold=fold,donor_id=d.donor_id.iloc[j],group=d.group.iloc[j],probability=float(v)) for j,v in zip(test,prob))
            feature_lists.extend(dict(repeat=rep+1,fold=fold,ensembl_id=genes[k]) for k in ix)
            print(f'Repeat {rep+1} fold {fold}: held-out donor-balanced R2={met["r2"]:.4f}',flush=True)
    require(np.isfinite(probs).all(),'Incomplete predictions')
    aucs=[float(roc_auc_score(labels,v)) for v in probs]; ci=conditional_ci(labels,probs)
    md=pd.DataFrame(metrics)
    summary=dict(spec_sha256=sha(ROOT/'part-b/AIM2_SPEC.md'),head=git('rev-parse','HEAD').decode().strip(),n_donors=len(d),sampled_cells=len(rows),sampled_group_cells={g:int(np.isin(codes,np.flatnonzero(d.group.eq(g))).sum()) for g in ['BRCA1','control']},sampled_cells_per_donor_min=int(np.bincount(codes).min()),sampled_cells_per_donor_max=int(np.bincount(codes).max()),stored_values_checked=checked,shared_genes=len(genes),folds=len(md),r2_mean=float(md.r2.mean()),r2_median=float(md.r2.median()),r2_range=[float(md.r2.min()),float(md.r2.max())],signature_feature_overlap_range=[int(md.signature_feature_overlap.min()),int(md.signature_feature_overlap.max())],signature_scorable_range=[int(md.scorable.min()),int(md.scorable.max())],auc_by_repeat=aucs,mean_auc=float(np.mean(aucs)),auc_conditional_bootstrap_95ci=ci,nee_expression_accessed=False,study_mixing='not applicable: Reed only',versions=dict(python=sys.version.split()[0],numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,h5py=h5py.__version__,sklearn=sklearn.__version__),input_sha256={str(q.relative_to(ROOT)):sha(q) for q in [p.TABLE,gfile,mfile,source]})
    with tempfile.TemporaryDirectory(dir=LOCAL) as tmp:
        t=Path(tmp)
        sparse.save_npz(t/'sampled_counts_LOCAL.npz',x)
        pd.DataFrame(dict(row_index=rows,donor_id=d.donor_id.to_numpy()[codes])).to_csv(t/'sampled_cells_LOCAL.tsv',sep='\t',index=False)
        pd.DataFrame(dict(ensembl_id=genes)).to_csv(t/'genes.tsv',sep='\t',index=False)
        md.to_csv(t/'fold_metrics.tsv',sep='\t',index=False)
        pd.DataFrame(predictions).to_csv(t/'predictions_LOCAL.tsv',sep='\t',index=False)
        pd.DataFrame(feature_lists).to_csv(t/'fold_features.tsv',sep='\t',index=False)
        (t/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
        require(not OUT.exists(),'Output appeared during run'); t.rename(OUT)
    print(json.dumps(summary,indent=2)); print('Internal PCA complete. No Nee expression accessed.')

if __name__=='__main__': main()
