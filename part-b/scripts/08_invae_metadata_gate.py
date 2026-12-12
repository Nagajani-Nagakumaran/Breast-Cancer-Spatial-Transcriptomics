#!/usr/bin/env python3
"""Read only existing sampled row IDs, eligibility and Reed obs annotations."""
import importlib.util
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
ROOT=Path(__file__).resolve().parents[2]
LOCAL=ROOT/'part-b/local'
PCA=LOCAL/'06_aim2_pca'
spec=importlib.util.spec_from_file_location('primary',Path(__file__).with_name('01_reed_pseudobulk.py'))
p=importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
def require(ok,msg):
    if not ok: raise ValueError(msg)
def main():
    d=p.read_eligibility(p.TABLE)
    cell=pd.read_csv(PCA/'sampled_cells_LOCAL.tsv',sep='\t')
    rows=cell.row_index.to_numpy(dtype=np.int64)
    ids=pd.Index(d.donor_id).get_indexer(cell.donor_id)
    require(len(rows)==15553 and len(d)==32 and (ids>=0).all() and cell.row_index.is_unique and cell.row_index.is_monotonic_increasing,'Saved sample mismatch')
    require(np.array_equal(np.bincount(ids),np.minimum(d.fib.to_numpy(),500)),'Sample donor sizes mismatch')
    rawtable=pd.read_csv(p.TABLE).set_index('donor_id')
    age=rawtable.loc[d.donor_id,'age_continuous'].to_numpy(dtype=float)
    require(np.isfinite(age).all(),'Missing Reed age')
    with h5py.File(p.REED,'r') as f:
        def obs(col): return p.audit.read_column(f['obs'],col).astype('string').fillna('').to_numpy(dtype=str)[rows]
        require(np.array_equal(obs('donor_id'),cell.donor_id.to_numpy(dtype=str)),'Reed donor mismatch')
        require((obs('level1')=='Fibroblast').all(),'Reed fibroblast mismatch')
        raw=obs('sample_type_coarse')
    fracmap={'Stroma enriched':'stroma','Epithelial enriched':'epithelial','Epithelial enriched - LASP-sorted':'epithelial'}
    require(set(raw).issubset(fracmap),'Unexpected sample fraction')
    ageband=np.where(age<40,'under40','40plus')
    frac=np.array([fracmap[x] for x in raw]); labels=d.group.eq('BRCA1').to_numpy(dtype=int)
    m=pd.DataFrame({'donor_id':cell.donor_id,'age_band':ageband[ids],'fraction':frac,'group':d.group.to_numpy()[ids]})
    def counts(frame,cols):
        return frame.groupby(cols,observed=True).agg(cells=('donor_id','size'),donors=('donor_id','nunique')).reset_index().to_dict('records')
    fold=[]; fmetrics=pd.read_csv(PCA/'fold_metrics.tsv',sep='\t')
    for rep in range(3):
        for k,(tr,te) in enumerate(StratifiedKFold(5,shuffle=True,random_state=20261212+rep).split(np.arange(32),labels),1):
            train=m.loc[np.isin(ids,tr)]; test=m.loc[np.isin(ids,te)]
            ref=fmetrics[(fmetrics['repeat']==rep+1)&(fmetrics.fold==k)].iloc[0]
            require((len(train),len(test),len(tr),len(te))==(ref.train_cells,ref.test_cells,ref.train_donors,ref.test_donors),'PCA fold mismatch')
            cats={c: {v:int(train.loc[train[c].eq(v),'donor_id'].nunique()) for v in sorted(m[c].unique())} for c in ['age_band','fraction']}
            combo={a+'|'+b:int(train.loc[train.age_band.eq(a)&train.fraction.eq(b),'donor_id'].nunique()) for a in sorted(m.age_band.unique()) for b in sorted(m.fraction.unique())}
            fold.append(dict(repeat=rep+1,fold=k,training_category_donors=cats,training_joint_donors=combo))
    n=pd.read_csv(LOCAL/'nee_donor_reconciliation_LOCAL.csv'); n=n[n.primary.astype(str).str.lower().eq('true')].copy()
    require(len(n)==19 and n.Age.notna().all(),'Nee age metadata incomplete')
    n['age_band']=np.where(n.Age.astype(float)<40,'under40','40plus')
    out={'reed_sampled_cells':len(m),'reed_donors':len(d),'reed_original_fraction_labels':pd.Series(raw).value_counts().to_dict(),'reed_age_fraction_by_group':counts(m,['group','age_band','fraction']),'nee_age_band_donors':n.groupby(['group','age_band']).size().rename('donors').reset_index().to_dict('records'),'folds':fold,'minimum_training_donors_per_marginal_category':min(v for f in fold for c in f['training_category_donors'].values() for v in c.values()),'minimum_training_donors_per_joint_category':min(v for f in fold for v in f['training_joint_donors'].values()),'reed_expression_accessed':False,'nee_expression_accessed':False}
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
