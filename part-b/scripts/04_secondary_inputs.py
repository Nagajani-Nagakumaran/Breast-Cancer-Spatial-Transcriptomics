#!/usr/bin/env python3
"""Secondary Reed pseudobulk and Reed/Nee annotation-only composition, after Freeze 2."""
import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile
import h5py
import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location('primary', Path(__file__).with_name('01_reed_pseudobulk.py'))
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
ROOT = p.ROOT
LOCAL = ROOT / 'part-b/local'
OUT = LOCAL / '04_secondary_inputs'

def check(ok, msg):
    if not ok: raise ValueError(msg)

def flag(d, col):
    v = d[col].astype(str).str.lower()
    check(v.isin(['true','false']).all(), f'Invalid {col}')
    return v.eq('true')

def read_obs(f, col):
    return p.audit.read_column(f['obs'], col).astype('string')

def composition(d, donor, broad, state, subtypes, groups, study):
    rows = []
    for r in d.itertuples(index=False):
        use = donor.eq(r.donor_id).fillna(False) & broad
        n = int(use.sum())
        check(n == r.fib, f'{study} fibroblast count mismatch')
        s = state[use]
        k = [int(s.eq(t).fillna(False).sum()) for t in subtypes]
        assigned = sum(k)
        for t, a in zip(subtypes, k):
            rows.append(dict(study=study, donor_id=r.donor_id, group=groups[r.group], subtype=t, k=a, assigned=assigned, broad_fib=n, assigned_fraction=assigned/n, eligible_composition=assigned/n>=.9))
    return pd.DataFrame(rows)

def main():
    f1 = p.check_freeze()
    f2 = subprocess.check_output(['git','-C',str(ROOT),'rev-parse','part-b-freeze-2^{commit}'],text=True).strip()
    check(f2=='e5d7ad96f83227e1daf25f168c025f55148b2edb','Wrong Freeze 2')
    check(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',f2,'HEAD']).returncode==0,'Freeze 2 not ancestor')
    check(subprocess.run(['git','-C',str(ROOT),'check-ignore','-q','part-b/local/04_secondary_inputs/SUMMARY.json']).returncode==0,'Output not ignored')
    check(not OUT.exists(),'Secondary input directory exists; do not overwrite')
    old = LOCAL/'01_reed_primary'
    previous = pd.read_csv(old/'counts.tsv.gz',sep='\t',index_col=0)
    d = pd.read_csv(p.TABLE,dtype={'donor_id':str})
    n = pd.read_csv(LOCAL/'nee_donor_reconciliation_LOCAL.csv',dtype={'donor_id':str})
    check(len(d)==55 and d.donor_id.is_unique and len(n)==22 and n.donor_id.is_unique,'Eligibility table invalid')
    primary = d.loc[flag(d,'primary')].copy()
    extra = d.loc[flag(d,'S_R5_with_contralateral') | flag(d,'secondary_BRCA1_vs_BRCA2')].copy().sort_values('donor_id')
    st = d.loc[flag(d,'S_R1_stroma_only')].copy().sort_values('donor_id')
    check(extra.groupby('group').size().to_dict()=={'BRCA1':11,'BRCA1_contra':5,'BRCA2':10,'control':21},'Wrong full secondary membership')
    check(st.groupby('group').size().to_dict()=={'BRCA1':10,'control':19},'Wrong stroma membership')
    check(set(primary.donor_id)==set(previous.columns),'Primary membership changed')
    with h5py.File(p.REED,'r') as f:
        g=p.gene_metadata(f); check(len(g)==33582,'Wrong Reed gene count')
        ix=g.index.get_indexer(previous.index); check((ix>=0).all() and len(ix)==23296,'Shared gene universe changed')
        donor=read_obs(f,'donor_id'); label=read_obs(f,'level1'); state=read_obs(f,'level2'); frac=read_obs(f,'sample_type_coarse')
        check(len(donor)==803283 and set(donor.dropna().unique())==set(d.donor_id),'Wrong Reed donors')
        broad=label.eq('Fibroblast').fillna(False)
        # Exact original Reed annotation. Unknown labels remain unassigned.
        subtypes=['FB1','FB2','FB3','FB4']
        # Keep the observed labels for diagnosis if source uses a prefix.
        observed=sorted(state[broad].dropna().unique().tolist())
        print('Reed level2 observed within fibroblasts:',observed,flush=True)
        check(set(subtypes).issubset(observed),'Unexpected Reed subtype labels; inspect before proceeding')
        rc=composition(primary,donor,broad,state,subtypes,{'BRCA1':'BRCA1','control':'control'},'Reed')
        # Aggregate all relevant donors once, then stroma-only in a separate bounded pass.
        def extract(table, mask, expected):
            code=donor.map(dict(zip(table.donor_id,range(len(table))))).fillna(-1).to_numpy(dtype=np.int64)
            code[~mask.to_numpy(dtype=bool)]=-1
            sizes=np.bincount(code[code>=0],minlength=len(table))
            check(np.array_equal(sizes,expected.to_numpy(dtype=np.int64)),'Cell counts differ from frozen table')
            for col in ['brca_status','tissue_condition']:
                v=read_obs(f,col); exp=donor.map(table.set_index('donor_id')[col]); use=code>=0
                check(v[use].eq(exp[use]).fillna(False).all(),f'{col} mismatch')
            x,checked=p.aggregate_csr(f['raw/X'],code,len(table),len(g))
            return pd.DataFrame(x[:,ix].T,index=previous.index,columns=table.donor_id),checked
        print('Extracting full secondary Reed counts',flush=True)
        full,checked=extract(extra,broad,extra.fib)
        check(np.array_equal(full.loc[:,previous.columns].to_numpy(),previous.to_numpy()),'Recomputed primary pseudobulk differs')
        print('Extracting stroma-enriched Reed counts',flush=True)
        stromal,checked_st=extract(st,broad & frac.eq('Stroma enriched').fillna(False),st['Stroma enriched'])
    # Nee annotation metadata only: no expression matrix or embeddings.
    with h5py.File(p.NEE,'r') as f:
        donor=read_obs(f,'donor_id'); broad=read_obs(f,'author_cell_type').eq('Fibroblasts').fillna(False); state=read_obs(f,'cell_state')
        check(len(donor)==230100 and set(donor.dropna().unique())==set(n.donor_id),'Wrong Nee donors')
        nc=composition(n.loc[flag(n,'primary')],donor,broad,state,['Fibroblasts_'+x for x in ['CLMP','COL1A1','DCN','IL6','MMP12','MMP3','PDGFRA']],{'carrier':'BRCA1','noncarrier':'control'},'Nee')
    comp=pd.concat([rc,nc],ignore_index=True)
    sizes=comp[['study','donor_id','group','eligible_composition']].drop_duplicates().groupby(['study','group','eligible_composition']).size()
    summary={'freeze1':f1,'freeze2':f2,'full_secondary_donors':extra.groupby('group').size().to_dict(),'stroma_donors':st.groupby('group').size().to_dict(),'full_stored_counts_checked':checked,'stroma_stored_counts_checked':checked_st,'primary_counts_reproduced_exactly':True,'nee_expression_accessed':False,'composition_eligibility':[{'study':a,'group':b,'eligible':bool(c),'donors':int(v)} for (a,b,c),v in sizes.items()]}
    with tempfile.TemporaryDirectory(dir=LOCAL) as tmp:
        t=Path(tmp)
        for name,mat,table,counts in [('full',full,extra,extra.fib),('stroma',stromal,st,st['Stroma enriched'])]:
            mat.rename_axis('ensembl_id').to_csv(t/f'{name}_counts.tsv.gz',sep='\t',compression='gzip')
            meta=table[['donor_id','group','age_continuous','parity_count','epi_frac','S_R3_parity_complete','S_R5_with_contralateral','secondary_BRCA1_vs_BRCA2']].copy()
            meta['fib']=counts.to_numpy(); meta['umi_shared_genes']=mat.sum().to_numpy()
            meta.to_csv(t/f'{name}_donors.tsv',sep='\t',index=False)
        comp.to_csv(t/'composition_LOCAL.tsv',sep='\t',index=False)
        (t/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
        check(not OUT.exists(),'Output appeared during run'); t.rename(OUT)
    print(json.dumps(summary,indent=2))
if __name__=='__main__': main()
