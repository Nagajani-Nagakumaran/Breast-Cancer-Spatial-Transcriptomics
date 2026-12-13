#!/usr/bin/env python3
"""Freeze 1: primary Reed pseudobulk only. Nee raw/var metadata only.
Run from the repo root. All outputs go under ignored part-b/local/.
No differential expression, filtering, normalisation or signature selection.
"""
import argparse
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import tempfile
import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REED = ROOT / 'data/raw/Reed_2024/ihbca-v1-reed-2024-r1.h5ad'
NEE = ROOT / 'data/raw/Nee_2023/ihbca-v1-nee-2023-r1.h5ad'
TABLE = ROOT / 'part-b/local/reed_donor_eligibility_LOCAL.csv'
OUT = ROOT / 'part-b/local/01_reed_primary'
spec = importlib.util.spec_from_file_location('phase0', Path(__file__).with_name('00_metadata_audit.py'))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_freeze():
    def git(*args):
        return subprocess.check_output(['git', '-C', str(ROOT), *args])
    tag = git('rev-parse','part-b-freeze-1^{commit}').decode().strip()
    require(tag == '449b1e147dc816db96d91a8aaf53a4adde945a86', 'Unexpected Freeze 1 commit')
    f2 = git('rev-parse','part-b-freeze-2^{commit}').decode().strip()
    require(f2 == 'e5d7ad96f83227e1daf25f168c025f55148b2edb', 'Unexpected Freeze 2 commit')
    require(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',f2,'HEAD']).returncode == 0, 'Freeze 2 is not an ancestor of HEAD')
    require(subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',tag,'HEAD']).returncode == 0, 'Freeze 1 is not an ancestor of HEAD')
    require(git('show', 'part-b-freeze-1:part-b/PROTOCOL.md') == (ROOT/'part-b/PROTOCOL.md').read_bytes(), 'Protocol differs from frozen tag')
    return tag


def gene_metadata(f):
    g = audit.read_dataframe(f['raw/var'])
    ids = g.index.astype(str)
    require(ids.is_unique, 'Duplicate Ensembl IDs')
    require(all(re.fullmatch(r'ENSG\d+(?:\.\d+)?', x) for x in ids), 'Non-Ensembl gene ID in raw/var')
    return g


def read_eligibility(path):
    d = pd.read_csv(path, dtype={'donor_id':str})
    require(len(d)==55 and d.donor_id.notna().all() and d.donor_id.is_unique, 'Expected 55 distinct Reed donor records')
    require(d.primary.astype(str).str.lower().isin(['true','false']).all(), 'Unexpected primary flag')
    d = d.loc[d.primary.astype(str).str.lower().eq('true')].copy().sort_values('donor_id').reset_index(drop=True)
    require(d.groupby('group').size().to_dict()=={'BRCA1':11,'control':21}, 'Primary groups differ from Freeze 1')
    require(d.groupby('group').fib.sum().to_dict()=={'BRCA1':35984,'control':65901}, 'Frozen fibroblast totals differ')
    require(d.fib.ge(250).all() and np.isfinite(d.age_continuous).all(), 'Coverage or age invalid')
    require(d.loc[d.group=='BRCA1','brca_status'].eq('BRCA1').all() and d.loc[d.group=='control','brca_status'].eq('assume_WT').all(), 'Unexpected genotype')
    return d


def aggregate_csr(matrix, donor_code, n_donors, n_genes, block_rows=512, progress=True):
    """Read contiguous blocks of CSR entries; validate all entries of selected rows.
    Unselected Reed entries in a block may be read transiently but never aggregated.
    Integer accumulation, avoiding float rounding. Memory is bounded by block size.
    """
    enc = audit.encoding(matrix)
    require(enc=='csr_matrix', f'Expected CSR, got {enc}')
    shape = tuple(matrix.attrs['shape'])
    require(shape == (len(donor_code), n_genes), 'Matrix shape mismatch')
    ptr = matrix['indptr'][()].astype(np.int64)
    require(len(ptr)==shape[0]+1 and ptr[0]==0 and (np.diff(ptr)>=0).all() and ptr[-1]==len(matrix['data'])==len(matrix['indices']), 'Invalid CSR pointers')
    counts = np.zeros((n_donors,n_genes), dtype=np.int64)
    checked = 0
    selected = np.flatnonzero(donor_code>=0)
    require(len(selected)>0, 'No selected cells')
    blocks = np.unique(selected//block_rows)
    for i,b in enumerate(blocks):
        lo=int(b*block_rows); hi=min(lo+block_rows,shape[0]); lengths=np.diff(ptr[lo:hi+1])
        codes=np.repeat(donor_code[lo:hi], lengths)
        use=codes>=0
        vals=matrix['data'][ptr[lo]:ptr[hi]][use]
        idx=matrix['indices'][ptr[lo]:ptr[hi]][use]
        require(np.isfinite(vals).all() and (vals>=0).all() and (vals==np.floor(vals)).all(), f'Nonfinite, negative or noninteger selected count in block {b}')
        require((vals<2**53).all(), 'Unexpectedly large UMI count')
        require((idx>=0).all() and (idx<n_genes).all(), 'Invalid gene index')
        np.add.at(counts,(codes[use],idx),vals.astype(np.int64))
        checked+=len(vals)
        if progress and ((i+1)%100==0 or i+1==len(blocks)):
            print(f'Processed {i+1}/{len(blocks)} selected-cell blocks',flush=True)
    require(checked==int(np.diff(ptr)[selected].sum()), 'Stored entry accounting mismatch')
    require((counts>=0).all() and (counts.sum(axis=1)>0).all(), 'Invalid aggregated counts')
    return counts,checked


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    tag=check_freeze()
    require(not OUT.exists(), f'Output already exists: {OUT}; do not overwrite without review')
    d=read_eligibility(TABLE)
    # Only gene metadata in Nee; no access to its expression arrays, cells or embeddings.
    with h5py.File(NEE,'r') as f:
        nee_ids=gene_metadata(f).index
        require(len(nee_ids)==23974, 'Nee gene count differs from audit')
    with h5py.File(REED,'r') as f:
        g=gene_metadata(f)
        require(len(g)==33582, 'Reed gene count differs from audit')
        obs=f['obs']
        donor=audit.read_column(obs,'donor_id').astype('string')
        label=audit.read_column(obs,'level1').astype('string')
        require(len(donor)==803283 and len(label)==len(donor), 'Reed dimensions differ from audit')
        require(donor.notna().all() and set(donor.unique())==set(pd.read_csv(TABLE,dtype={'donor_id':str}).donor_id), 'Reed donor IDs differ from frozen table')
        code=donor.map(dict(zip(d.donor_id,range(len(d))))).fillna(-1).to_numpy(dtype=np.int64)
        code[~label.eq('Fibroblast').fillna(False).to_numpy(dtype=bool)]=-1
        per_donor=np.bincount(code[code>=0],minlength=len(d))
        require(np.array_equal(per_donor,d.fib.to_numpy()), 'Per-donor fibroblast counts differ from frozen table')
        for col in ['brca_status','tissue_condition']:
            vals=audit.read_column(obs,col).astype('string')
            expected=donor.map(d.set_index('donor_id')[col])
            selected=code>=0
            require(vals[selected].eq(expected[selected]).fillna(False).all(),f'{col} inconsistent with eligibility table')
        shared=g.index.isin(nee_ids)
        require(shared.any(), 'No shared Ensembl IDs')
        print(f'Primary donors: {len(d)}; fibroblasts: {per_donor.sum():,}; shared Ensembl IDs: {shared.sum():,}',flush=True)
        all_counts,checked=aggregate_csr(f['raw/X'],code,len(d),len(g))
    counts=all_counts[:,shared]
    require((counts.sum(axis=1)>0).all(), 'Zero shared-gene library')
    # Feature names are candidate symbols, not proof of HGNC-approved status.
    features=pd.DataFrame({'ensembl_id':g.index[shared], 'feature_name':g.loc[shared,'feature_name'].to_numpy()})
    meta=d[['donor_id','group','age_continuous','parity_count','fib','epi_frac']].copy()
    meta['umi_all_genes']=all_counts.sum(axis=1)
    meta['umi_shared_genes']=counts.sum(axis=1)
    summary={'freeze1_commit':tag,'reed_donors':int(len(d)),'reed_fibroblasts':int(per_donor.sum()),'group_donors':d.groupby('group').size().to_dict(),'group_fibroblasts':d.groupby('group').fib.sum().to_dict(),'reed_raw_genes':int(len(g)),'nee_raw_genes':int(len(nee_ids)),'shared_ensembl_genes':int(shared.sum()),'selected_stored_values_checked':int(checked),'all_selected_values_nonnegative_integer':True,'nee_expression_accessed':False,'outputs_local_only':True}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT.parent) as temp:
        t=Path(temp)
        pd.DataFrame(counts.T,index=g.index[shared],columns=d.donor_id).rename_axis('ensembl_id').to_csv(t/'counts.tsv.gz',sep='\t',compression='gzip')
        features.to_csv(t/'genes.tsv',sep='\t',index=False)
        meta.to_csv(t/'donors.tsv',sep='\t',index=False)
        (t/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
        # Publish the complete local directory only after all checks and writes succeed.
        require(not OUT.exists(), 'Output appeared during run')
        t.rename(OUT)
    print(json.dumps(summary,indent=2))
    print('Extraction complete. No differential expression run.')

if __name__=='__main__':
    main()
