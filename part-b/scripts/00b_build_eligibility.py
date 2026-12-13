#!/usr/bin/env python3
"""Rebuild Freeze 1 analysis eligibility from H5AD obs and Nee supplementary Table 1.
No expression matrices are opened. Existing frozen CSVs are never overwritten.
Default: write regenerated copies and an aggregate comparison to local/00b_eligibility.
--install-missing: install only absent canonical CSVs after all checks pass.
"""
from pathlib import Path
import argparse, hashlib, importlib.util, json, re, subprocess, tempfile, zipfile
from xml.etree import ElementTree as ET
import h5py
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]; L=ROOT/'part-b/local'
REED=ROOT/'data/raw/Reed_2024/ihbca-v1-reed-2024-r1.h5ad'; NEE=ROOT/'data/raw/Nee_2023/ihbca-v1-nee-2023-r1.h5ad'
WNAME='NIHMS1930037-supplement-Supplementary_Tables.xlsx'
FRACS=['Epithelial enriched','Epithelial enriched - LASP-sorted','Stroma enriched']
REED_COLS=['donor_id','group','brca_status','tissue_condition','age_continuous','parity_count','sample_type','fib',*FRACS,'epi_frac','eligible','primary','S_R1_stroma_only','S_R3_parity_complete','S_R5_with_contralateral','secondary_BRCA1_vs_BRCA2']
NEE_COLS=['donor_id','patient','Patient No.','Patient ID','n_cells','Number of Cells','age','Age','group','BRCA1 Mutation','mutation','Tissue Source','surgical_procedure','Cancer History','diagnosis','Chemo','chemotherapy','Radiation','Hormone Therapy','hormone','fib','cell_state_fib_total','cell_state_unassigned','primary','S_N1','S_N2','S_N3','S_N4','S_N5','discrepancies']
FROZEN=[('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]
def check(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()
def gate():
    def git(*args): return subprocess.check_output(['git','-C',str(ROOT),*args])
    for tag,c in FROZEN:
        check(git('rev-parse',tag+'^{commit}').decode().strip()==c,'Freeze mismatch'); subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    check(git('show','part-b-freeze-1:part-b/PROTOCOL.md')==(ROOT/'part-b/PROTOCOL.md').read_bytes(),'Protocol changed')
    check(git('show','HEAD:'+str(Path(__file__).resolve().relative_to(ROOT)))==Path(__file__).read_bytes(),'Commit builder first')
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q','part-b/local/00b_eligibility/SUMMARY.json'],check=True)
def workbook(path):
    # Read Table 1 with standard-library XML; no optional Excel package required.
    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}; rel='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    with zipfile.ZipFile(path) as z:
        wb=ET.fromstring(z.read('xl/workbook.xml')); sheets=wb.find('x:sheets',ns)
        sheet=next(s for s in sheets if s.attrib['name']=='Table 1'); rid=sheet.attrib['{'+rel+'}id']
        rs=ET.fromstring(z.read('xl/_rels/workbook.xml.rels')); target=next(r.attrib['Target'] for r in rs if r.attrib['Id']==rid); target=target.lstrip('/') if target.startswith('/') else 'xl/'+target
        shared=[]
        if 'xl/sharedStrings.xml' in z.namelist(): shared=[''.join(t.text or '' for t in s.findall('.//x:t',ns)) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        rows=[]
        for row in ET.fromstring(z.read(target)).findall('.//x:sheetData/x:row',ns):
            vals={}
            for c in row.findall('x:c',ns):
                col=re.match('[A-Z]+',c.attrib['r']).group(); v=c.find('x:v',ns); typ=c.attrib.get('t'); value=v.text if v is not None else None
                if typ=='s': value=shared[int(value)]
                elif typ=='inlineStr': value=''.join(t.text or '' for t in c.findall('.//x:t',ns))
                vals[col]=value
            rows.append(vals)
    header=next(r for r in rows if any(str(v).strip()=='Patient No.' for v in r.values())); names={k:str(v).strip() for k,v in header.items() if v is not None}
    t=pd.DataFrame([{name:r.get(k) for k,name in names.items()} for r in rows]); t=t[pd.to_numeric(t['Number of Cells'],errors='coerce').notna()].copy(); t['Number of Cells']=pd.to_numeric(t['Number of Cells']).astype(int);t['Age']=pd.to_numeric(t['Age']).astype(int)
    check(len(t)==22 and t['Number of Cells'].is_unique,'Expected 22 unique sequencing donors in Table 1');return t

def read_obs(path,cols):
    spec=importlib.util.spec_from_file_location('audit',Path(__file__).with_name('00_metadata_audit.py')); mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    with h5py.File(path,'r') as f:
        return pd.DataFrame({c:mod.read_column(f['obs'],c).astype(object) for c in cols})
def donor_meta(obs,cols):
    check(obs.donor_id.notna().all(),'Missing donor ID');g=obs.groupby('donor_id',sort=True); check((g[cols].nunique(dropna=True)<=1).all().all(),'Conflicting within-donor metadata');return g[cols].first().reset_index()
def reed(obs):
    cols=['brca_status','tissue_condition','age_continuous','parity_count','sample_type'];d=donor_meta(obs,cols).set_index('donor_id');check(len(d)==55 and len(obs)==803283,'Reed atlas dimensions changed')
    fib=obs[obs.level1.eq('Fibroblast')]; d['fib']=fib.groupby('donor_id').size().reindex(d.index,fill_value=0).astype(int)
    ct=pd.crosstab(fib.donor_id,fib.sample_type_coarse);check(set(ct.columns)==set(FRACS) and int(ct.to_numpy().sum())==len(fib),'Unexpected or missing Reed fraction');d=d.join(ct.reindex(columns=FRACS).reindex(d.index,fill_value=0).astype(float))
    groups={('BRCA1','Mastectomy BRCA1'):'BRCA1',('BRCA1','Contralateral BRCA1'):'BRCA1_contra',('BRCA2','Mastectomy BRCA2'):'BRCA2',('assume_WT','Mammoplasty WT'):'control',('WT','Mastectomy WT'):'excluded_prophylactic_WT',('unknown','Mastectomy unknown'):'excluded_prophylactic_unknown'}
    d['group']=[groups[(b,t)] for b,t in zip(d.brca_status,d.tissue_condition)]; excluded=d.group.str.startswith('excluded_'); d.loc[excluded,FRACS]=np.nan # replicate frozen missingness, do not invent excluded-donor values
    d['epi_frac']=(d[FRACS[0]]+d[FRACS[1]])/d.fib;d['eligible']=d.fib.ge(250);d['primary']=d.eligible&d.group.isin(['BRCA1','control']);d['S_R1_stroma_only']=d.primary&d[FRACS[2]].ge(250);d['S_R3_parity_complete']=d.primary&d.parity_count.notna();d['S_R5_with_contralateral']=d.eligible&d.group.isin(['BRCA1','control','BRCA1_contra']);d['secondary_BRCA1_vs_BRCA2']=d.eligible&d.group.isin(['BRCA1','BRCA2'])
    d=pd.concat([d[~excluded],d[excluded]]).reset_index()[REED_COLS];check(d[d.primary].groupby('group').fib.sum().to_dict()=={'BRCA1':35984,'control':65901},'Reed primary totals changed')
    for flag,n in [('primary',32),('S_R1_stroma_only',29),('S_R3_parity_complete',29),('S_R5_with_contralateral',37),('secondary_BRCA1_vs_BRCA2',21)]:check(int(d[flag].sum())==n,'Reed flag count mismatch '+flag)
    return d

def nee(obs,t):
    cols=['patient','age','mutation','surgical_procedure','diagnosis','chemotherapy','hormone'];d=donor_meta(obs,cols).set_index('donor_id');check(len(d)==22 and len(obs)==230100,'Nee atlas dimensions changed');d['n_cells']=obs.groupby('donor_id').size();check(d.n_cells.is_unique,'Nonunique Nee cell counts')
    for name,mask in [('fib',obs.author_cell_type.eq('Fibroblasts')),('cell_state_fib_total',obs.cell_state.astype(str).str.match(r'^Fibroblasts(?:_|$)')),('cell_state_unassigned',obs.cell_state.eq('Fibroblasts'))]:d[name]=obs[mask].groupby('donor_id').size().reindex(d.index,fill_value=0).astype(int)
    wanted=['Patient No.','Patient ID','Number of Cells','Age','BRCA1 Mutation','Tissue Source','Cancer History','Chemo','Radiation','Hormone Therapy']; d=d.reset_index().merge(t[wanted],left_on='n_cells',right_on='Number of Cells',validate='one_to_one');check(len(d)==22,'Incomplete Table 1 join')
    c=d['Patient No.'].str.strip().str.startswith('BRCA1+/mut');check((c|d['BRCA1 Mutation'].eq('No (confirmed by sequencing)')).all(),'Unexpected Table 1 genotype');d['group']=np.where(c,'carrier','noncarrier');d['primary']=d.fib.ge(250)
    specific=d['BRCA1 Mutation'].str.strip().ne('Unknown');hist=d['Cancer History'].fillna('').str.strip().str.lower();personal=~hist.isin(['','-','none','unknown'])&~hist.str.startswith('family history'); chemo=d.Chemo.fillna('').str.strip().str.lower().eq('yes');contra=d['Tissue Source'].str.strip().str.lower().str.startswith('contralateral')
    d['S_N1']=d.primary&(~c|specific);d['S_N2']=d.primary&~(personal|chemo);d['S_N3']=d.primary&(c|~contra);d['S_N4']=d.primary&~d['Patient No.'].str.strip().isin(['BRCA1+/mut 1','Non-Carrier 1']);d['S_N5']=d.primary&(~c|d.mutation.eq('BRCA1'))
    # Regenerate objective conflict flags; historical narrative notes remain in original CSV.
    def notes(r):
        x=[]
        if re.search(r'\d+$',r['donor_id']).group()!=re.search(r'\d+$',r['Patient No.'].strip()).group():x.append('patient number differs; matched by total cells')
        if r['group']=='carrier' and r['mutation']!='BRCA1':x.append('processed mutation conflicts with Table 1')
        if int(r['age'])!=int(r['Age']):x.append('processed age conflicts with Table 1')
        proc=lambda v:str(v).strip().lower().replace('prophylatic','prophylactic')
        a,b=proc(r['Tissue Source']),proc(r['surgical_procedure']);
        if not (a==b or (a.startswith('contralateral') and b=='contralateral')):x.append('processed surgery conflicts with Table 1')
        if r['fib']!=r['cell_state_fib_total']:x.append('cell_state and author_cell_type fibroblast counts differ')
        if str(r['Chemo']).strip().lower()=='no' and r['chemotherapy']=='Chemotherapy':x.append('processed chemotherapy conflicts with Table 1')
        return '; '.join(x)
    d['discrepancies']=d.apply(notes,axis=1);d=d.sort_values('donor_id').reset_index(drop=True)[NEE_COLS];check(d[d.primary].groupby('group').fib.sum().to_dict()=={'carrier':17641,'noncarrier':37512},'Nee primary totals changed')
    for flag,n in [('primary',19),('S_N1',17),('S_N2',11),('S_N3',13),('S_N4',17),('S_N5',18)]:check(int(d[flag].sum())==n,'Nee flag count mismatch '+flag)
    return d

def compare(new,old,skip=()):
    check(set(new.columns)==set(old.columns),'Schema mismatch');a=new.set_index('donor_id').sort_index();b=old.set_index('donor_id').sort_index();check(a.index.equals(b.index),'Donor IDs mismatch');bad=[]
    for col in a.columns:
        if col in skip:continue
        try:pd.testing.assert_series_equal(a[col],b[col],check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-14)
        except AssertionError:bad.append(col)
    check(not bad,'Regenerated fields differ: '+', '.join(bad));return len(a.columns)-len(skip)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workbook',type=Path,required=True);ap.add_argument('--install-missing',action='store_true');args=ap.parse_args();gate();out=L/'00b_eligibility';check(not out.exists(),'Output exists; retain previous evidence');check(args.workbook.is_file(),'Workbook not found');check(sha(args.workbook)=='3be5fe34066b52a5115cf8fe43babc71a3729ce42ccd3885e48f5d6353ab687f','Workbook hash mismatch');L.mkdir(parents=True,exist_ok=True);
    results={}; pairs=[('reed_donor_eligibility_LOCAL.csv',reed(read_obs(REED,['donor_id','brca_status','tissue_condition','age_continuous','parity_count','sample_type','level1','sample_type_coarse'])),()),('nee_donor_reconciliation_LOCAL.csv',nee(read_obs(NEE,['donor_id','patient','age','mutation','surgical_procedure','diagnosis','chemotherapy','hormone','author_cell_type','cell_state']),workbook(args.workbook)),('discrepancies',))]
    with tempfile.TemporaryDirectory(dir=L) as tmp:
        p=Path(tmp)
        for name,d,skip in pairs:
            target=p/name;d.to_csv(target,index=False);original=L/name;row={'donors':len(d),'primary':int(d.primary.sum()),'regenerated_sha256':sha(target),'original_present':original.exists(),'comparison_excludes':list(skip)}
            if original.exists():row.update(fields_verified=compare(pd.read_csv(target),pd.read_csv(original),skip),original_sha256=sha(original),byte_identical=sha(original)==sha(target))
            results[name]=row
        (p/'SUMMARY.json').write_text(json.dumps({'tables':results,'expression_arrays_read':False,'notes':'Historical manual Nee discrepancy prose is not regenerated verbatim; all other fields compared, including flags and counts. Original inputs retained.'},indent=2)+'\n');p.rename(out)
    if args.install_missing:
        for name,_,_ in pairs:
            dst=L/name
            if not dst.exists():
                with dst.open('xb') as f:f.write((out/name).read_bytes())
    print((out/'SUMMARY.json').read_text());print('ELIGIBILITY REGENERATION PASS')
if __name__=='__main__':main()
