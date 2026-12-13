#!/usr/bin/env python3
"""Capture input hashes and current environment inventories locally; never publish donor data."""
import argparse, hashlib, json, subprocess, tempfile
from pathlib import Path
R=Path(__file__).resolve().parents[2]; L=R/'part-b/local'
ENVS=['partb-audit','partb-edger','partb-aim2-pca','partb-aim2-scvi','partb-aim2-invae']
def check(ok, message):
    if not ok:
        raise ValueError(message)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workbook',type=Path,required=True);ap.add_argument('--conda',default='conda');args=ap.parse_args()
    out=L/'17_provenance';check(not out.exists(),'Preserve previous provenance snapshot')
    files={'Reed H5AD':R/'data/raw/Reed_2024/ihbca-v1-reed-2024-r1.h5ad','Nee H5AD':R/'data/raw/Nee_2023/ihbca-v1-nee-2023-r1.h5ad','Nee supplementary workbook':args.workbook,'HGNC snapshot':L/'reference/hgnc_complete_set.txt'}
    inputs={}
    for key,p in files.items():
        print('Hashing '+key,flush=True); check(p.is_file(),key+' missing'); inputs[key]={'filename':p.name,'bytes':p.stat().st_size,'sha256':sha(p)}
    check(inputs['Nee supplementary workbook']['sha256']=='3be5fe34066b52a5115cf8fe43babc71a3729ce42ccd3885e48f5d6353ab687f','Workbook differs from archived Table 1 source')
    subprocess.run(['git','-C',str(R),'check-ignore','-q','part-b/local/17_provenance/SUMMARY.json'],check=True)
    with tempfile.TemporaryDirectory(dir=L) as tmp:
        p=Path(tmp);versions={}
        for env in ENVS:
            print('Inventory '+env,flush=True)
            raw=subprocess.check_output([args.conda,'list','-n',env,'--json']); records=json.loads(raw)
            # Only package name/version/build; no local URLs, channel tokens or paths in export.
            versions[env]=[{'name':q['name'],'version':q['version'],'build':q.get('build_string',q.get('build',''))} for q in sorted(records,key=lambda v:v['name'])]
            # Explicit conda URLs and pip freeze can contain local paths or credentials; local only.
            (p/(env+'_conda_explicit_LOCAL.txt')).write_bytes(subprocess.check_output([args.conda,'list','-n',env,'--explicit']))
            if env!='partb-edger':
                (p/(env+'_pip_freeze_LOCAL.txt')).write_bytes(subprocess.check_output([args.conda,'run','-n',env,'python','-m','pip','freeze']))
        summary={'inputs':inputs,'environment_snapshot':'Current installed environments at audit follow-up; not proof of versions at original training time. Compare against original run manifests.','environment_names':ENVS,'hgnc_download_date':None,'note':'HGNC original download date not established; filesystem modification time is not a verified download date.'}
        (p/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n');(p/'environment_inventory.json').write_text(json.dumps(versions,indent=2)+'\n');p.rename(out)
    print(json.dumps(summary,indent=2));print('PROVENANCE PASS')
if __name__=='__main__':main()
