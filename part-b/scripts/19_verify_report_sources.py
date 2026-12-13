#!/usr/bin/env python3
"""Verify historical source outputs and reproduce selected report tables locally.
No donor-level records are read or exported. Historical runs are not resumed.
"""
import hashlib,json,argparse
from pathlib import Path
import pandas as pd
import numpy as np
B=Path(__file__).resolve().parents[1]; L=B/'local'; T=B/'report/tables'
DIRS={'primary':'02_reed_primary_de','precaf':'03_reed_precaf','pca':'06_aim2_pca','scvi':'07_aim2_scvi','invae':'10_aim2_invae','external':'11_aim2_external','study':'12_aim2_study_mixing','exclusion':'13_aim2_signature_exclusion','shap':'14_aim2_shap','calibration':'15_aim2_calibration'}
def path(exp,n):return L/(('04_secondary_inputs' if n=='SUMMARY.json' else '05_secondary') if exp=='secondary' else DIRS[exp])/n
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(exp,n):return pd.read_csv(path(exp,n),sep='\t')
def same(a,b):
    pd.testing.assert_frame_equal(a.reset_index(drop=True),b.reset_index(drop=True),check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-14)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=L/'19_report_verification');a=ap.parse_args();o=a.out
    if o.exists():raise FileExistsError('Preserve original verification')
    h=pd.read_csv(B/'report/source_checksums.tsv',sep='\t');fail=[]
    for r in h.itertuples(index=False):
        p=path(r.experiment,r.source_member)
        if not p.is_file() or sha(p)!=r.sha256:fail.append(r.experiment+'/'+r.source_member)
    if fail:raise ValueError('Historical source missing or changed: '+', '.join(fail))
    direct={'DE_all_tested.tsv':('primary','DE_all_tested.tsv'),'precaf_tests.tsv':('precaf','signature_tests.tsv'),'secondary_DE_summary.tsv':('secondary','secondary_DE_summary.tsv'),'composition_summary.tsv':('secondary','composition_summary.tsv'),'internal_fold_metrics.tsv':('invae','fold_metrics.tsv'),'external_metrics.tsv':('external','external_metrics.tsv'),'study_fold_metrics.tsv':('study','fold_metrics.tsv'),'study_model_summary.tsv':('study','model_summary.tsv'),'signature_exclusion_folds.tsv':('exclusion','fold_metrics.tsv'),'signature_exclusion_models.tsv':('exclusion','model_summary.tsv'),'signature_exclusion_features.tsv':('exclusion','feature_exclusion.tsv'),'shap_fold_summary.tsv':('shap','fold_summary.tsv'),'shap_latent_features.tsv':('shap','latent_feature_fold.tsv'),'shap_model_summary.tsv':('shap','model_summary.tsv'),'shap_pca_gene_stability.tsv':('shap','pca_gene_stability.tsv'),'calibration_folds.tsv':('calibration','fold_metrics.tsv')}
    for n,(e,f) in direct.items():same(rd(e,f),pd.read_csv(T/n,sep='\t'))
    s=json.loads(path('invae','SUMMARY.json').read_text());ex=rd('external','external_metrics.tsv');st=rd('study','model_summary.tsv').set_index('model');rows=[]
    for m,r in s['models'].items():
        if m=='covariates_only':continue
        d={'model':m,'internal_r2':r['r2_mean'],'internal_auc':r['mean_auc'],'internal_auc_lo':r['auc_conditional_bootstrap_95ci'][0],'internal_auc_hi':r['auc_conditional_bootstrap_95ci'][1],'fraction_ba':r['fraction_balanced_accuracy_mean']}
        for regime in ['zero','joint']:
            q=ex[(ex.model==m)&(ex.regime==regime)].iloc[0]
            for k in ['r2','auc','auc_lo','auc_hi']:d[regime+'_'+k]=q[k]
        d.update(st.loc[m].to_dict());rows.append(d)
    models=pd.DataFrame(rows);same(models,pd.read_csv(T/'model_comparison.tsv',sep='\t'))
    # Check aggregate gene annotation through an Ensembl-keyed join (not causal evidence).
    g=rd('shap','pca_gene_stability.tsv');de=rd('primary','DE_all_tested.tsv');ann=g.merge(de[['ensembl_id','hgnc_symbol','FDR']],left_on='gene',right_on='ensembl_id',how='left',validate='one_to_one').drop(columns='ensembl_id');same(ann,pd.read_csv(T/'shap_gene_annotation.tsv',sep='\t'))
    o.mkdir(parents=True); (o/'model_comparison.tsv').write_text(models.to_csv(sep='\t',index=False));(o/'shap_gene_annotation.tsv').write_text(ann.to_csv(sep='\t',index=False))
    for n,(e,f) in direct.items():(o/n).write_bytes(path(e,f).read_bytes())
    result={'historical_source_hashes_verified':len(h),'direct_tables_semantically_matched':len(direct),'derived_tables_semantically_matched':2,'note':'Historical aggregate outputs only. No model refitting or full fresh reproduction; report JSON and narrative not regenerated.'}
    (o/'SUMMARY.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));print('REPORT SOURCE VERIFICATION PASS')
if __name__=='__main__':main()
