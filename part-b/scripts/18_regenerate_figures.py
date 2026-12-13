#!/usr/bin/env python3
"""Regenerate equivalent figures from committed aggregate tables, without raw data."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
B=Path(__file__).resolve().parents[1]
MODELS=['PCA','scVI','inVAE_full','inVAE_invariant','inVAE_spurious']
NAMES=['PCA','scVI','inVAE full','inVAE invariant','inVAE spurious']
COL=['#4477AA','#EE6677','#228833']
def table(name):return pd.read_csv(B/'report/tables'/name,sep='\t')
def ordered(d):
    if len(d)!=5 or set(d.model)!=set(MODELS):raise ValueError('Unexpected model rows')
    d=d.set_index('model').loc[MODELS]
    return d
def grouped(d,cols,labels,ylabel,title,path):
    fig,ax=plt.subplots(figsize=(9,5)); x=np.arange(5); w=.75/len(cols)
    for i,(col,label) in enumerate(zip(cols,labels)):
        v=d[col].to_numpy(float); assert np.isfinite(v).all(); ax.bar(x+(i-(len(cols)-1)/2)*w,v,w,label=label,color=COL[i])
    ax.axhline(0,color='black',lw=.7); ax.set(xticks=x,xticklabels=NAMES,ylabel=ylabel,title=title);ax.tick_params(axis='x',rotation=15);ax.legend(frameon=False);ax.grid(axis='y',alpha=.2);fig.tight_layout();fig.savefig(path,dpi=180);plt.close(fig)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=B/'local/18_figures');args=ap.parse_args();o=args.out
    if o.exists():raise FileExistsError('Choose a new output directory; original figures preserved')
    o.mkdir(parents=True)
    d=ordered(table('model_comparison.tsv'))
    grouped(d,['internal_r2','zero_r2','joint_r2'],['Internal Reed','Reed-only transfer*','Joint unlabelled fit'],'Expression-score R²','Expression-score prediction (*inVAE missing-fraction probe)',o/'signature_preservation.png')
    fig,ax=plt.subplots(figsize=(9,5)); x=np.arange(5)
    for i,(c,l) in enumerate(zip(['internal','zero','joint'],['Internal','Reed-only transfer*','Joint fit'])):
        v=d[c+'_auc'].to_numpy();lo=d[c+'_auc_lo'].to_numpy();hi=d[c+'_auc_hi'].to_numpy();assert np.isfinite([v,lo,hi]).all(); ax.errorbar(x+(i-1)*.23,v,yerr=[v-lo,hi-v],fmt='o',capsize=3,label=l,color=COL[i])
    ax.axhline(.5,color='grey',ls='--');ax.set(ylim=(0,1.02),xticks=x,xticklabels=NAMES,ylabel='Donor AUROC',title='Genotype discrimination (conditional bootstrap intervals)');ax.tick_params(axis='x',rotation=15);ax.legend(frameon=False);fig.tight_layout();fig.savefig(o/'genotype_discrimination.png',dpi=180);plt.close(fig)
    d2=ordered(table('study_model_summary.tsv'));fig,ax=plt.subplots(figsize=(8,5.2));offs=[(-12,10),(-12,-10),(-12,0),(-12,-12),(10,9)]
    for i,(m,r) in enumerate(d2.iterrows()):
        c=m.startswith('inVAE');ax.scatter(r.study_ba,r.signature_r2_pooled,c='#b35b36' if c else '#276487',marker='^' if c else 'o',s=80);ax.annotate(NAMES[i],(r.study_ba,r.signature_r2_pooled),xytext=offs[i],textcoords='offset points',ha='left' if i==4 else 'right')
    ax.set(xlim=(.8,1.025),ylim=(0,.65),xlabel='Study-membership balanced accuracy',ylabel='Pooled expression-score prediction R²',title='Study predictability and expression-score prediction');ax.grid(alpha=.2);ax.text(.02,.98,'PCA/scVI: expression only\nFinVAE: study-conditioned encoder',transform=ax.transAxes,va='top');fig.text(.5,.02,'Five held-out donor folds; distinct encoder inputs, not a like-for-like ranking.',ha='center',fontsize=9);fig.tight_layout(rect=(0,.045,1,1));fig.savefig(o/'study_tradeoff.png',dpi=180);plt.close(fig)
    grouped(ordered(table('signature_exclusion_models.tsv')),['original_r2','excluded_r2'],['Original','100 signature genes excluded'],'Expression-score R²','Direct input-feature exclusion (15 matched folds)',o/'signature_exclusion.png')
    sh=table('shap_model_summary.tsv');a=ordered(sh[sh.task=='BRCA1']);s=ordered(sh[sh.task=='study_linear_probe']);fig,axs=plt.subplots(1,2,figsize=(12,5));axs[0].barh(NAMES,a.mean_top3_share,color=COL[0]);axs[0].set(xlim=(0,1),xlabel='Top-three absolute SHAP share',title='Genotype probe (15 folds)');axs[1].barh(NAMES,s.mean_study_donor_ba,color=COL[1]);axs[1].axvline(.5,ls='--',color='grey');axs[1].set(xlim=(0,1.03),xlabel='Donor-balanced accuracy',title='Study linear probe (5 folds)');fig.tight_layout();fig.savefig(o/'shap_summary.png',dpi=180);plt.close(fig)
    cal=table('calibration_folds.tsv'); assert len(cal)==15; v=list(d.internal_r2)+[cal.qc_knn_r2.mean(),cal.constant_train_mean_r2.mean()];fig,ax=plt.subplots(figsize=(8,5));ax.barh(NAMES+['QC-only','Constant'],v,color=[COL[0]]*5+['#999999']*2);ax.axvline(0,color='black',lw=.7);ax.set(xlabel='Mean donor-balanced R²',title='Post-audit score-prediction calibration');ax.invert_yaxis();fig.tight_layout();fig.savefig(o/'calibration.png',dpi=180);plt.close(fig)
    print('FIGURES PASS:',len(list(o.glob('*.png'))),'equivalent figures; original report images unchanged')
if __name__=='__main__':main()
