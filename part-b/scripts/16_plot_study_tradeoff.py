#!/usr/bin/env python3
"""Reproduce post-audit study comparison figure from aggregate table."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
r=Path(__file__).resolve().parents[1]/'report'; d=pd.read_csv(r/'tables/study_model_summary.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(8,5.2));
for i,row in d.iterrows():
    c=row.model.startswith('inVAE'); ax.scatter(row.study_ba,row.signature_r2_pooled,c='#b35b36' if c else '#276487',marker='^' if c else 'o',s=80)
    offsets={'PCA':(-13,9),'scVI':(-13,-13),'inVAE_full':(-13,0),'inVAE_invariant':(-12,-12),'inVAE_spurious':(10,9)}
    ax.annotate(row.model.replace('_',' '),(row.study_ba,row.signature_r2_pooled),xytext=offsets[row.model],textcoords='offset points',ha='left' if row.model=='inVAE_spurious' else 'right',fontsize=10)
ax.set(xlim=(.80,1.025),ylim=(0,.65),xlabel='Study-membership balanced accuracy',ylabel='Pooled expression-score prediction R²',title='Study predictability and expression-score prediction')
ax.grid(alpha=.2); ax.text(.02,.98,'●  PCA/scVI: expression only\n▲  FinVAE: study-conditioned encoder',transform=ax.transAxes,va='top',fontsize=10); fig.text(.5,.02,'Five held-out donor folds; distinct encoder inputs, not a like-for-like ranking.',ha='center',fontsize=9); fig.tight_layout(rect=(0,.045,1,1)); fig.savefig(r/'figures/study_tradeoff.png',dpi=180); plt.close(fig)
