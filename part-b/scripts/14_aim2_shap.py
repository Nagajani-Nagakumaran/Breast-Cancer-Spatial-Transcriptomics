#!/usr/bin/env python3
"""Exact interventional linear logit SHAP; original internal and study embeddings."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(k,'2')
import argparse, importlib.util, json, itertools, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[2]; B=ROOT/'part-b'; L=B/'local'; OUT=L/'14_aim2_shap'; I=L/'10_aim2_invae'; S=L/'12_aim2_study_mixing'; P=L/'06_aim2_pca'; V=L/'07_aim2_scvi'; SPEC=B/'AIM2_SHAP_SPEC.md'; SCRIPT=Path(__file__).resolve(); SEED=20261212
NAMES=['PCA','scVI','inVAE_full','inVAE_invariant','inVAE_spurious']
def require(ok,msg):
    if not ok: raise ValueError(msg)
def load(n):
    spec=importlib.util.spec_from_file_location(n,B/'scripts'/n); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
def linear_shap(w, intercept, train, test):
    w=np.asarray(w,dtype=float); mu=np.asarray(train,dtype=float).mean(0); test=np.asarray(test,dtype=float)
    phi=(test-mu)*w; baseline=float(intercept+mu@w)
    return phi,baseline

def probe(a,b,labels,train,test):
    sc=StandardScaler().fit(a); u=sc.transform(a); v=sc.transform(b)
    clf=LogisticRegression(C=1,solver='lbfgs',class_weight='balanced',max_iter=2000).fit(u,labels[train]); require(np.array_equal(clf.classes_,[0,1]),'Class encoding')
    phi,baseline=linear_shap(clf.coef_[0],clf.intercept_[0],u,v); logit=clf.decision_function(v)
    err=float(np.max(np.abs(phi.sum(1)+baseline-logit))); require(err<2e-5,'SHAP additivity failure')
    return sc,clf,phi,logit,clf.predict_proba(v)[:,1],err

def summary_row(task,name,fold,phi,err):
    imp=np.abs(phi).mean(0); total=imp.sum(); require(np.isfinite(imp).all() and total>0,'Invalid attribution')
    profile=np.sort(imp/total)[::-1]
    row=dict(task=task,model=name,fold=fold,dimensions=len(imp),mean_total_abs_shap=float(total),top3_share=float(profile[:3].sum()),additivity_max_error=err)
    if name=='inVAE_full': row['invariant_block_share']=float(imp[:15].sum()/total); row['spurious_block_share']=float(imp[15:].sum()/total)
    return row,profile,imp

def parts(name,a,b):
    if name!='inVAE': return [(name,a,b)]
    return [('inVAE_full',a,b),('inVAE_invariant',a[:,:15],b[:,:15]),('inVAE_spurious',a[:,15:],b[:,15:])]

def checked_latent(a,b,n,m):
    require(a.shape==(n,20) and b.shape==(m,20) and np.isfinite(a).all() and np.isfinite(b).all(),'Checkpoint shape/finite failure')

def gene_phi(pca,sc,clf,ga,gb,logit):
    # Donor averaging commutes with the affine PCA transform.
    w=pca.components_.astype(float).T@(clf.coef_[0]/sc.scale_)
    intercept=float(clf.intercept_[0]-(pca.mean_.astype(float)@w)-(sc.mean_@(clf.coef_[0]/sc.scale_)))
    phi,baseline=linear_shap(w,intercept,ga,gb)
    # Evaluate the same fitted affine map in float64, without refitting any model.
    # Original PCA/StandardScaler transformations and donor means are float32.
    projected=(np.asarray(gb,dtype=np.float64)-pca.mean_.astype(float))@pca.components_.astype(float).T
    reference=((projected-sc.mean_)/sc.scale_)@clf.coef_[0]+clf.intercept_[0]
    exact_err=float(np.max(np.abs(phi.sum(1)+baseline-reference)))
    require(exact_err<1e-9,'Gene SHAP affine additivity failure: '+str(exact_err))
    err=float(np.max(np.abs(phi.sum(1)+baseline-logit)))
    require(err<1e-4,'Gene SHAP original-logit reconstruction failure: '+str(err))
    return phi,w,err,exact_err

def smoke():
    rng=np.random.default_rng(9); a=rng.normal(size=(24,9)); b=rng.normal(size=(8,9)); labels=np.arange(32)%2; pca=PCA(4).fit(a); sc,clf,phi,logit,pr,err=probe(pca.transform(a),pca.transform(b),labels,np.arange(24),np.arange(24,32)); g,w,e,affine_error=gene_phi(pca,sc,clf,a,b,logit)
    # Enumerate the interventional coalition game for a small linear model.
    x=np.array([[1.,3.,-2.]]); bg=np.array([[0.,1.,2.],[2.,0.,1.]]); w=np.array([.5,-2.,1.]); ph,_=linear_shap(w,.2,bg,x); exact=np.zeros(3)
    for order in itertools.permutations(range(3)):
        prev=bg.copy()
        for j in order:
            before=(prev@w).mean(); prev[:,j]=x[0,j]; exact[j]+=((prev@w).mean()-before)/6
    require(np.allclose(ph[0],exact),'Coalition SHAP test failed'); print('SYNTHETIC SHAP PASS',err,e,affine_error)

def main():
    old=load('10_aim2_invae.py'); base=load('06_aim2_pca.py'); sha=old.sha
    require(old.git('branch','--show-current')=='part-b-development','Wrong branch')
    for tag,c in [('part-b-freeze-1','449b1e147dc816db96d91a8aaf53a4adde945a86'),('part-b-freeze-2','e5d7ad96f83227e1daf25f168c025f55148b2edb')]:
        require(old.git('rev-parse',tag+'^{commit}')==c,'Freeze mismatch'); subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',c,'HEAD'],check=True)
    require(subprocess.check_output(['git','-C',str(ROOT),'show','part-b-freeze-1:part-b/PROTOCOL.md'])==(B/'PROTOCOL.md').read_bytes(),'Protocol changed')
    for p in [SPEC,SCRIPT,B/'scripts/06_aim2_pca.py',B/'scripts/10_aim2_invae.py',B/'scripts/12_aim2_study_mixing.py']:
        require(subprocess.check_output(['git','-C',str(ROOT),'show','HEAD:'+str(p.relative_to(ROOT))])==p.read_bytes(),'Commit unchanged '+str(p))
    subprocess.run(['git','-C',str(ROOT),'check-ignore','-q',str(OUT.relative_to(ROOT)/'SUMMARY.json')],check=True)
    require(not (OUT/'SUMMARY.json').exists(),'Completed results exist; no overwrite'); old.pca_env(); q=old.prepared(); x=sparse.load_npz(P/'sampled_counts_LOCAL.npz').tocsr(); y=base.lognorm(x)
    ref=json.loads((I/'SUMMARY.json').read_text()); require(ref['spec_sha256']==sha(B/'AIM2_INVAE_SPEC.md'),'Original spec mismatch')
    pp=pd.read_csv(I/'predictions_LOCAL.tsv',sep='\t'); donor=q['donor']; labels=q['labels']; genes=q['genes']; require(len(pp)==576 and len(genes)==23296 and len(labels)==32,'Original inputs mismatch')
    paths=[SCRIPT,SPEC,I/'SUMMARY.json',I/'predictions_LOCAL.tsv',I/'prepared_LOCAL.npz',P/'sampled_counts_LOCAL.npz',S/'SUMMARY.json',S/'design_LOCAL.npz',S/'manifest_LOCAL.json']
    rows=[]; feats=[]; profiles={}; gs=[]; tops=[]; gerrs=[]; gexact=[]; pmax=0.; probs={n:np.full((3,32),np.nan) for n in NAMES}
    def record(task,name,key,phi,err,**extra):
        row,profile,imp=summary_row(task,name,key,phi,err); row.update(extra); rows.append(row); profiles.setdefault((task,name),[]).append(profile)
        feats.extend(dict(task=task,model=name,fold=key,latent_feature=j+1,mean_abs_shap=float(v)) for j,v in enumerate(imp))
    with threadpool_limits(limits=2):
        for rep in range(1,4):
            for f in range(1,6):
                key=f'{rep}_{f}'; a,b,ix,tr,te=[q[k+'_'+key] for k in ('a','b','ix','tr','te')]; require(not np.intersect1d(tr,te).size and np.array_equal(a,np.flatnonzero(np.isin(donor,tr))) and np.array_equal(b,np.flatnonzero(np.isin(donor,te))),'Donor partition mismatch')
                pca=PCA(n_components=20,svd_solver='randomized',random_state=SEED+(rep-1)*5+f); aa=y[a][:,ix].toarray(); bb=y[b][:,ix].toarray(); za=pca.fit_transform(aa); zb=pca.transform(bb)
                lat=[('PCA',za,zb)]
                for n,folder in [('scVI',V),('inVAE',I)]:
                    path=folder/f'fold_{key}_LOCAL.npz'; paths.append(path)
                    with np.load(path,allow_pickle=False) as z:
                        if n=='scVI': require(np.array_equal(z['train'],tr) and np.array_equal(z['test'],te),'scVI split mismatch')
                        else: require(np.array_equal(z['a'],a) and np.array_equal(z['b'],b),'inVAE split mismatch')
                        checked_latent(z['za'],z['zb'],len(a),len(b)); lat.extend(parts(n,z['za'],z['zb']))
                for n,u,v in lat:
                    da=base.donor_means(u,donor[a],tr); db=base.donor_means(v,donor[b],te); sc,clf,phi,logit,pr,err=probe(da,db,labels,tr,te)
                    pr0=pp[(pp.model==n)&(pp['repeat']==rep)&(pp.fold==f)].set_index('donor_id').loc[q['donor_ids'][te],'probability'].to_numpy(); pe=float(np.max(np.abs(pr-pr0))); require(pe<1e-6,'Original prediction mismatch '+n+' '+key+' '+str(pe)); pmax=max(pmax,pe); probs[n][rep-1,te]=pr
                    record('BRCA1',n,key,phi,err,heldout_donors=len(te))
                    if n=='PCA':
                        ga=np.vstack([aa[donor[a]==j].mean(axis=0,dtype=np.float64) for j in tr]); gb=np.vstack([bb[donor[b]==j].mean(axis=0,dtype=np.float64) for j in te]); gp,w,ge,gex=gene_phi(pca,sc,clf,ga,gb,logit); gerrs.append(ge); gexact.append(gex); print(f'PCA gene SHAP {key}: original_logit_error={ge:.3g}, affine_error={gex:.3g}',flush=True); imp=np.abs(gp).mean(0); order=np.lexsort((genes[ix],-imp)); top=order[imp[order]>0][:20]; tops.append({str(genes[ix[j]]):int(np.sign(w[j])) for j in top})
                        gs.extend(dict(gene=str(g),fold=key,mean_abs_shap=float(v),coefficient_sign=int(np.sign(c)),top20=int(j in top)) for j,(g,v,c) in enumerate(zip(genes[ix],imp,w)))
                print('BRCA1 fold',key,'PASS',flush=True)
        # Study embeddings already exist; do not open raw data or refit representations.
        manifest=json.loads((S/'manifest_LOCAL.json').read_text()); require(manifest['inputs'][str((S/'design_LOCAL.npz').relative_to(ROOT))]==sha(S/'design_LOCAL.npz'),'Study design hash mismatch')
        sr=json.loads((S/'SUMMARY.json').read_text()); require(sr['spec_sha256']==sha(B/'AIM2_STUDY_SPEC.md'),'Study spec mismatch')
        with np.load(S/'design_LOCAL.npz',allow_pickle=False) as z: d=dict(z)
        ds=d['donor']; st=d['study']; labs=np.array([np.unique(st[ds==j]).item() for j in range(51)])
        for f in range(1,6):
            a,b,tr,te=[d[k+str(f)] for k in ('a','b','tr','te')]; require(not np.intersect1d(tr,te).size and np.array_equal(a,np.flatnonzero(np.isin(ds,tr))) and np.array_equal(b,np.flatnonzero(np.isin(ds,te))),'Study donor split mismatch')
            for kind in ('PCA','scVI','inVAE'):
                path=S/f'{kind}_fold{f}_LOCAL.npz'; paths.append(path)
                with np.load(path,allow_pickle=False) as z:
                    require(np.array_equal(z['a'],a) and np.array_equal(z['b'],b),'Study checkpoint row mismatch'); checked_latent(z['za'],z['zb'],len(a),len(b))
                    for n,u,v in parts(kind,z['za'],z['zb']):
                        da=base.donor_means(u,ds[a],tr); db=base.donor_means(v,ds[b],te); sc,clf,phi,logit,pr,err=probe(da,db,labs,tr,te); ba=balanced_accuracy_score(labs[te],(pr>.5).astype(int)); record('study_linear_probe',n,str(f),phi,err,heldout_donors=len(te),study_donor_ba=float(ba))
            print('Study fold',f,'PASS',flush=True)
    fr=pd.DataFrame(rows); sm=[]
    for (task,n),g in fr.groupby(['task','model'],sort=False):
        ps=profiles[task,n]; tv=[float(.5*np.abs(a-b).sum()) for a,b in itertools.combinations(ps,2)]; row=dict(task=task,model=n,folds=len(g),mean_total_abs_shap=float(g.mean_total_abs_shap.mean()),mean_top3_share=float(g.top3_share.mean()),mean_sorted_profile_TV=float(np.mean(tv)),max_additivity_error=float(g.additivity_max_error.max()))
        if n=='inVAE_full': row.update(mean_invariant_block_share=float(g.invariant_block_share.mean()),mean_spurious_block_share=float(g.spurious_block_share.mean()))
        if task=='BRCA1':
            auc=[float(roc_auc_score(labels,p)) for p in probs[n]]; require(np.allclose(auc,ref['models'][n]['auc_by_repeat']),'AUROC mismatch'); row.update(mean_auc=float(np.mean(auc)),auc_lo=ref['models'][n]['auc_conditional_bootstrap_95ci'][0],auc_hi=ref['models'][n]['auc_conditional_bootstrap_95ci'][1])
        else: row['mean_study_donor_ba']=float(g.study_donor_ba.mean())
        sm.append(row)
    gene=pd.DataFrame(gs); agg=gene.groupby('gene',sort=True).agg(selected_folds=('fold','size'),top20_folds=('top20','sum'),mean_abs_sum=('mean_abs_shap','sum'),positive_folds=('coefficient_sign',lambda s:int((s>0).sum())),negative_folds=('coefficient_sign',lambda s:int((s<0).sum()))).reset_index(); agg['mean_abs_shap_all_folds']=agg.pop('mean_abs_sum')/15; agg['sign_agreement_selected']=agg[['positive_folds','negative_folds']].max(axis=1)/agg.selected_folds; agg=agg.sort_values(['top20_folds','mean_abs_shap_all_folds','gene'],ascending=[False,False,True]); j=[]; sign=[]
    for a,b in itertools.combinations(tops,2):
        common=set(a)&set(b); j.append(len(common)/len(set(a)|set(b))); sign.extend(a[k]==b[k] for k in common)
    summary=pd.DataFrame(sm); OUT.mkdir(exist_ok=True); fr.to_csv(OUT/'fold_summary.tsv',sep='\t',index=False); pd.DataFrame(feats).to_csv(OUT/'latent_feature_fold.tsv',sep='\t',index=False); agg.to_csv(OUT/'pca_gene_stability.tsv',sep='\t',index=False); summary.to_csv(OUT/'model_summary.tsv',sep='\t',index=False)
    old.dump(OUT/'input_hashes_LOCAL.json',{str(p.relative_to(ROOT)):sha(p) for p in paths}); old.dump(OUT/'SUMMARY.json',{'head':old.git('rev-parse','HEAD'),'spec_sha256':sha(SPEC),'carrier_folds':15,'study_folds':5,'max_original_probability_difference':pmax,'max_gene_additivity_error':max(gerrs),'max_gene_affine_additivity_error':max(gexact),'gene_top20_mean_pairwise_jaccard':float(np.mean(j)),'gene_top20_shared_sign_agreement':float(np.mean(sign)) if sign else None,'gene_top20_shared_comparisons':len(sign),'models':json.loads(summary.to_json(orient='records')),'interpretation':'Exploratory exact interventional logit SHAP; sorted profiles are not factor identity; no biomarker claims; study probe is new donor-level linear classifier.'}); print(summary.to_string(index=False)); print('SHAP PASS',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--smoke',action='store_true'); args=ap.parse_args(); smoke() if args.smoke else main()
