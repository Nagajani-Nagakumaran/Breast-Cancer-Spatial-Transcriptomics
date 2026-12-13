#!/usr/bin/env Rscript
# Secondary analyses under Freeze 1 after inconclusive primary Freeze 2.
options(stringsAsFactors=FALSE,warn=1)
check <- function(x,m) if(!isTRUE(x)) stop(m,call.=FALSE)
git <- function(...) {x<-system2('git',c(...),stdout=TRUE,stderr=TRUE);check(is.null(attr(x,'status')),paste(x,collapse=' '));x}
f1 <- git('rev-parse','part-b-freeze-1^{commit}')
check(identical(f1,'449b1e147dc816db96d91a8aaf53a4adde945a86'),'Wrong Freeze 1')
check(system2('git',c('merge-base','--is-ancestor',f1,'HEAD'))==0,'Freeze 1 not ancestor')
f2<-git('rev-parse','part-b-freeze-2^{commit}');check(identical(f2,'e5d7ad96f83227e1daf25f168c025f55148b2edb'),'Wrong Freeze 2')
check(system2('git',c('merge-base','--is-ancestor',f2,'HEAD'))==0,'Freeze 2 not ancestor')
check(identical(git('hash-object','part-b/PROTOCOL.md'),git('rev-parse','part-b-freeze-1:part-b/PROTOCOL.md')),'Protocol changed')
check(system2('git',c('check-ignore','-q','part-b/local/05_secondary/SUMMARY.txt'))==0,'Output not ignored')
suppressPackageStartupMessages(library(edgeR));check(as.character(packageVersion('edgeR'))=='4.10.7','Wrong edgeR version')
local<-'part-b/local'; inp<-file.path(local,'04_secondary_inputs'); out<-file.path(local,'05_secondary'); check(!file.exists(out),'Output exists; refusing overwrite')
read_tsv<-function(p,...) read.delim(p,check.names=FALSE,comment.char='',...)
write_tsv<-function(x,p) write.table(x,p,sep='\t',quote=TRUE,row.names=FALSE,na='')
flag<-function(x){v<-tolower(as.character(x));check(all(v %in% c('true','false')),'Invalid eligibility flag');v=='true'}
primary_dir<-file.path(local,'02_reed_primary_de'); old<-read_tsv(file.path(primary_dir,'DE_all_tested.tsv')); anno<-read_tsv(file.path(primary_dir,'gene_annotation.tsv'))
check(nrow(old)==14953 && min(old$FDR)>.1 && nrow(read_tsv(file.path(primary_dir,'signature_candidate.tsv')))==0,'Primary outcome changed')
load_set<-function(prefix){
 x<-read_tsv(file.path(inp,paste0(prefix,'_counts.tsv.gz')),quote='');m<-read_tsv(file.path(inp,paste0(prefix,'_donors.tsv')),quote='')
 check(identical(x$ensembl_id,anno$ensembl_id) && identical(names(x)[-1],m$donor_id) && !anyDuplicated(m$donor_id),'Input ordering mismatch')
 y<-as.matrix(x[,-1,drop=FALSE]);rownames(y)<-x$ensembl_id
 check(is.numeric(y)&&all(is.finite(y))&&all(y>=0)&&all(y==floor(y))&&all(colSums(y)==m$umi_shared_genes)&&all(colSums(y)>0),'Invalid counts')
 list(x=y,m=m)
}
full<-load_set('full');st<-load_set('stroma');m<-full$m
# Recheck primary expression before fitting the secondary models.
pr<-read_tsv(file.path(local,'01_reed_primary/counts.tsv.gz'),quote='');check(identical(pr$ensembl_id,rownames(full$x)) && all(as.matrix(pr[,-1])==full$x[,names(pr)[-1],drop=FALSE]),'Primary counts changed')
primary<-m$group %in% c('BRCA1','control'); parity<-primary & flag(m$S_R3_parity_complete)
stopifnot(sum(primary)==32,sum(parity)==29)
tmp<-tempfile('05_secondary_',tmpdir=local);dir.create(tmp)
run<-function(id,dat,sel,formula,comparator='control',n1,n0,signature=FALSE){
  mm<-dat$m[sel,,drop=FALSE]; counts<-dat$x[,sel,drop=FALSE]
  mm$genotype<-factor(ifelse(mm$group=='BRCA1_contra','BRCA1',mm$group),levels=c(comparator,'BRCA1'))
  check(sum(mm$genotype=='BRCA1')==n1 && sum(mm$genotype==comparator)==n0 && !anyNA(mm$genotype),'Group sizes differ from protocol')
  mm$age_centered<-mm$age_continuous-mean(mm$age_continuous)
  design<-model.matrix(formula,data=mm,na.action=na.fail)
  check(nrow(design)==nrow(mm) && qr(design)$rank==ncol(design),'Rank deficient or missing covariates')
  y0<-DGEList(counts=counts,group=mm$genotype); keep<-filterByExpr(y0,group=mm$genotype)
  y<-normLibSizes(y0[keep,,keep.lib.sizes=FALSE],method='TMM');y<-estimateDisp(y,design)
  fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=which(colnames(design)=='genotypeBRCA1'))
  res<-topTags(test,n=Inf,adjust.method='BH',sort.by='none')$table
  check(all(is.finite(res$logFC))&&all(is.finite(res$FDR))&&all(is.finite(res$PValue)),'Invalid DE statistics')
  res<-cbind(anno[match(rownames(res),anno$ensembl_id),,drop=FALSE],res)
  res<-res[order(res$PValue,-abs(res$logFC),res$ensembl_id),,drop=FALSE]
  write_tsv(res,file.path(tmp,paste0(id,'_DE.tsv')))
  r<-merge(res[,c('ensembl_id','logFC')],old[,c('ensembl_id','logFC')],by='ensembl_id')
  # No frozen signature: correlations across all jointly tested genes are exploratory.
  pearson<-if(signature) NA_real_ else cor(r$logFC.x,r$logFC.y,method='pearson')
  spearman<-if(signature) NA_real_ else cor(r$logFC.x,r$logFC.y,method='spearman')
  sig_n<-NA_integer_
  if(signature){
    ok<-flag(res$signature_annotation_ok)&res$FDR<.1&abs(res$logFC)>=.5
    up<-head(res[ok&res$logFC>0,,drop=FALSE],50);down<-head(res[ok&res$logFC<0,,drop=FALSE],50)
    if(nrow(up)<5)up<-up[FALSE,,drop=FALSE];if(nrow(down)<5)down<-down[FALSE,,drop=FALSE]
    s<-rbind(up,down);if(nrow(s)<10)s<-s[FALSE,,drop=FALSE]
    sig_n<-nrow(s);write_tsv(s,file.path(tmp,'BRCA1_vs_BRCA2_candidate.tsv'))
  }
  data.frame(analysis=id,carriers=n1,comparators=n0,comparator=comparator,genes_tested=nrow(res),FDR_10=sum(res$FDR<.1),FDR_05=sum(res$FDR<.05),min_FDR=min(res$FDR),joint_genes=if(signature)NA_integer_ else nrow(r),exploratory_Pearson=pearson,exploratory_Spearman=spearman,secondary_signature_genes=sig_n)
}
results<-rbind(
 run('S_R1_stroma',st,rep(TRUE,nrow(st$m)),~genotype+age_centered,n1=10,n0=19),
 run('S_R2_fraction',full,primary,~genotype+age_centered+epi_frac,n1=11,n0=21),
 run('S_R3_no_age',full,primary,~genotype,n1=11,n0=21),
 run('S_R3_parity',full,parity,~genotype+age_centered+parity_count,n1=11,n0=18),
 run('S_R5_contralateral',full,flag(m$S_R5_with_contralateral),~genotype+age_centered,n1=16,n0=21),
 run('BRCA1_vs_BRCA2',full,flag(m$secondary_BRCA1_vs_BRCA2),~genotype+age_centered,comparator='BRCA2',n1=11,n0=10,signature=TRUE))
write_tsv(results,file.path(tmp,'secondary_DE_summary.tsv'))
# Subtype composition: only original broad fibroblasts, original subtype labels,
# >=90% assigned; proportion is among assigned cells. Nee descriptive only.
c<-read_tsv(file.path(inp,'composition_LOCAL.tsv'));c<-c[flag(c$eligible_composition),,drop=FALSE]
comp<-do.call(rbind,lapply(split(c,interaction(c$study,c$subtype,drop=TRUE)),function(z){
 check(all(z$assigned>0)&&all(z$k>=0)&all(z$k<=z$assigned),'Invalid subtype count')
 a<-z[z$group=='BRCA1',];b<-z[z$group=='control',]
 la<-qlogis((a$k+.5)/(a$assigned+1));lb<-qlogis((b$k+.5)/(b$assigned+1))
 pv<-if(z$study[1]=='Reed' && length(la)>1 && length(lb)>1 && var(la)+var(lb)>0) tryCatch(t.test(la,lb)$p.value,error=function(e)NA_real_) else NA_real_
 data.frame(study=z$study[1],subtype=z$subtype[1],n_BRCA1=nrow(a),n_control=nrow(b),mean_prop_BRCA1=mean(a$k/a$assigned),mean_prop_control=mean(b$k/b$assigned),logit_difference=mean(la)-mean(lb),p=pv)
}))
comp$BH<-NA_real_; rr<-comp$study=='Reed';comp$BH[rr]<-p.adjust(comp$p[rr],method='BH',n=sum(rr));write_tsv(comp,file.path(tmp,'composition_summary.tsv'))
# Plot correction only: use existing saved scores, show complete score range.
sc<-read_tsv(file.path(local,'03_reed_precaf/donor_scores_LOCAL.tsv'));check(nrow(sc)==32 && sum(sc$group=='BRCA1')==11 && sum(sc$group=='control')==21,'Score donor mismatch')
prior<-read_tsv(file.path(local,'03_reed_precaf/signature_tests.tsv'))
for(k in c(50,100)){
 a<-sc[[paste0('top',k)]][sc$group=='BRCA1'];b<-sc[[paste0('top',k)]][sc$group=='control'];r<-prior[prior$signature_size==k,]
 check(abs(mean(a)-r$mean_BRCA1)<1e-10&&abs(mean(b)-r$mean_control)<1e-10&&abs(t.test(a,b,alternative='greater')$p.value-r$p_greater)<1e-10,'Saved scores differ from original tests')
}
png(file.path(tmp,'preCAF_scores_corrected.png'),width=1400,height=850,res=150)
par(mfrow=c(1,2),mar=c(5,4,4,1));set.seed(20261212)
for(k in c(50,100)){
 a<-sc[[paste0('top',k)]][sc$group=='BRCA1'];b<-sc[[paste0('top',k)]][sc$group=='control']; lim<-range(c(a,b));lim<-lim+c(-1,1)*diff(lim)*.05
 boxplot(list(Control=b,BRCA1=a),col=c('#d6e6ed','#ead9e6'),outline=FALSE,ylim=lim,ylab='Mean gene z-score',main=paste('Nee pre-CAF top',k));stripchart(list(b,a),vertical=TRUE,method='jitter',add=TRUE,pch=19,col=c('#397DA5','#A45B91'));abline(h=0,lty=3,col='grey50')
};dev.off()
summary<-c(paste('Freeze 2:',f2),'Reed primary result unchanged; no signature-specific sensitivity correlations possible. Gene-wide logFC correlations are exploratory.','Positive logFC = higher in BRCA1; secondary BRCA1 vs BRCA2 signature is not a replacement for the failed primary signature.','Nee subtype composition uses annotation metadata only; descriptive; no expression read.','Corrected pre-CAF plot includes full score range; original means and Welch tests verified from local saved scores.','Nee primary-signature sensitivity analyses and BRCA2 scoring of the nonexistent frozen signature are not applicable.',capture.output(print(results,row.names=FALSE,digits=5)),capture.output(print(comp,row.names=FALSE,digits=5)))
writeLines(summary,file.path(tmp,'SUMMARY.txt'));writeLines(capture.output(sessionInfo()),file.path(tmp,'sessionInfo.txt'))
check(!file.exists(out)&&file.rename(tmp,out),'Cannot publish output');cat(paste(summary,collapse='\n'),'\n',sep='')
