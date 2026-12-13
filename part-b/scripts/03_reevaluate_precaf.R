#!/usr/bin/env Rscript
# Prespecified external signature test, after Freeze 2; Reed pseudobulk only.
options(stringsAsFactors=FALSE, warn=1)
check <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
git <- function(...) {
  x <- system2('git',c(...),stdout=TRUE,stderr=TRUE)
  check(is.null(attr(x,'status')),paste(x,collapse=' ')); x
}
f1 <- git('rev-parse','part-b-freeze-1^{commit}')
check(identical(f1,'449b1e147dc816db96d91a8aaf53a4adde945a86'),'Wrong Freeze 1')
check(system2('git',c('merge-base','--is-ancestor',f1,'HEAD'))==0,'Freeze 1 not ancestor')
f2 <- git('rev-parse','part-b-freeze-2^{commit}')
check(identical(f2,'e5d7ad96f83227e1daf25f168c025f55148b2edb'),'Unexpected Freeze 2 commit')
check(system2('git',c('merge-base','--is-ancestor',f2,'HEAD'))==0,'Freeze 2 not ancestor')
check(identical(git('hash-object','part-b/PROTOCOL.md'),git('rev-parse','part-b-freeze-1:part-b/PROTOCOL.md')),'Protocol modified')
check(system2('git',c('check-ignore','-q','part-b/local/03_reed_precaf/SUMMARY.txt'))==0,'Output is not ignored')
suppressPackageStartupMessages(library(edgeR))
check(as.character(packageVersion('edgeR'))=='4.10.7','Wrong edgeR version')
input <- 'part-b/local/01_reed_primary'
primary <- 'part-b/local/02_reed_primary_de'
hgnc <- 'part-b/local/reference/hgnc_complete_set.txt'
source <- 'part-b/reference/nee_precaf_top100.tsv'
out <- 'part-b/local/03_reed_precaf'
check(!file.exists(out),'Output already exists; refusing overwrite')
read_tsv <- function(p,...) read.delim(p,check.names=FALSE,comment.char='',...)
write_tsv <- function(x,p) write.table(x,p,sep='\t',row.names=FALSE,quote=TRUE,na='')
paths <- c(file.path(input,c('counts.tsv.gz','genes.tsv','donors.tsv','SUMMARY.json')),hgnc,'part-b/local/reed_donor_eligibility_LOCAL.csv')
old <- read_tsv(file.path(primary,'input_checksums_LOCAL.tsv'))
check(identical(as.character(old$file),basename(paths)) && identical(as.character(old$md5),unname(tools::md5sum(paths))),'Primary input checksum mismatch')
check(nrow(read_tsv(file.path(primary,'signature_candidate.tsv')))==0,'Unexpected Reed signature')
raw <- read_tsv(paths[1],quote='',colClasses=c(ensembl_id='character'))
meta <- read_tsv(paths[3],quote='',colClasses=c(donor_id='character',group='character'))
features <- read_tsv(paths[2],quote='',colClasses='character')
check(nrow(raw)==23296L && ncol(raw)==33L && nrow(meta)==32L && !anyDuplicated(raw$ensembl_id) && !anyDuplicated(meta$donor_id),'Unexpected input dimensions or duplicate IDs')
check(identical(raw$ensembl_id,features$ensembl_id) && identical(names(raw)[-1],meta$donor_id),'Input ordering mismatch')
check(sum(meta$group=='BRCA1')==11 && sum(meta$group=='control')==21,'Unexpected group sizes')
counts <- as.matrix(raw[,-1,drop=FALSE]); rownames(counts) <- raw$ensembl_id
check(is.numeric(counts) && all(is.finite(counts)) && all(counts>=0) && all(counts==floor(counts)) && all(colSums(counts)==meta$umi_shared_genes) && all(colSums(counts)>0),'Invalid counts')
sig <- read_tsv(source)
check(nrow(sig)==100 && identical(as.integer(sig$rank),1:100) && !anyDuplicated(sig$source_symbol) && all(sig$nee_log2FC>0) && all(diff(sig$nee_log2FC)<=0),'Invalid signature')
ref <- read_tsv(hgnc,colClasses='character',na.strings='')
check(all(c('symbol','ensembl_gene_id','status','prev_symbol','alias_symbol') %in% names(ref)),'HGNC columns missing')
ref <- ref[!is.na(ref$status) & ref$status=='Approved' & !is.na(ref$symbol),,drop=FALSE]
base_id <- sub('\\.[0-9]+$','',rownames(counts)); check(!anyDuplicated(base_id),'Ambiguous count IDs')
# Match on the full HGNC snapshot, before looking at shared gene membership.
contains <- function(x,s) vapply(strsplit(ifelse(is.na(x),'',x),'|',fixed=TRUE),function(z) s %in% trimws(z),logical(1))
map_one <- function(s) {
  m <- which(ref$symbol==s); method <- 'approved_exact'
  if(length(m)==0){m <- which(contains(ref$prev_symbol,s) | contains(ref$alias_symbol,s)); method <- 'unique_previous_or_alias'}
  if(length(m)!=1) return(c(approved_symbol=NA_character_,ensembl_id=NA_character_,mapping=if(length(m)==0)'not_found' else 'ambiguous_symbol'))
  e <- ref$ensembl_gene_id[m]; if(is.na(e) || !nzchar(e)) return(c(approved_symbol=ref$symbol[m],ensembl_id=NA_character_,mapping='no_ensembl'))
  e <- sub('\\.[0-9]+$','',e)
  if(sum(sub('\\.[0-9]+$','',ref$ensembl_gene_id)==e,na.rm=TRUE)!=1) return(c(approved_symbol=ref$symbol[m],ensembl_id=NA_character_,mapping='ambiguous_ensembl'))
  j <- match(e,base_id)
  c(approved_symbol=ref$symbol[m],ensembl_id=if(is.na(j)) NA_character_ else rownames(counts)[j],mapping=if(is.na(j))'absent_from_shared_universe' else method)
}
mp <- as.data.frame(t(vapply(sig$source_symbol,map_one,character(3))),stringsAsFactors=FALSE)
mp <- cbind(sig,mp)
dup <- !is.na(mp$ensembl_id) & (duplicated(mp$ensembl_id)|duplicated(mp$ensembl_id,fromLast=TRUE)); mp$mapping[dup] <- 'duplicate_target'; mp$ensembl_id[dup] <- NA_character_
# All shared genes used for TMM, including those not passing DE filtering.
y <- normLibSizes(DGEList(counts=counts),method='TMM')
lcp <- cpm(y,log=TRUE,prior.count=2)
mp$scorable <- !is.na(mp$ensembl_id)
for(i in which(mp$scorable)) if(!is.finite(sd(lcp[mp$ensembl_id[i],])) || sd(lcp[mp$ensembl_id[i],])==0){mp$scorable[i]<-FALSE;mp$mapping[i]<-'zero_or_invalid_variance'}
# DeLong AUC variance from positive/negative placement values; normal CI clipped to [0,1].
auc_delong <- function(a,b){
  m <- outer(a,b,function(x,y) (x>y)+0.5*(x==y)); auc <- mean(m)
  se <- sqrt(var(rowMeans(m))/length(a)+var(colMeans(m))/length(b))
  c(auc=auc,auc_lo=max(0,auc-qnorm(.975)*se),auc_hi=min(1,auc+qnorm(.975)*se))
}
# Hedges g using exact small-sample J and conventional approximate normal CI.
hedges <- function(a,b){
  n1<-length(a);n0<-length(b);df<-n1+n0-2
  sp<-sqrt(((n1-1)*var(a)+(n0-1)*var(b))/df)
  if(!is.finite(sp)||sp==0) return(c(g=NA,g_lo=NA,g_hi=NA))
  d<-(mean(a)-mean(b))/sp;J<-exp(lgamma(df/2)-log(sqrt(df/2))-lgamma((df-1)/2));g<-J*d
  se<-J*sqrt((n1+n0)/(n1*n0)+d^2/(2*df))
  c(g=g,g_lo=g-qnorm(.975)*se,g_hi=g+qnorm(.975)*se)
}
sc <- data.frame(donor_id=meta$donor_id,group=meta$group)
run <- function(k){
  use <- mp$rank<=k & mp$scorable; n<-sum(use)
  r<-data.frame(signature_size=k,scorable=n,coverage=n/k,mean_BRCA1=NA_real_,mean_control=NA_real_,difference=NA_real_,p_greater=NA_real_,p_less=NA_real_,g=NA_real_,g_lo=NA_real_,g_hi=NA_real_,auc=NA_real_,auc_lo=NA_real_,auc_hi=NA_real_,outcome='inconclusive_coverage')
  if(n<max(5,ceiling(.8*k))) return(r)
  z<-t(scale(t(lcp[mp$ensembl_id[use],,drop=FALSE]))); score<-colMeans(z)
  sc[[paste0('top',k)]] <<- score
  a<-score[meta$group=='BRCA1'];b<-score[meta$group=='control']
  r$mean_BRCA1<-mean(a);r$mean_control<-mean(b);r$difference<-mean(a)-mean(b)
  if(!is.finite(var(a)+var(b)) || var(a)+var(b)==0){r$outcome<-'inconclusive_constant_scores';return(r)}
  r$p_greater<-t.test(a,b,alternative='greater')$p.value;r$p_less<-t.test(a,b,alternative='less')$p.value
  r[,c('g','g_lo','g_hi')]<-as.list(hedges(a,b));r[,c('auc','auc_lo','auc_hi')]<-as.list(auc_delong(a,b))
  r$outcome<-if(r$p_greater<.05)'replicated_nominal' else if(r$p_less<.05)'opposite_direction_nominal' else 'inconclusive'
  r
}
res<-rbind(run(50),run(100))
res$BH_greater<-p.adjust(res$p_greater,method='BH',n=2);res$BH_less<-p.adjust(res$p_less,method='BH',n=2)
# Nominal protocol outcome and BH family support reported separately.
res$BH_direction_support<-ifelse(res$outcome=='replicated_nominal',res$BH_greater<.05,ifelse(res$outcome=='opposite_direction_nominal',res$BH_less<.05,FALSE))
tmp<-tempfile('03_reed_precaf_',tmpdir=dirname(out));dir.create(tmp)
write_tsv(mp,file.path(tmp,'gene_mapping.tsv'));write_tsv(res,file.path(tmp,'signature_tests.tsv'));write_tsv(sc,file.path(tmp,'donor_scores_LOCAL.tsv'))
if(ncol(sc)>2){
  png(file.path(tmp,'preCAF_scores.png'),width=1400,height=850,res=150)
  par(mfrow=c(1,ncol(sc)-2),mar=c(5,4,4,1));set.seed(20261212)
  for(nm in names(sc)[-(1:2)]){a<-sc[[nm]][sc$group=='BRCA1'];b<-sc[[nm]][sc$group=='control'];boxplot(list(Control=b,BRCA1=a),col=c('#d6e6ed','#ead9e6'),outline=FALSE,ylab='Mean gene z-score',main=paste('Nee pre-CAF',nm));stripchart(list(b,a),vertical=TRUE,method='jitter',add=TRUE,pch=19,col=c('#397DA5','#A45B91'));abline(h=0,lty=3,col='grey50')};dev.off()
}
summary<-c(paste('Freeze 2:',f2),'External signature: Table 6, descending positive log2FC; reconstructed top 50 and 100.','Reed: 11 BRCA1 vs 21 average-risk genotype-unknown controls.','No Nee H5AD access; no age adjustment in prespecified score comparison.','TMM over full shared gene universe; logCPM prior count 2; donor-wise gene z scores, mean across scorable genes.','Coverage denominator is original list size. No replacements.','Hedges g CI: approximate normal; AUC CI: DeLong normal, clipped to [0,1].','Nominal directional outcome per protocol; BH across the two nested sizes per direction reported separately.','Secondary exploratory analysis; surgical context confounding remains.',capture.output(print(res,row.names=FALSE,digits=5)))
writeLines(summary,file.path(tmp,'SUMMARY.txt'));writeLines(capture.output(sessionInfo()),file.path(tmp,'sessionInfo.txt'))
write_tsv(data.frame(file=basename(c(paths,source)),md5=unname(tools::md5sum(c(paths,source)))),file.path(tmp,'input_checksums_LOCAL.tsv'))
check(!file.exists(out) && file.rename(tmp,out),'Could not publish output');cat(paste(summary,collapse='\n'),'\n',sep='')
