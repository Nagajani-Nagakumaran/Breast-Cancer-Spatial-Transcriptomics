#!/usr/bin/env Rscript
# Primary Reed analysis only, following part-b-freeze-1 sections 3–5.
# Run from repository root using Rscript --vanilla in partb-edger.
# No H5AD access; all inputs and outputs are local. No automatic Git actions.
options(stringsAsFactors = FALSE, warn = 1)
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
git <- function(...) {
  ans <- system2('git', c(...), stdout = TRUE, stderr = TRUE)
  check(is.null(attr(ans, 'status')) || attr(ans, 'status') == 0L,
        paste('Git check failed:', paste(ans, collapse = ' ')))
  ans
}
read_tsv <- function(path, ...) read.delim(path, check.names = FALSE, quote = '', comment.char = '', ...)
write_tsv <- function(x, path) write.table(x, path, sep = '\t', row.names = FALSE, quote = TRUE, na = '')
tag <- git('rev-parse', 'part-b-freeze-1^{commit}')
check(identical(tag, '449b1e147dc816db96d91a8aaf53a4adde945a86'), 'Unexpected Freeze 1 commit')
check(system2('git', c('merge-base','--is-ancestor',tag,'HEAD')) == 0L, 'Freeze 1 is not ancestor of HEAD')
f2 <- git('rev-parse','part-b-freeze-2^{commit}')
check(identical(f2, 'e5d7ad96f83227e1daf25f168c025f55148b2edb'), 'Unexpected Freeze 2 commit')
check(system2('git', c('merge-base','--is-ancestor',f2,'HEAD')) == 0L, 'Freeze 2 is not ancestor of HEAD')
check(identical(git('hash-object','part-b/PROTOCOL.md'), git('rev-parse','part-b-freeze-1:part-b/PROTOCOL.md')), 'Protocol differs from Freeze 1')
check(system2('git', c('check-ignore','-q','part-b/local/02_reed_primary_de/SUMMARY.txt')) == 0L, 'Output location is not ignored by Git')
suppressPackageStartupMessages(library(edgeR))
check(as.character(packageVersion('edgeR')) == '4.10.7', 'Unexpected edgeR version; use supplied environment')
input <- 'part-b/local/01_reed_primary'
hgnc <- 'part-b/local/reference/hgnc_complete_set.txt'
out <- 'part-b/local/02_reed_primary_de'
check(!file.exists(out), 'Output directory already exists; do not overwrite')
paths <- c(file.path(input, c('counts.tsv.gz','genes.tsv','donors.tsv','SUMMARY.json')), hgnc, 'part-b/local/reed_donor_eligibility_LOCAL.csv')
check(all(file.exists(paths)), paste('Missing inputs:', paste(paths[!file.exists(paths)], collapse=', ')))
meta <- read_tsv(paths[3], colClasses = c(donor_id='character', group='character'))
features <- read_tsv(paths[2], colClasses='character')
raw <- read_tsv(paths[1], colClasses = c(ensembl_id='character'))
check(identical(names(raw)[1], 'ensembl_id'), 'Unexpected count matrix layout')
check(nrow(raw)==23296L && ncol(raw)==33L && nrow(meta)==32L, 'Incorrect dimensions')
check(!anyNA(raw$ensembl_id) && !anyDuplicated(raw$ensembl_id) && all(grepl('^ENSG[0-9]+(\\.[0-9]+)?$',raw$ensembl_id)), 'Invalid gene IDs')
check(identical(raw$ensembl_id, features$ensembl_id), 'Gene metadata order mismatch')
check(!anyNA(meta$donor_id) && !anyDuplicated(meta$donor_id) && identical(names(raw)[-1],meta$donor_id), 'Donor ordering mismatch')
check(all(meta$group %in% c('control','BRCA1')) && sum(meta$group=='BRCA1')==11 && sum(meta$group=='control')==21, 'Incorrect groups')
check(all(is.finite(meta$age_continuous)) && all(is.finite(meta$fib)) && all(meta$fib>=250) && sum(meta$fib[meta$group=='BRCA1'])==35984 && sum(meta$fib[meta$group=='control'])==65901, 'Age or coverage mismatch')
# Validate primary membership and key metadata against the local eligibility record.
elig <- read.csv(paths[6], check.names=FALSE, colClasses=c(donor_id='character'))
check(nrow(elig)==55L && !anyDuplicated(elig$donor_id) && all(tolower(as.character(elig$primary)) %in% c('true','false')), 'Invalid eligibility table')
primary <- elig[tolower(as.character(elig$primary))=='true',,drop=FALSE]
check(nrow(primary)==32L && setequal(primary$donor_id,meta$donor_id), 'Primary membership mismatch')
primary <- primary[match(meta$donor_id,primary$donor_id),,drop=FALSE]
check(all(primary$group==meta$group) && all(primary$fib==meta$fib) && isTRUE(all.equal(primary$age_continuous,meta$age_continuous,tolerance=1e-10)), 'Eligibility metadata mismatch')
counts <- as.matrix(raw[,-1,drop=FALSE]); rownames(counts) <- raw$ensembl_id
check(is.numeric(counts) && all(is.finite(counts)) && all(counts>=0) && all(counts==floor(counts)), 'Invalid count matrix')
check(all(colSums(counts)>0) && all(colSums(counts)==meta$umi_shared_genes), 'Library size mismatch')
# Define the HGNC eligibility rule BEFORE fitting. Match approved records by Ensembl
# stable ID (remove version suffix for annotation only); ambiguous IDs are ineligible.
# Retain all shared genes in DE filtering/TMM irrespective of signature eligibility.
ref <- read.delim(hgnc, check.names=FALSE, quote='"', comment.char='', colClasses='character', na.strings='')
check(all(c('symbol','ensembl_gene_id','status') %in% names(ref)), 'HGNC reference has unexpected columns')
ref <- unique(ref[!is.na(ref$status) & ref$status=='Approved' & !is.na(ref$ensembl_gene_id) & !is.na(ref$symbol) & nzchar(ref$symbol),c('ensembl_gene_id','symbol')])
check(nrow(ref)>10000L, 'HGNC reference unexpectedly small')
ref$ensembl_gene_id <- sub('\\.[0-9]+$','',ref$ensembl_gene_id)
ref <- unique(ref)
ambig <- unique(ref$ensembl_gene_id[duplicated(ref$ensembl_gene_id)])
ref <- ref[!ref$ensembl_gene_id %in% ambig,,drop=FALSE]
base_id <- sub('\\.[0-9]+$','',features$ensembl_id)
check(!anyDuplicated(base_id), 'Version-stripped gene IDs are not unique')
features$hgnc_symbol <- ref$symbol[match(base_id,ref$ensembl_gene_id)]
features$signature_annotation_ok <- !is.na(features$hgnc_symbol) & !grepl('^(MT-|RPL|RPS)', features$hgnc_symbol)
check(sum(!is.na(features$hgnc_symbol))>10000L, 'Too few HGNC mappings; inspect reference before fitting')
meta$genotype <- factor(meta$group, levels=c('control','BRCA1'))
meta$age_centered <- meta$age_continuous - mean(meta$age_continuous)
design <- model.matrix(~ genotype + age_centered, data=meta)
rownames(design) <- meta$donor_id
check(qr(design)$rank == ncol(design) && ncol(design)==3L && 'genotypeBRCA1' %in% colnames(design), 'Design not full rank or incorrect contrast')
# Primary edgeR quasi-likelihood pipeline. Positive logFC = BRCA1 > control.
y0 <- DGEList(counts=counts, group=meta$genotype)
keep <- filterByExpr(y0, group=meta$genotype)
check(any(keep), 'No genes pass filtering')
y <- y0[keep,,keep.lib.sizes=FALSE]
y <- calcNormFactors(y, method='TMM')
check(all(is.finite(y$samples$norm.factors)) && all(y$samples$norm.factors>0), 'Invalid TMM factors')
y <- estimateDisp(y,design)
fit <- glmQLFit(y,design,robust=TRUE)
test <- glmQLFTest(fit,coef=which(colnames(design)=='genotypeBRCA1'))
res <- topTags(test,n=Inf,adjust.method='BH',sort.by='none')$table
check(nrow(res)==sum(keep) && all(is.finite(res$PValue)) && all(is.finite(res$FDR)) && all(is.finite(res$logFC)), 'Nonfinite or incomplete DE results')
res <- cbind(features[match(rownames(res),features$ensembl_id),,drop=FALSE],res)
res <- res[order(res$PValue,-abs(res$logFC),res$ensembl_id),,drop=FALSE]
# Frozen signature algorithm; Ensembl ID is deterministic tertiary tie-break.
pass <- res$signature_annotation_ok & res$FDR<0.10 & abs(res$logFC)>=0.5
up <- head(res[pass & res$logFC>0,,drop=FALSE],50)
down <- head(res[pass & res$logFC<0,,drop=FALSE],50)
if(nrow(up)<5) up <- up[FALSE,,drop=FALSE]
if(nrow(down)<5) down <- down[FALSE,,drop=FALSE]
selected <- rbind(up,down)
status <- if(nrow(selected)>=10) 'eligible_signature' else 'inconclusive_discovery'
sig <- selected[,c('ensembl_id','hgnc_symbol','logFC','PValue','FDR'),drop=FALSE]
sig$direction <- ifelse(sig$logFC>0,'up','down')
if(status=='inconclusive_discovery') sig <- sig[FALSE,,drop=FALSE]
# Outputs only after successful fit. No tag: review and sensitivity checks still required.
tmp <- tempfile('02_reed_de_',tmpdir=dirname(out)); dir.create(tmp)
write_tsv(res,file.path(tmp,'DE_all_tested.tsv'))
write_tsv(features,file.path(tmp,'gene_annotation.tsv'))
write_tsv(data.frame(ensembl_id=rownames(counts),passed_filter=keep),file.path(tmp,'gene_filter.tsv'))
write_tsv(sig,file.path(tmp,'signature_candidate.tsv'))
write_tsv(data.frame(donor_id=meta$donor_id,group=meta$group,age=meta$age_continuous,fibroblasts=meta$fib,shared_umi=colSums(counts),filtered_library=y$samples$lib.size,TMM=y$samples$norm.factors),file.path(tmp,'donor_QC_LOCAL.tsv'))
saveRDS(list(y=y,design=design,fit=fit,test=test,meta=meta),file.path(tmp,'model_LOCAL.rds'))
# Label-independent descriptive Reed score, using the full shared gene universe,
# TMM re-estimated on the full cohort independently of the filtered DE model.
if(nrow(sig)>0){
  ys <- calcNormFactors(DGEList(counts=counts),method='TMM')
  lcp <- cpm(ys,log=TRUE,prior.count=2)[sig$ensembl_id,,drop=FALSE]
  check(all(apply(lcp,1,sd)>0),'Zero variance in selected Reed signature')
  z <- t(scale(t(lcp)))
  score <- rep(0,ncol(z))
  if(any(sig$direction=='up')) score <- score+colMeans(z[sig$direction=='up',,drop=FALSE])
  if(any(sig$direction=='down')) score <- score-colMeans(z[sig$direction=='down',,drop=FALSE])
  write_tsv(data.frame(donor_id=meta$donor_id,group=meta$group,score=score),file.path(tmp,'Reed_scores_LOCAL.tsv'))
}
# No donor identifiers on figures; group colors describe samples, not inference.
png(file.path(tmp,'MDS.png'),width=1400,height=1000,res=160)
cols <- ifelse(meta$group=='BRCA1','#A45B91','#397DA5')
plotMDS(y,col=cols,pch=19,main='Reed donor pseudobulk: MDS')
legend('topright',legend=c('BRCA1','Average-risk controls'),col=c('#A45B91','#397DA5'),pch=19,bty='n'); dev.off()
png(file.path(tmp,'MD.png'),width=1400,height=1000,res=160)
plotMD(test,status=limma::decideTests(test,adjust.method='BH',p.value=.1,lfc=.5),main='Reed: BRCA1 vs controls (age adjusted)'); abline(h=c(-.5,.5),lty=2); dev.off()
summary <- c(paste('Freeze 1:',tag),paste('edgeR:',packageVersion('edgeR')),paste('Donors:',nrow(meta),'(11 BRCA1, 21 controls)'),paste('Genes before filtering:',nrow(counts)),paste('Genes tested:',sum(keep)),paste('Genes removed by filtering:',sum(!keep)),paste('Approved HGNC mapped:',sum(!is.na(features$hgnc_symbol))),paste('FDR < 0.10:',sum(res$FDR<.10)),paste('FDR < 0.05:',sum(res$FDR<.05)),paste('FDR < 0.10 and |logFC| >= 0.5, annotation eligible:',sum(pass)),paste('Eligible before cap, up:',sum(pass & res$logFC>0)),paste('Eligible before cap, down:',sum(pass & res$logFC<0)),paste('After cap and direction rule, up:',nrow(up)),paste('After cap and direction rule, down:',nrow(down)),paste('Candidate signature genes:',nrow(sig)),paste('Discovery status:',status),paste('TMM factor range:',paste(signif(range(y$samples$norm.factors),5),collapse=' to ')),paste('Design rank:',qr(design)$rank,'of',ncol(design)),paste('Age range, BRCA1:',paste(range(meta$age_continuous[meta$group=='BRCA1']),collapse=' to ')),paste('Age range, controls:',paste(range(meta$age_continuous[meta$group=='control']),collapse=' to ')),'Positive logFC means higher expression in BRCA1.','Reed scores are descriptive, not validation.','No Nee expression accessed. No Freeze 2 tag created.')
writeLines(summary,file.path(tmp,'SUMMARY.txt'))
writeLines(capture.output(sessionInfo()),file.path(tmp,'sessionInfo.txt'))
write_tsv(data.frame(file=basename(paths),md5=unname(tools::md5sum(paths))),file.path(tmp,'input_checksums_LOCAL.tsv'))
check(!file.exists(out) && file.rename(tmp,out),'Could not publish complete local output')
cat(paste(summary,collapse='\n'),'\n',sep='')
