Sys.setenv(TRANSCRIPTOME_KIT_LANG='en')
source('skills/_lib_i18n.R',encoding='UTF-8')
script <- parse('skills/geo-microarray-analysis/scripts/03_merge_batches.R',encoding='UTF-8')
tmp <- tempfile('merge-check-');dir.create(tmp)
set.seed(17)
make_matrix <- function(ids,file) {
  x <- matrix(rnorm(40*length(ids)),40,dimnames=list(paste0('g',1:40),ids))
  write.csv(x,file)
}
aa <- file.path(tmp,'A.csv');bb <- file.path(tmp,'B.csv');gg <- file.path(tmp,'groups.csv')
a <- paste0('A',1:12);b <- paste0('B',1:12)
make_matrix(a,aa);make_matrix(b,bb)
g <- data.frame(sample=c(a,b),group=rep(c('normal','tumor'),12))
write.csv(g,gg,row.names=FALSE)
run_input_stage <- function(extra=character()) {
  e <- new.env(parent=globalenv())
  args <- c(paste0('--inputs=',aa,',',bb),'--pre=none','--method=none',paste0('--dir=',tmp),paste0('--group_file=',gg),extra)
  e$commandArgs <- function(trailingOnly=FALSE) args
  e$tk_args <- function() args
  for(expr in script) {
    if(grepl('\\[6/8\\]',paste(deparse(expr),collapse=''))) break
    eval(expr,e)
  }
  e
}
expect_error <- function(code,pattern) {
  err <- tryCatch({force(code);NULL},error=function(e)e)
  stopifnot(inherits(err,'error'),grepl(pattern,conditionMessage(err)))
}
# Empty/whitespace labels are missing; they must not become a biological group.
g$group[1:2] <- c('','   ');write.csv(g,gg,row.names=FALSE)
e <- run_input_stage('--group_na=drop')
stopifnot(ncol(e$merged_raw)==22,all(nzchar(trimws(e$group))))
g$group <- rep(c('normal','tumor'),12)
write.csv(rbind(g,g[1,]),gg,row.names=FALSE)
expect_error(run_input_stage(),'duplicate')
write.csv(g,gg,row.names=FALSE)
make_matrix(c(a[1],b[-1]),bb)
expect_error(run_input_stage(),'duplicate')
make_matrix(b,bb)
e <- run_input_stage()
clin <- file.path(tmp,'clinical.csv')
write.csv(data.frame(sample=c('A1','A1'),age=c(30,80)),clin,row.names=FALSE)
expect_error(e$read_clinical_file(clin),'duplicate')
if(!requireNamespace('MASS',quietly=TRUE)) stopifnot(identical(e$OPT$ellipse,'FALSE'))
unlink(tmp,recursive=TRUE)
cat('PASS: blank groups, ambiguous group keys, sample collisions, ambiguous clinical keys, optional ellipse dependency\n')
