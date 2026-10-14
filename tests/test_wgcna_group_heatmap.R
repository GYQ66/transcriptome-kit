# Both tissue groups must be visible without duplicating hypothesis tests.
source('skills/wgcna-analysis/scripts/lib_wgcna.R',encoding='UTF-8')
encoded <- wgcna_encode_traits(data.frame(group=c('normal','tumor',NA)),categorical_cols='group')
a <- data.frame(module='MEblue',trait='group=tumor',n=2L,n_subject=2L,r=.6,
                effect=.2,p=.01,status='ok',q=.02)
# Exercise the actual CLI heatmap preparation before the PDF device is opened.
script <- parse('skills/wgcna-analysis/scripts/01_wgcna.R',encoding='UTF-8')
lines <- vapply(script,function(x) paste(deparse(x),collapse=' '),character(1))
start <- which(grepl('^(display|hm) <-',lines))[1]
end <- which(grepl('^pdf\\(path\\("_module_traits.pdf"\\)',lines))[1]
e <- new.env(parent=globalenv());e$assoc <- a;e$encoded <- encoded
e$mes <- data.frame(MEblue=1:3)
e$write_table <- function(...) invisible(NULL)
for(i in seq.int(start,end-1L))eval(script[[i]],e)
stopifnot(identical(colnames(e$hm),c('group=normal','group=tumor')),
          identical(unname(e$hm[1,]),c(-.6,.6)))
display <- wgcna_heatmap_associations(a,encoded)
stopifnot(identical(display$trait,c('group=normal','group=tumor')),
          identical(display$r,c(-.6,.6)),identical(display$effect,c(-.2,.2)),
          all(display$p==a$p),all(display$q==a$q),all(display$n==a$n),
          sum(display$display_role=='tested')==1L,
          display$tested_trait[1]=='group=tumor')
encoded3 <- wgcna_encode_traits(data.frame(stage=c('I','II','III')),categorical_cols='stage')
a3 <- rbind(transform(a,trait='stage=II'),transform(a,trait='stage=III'))
stopifnot(nrow(wgcna_heatmap_associations(a3,encoded3))==2L)
cat('PASS: two tissue columns, opposite correlations, identical p/q/n, one independent test, multi-level traits unchanged\n')
