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
stopifnot(identical(names(encoded3$values),c('stage=I','stage=II','stage=III')))
a3 <- rbind(transform(a,trait='stage=I',r=-.5,effect=-.15),
            transform(a,trait='stage=II',r=.1,effect=.05),
            transform(a,trait='stage=III',r=.4,effect=.1))
display3 <- wgcna_heatmap_associations(a3,encoded3)
stopifnot(identical(display3$trait,c('stage=I','stage=II','stage=III')),
          all(display3$display_role=='tested'))
# Multi-level case/control groups must keep control (the first level) in heatmap.
encoded_cc3 <- wgcna_encode_traits(data.frame(group=c('Control','Mild','Severe')),categorical_cols='group')
stopifnot(identical(names(encoded_cc3$values),c('group=Control','group=Mild','group=Severe')))
# Binary case/control with lowercase/variant missing tokens must stay binary and show both groups.
encoded_na <- wgcna_encode_traits(data.frame(group=c('control','case','na','n/a','NaN')),categorical_cols='group')
stopifnot(identical(names(encoded_na$values),'group=control'))
a_na <- transform(a,trait='group=control',r=-.6,effect=-.2)
display_na <- wgcna_heatmap_associations(a_na,encoded_na)
stopifnot(identical(display_na$trait,c('group=case','group=control')),
          identical(display_na$r,c(.6,-.6)))
# Binary category containing '|' still generates complement via n_levels == 2L
d_pipe <- data.frame(group = rep(c('Ctrl|A', 'Case'), each = 10), row.names = paste0('P', 1:20))
enc_pipe <- wgcna_encode_traits(d_pipe, categorical_cols = 'group')
assoc_pipe <- data.frame(module = 'MEblue', trait = 'group=Ctrl|A', n = 20L, n_subject = 20L,
                         r = 0.5, effect = 0.4, p = 0.02, status = 'ok', q = 0.02)
hm_pipe <- wgcna_heatmap_associations(assoc_pipe, enc_pipe)
stopifnot(setequal(hm_pipe$trait, c('group=Case', 'group=Ctrl|A')))

# Large-scale covariate does not crash solve(crossprod(design)) via chol2inv(qr)
set.seed(1)
n_s <- 30L
cov_df <- data.frame(libsize = seq(1e7, 2e7, length.out = n_s))
x_vec <- rep(c(0, 1), each = 15L)
y_vec <- 0.5 * x_vec + rnorm(n_s, sd = 0.3)
res_big <- wgcna_association(y_vec, x_vec, adjust = cov_df, min_n = 20L)
stopifnot(res_big$status == 'ok', is.finite(res_big$p))

cat('PASS: binary complement, multi-level all levels incl. control, case-insensitive NA tokens, pipe level & large-scale covariate\n')
