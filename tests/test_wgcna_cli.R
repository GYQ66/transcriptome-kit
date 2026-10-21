# Small end-to-end fixture checks output invariants and the no-threshold stop.
Sys.setenv(TRANSCRIPTOME_KIT_LANG='en')
tmp <- tempfile('wgcna-cli-'); dir.create(tmp)
set.seed(314)
samples <- paste0('s',1:40)
latent <- matrix(rnorm(40*3),40,3)
m <- sapply(1:90,function(i) latent[,1+(i-1)%/%30]+rnorm(40,sd=.3))
colnames(m) <- paste0('g',1:90);rownames(m) <- samples
write.csv(t(m),file.path(tmp,'expression.csv'))
d <- data.frame(sample=rev(samples),age=rev(c(1:25,rep(NA,15))),sex=rep(c('Female','Male'),20))
write.csv(d,file.path(tmp,'traits.csv'),row.names=FALSE)
exe <- file.path(R.home('bin'),'Rscript.exe')
if(!file.exists(exe))exe <- file.path(R.home('bin'),'Rscript')
base <- c(shQuote('skills/wgcna-analysis/scripts/01_wgcna.R'),
          shQuote(paste0('--expr=',file.path(tmp,'expression.csv'))),shQuote(paste0('--traits=',file.path(tmp,'traits.csv'))),
          '--numeric=age','--categorical=sex','--top_genes=90','--min_module_size=10',
          shQuote(paste0('--outdir=',tmp)))
status <- system2(exe,c(base,'--power=6'),stdout=file.path(tmp,'run.log'),stderr=file.path(tmp,'run.log'))
stopifnot(status==0L)
a <- read.csv(file.path(tmp,'wgcna_module_traits.csv'))
stopifnot(all(a$n[a$trait=='age']==25),all(a$n[a$trait=='sex=Male']==40),!any(a$module=='MEgrey'))
display <- read.csv(file.path(tmp,'wgcna_module_traits_heatmap.csv'))
stopifnot(setequal(unique(display$trait),c('age','sex=Female','sex=Male')))
for(module in unique(a$module)) {
  pair <- display[display$module==module & display$trait %in% c('sex=Female','sex=Male'),]
  stopifnot(nrow(pair)==2L,abs(sum(pair$r))<1e-12,abs(diff(pair$q))<1e-12)
}
used <- read.csv(file.path(tmp,'wgcna_analysis_samples.csv'))
stopifnot(identical(used$sample,samples),identical(used$age,d$age[match(samples,d$sample)]))
stopifnot(all(file.exists(file.path(tmp,paste0('wgcna_',c('modules.pdf','module_traits.pdf','network.rds','parameters.csv'))))))
# Fresh output directory must not contain a successful-network artifact after failure.
failed <- file.path(tmp,'failed')
failure_args <- base
failure_args[length(failure_args)] <- shQuote(paste0('--outdir=',failed))
status <- system2(exe,c(failure_args,'--r2_target=1'),stdout=file.path(tmp,'fail.log'),stderr=file.path(tmp,'fail.log'))
stopifnot(status!=0L,file.exists(file.path(failed,'wgcna_soft_threshold.csv')),
          !file.exists(file.path(failed,'wgcna_network.rds')),
          any(grepl('No soft threshold meets',readLines(file.path(tmp,'fail.log')))))
unlink(tmp,recursive=TRUE)
cat('PASS: CLI network artifacts, shuffled metadata, clinical n, grey exclusion, explicit threshold failure\n')
