root <- 'test-output/wgcna'
dirs <- list.dirs(root,recursive=FALSE,full.names=TRUE)
summaries <- list()
fraction <- function(mat,batch,group=NULL) {
  if(is.null(group)||length(unique(group))==1L) {
    reduced <- matrix(1,ncol(mat),1)
    full <- model.matrix(~factor(batch))
  } else {
    reduced <- model.matrix(~factor(group))
    full <- model.matrix(~factor(group)+factor(batch))
  }
  r0 <- lm.fit(reduced,t(mat))$residuals
  r1 <- lm.fit(full,t(mat))$residuals
  (sum(r0*r0)-sum(r1*r1))/sum(r0*r0)
}
for(d in dirs) {
  network <- file.path(d,'network')
  params_file <- file.path(network,'wgcna_parameters.csv')
  if(!file.exists(params_file))next
  pp <- read.csv(params_file); params <- setNames(pp$value,pp$parameter)
  a <- read.csv(file.path(network,'wgcna_module_traits.csv'))
  sizes <- read.csv(file.path(network,'wgcna_module_sizes.csv'))
  fit <- read.csv(file.path(network,'wgcna_soft_threshold.csv'))
  row <- which(fit$Power==as.numeric(params['selected_power']))
  s <- data.frame(run=basename(d),samples=as.integer(params['n_samples']),genes=as.integer(params['n_genes']),
                  power=as.integer(params['selected_power']),signed_R2=if(length(row))fit$signed_R2[row] else NA_real_,
                  mean_connectivity=if(length(row))fit$mean.k.[row] else NA_real_,
                  modules=as.integer(params['n_modules']),grey_genes=sum(sizes$genes[sizes$module=='grey']),
                  significant_tests=sum(a$q<0.05,na.rm=TRUE),tested=sum(a$status=='ok'),
                  common_genes=NA_integer_,batch_fraction_before=NA_real_,batch_fraction_after=NA_real_)
  rdata <- file.path(d,'merged.RData')
  if(file.exists(rdata)) {
    e <- new.env();load(rdata,envir=e)
    stopifnot(identical(dim(e$merged),dim(e$merged_raw)),all(is.finite(e$merged)),
              identical(colnames(e$merged),as.character(e$meta$sample)),
              identical(rownames(e$clinical),colnames(e$merged)))
    sample_table <- read.csv(file.path(root,'cohorts/clinical.csv'),check.names=FALSE)
    j <- match(colnames(e$merged),sample_table$sample)
    stopifnot(!anyNA(j),identical(as.character(e$clinical$title),as.character(sample_table$title[j])))
    s$common_genes <- nrow(e$merged)
    s$batch_fraction_before <- fraction(e$merged_raw,e$batch,e$group)
    s$batch_fraction_after <- fraction(e$merged,e$batch,e$group)
  }
  summaries[[length(summaries)+1L]] <- s
}
summary <- do.call(rbind,summaries)
write.csv(summary,file.path(root,'summary.csv'),row.names=FALSE)
print(summary,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,'validation_sessionInfo.txt'))
