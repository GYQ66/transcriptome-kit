#!/usr/bin/env Rscript
# Locate shared language resources for direct, wrapped and sourced execution.
if (!exists("tk_t", mode="function")) local({
  files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
  dirs <- unique(c(dirname(c(files, script)), getwd()))
  for (i in 1:4) dirs <- unique(c(dirs, dirname(dirs)))
  candidates <- c(file.path(dirs, "_lib_i18n.R"), file.path(dirs, "skills", "_lib_i18n.R"))
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) stop("Cannot locate transcriptome-kit language resources")
  source(hit[1], encoding="UTF-8")
})
options(stringsAsFactors=FALSE, warn=1)
defaults <- list(expr='',traits='',sample_col='sample',numeric='',categorical='',adjust='',subject='',
                 subset_col='',subset_value='',outdir='wgcna_out',prefix='wgcna',top_genes='3000',
                 power='',r2_target='0.80',min_module_size='30',merge_height='0.25',min_n='20',seed='20261014',help='FALSE')
argv <- tk_args()
for (a in argv) {
  a <- sub('^--','',a)
  pos <- regexpr('=',a,fixed=TRUE)[1]
  key <- if(pos>0) substr(a,1,pos-1) else a
  if (!key %in% names(defaults)) stop(tk_t('Unknown option: '),key)
  defaults[[key]] <- if(pos>0) substring(a,pos+1) else 'TRUE'
}
opt <- defaults
if (opt$help=='TRUE') {
  cat('WGCNA: --expr=gene_expression.csv --traits=clinical.csv --numeric=age --categorical=group,sex\n',
      ' --adjust=dataset --subject=patient --subset_col=group --subset_value=tumor --outdir=out\n',
      tk_t('Input must be annotated normalized log expression or VST, never raw counts.\n'))
  quit(status=0)
}
if (!nzchar(opt$expr) || !nzchar(opt$traits)) stop(tk_t('Both --expr and --traits are required'))
split_cols <- function(s) if(nzchar(s)) trimws(strsplit(s,',',fixed=TRUE)[[1]]) else character()
int_arg <- function(s,lo) {v <- suppressWarnings(as.numeric(s));if(length(v)!=1||!is.finite(v)||v<lo||v!=floor(v))stop(tk_t('Invalid integer argument: '),s);as.integer(v)}
top <- int_arg(opt$top_genes,30); min_n <- int_arg(opt$min_n,4); seed <- int_arg(opt$seed,0)
target <- as.numeric(opt$r2_target); height <- as.numeric(opt$merge_height)
if (!is.finite(target)||target<=0||target>1||!is.finite(height)||height<=0||height>=1) stop(tk_t('Invalid R2 target or merge height'))
missing <- c('WGCNA','data.table','pheatmap')[!vapply(c('WGCNA','data.table','pheatmap'),requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop(tk_t('Missing packages: '),paste(missing,collapse=', '))
script_arg <- grep('^--file=',commandArgs(),value=TRUE)
scripts <- Sys.getenv('WGCNA_SKILL_SCRIPTS',unset=if(length(script_arg)) dirname(sub('^--file=','',script_arg[1])) else '.')
source(file.path(scripts,'lib_wgcna.R'),encoding='UTF-8')
suppressPackageStartupMessages(library(WGCNA))
disableWGCNAThreads()
set.seed(seed)
dir.create(opt$outdir,recursive=TRUE,showWarnings=FALSE)
path <- function(suffix) file.path(opt$outdir,paste0(opt$prefix,suffix))
write_table <- function(d,suffix) write.csv(d,path(suffix),row.names=FALSE,na='')
expr <- wgcna_read_expression(opt$expr)
traits <- wgcna_align_traits(read.csv(opt$traits,check.names=FALSE,na.strings=c('','NA','?')),colnames(expr),opt$sample_col)
if (nzchar(opt$subset_col)) {
  if(!opt$subset_col %in% names(traits)||!nzchar(opt$subset_value)) stop(tk_t('Subset needs an existing column and explicit value'))
  keep <- !is.na(traits[[opt$subset_col]]) & as.character(traits[[opt$subset_col]])==opt$subset_value
  expr <- expr[,keep,drop=FALSE];traits <- traits[keep,,drop=FALSE]
}
if(ncol(expr)<min_n) stop(tk_t('Too few samples for WGCNA: '),ncol(expr))
dat <- t(expr)
qc <- goodSamplesGenes(dat,verbose=2)
write_table(data.frame(sample=rownames(dat),included=qc$goodSamples),'_sample_qc.csv')
write_table(data.frame(gene=colnames(dat),included=qc$goodGenes),'_gene_qc.csv')
dat <- dat[qc$goodSamples,qc$goodGenes,drop=FALSE];traits <- traits[qc$goodSamples,,drop=FALSE]
variances <- apply(dat,2,var)
selected <- order(-variances,colnames(dat))[seq_len(min(top,ncol(dat)))]
dat <- dat[,selected,drop=FALSE]
if(nrow(dat)<min_n||ncol(dat)<30L) stop(tk_t('Too few samples/genes after QC'))
encoded <- wgcna_encode_traits(traits,split_cols(opt$numeric),split_cols(opt$categorical))
adjust_cols <- split_cols(opt$adjust)
if(!all(adjust_cols %in% names(traits))) stop(tk_t('Unknown adjustment column'))
adjust <- traits[,adjust_cols,drop=FALSE]
subject <- if(nzchar(opt$subject)) {
  if(!opt$subject %in% names(traits)) stop(tk_t('Unknown subject column'))
  as.character(traits[[opt$subject]])
} else NULL
if(!is.null(subject) && any(is.na(subject)|!nzchar(subject))) stop(tk_t('Missing subject IDs'))
write_table(traits,'_analysis_samples.csv')
write_table(encoded$audit,'_trait_encoding.csv')
write_table(data.frame(gene=colnames(dat),variance=variances[selected]),'_selected_genes.csv')
powers <- c(1:10,seq(12,30,2))
message(tk_t('Selecting soft threshold: '),nrow(dat),' samples x ',ncol(dat),' genes')
sft <- pickSoftThreshold(dat,powerVector=powers,networkType='signed',corFnc='cor',corOptions=list(use='p'),verbose=2)
fit <- sft$fitIndices
fit$signed_R2 <- -sign(fit$slope)*fit$SFT.R.sq
if(nzchar(opt$power)) {
  power <- int_arg(opt$power,1);if(power>30)stop(tk_t('Power >30 unsupported in this interface'))
  reason <- 'explicit_user_power'
} else {
  acceptable <- which(is.finite(fit$signed_R2)&fit$signed_R2>=target&fit$mean.k.>=1)
  if(!length(acceptable)) {
    write_table(fit,'_soft_threshold.csv')
    stop(tk_t('No soft threshold meets signed R2 target and mean connectivity >=1. Inspect _soft_threshold.csv; provide --power explicitly for exploratory validation'))
  }
  power <- fit$Power[acceptable[1]];reason <- 'first_power_meeting_R2_and_connectivity'
}
write_table(fit,'_soft_threshold.csv')
pdf(path('_soft_threshold.pdf'),width=10,height=4.8)
par(mfrow=c(1,2),mar=c(4,4,3,1))
plot(fit$Power,fit$signed_R2,type='b',pch=19,xlab='Soft power',ylab='Signed scale-free R2',main='Signed network fit');abline(h=target,col='red',lty=2);abline(v=power,col='steelblue',lty=3)
plot(fit$Power,fit$mean.k.,type='b',log='y',pch=19,xlab='Soft power',ylab='Mean connectivity',main='Network connectivity');abline(v=power,col='steelblue',lty=3)
dev.off()
pdf(path('_sample_tree.pdf'),width=10,height=5)
plot(hclust(dist(dat),method='average'),labels=FALSE,main='Sample clustering (no automatic outlier deletion)',xlab='Samples',sub='')
dev.off()
message(tk_t('Building signed network with power '),power)
net <- blockwiseModules(dat,power=power,networkType='signed',TOMType='signed',corType='pearson',
                        minModuleSize=int_arg(opt$min_module_size,5),mergeCutHeight=height,maxBlockSize=3000,
                        numericLabels=FALSE,pamRespectsDendro=TRUE,randomSeed=seed,verbose=2)
colors <- net$colors
mes <- orderMEs(net$MEs)
# Grey is unassigned and is not tested as a biological module.
mes <- mes[,names(mes)!='MEgrey',drop=FALSE]
if(!ncol(mes))stop(tk_t('No non-grey modules detected'))
pdf(path('_modules.pdf'),width=11,height=5)
for(b in seq_along(net$dendrograms)) plotDendroAndColors(net$dendrograms[[b]],colors[net$blockGenes[[b]]],
                                                      'Modules',dendroLabels=FALSE,hang=0.03,main=paste('Gene modules - block',b))
dev.off()
assoc <- list()
for(module in names(mes)) for(trait in names(encoded$values)) {
  test <- wgcna_association(mes[[module]],encoded$values[[trait]],adjust,subject,min_n)
  assoc[[length(assoc)+1L]] <- data.frame(module=module,trait=trait,as.data.frame(test),check.names=FALSE)
}
assoc <- do.call(rbind,assoc)
assoc$q <- p.adjust(assoc$p,method='BH')
write_table(assoc,'_module_traits.csv')
write_table(data.frame(sample=rownames(dat),mes,check.names=FALSE),'_eigengenes.csv')
members <- do.call(rbind,lapply(names(mes),function(me) {
  module <- sub('^ME','',me); i <- which(colors==module)
  if(!length(i))return(NULL)
  data.frame(gene=colnames(dat)[i],module=module,kME=as.numeric(cor(dat[,i,drop=FALSE],mes[[me]])))
}))
members <- members[order(members$module,-abs(members$kME),members$gene),]
write_table(data.frame(gene=colnames(dat),module=colors),'_gene_modules.csv')
write_table(members,'_module_membership.csv')
write_table(do.call(rbind,lapply(split(members,members$module),head,10L)),'_hub_candidates.csv')
write_table(data.frame(module=names(table(colors)),genes=as.integer(table(colors))),'_module_sizes.csv')
display <- wgcna_heatmap_associations(assoc,encoded)
write_table(display,'_module_traits_heatmap.csv')
hm <- matrix(NA_real_,ncol(mes),length(unique(display$trait)),dimnames=list(names(mes),unique(display$trait)))
labels <- matrix('',nrow(hm),ncol(hm),dimnames=dimnames(hm))
for(i in seq_len(nrow(display))) {
  r <- match(display$module[i],rownames(hm));c <- match(display$trait[i],colnames(hm))
  if(display$status[i]=='ok') {
    hm[r,c] <- display$r[i]
    labels[r,c] <- sprintf('%.2f\nq=%.2g\nn=%d',display$r[i],display$q[i],display$n[i])
  } else labels[r,c] <- paste0('NA\nn=',display$n[i])
}
pdf(path('_module_traits.pdf'),width=max(7,3+ncol(hm)*1.1),height=max(5,2+nrow(hm)*0.4))
pheatmap::pheatmap(hm,cluster_rows=FALSE,cluster_cols=FALSE,breaks=seq(-1,1,length.out=101),
                  color=colorRampPalette(c('#2166AC','white','#B2182B'))(100),na_col='#E0E0E0',
                  display_numbers=labels,number_color='black',fontsize_number=8,main='Module-trait partial correlations / BH q / complete-case n')
dev.off()
params <- c(unlist(opt),selected_power=power,power_reason=reason,n_samples=nrow(dat),n_genes=ncol(dat),
            n_modules=ncol(mes),p_method=if(is.null(subject))'OLS_t' else 'subject_cluster_HC1_t',
            q_family='all_non_grey_module_trait_tests_in_this_run',WGCNA_version=as.character(packageVersion('WGCNA')))
write_table(data.frame(parameter=names(params),value=as.character(params)),'_parameters.csv')
capture.output(sessionInfo(),file=path('_sessionInfo.txt'))
saveRDS(list(datExpr=dat,traits=traits,encoded=encoded,net=net,MEs=mes,associations=assoc,parameters=params),path('_network.rds'))
message('Completed: ',ncol(mes),' modules; ',sum(assoc$q<0.05,na.rm=TRUE),tk_t(' BH-significant module/trait tests'))

