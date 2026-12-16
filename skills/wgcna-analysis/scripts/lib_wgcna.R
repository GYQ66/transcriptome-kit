# Input and association boundaries shared by the CLI and regression checks.
wgcna_read_expression <- function(path) {
  d <- as.data.frame(data.table::fread(path, check.names=FALSE, na.strings=c('', 'NaN')))
  if (ncol(d) < 3L || nrow(d) < 30L) stop('Expression must be genes x samples, first column gene ID; at least 30 genes and 2 samples')
  genes <- trimws(as.character(d[[1]])); samples <- names(d)[-1]
  if (anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes)) stop('Missing/duplicate gene IDs; annotate and collapse probes first')
  if (any(!nzchar(samples)) || anyDuplicated(samples)) stop('Missing/duplicate expression sample IDs')
  m <- suppressWarnings(matrix(as.numeric(as.matrix(d[,-1,drop=FALSE])), nrow=nrow(d), dimnames=list(genes,samples)))
  if (any(!is.finite(m))) stop('Expression contains missing/non-finite/non-numeric values; handle upstream explicitly')
  m
}

wgcna_align_traits <- function(d, samples, sample_col='sample') {
  if (!sample_col %in% names(d)) stop('Traits need sample column: ', sample_col)
  ids <- trimws(as.character(d[[sample_col]]))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop('Missing/duplicate trait sample IDs')
  j <- match(samples, ids)
  if (anyNA(j)) stop('Traits do not cover expression samples: ', paste(head(samples[is.na(j)]),collapse=', '))
  d <- d[j,,drop=FALSE]; rownames(d) <- samples
  d
}

wgcna_normalize_na_tokens <- function(x) {
  v <- trimws(as.character(x))
  v[is.na(v) | tolower(v) %in% c('', 'na', 'n/a', 'nan', '?', 'null', '---')] <- NA_character_
  v
}

wgcna_encode_traits <- function(d, numeric_cols=character(), categorical_cols=character()) {
  requested <- c(numeric_cols,categorical_cols)
  if (!length(requested) || anyDuplicated(requested)) stop('Specify distinct --numeric/--categorical trait columns')
  if (!all(requested %in% names(d))) stop('Unknown trait columns: ', paste(setdiff(requested,names(d)),collapse=', '))
  out <- list(); audit <- list()
  for (cc in requested) {
    v <- wgcna_normalize_na_tokens(d[[cc]])
    if (cc %in% numeric_cols) {
      x <- suppressWarnings(as.numeric(v))
      if (any(!is.na(v) & (!is.finite(x) | is.na(x)))) stop('Non-numeric value in numeric trait ',cc,': ',paste(unique(v[!is.na(v) & !is.finite(x)]),collapse=', '))
      out[[cc]] <- x
      audit[[length(audit)+1L]] <- data.frame(trait=cc,source=cc,type='numeric',reference='',n_levels=NA_integer_,n=sum(!is.na(x)))
    } else {
      levels <- sort(unique(v[!is.na(v)]))
      if (length(levels) > 12L) stop('Too many categorical levels in ',cc,'; sample/patient IDs are not traits')
      if (length(levels) < 2L) {
        audit[[length(audit)+1L]] <- data.frame(trait=cc,source=cc,type='constant_skipped',reference=paste(levels,collapse=''),n_levels=length(levels),n=sum(!is.na(v)))
        next
      }
      # Binary traits test one indicator (heatmap adds the complement without duplicating BH);
      # multi-level (>=3) traits test every level one-vs-rest so the first level (e.g. control) is never dropped.
      encoded_levels <- if (length(levels) == 2L) levels[2L] else levels
      for (lv in encoded_levels) {
        name <- paste0(cc,'=',lv)
        out[[name]] <- ifelse(is.na(v),NA_real_,as.numeric(v==lv))
        audit[[length(audit)+1L]] <- data.frame(trait=name,source=cc,type='one_vs_rest',reference=paste(setdiff(levels,lv),collapse='|'),n_levels=length(levels),n=sum(!is.na(v)))
      }
    }
  }
  if (!length(out)) stop('No variable traits to associate')
  list(values=as.data.frame(out,check.names=FALSE,row.names=rownames(d)),audit=do.call(rbind,audit))
}

# Binary complements show both groups but share one hypothesis and its BH q.
wgcna_heatmap_associations <- function(assoc,encoded) {
  display <- assoc
  display$display_role <- 'tested'
  display$tested_trait <- display$trait
  columns <- character()
  for (trait in names(encoded$values)) {
    a <- encoded$audit[encoded$audit$trait==trait,,drop=FALSE]
    is_two <- if ('n_levels' %in% names(a) && !is.na(a$n_levels[1L])) a$n_levels[1L] == 2L else !grepl('|',a$reference,fixed=TRUE)
    binary <- nrow(a)==1L && a$type=='one_vs_rest' && sum(encoded$audit$source==a$source)==1L &&
      nzchar(a$reference) && is_two
    if(binary) {
      complement <- display[display$trait==trait,,drop=FALSE]
      complement$trait <- paste0(a$source,'=',a$reference)
      complement$r <- -complement$r
      complement$effect <- -complement$effect
      complement$display_role <- 'binary_complement'
      display <- rbind(display,complement)
      columns <- c(columns,paste0(a$source,'=',a$reference))
    }
    columns <- c(columns,trait)
  }
  display <- display[order(match(display$module,unique(assoc$module)),match(display$trait,columns)),,drop=FALSE]
  rownames(display) <- NULL
  display
}

# Each trait uses its actual complete cases. HC1 cluster sandwich handles paired tissues.
wgcna_association <- function(y,x,adjust=NULL,subject=NULL,min_n=20L) {
  if (is.null(adjust)) adjust <- data.frame(row.names=seq_along(y))
  ok <- is.finite(y) & is.finite(x) & complete.cases(adjust)
  if (!is.null(subject)) ok <- ok & !is.na(subject) & nzchar(as.character(subject))
  n <- sum(ok)
  result <- list(n=n,n_subject=if(is.null(subject)) n else length(unique(subject[ok])),r=NA_real_,effect=NA_real_,p=NA_real_,status='insufficient_samples')
  if (n < min_n || result$n_subject < min_n) return(result)
  y <- y[ok]; x <- x[ok]; a <- adjust[ok,,drop=FALSE]
  if (sd(y)==0 || sd(x)==0) { result$status <- 'constant'; return(result) }
  if (length(unique(x))==2L && min(table(x))<5L) {result$status <- 'sparse_binary_level';return(result)}
  variable <- vapply(a,function(z) length(unique(z))>1L,logical(1))
  a <- a[,variable,drop=FALSE]
  z <- if(ncol(a)) model.matrix(~.,data=a) else matrix(1,n,1)
  design <- cbind(z,trait=x)
  k <- ncol(design)
  if (qr(design)$rank < k || n <= k+2L) {result$status <- 'confounded';return(result)}
  fit <- lm.fit(design,y)
  ry <- lm.fit(z,y)$residuals
  rx <- lm.fit(z,x)$residuals
  if (sd(ry) == 0 || sd(rx) == 0) {result$status <- 'confounded'; return(result)}
  result$r <- cor(ry,rx)
  result$effect <- unname(tail(fit$coefficients,1))
  bread <- tryCatch(chol2inv(fit$qr$qr[seq_len(k), seq_len(k), drop = FALSE]), error = function(e) NULL)
  if (is.null(bread) || any(!is.finite(bread))) {result$status <- 'confounded'; return(result)}
  if (is.null(subject)) {
    vc <- sum(fit$residuals^2)/(n-k)*bread
    df <- n-k
  } else {
    clusters <- subject[ok]; g <- result$n_subject
    scores <- rowsum(design*as.numeric(fit$residuals),clusters,reorder=FALSE)
    vc <- (g/(g-1))*((n-1)/(n-k))*bread %*% crossprod(scores) %*% bread
    df <- g-1
  }
  se <- sqrt(max(0,vc[k,k]))
  if (!is.finite(se) || se==0) {result$status <- 'zero_standard_error';return(result)}
  result$p <- 2*pt(-abs(result$effect/se),df=df)
  result$status <- 'ok'
  result
}
