# Shared language catalog for R entrypoints.
.tk_catalog <- local({
  frames <- rev(sys.frames())
  file <- NULL
  for (frame in frames) if (!is.null(frame$ofile)) { file <- frame$ofile; break }
  if (is.null(file)) {
    script <- grep("^--file=", commandArgs(), value=TRUE)
    file <- if (length(script)) sub("^--file=", "", script[1]) else "skills/_lib_i18n.R"
  }
  root <- dirname(normalizePath(file, winslash="/"))
  read.delim(file.path(root, "locales", "messages.tsv"), sep="\t", quote="\"", comment.char="", check.names=FALSE, colClasses="character", na.strings=NULL, fileEncoding="UTF-8")
})
tk_lang <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  flags <- args[grepl("^--lang=", args)]
  lang <- if (length(flags)) sub("^--lang=", "", tail(flags, 1)) else Sys.getenv("TRANSCRIPTOME_KIT_LANG", "zh")
  if (!lang %in% c("zh", "en")) stop("TRANSCRIPTOME_KIT_LANG / --lang must be zh or en", call.=FALSE)
  lang
}
tk_args <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  args[!grepl("^--lang=", args)]
}
tk_t <- function(text) {
  row <- match(text, .tk_catalog$source)
  if (is.na(row)) text else .tk_catalog[[tk_lang()]][row]
}
invisible(tk_lang())
