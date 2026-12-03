## step06_manifest.R <output_dir>: md5 + numeric digest of every produced file, plus session info
out <- commandArgs(TRUE)[1]
fs <- list.files(out, recursive = TRUE, full.names = TRUE); fs <- fs[!file.info(fs)$isdir]
fs <- fs[!grepl("/logs/|/status\\.txt$|/manifest\\.csv$|\\.rds$|\\.RData$|\\.zip$", fs)]
num_digest <- function(f) {   # content digest independent of formatting for csv: rounded to 6 significant digits
  if (!grepl("\\.csv$", f)) return(NA_character_)
  d <- tryCatch(read.csv(f), error = function(e) NULL); if (is.null(d)) return(NA_character_)
  d[] <- lapply(d, function(x) if (is.numeric(x)) signif(x, 6) else x)
  as.character(tools::md5sum({ tf <- tempfile(); write.csv(d, tf, row.names = FALSE); tf }))
}
M <- data.frame(file = sub(paste0(out, "/"), "", fs, fixed = TRUE), bytes = file.size(fs), md5 = as.character(tools::md5sum(fs)),
                md5_csv_6sig = vapply(fs, num_digest, ""), stringsAsFactors = FALSE)
write.csv(M, file.path(out, "manifest.csv"), row.names = FALSE); cat("manifest:", nrow(M), "files\n")
