#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: aggregate_results.R OUTPUT_ROOT")
root <- normalizePath(args[1], mustWork=TRUE)

completed <- list.files(root, pattern="^\\.complete$", recursive=TRUE,
                        full.names=TRUE, all.files=TRUE)
expected <- 55L
if (length(completed) != expected)
  stop("Expected ", expected, " completed tasks; found ", length(completed),
       ". Aggregation intentionally waits for a complete dataset-wide run.")

read_group <- function(filename) {
  files <- list.files(root, pattern=paste0("^",filename,"$"), recursive=TRUE, full.names=TRUE)
  if (length(files) != expected) stop("Expected ",expected," ",filename," files; found ",length(files))
  out <- do.call(rbind, lapply(files, function(f) read.delim(f, check.names=FALSE)))
  rownames(out) <- NULL; out
}
folds <- read_group("fold_summary.tsv")
features <- read_group("feature_summary.tsv")
write.table(folds,file.path(root,"datasetwide_fold_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
feature_con <- gzfile(file.path(root,"datasetwide_feature_summary.tsv.gz"), "wt")
write.table(features,feature_con,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
close(feature_con)

overall <- aggregate(cbind(retention_fraction,direction_concordance_fraction) ~
                     method + comparison, data=folds, FUN=mean, na.rm=TRUE)
names(overall)[names(overall)=="retention_fraction"] <- "mean_retention_fraction"
names(overall)[names(overall)=="direction_concordance_fraction"] <- "mean_direction_concordance_fraction"
ranges <- aggregate(retention_fraction ~ method + comparison, data=folds,
                    FUN=function(x) paste(min(x,na.rm=TRUE),max(x,na.rm=TRUE),sep=" to "))
names(ranges)[3] <- "retention_range"
overall <- merge(overall,ranges,by=c("method","comparison"),sort=FALSE)
write.table(overall,file.path(root,"datasetwide_method_comparison_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")

failures <- folds[folds$fold_status != "ok",]
write.table(failures,file.path(root,"datasetwide_failed_folds.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
writeLines(paste("completed",format(Sys.time()),sep="\t"),file.path(root,"AGGREGATION_COMPLETE.txt"))
message("Aggregated ",nrow(folds)," folds and ",nrow(features)," feature summaries")
