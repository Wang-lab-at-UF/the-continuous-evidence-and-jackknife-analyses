#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, warn=1)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) stop("Usage: worker METHOD ALG_INDEX PROJECT OUTPUT_ROOT SCRIPT_DIR")
method <- toupper(args[1]); alg_index <- as.integer(args[2]); project_dir <- args[3]
output_root <- args[4]; script_dir <- args[5]
if (!method %in% c("DEG","DET") || !alg_index %in% 1:11) stop("Invalid method/index")
source(file.path(script_dir, "jackknife_common.R"))
suppressPackageStartupMessages({library(DESeq2); library(apeglm)})

alg <- paste0("alg", alg_index)
metadata <- read_sample_metadata(file.path(script_dir, "sample_metadata.tsv"))
ballgown <- file.path(project_dir, "Transcript_assembly_for_each_sample", "ballgown")
matrix_path <- discover_count_matrix(project_dir, alg, method)
raw <- read_count_matrix(matrix_path, method, if (method == "DET") ballgown else NULL)
counts <- raw$counts
meta <- metadata_for_counts(counts, metadata, alg)
genotype <- unique(meta$genotype)
out <- prepare_task_dir(output_root, method, paste(alg, genotype, sep="_"))

extract_result <- function(dds, coef_name, comparison) {
  if (!coef_name %in% resultsNames(dds)) stop("Missing coefficient: ", coef_name)
  x <- as.data.frame(lfcShrink(dds, coef=coef_name, type="apeglm"))
  data.frame(feature_id=rownames(x), baseMean=x$baseMean, effect=x$log2FoldChange,
             lfcSE=x$lfcSE, pvalue=x$pvalue, padj=x$padj, comparison=comparison)
}

fit_all <- function(counts, meta) {
  keep <- rowSums(counts) >= 10
  dds <- DESeqDataSetFromMatrix(counts[keep,,drop=FALSE], meta, ~condition)
  dds <- DESeq(dds, quiet=TRUE)
  a <- extract_result(dds, "condition_LDS_vs_BS", "LDS_vs_BS")
  b <- extract_result(dds, "condition_Re_vs_BS", "Re_vs_BS")
  dds2 <- dds
  dds2$condition <- relevel(dds2$condition, ref="LDS")
  design(dds2) <- ~condition
  dds2 <- nbinomWaldTest(dds2, betaPrior=FALSE)
  c <- extract_result(dds2, "condition_Re_vs_LDS", "Re_vs_LDS")
  rm(dds, dds2); gc(FALSE)
  rbind(a,b,c)
}

full <- fit_all(counts, meta)
comparisons <- c("LDS_vs_BS","Re_vs_BS","Re_vs_LDS")
evidence <- list(); summaries <- list(); k <- 0L
for (omitted in colnames(counts)) {
  keep <- setdiff(colnames(counts), omitted)
  err <- NA_character_
  fold <- tryCatch(fit_all(counts[,keep,drop=FALSE], droplevels(meta[keep,,drop=FALSE])),
                   error=function(e) {err <<- conditionMessage(e); NULL})
  for (comparison in comparisons) {
    comparison_conditions <- strsplit(comparison, "_vs_", fixed=TRUE)[[1]]
    omitted_condition <- as.character(meta[omitted,"condition"])

    # Only report omissions belonging to the two conditions in this contrast.
    # The third condition remains in the DESeq2 model for dispersion estimation.
    if (!omitted_condition %in% comparison_conditions) next

    k <- k + 1L
    f0 <- full[full$comparison == comparison,,drop=FALSE]
    f1 <- if (is.null(fold)) NULL else fold[fold$comparison == comparison,,drop=FALSE]
    z <- make_evidence(f0, f1, method, genotype, alg, comparison, omitted,
                       omitted_condition, err)
    evidence[[k]] <- z$evidence; summaries[[k]] <- z$summary
  }
  rm(fold); gc(FALSE)
}
evidence <- do.call(rbind, evidence); summaries <- do.call(rbind, summaries)
features <- summarize_features(evidence)
write_tsv(evidence, file.path(out, "fold_evidence.tsv.gz"), gzip=TRUE)
write_tsv(features, file.path(out, "feature_summary.tsv"))
write_tsv(summaries, file.path(out, "fold_summary.tsv"))
raw$audit$method <- method; raw$audit$algorithm <- alg; raw$audit$matrix_path <- matrix_path
write_tsv(raw$audit, file.path(out, "input_NA_audit.tsv"))
manifest <- data.frame(field=c("version","completed_at","method","algorithm","genotype","matrix","model","threshold"),
 value=c("datasetwide-v1",format(Sys.time()),method,alg,genotype,matrix_path,
 "unpaired condition-only; 9 libraries; one omitted per fold",
 "abs(apeglm-shrunken LFC)>1, p<0.05, padj<0.01"))
write_tsv(manifest, file.path(out, "run_manifest.tsv"))
capture.output(sessionInfo(), file=file.path(out, "sessionInfo.txt"))
if (any(summaries$fold_status != "ok"))
  stop("One or more folds failed; diagnostics were retained but this task was not marked complete")
mark_complete(out)
message("Completed ", method, " ", alg, " ", genotype)
