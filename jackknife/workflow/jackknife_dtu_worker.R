#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, warn=1)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) stop("Usage: worker TASK_INDEX PROJECT OUTPUT_ROOT SCRIPT_DIR")
task_index <- as.integer(args[1]); project_dir <- args[2]; output_root <- args[3]; script_dir <- args[4]
if (!task_index %in% 0:32) stop("DTU task index must be 0..32")
source(file.path(script_dir, "jackknife_common.R"))
suppressPackageStartupMessages({library(IsoformSwitchAnalyzeR); library(rtracklayer)})

alg_index <- task_index %/% 3L + 1L
comparison_index <- task_index %% 3L + 1L
alg <- paste0("alg", alg_index)
comparison <- c("LDS_vs_BS","Re_vs_BS","Re_vs_LDS")[comparison_index]
conditions <- strsplit(comparison, "_vs_", fixed=TRUE)[[1]][2:1]
metadata <- read_sample_metadata(file.path(script_dir, "sample_metadata.tsv"))

# Infer genotype from the genotype-specific gene matrix, avoiding a fragile hard-coded alg map.
gene_path <- discover_count_matrix(project_dir, alg, "DEG")
gene_header <- read.csv(gene_path, nrows=1, check.names=FALSE)
dummy <- matrix(0, nrow=1, ncol=ncol(gene_header)-1,
                dimnames=list("x", names(gene_header)[-1]))
meta9 <- metadata_for_counts(dummy, metadata, alg)
genotype <- unique(meta9$genotype)
design <- meta9[as.character(meta9$condition) %in% conditions,,drop=FALSE]
design <- data.frame(sampleID=rownames(design),
                     condition=factor(as.character(design$condition), levels=conditions))
if (nrow(design) != 6L || any(table(design$condition) != 3L)) stop("Invalid DTU design")
out <- prepare_task_dir(output_root, "DTU", paste(alg, genotype, comparison, sep="_"))

ballgown <- file.path(project_dir, "Transcript_assembly_for_each_sample", "ballgown")
ballgown_dirs <- list.dirs(ballgown, recursive=FALSE, full.names=TRUE)
ballgown_match <- match(canonical_sample(design$sampleID),
                        canonical_sample(basename(ballgown_dirs)))
if (anyNA(ballgown_match))
  stop("Could not match every DTU library to a Ballgown directory: ",
       paste(design$sampleID[is.na(ballgown_match)], collapse=", "))
design$sampleID <- basename(ballgown_dirs[ballgown_match])
gtf_path <- file.path(project_dir, "comparing_ref_and_experiment_gtfs_gffread", "inputs", "merged.gtf")
scratch_parent <- Sys.getenv("SLURM_TMPDIR", unset=tempdir())
scratch_dir <- tempfile(paste0("jk_dtu_", alg, "_"), tmpdir=scratch_parent)
dir.create(scratch_dir, recursive=TRUE); on.exit(unlink(scratch_dir, recursive=TRUE, force=TRUE), add=TRUE)

iso <- importIsoformExpression(parentDir=ballgown, readLength=75,
  pattern=paste(design$sampleID, collapse="|"))
iso$counts$isoform_id <- fix_isoform_ids(iso$counts$isoform_id)
iso$abundance$isoform_id <- fix_isoform_ids(iso$abundance$isoform_id)
gtf <- rtracklayer::import(gtf_path)
gtf_ids <- unique(as.character(S4Vectors::mcols(gtf)$transcript_id))
common <- intersect(iso$counts$isoform_id, gtf_ids)
counts <- iso$counts[iso$counts$isoform_id %in% common,,drop=FALSE]
abundance <- iso$abundance[iso$abundance$isoform_id %in% common,,drop=FALSE]
rm(iso,gtf,gtf_ids,common); gc(FALSE)

first_col <- function(x, choices, required=TRUE) {
  z <- choices[choices %in% names(x)][1]
  if (is.na(z) && required) stop("Missing columns: ", paste(choices, collapse=","))
  z
}
fit_dtu <- function(design) {
  ids <- as.character(design$sampleID)
  cs <- counts[,c("isoform_id",ids),drop=FALSE]
  as <- abundance[,c("isoform_id",ids),drop=FALSE]
  wd <- getwd(); work <- tempfile("fit_", tmpdir=scratch_dir); dir.create(work)
  on.exit({setwd(wd); unlink(work,recursive=TRUE,force=TRUE)}, add=TRUE); setwd(work)
  sw <- importRdata(isoformCountMatrix=cs, isoformRepExpression=as,
    designMatrix=design, isoformExonAnnoation=gtf_path,
    detectUnwantedEffects=TRUE, fixStringTieAnnotationProblem=TRUE)
  sw <- preFilter(sw, geneExpressionCutoff=1, isoformExpressionCutoff=0,
                  removeSingleIsoformGenes=TRUE)
  sw <- isoformSwitchTestDEXSeq(sw, alpha=.01, dIFcutoff=.1,
                                reduceToSwitchingGenes=FALSE)
  x <- as.data.frame(sw$isoformFeatures)
  id <- first_col(x,c("isoform_id")); gene <- first_col(x,c("gene_id"),FALSE)
  p <- first_col(x,c("isoform_switch_p_value","isoform_switch_pvalue","pvalue"),FALSE)
  q <- first_col(x,c("isoform_switch_q_value","isoform_switch_qvalue","padj"))
  data.frame(feature_id=x[[id]], gene_id=if(is.na(gene)) NA_character_ else x[[gene]],
             effect=x[[first_col(x,c("dIF"))]], pvalue=if(is.na(p)) x[[q]] else x[[p]], padj=x[[q]])
}

full <- fit_dtu(design)
evidence <- list(); summaries <- list()
for (i in seq_len(nrow(design))) {
  omitted <- design$sampleID[i]; err <- NA_character_
  fold_design <- droplevels(design[-i,,drop=FALSE])
  fold <- tryCatch(fit_dtu(fold_design), error=function(e){err <<- conditionMessage(e); NULL})
  z <- make_evidence(full, fold, "DTU", genotype, alg, comparison, omitted,
                     as.character(design$condition[i]), err)
  evidence[[i]] <- z$evidence; summaries[[i]] <- z$summary
  rm(fold); gc(FALSE)
}
evidence <- do.call(rbind,evidence); summaries <- do.call(rbind,summaries)
write_tsv(evidence,file.path(out,"fold_evidence.tsv.gz"),gzip=TRUE)
write_tsv(summarize_features(evidence),file.path(out,"feature_summary.tsv"))
write_tsv(summaries,file.path(out,"fold_summary.tsv"))
manifest <- data.frame(field=c("version","completed_at","method","algorithm","genotype","comparison","model","threshold"),
 value=c("datasetwide-v1",format(Sys.time()),"DTU",alg,genotype,comparison,
 "unpaired condition with automatic SVA; detectUnwantedEffects=TRUE; 6 libraries; one omitted per fold",
 "abs(dIF)>0.1, p<0.05, q<0.01"))
write_tsv(manifest,file.path(out,"run_manifest.tsv"))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
if (any(summaries$fold_status != "ok"))
  stop("One or more folds failed; diagnostics were retained but this task was not marked complete")
mark_complete(out)
message("Completed DTU ",alg," ",genotype," ",comparison)
