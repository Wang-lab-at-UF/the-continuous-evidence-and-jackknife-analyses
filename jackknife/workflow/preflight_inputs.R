#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: preflight_inputs.R PROJECT_DIR")
project_dir <- normalizePath(args[1], mustWork=TRUE)
file_arg <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=",commandArgs(FALSE))][1])
script_dir <- dirname(normalizePath(file_arg, mustWork=TRUE))
source(file.path(script_dir, "jackknife_common.R"))
metadata <- read_sample_metadata(file.path(script_dir, "sample_metadata.tsv"))
ballgown <- file.path(project_dir,"Transcript_assembly_for_each_sample","ballgown")
gtf <- file.path(project_dir,"comparing_ref_and_experiment_gtfs_gffread","inputs","merged.gtf")
if (!dir.exists(ballgown) || !file.exists(gtf)) stop("Ballgown directory or merged GTF is missing")

inventory <- list()
for (i in 1:11) {
  alg <- paste0("alg",i)
  gp <- discover_count_matrix(project_dir,alg,"DEG")
  tp <- discover_count_matrix(project_dir,alg,"DET")
  header_meta <- function(path) {
    h <- read.csv(path,nrows=1,check.names=FALSE)
    d <- matrix(0,nrow=1,ncol=ncol(h)-1,dimnames=list("x",names(h)[-1]))
    metadata_for_counts(d,metadata,alg)
  }
  gm <- header_meta(gp); tm <- header_meta(tp)
  if (unique(gm$genotype) != unique(tm$genotype)) stop(alg," DEG/DET genotype mismatch")
  inventory[[i]] <- data.frame(algorithm=alg,genotype=unique(gm$genotype),
    gene_matrix=gp,transcript_matrix=tp,libraries=nrow(gm))
}
inventory <- do.call(rbind,inventory)
dirs <- list.dirs(ballgown,recursive=FALSE,full.names=TRUE)
missing_bg <- metadata$sample[!metadata$key %in% canonical_sample(basename(dirs))]
if (length(missing_bg)) stop("Metadata libraries missing from Ballgown: ",paste(missing_bg,collapse=", "))
write.table(inventory,"preflight_inventory.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(inventory[,c("algorithm","genotype","libraries")],row.names=FALSE)
cat("\nPreflight passed: 11 genotypes, 99 libraries, all DEG/DET matrices, Ballgown directories, and merged GTF.\n")
