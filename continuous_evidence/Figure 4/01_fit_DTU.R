rm(list = ls())

library(IsoformSwitchAnalyzeR)
library(dplyr)
library(rtracklayer)

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("IsoformSwitchAnalyzeR version:",
    as.character(packageVersion("IsoformSwitchAnalyzeR")), "\n")

# ------------------------------------------------------------
# 1. Metadata: exact six samples used by Sandaru for alg1 DTU
# ------------------------------------------------------------

meta_file <- file.path(
  ROOT,
  "DESeq2_analysis",
  "alg1",
  "DTU",
  "alg1_meta_bslds.txt"
)

sample_info <- read.table(
  meta_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

print(sample_info)

# ------------------------------------------------------------
# 2. Import exactly the same Ballgown isoform expression data
# ------------------------------------------------------------

ballgown_dir <- file.path(
  ROOT,
  "Transcript_assembly_for_each_sample",
  "ballgown"
)

isoform_data <- importIsoformExpression(
  parentDir = ballgown_dir,
  readLength = 75,
  pattern = paste(
    c(
      "11LDSrun4",
      "35LDSrun4",
      "45LDSrun4",
      "11BSrun4",
      "35BSrun4",
      "45BSrun4"
    ),
    collapse = "|"
  )
)

# Match transcript naming convention used in merged.gtf
isoform_data$counts$isoform_id <-
  gsub("^rna\\.", "rna-", isoform_data$counts$isoform_id)

isoform_data$abundance$isoform_id <-
  gsub("^rna\\.", "rna-", isoform_data$abundance$isoform_id)

isoform_data$counts$isoform_id <-
  gsub("^gene\\.", "gene-", isoform_data$counts$isoform_id)

isoform_data$abundance$isoform_id <-
  gsub("^gene\\.", "gene-", isoform_data$abundance$isoform_id)

# ------------------------------------------------------------
# 3. Restrict to transcripts present in merged.gtf
# ------------------------------------------------------------

gtf_file <- file.path(
  ROOT,
  "comparing_ref_and_experiment_gtfs_gffread",
  "inputs",
  "merged.gtf"
)

gtf <- import(gtf_file)

gtf_ids <- unique(mcols(gtf)$transcript_id)
gtf_ids <- gtf_ids[!is.na(gtf_ids)]

common_ids <- intersect(
  isoform_data$counts$isoform_id,
  gtf_ids
)

counts_filtered <- isoform_data$counts[
  isoform_data$counts$isoform_id %in% common_ids,
]

abundance_filtered <- isoform_data$abundance[
  isoform_data$abundance$isoform_id %in% common_ids,
]

cat("Transcripts imported:", nrow(isoform_data$counts), "\n")
cat("Transcripts matching merged.gtf:", length(common_ids), "\n")

# ------------------------------------------------------------
# 4. Recreate Sandaru's switchAnalyzeRlist
# ------------------------------------------------------------

switchList <- importRdata(
  isoformCountMatrix = counts_filtered,
  isoformRepExpression = abundance_filtered,
  designMatrix = sample_info,
  isoformExonAnnoation = gtf_file,
  fixStringTieAnnotationProblem = TRUE
)

cat("\nBefore prefilter:\n")
print(summary(switchList))

# ------------------------------------------------------------
# 5. Apply Sandaru's exact prefilter
# ------------------------------------------------------------

switchList_prefilter <- preFilter(
  switchAnalyzeRlist = switchList,
  geneExpressionCutoff = 1,
  isoformExpressionCutoff = 0,
  removeSingleIsoformGenes = TRUE
)

cat("\nAfter prefilter:\n")
print(summary(switchList_prefilter))

# Save the full pre-test feature population.
write.csv(
  switchList_prefilter$isoformFeatures,
  file.path(OUT, "01_isoformFeatures_prefilter_all.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. DEXSeq test
#
# CRITICAL CHANGE:
# reduceToSwitchingGenes = FALSE
#
# Everything else follows Sandaru's original analysis.
# ------------------------------------------------------------

switchList_full <- isoformSwitchTestDEXSeq(
  switchAnalyzeRlist = switchList_prefilter,
  alpha = 0.01,
  dIFcutoff = 0.1,
  reduceToSwitchingGenes = FALSE
)

full_features <- switchList_full$isoformFeatures

write.csv(
  full_features,
  file.path(OUT, "02_isoformFeatures_DTU_full.csv"),
  row.names = FALSE
)

saveRDS(
  switchList_full,
  file.path(OUT, "02_switchList_DTU_full.rds")
)

# ------------------------------------------------------------
# 7. Basic diagnostics
# ------------------------------------------------------------

cat("\n===== FULL RESULT DIAGNOSTICS =====\n")

cat("Rows:", nrow(full_features), "\n")
cat("Unique IsoformSwitchAnalyzeR gene IDs:",
    length(unique(full_features$gene_id)), "\n")

cat(
  "Non-NA isoform switch q-values:",
  sum(!is.na(full_features$isoform_switch_q_value)),
  "\n"
)

cat(
  "Non-NA gene switch q-values:",
  sum(!is.na(full_features$gene_switch_q_value)),
  "\n"
)

cat("\nColumns:\n")
print(colnames(full_features))

# ------------------------------------------------------------
# 8. Reconstruct significant subset using Sandaru's thresholds
# ------------------------------------------------------------

sig_isoforms <- full_features %>%
  filter(
    !is.na(isoform_switch_q_value),
    isoform_switch_q_value < 0.01,
    abs(dIF) > 0.10
  )

sig_genes <- unique(sig_isoforms$gene_id)

cat("\n===== THRESHOLD RECONSTRUCTION =====\n")
cat("Significant isoform rows:", nrow(sig_isoforms), "\n")
cat("Significant genes:", length(sig_genes), "\n")

write.csv(
  sig_isoforms,
  file.path(OUT, "03_DTU_significant_reconstructed.csv"),
  row.names = FALSE
)

write.table(
  sig_genes,
  file.path(OUT, "03_DTU_significant_genes_reconstructed.txt"),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# ------------------------------------------------------------
# 9. Build transcript -> canonical MSTRG locus map from GTF
# ------------------------------------------------------------

gtf_tx <- gtf[gtf$type == "transcript"]

tx_map <- data.frame(
  isoform_id = mcols(gtf_tx)$transcript_id,
  canonical_gene_id = mcols(gtf_tx)$gene_id,
  ref_gene_id = mcols(gtf_tx)$ref_gene_id,
  gene_name_gtf = mcols(gtf_tx)$gene_name,
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(isoform_id)) %>%
  distinct(isoform_id, .keep_all = TRUE)

write.csv(
  tx_map,
  file.path(OUT, "04_transcript_to_MSTRG_gene_map.csv"),
  row.names = FALSE
)

# Join canonical MSTRG locus into the full DTU results
full_features_mapped <- full_features %>%
  left_join(tx_map, by = "isoform_id")

cat("\n===== IDENTIFIER MAPPING =====\n")
cat(
  "DTU rows mapped to canonical MSTRG locus:",
  sum(!is.na(full_features_mapped$canonical_gene_id)),
  "/",
  nrow(full_features_mapped),
  "\n"
)

cat(
  "Unique canonical loci:",
  length(unique(na.omit(full_features_mapped$canonical_gene_id))),
  "\n"
)

write.csv(
  full_features_mapped,
  file.path(OUT, "05_DTU_full_with_MSTRG_locus.csv"),
  row.names = FALSE
)

cat("\nFinished successfully.\n")
