rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(rtracklayer)
})

# ============================================================
# Panel D proof of concept:
# DEG evidence vs DET evidence
# ValSten: LDS vs BS
#
# Each point = one transcript that can be mapped to a canonical
# StringTie MSTRG locus and therefore to the parent-gene DEG result.
#
# x = -log10(parent-gene DEG adjusted P)
# y = -log10(transcript DET adjusted P)
#
# Two figure versions are written:
#   1) continuous: colored by |transcript log2FC|
#   2) significance foreground:
#      manuscript-style DET hits in red
#      (padj < 0.01, p < 0.05, |log2FC| > 1)
# ============================================================

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

TX_COUNT_FILE <- file.path(
  ROOT,
  "Transcript_assembly_for_each_sample",
  "ballgown",
  "transcript_count_matrix.csv"
)

GTF_FILE <- file.path(
  ROOT,
  "comparing_ref_and_experiment_gtfs_gffread",
  "inputs",
  "merged.gtf"
)

DEG_FILE <- file.path(
  ROOT,
  "DESeq2_analysis",
  "alg1",
  "lfc1",
  "DESeq2_shrunkLFC_LDS_vs_BS_allgenes.txt"
)

samples_BS  <- c("11BSrun4", "35BSrun4", "45BSrun4")
samples_LDS <- c("11LDSrun4", "35LDSrun4", "45LDSrun4")
samples <- c(samples_BS, samples_LDS)

# ------------------------------------------------------------
# 1. Read and clean transcript count matrix
# ------------------------------------------------------------

tx <- read.csv(
  TX_COUNT_FILE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

missing_samples <- setdiff(samples, colnames(tx))
if (length(missing_samples) > 0) {
  stop(
    "Missing transcript-count columns: ",
    paste(missing_samples, collapse = ", ")
  )
}

tx6 <- tx[, samples, drop = FALSE]

tx6 <- as.data.frame(
  lapply(tx6, function(z) suppressWarnings(as.numeric(z))),
  check.names = FALSE
)
rownames(tx6) <- rownames(tx)

cat("===== TRANSCRIPT INPUT =====\n")
cat("Rows before cleaning:", nrow(tx6), "\n")
cat("NA cells before zero-fill:", sum(is.na(tx6)), "\n")

# Previously validated against each sample's t_data.ctab:
# these NA cells correspond to cov=0 and FPKM=0.
tx6[is.na(tx6)] <- 0

tx6 <- as.matrix(tx6)
storage.mode(tx6) <- "numeric"

if (any(!is.finite(tx6))) {
  stop("Non-finite values remain after cleaning transcript counts.")
}
if (any(tx6 < 0)) {
  stop("Negative transcript counts detected.")
}

# Match Sandaru's DEG-style low-count rule for the continuous POC:
# retain features with total count >= 10 across the six libraries.
tx6 <- tx6[rowSums(tx6) >= 10, , drop = FALSE]
tx6 <- round(tx6)

cat("Transcript rows after rowSum >= 10:", nrow(tx6), "\n")

# ------------------------------------------------------------
# 2. Transcript-level DESeq2: LDS vs BS
# ------------------------------------------------------------

meta <- data.frame(
  condition = factor(
    c(rep("BS", 3), rep("LDS", 3)),
    levels = c("BS", "LDS")
  ),
  row.names = samples
)

dds <- DESeqDataSetFromMatrix(
  countData = tx6,
  colData = meta,
  design = ~ condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "LDS", "BS")
)

det <- as.data.frame(res)
det$transcript_id <- rownames(det)

# Optional apeglm shrinkage for magnitude only.
# P values and adjusted P values remain those from the DESeq2 test.
if (requireNamespace("apeglm", quietly = TRUE)) {
  rn <- resultsNames(dds)
  coef_name <- "condition_LDS_vs_BS"

  if (coef_name %in% rn) {
    shr <- lfcShrink(
      dds,
      coef = coef_name,
      type = "apeglm"
    )

    det$log2FoldChange_shrunk <- shr$log2FoldChange[
      match(det$transcript_id, rownames(shr))
    ]
  } else {
    det$log2FoldChange_shrunk <- det$log2FoldChange
  }
} else {
  det$log2FoldChange_shrunk <- det$log2FoldChange
}

det <- det %>%
  mutate(
    abs_transcript_LFC = abs(log2FoldChange_shrunk),
    DET_evidence = ifelse(
      !is.na(padj),
      -log10(pmax(padj, .Machine$double.xmin)),
      NA_real_
    ),
    DET_q_sig = !is.na(padj) & padj < 0.01,
    DET_manuscript_sig =
      !is.na(padj) &
      !is.na(pvalue) &
      padj < 0.01 &
      pvalue < 0.05 &
      abs(log2FoldChange_shrunk) > 1
  )

write.csv(
  det,
  file.path(OUT, "PanelD_full_transcript_DESeq2_results.csv"),
  row.names = FALSE
)

cat("\n===== DET RESULTS =====\n")
cat("Tested transcript rows:", nrow(det), "\n")
cat("Non-NA DET padj:", sum(!is.na(det$padj)), "\n")
cat("DET q < 0.01:", sum(det$DET_q_sig, na.rm = TRUE), "\n")
cat(
  "DET manuscript-style significant:",
  sum(det$DET_manuscript_sig, na.rm = TRUE),
  "\n"
)

# ------------------------------------------------------------
# 3. Transcript -> canonical MSTRG map
# ------------------------------------------------------------

gtf <- import(GTF_FILE)
gtf_tx <- gtf[gtf$type == "transcript"]

tx_map <- data.frame(
  transcript_id = mcols(gtf_tx)$transcript_id,
  canonical_gene_id = mcols(gtf_tx)$gene_id,
  stringsAsFactors = FALSE
) %>%
  filter(
    !is.na(transcript_id),
    !is.na(canonical_gene_id)
  ) %>%
  distinct(transcript_id, .keep_all = TRUE)

det_mapped <- det %>%
  inner_join(tx_map, by = "transcript_id")

cat("\n===== TRANSCRIPT MAPPING =====\n")
cat("Mapped DET transcripts:", nrow(det_mapped), "\n")
cat(
  "Canonical MSTRG loci represented:",
  n_distinct(det_mapped$canonical_gene_id),
  "\n"
)

# ------------------------------------------------------------
# 4. Parent-gene DEG results
# ------------------------------------------------------------

deg <- read.table(
  DEG_FILE,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(all(c(
  "baseMean",
  "log2FoldChange",
  "pvalue",
  "padj",
  "gene_id"
) %in% colnames(deg)))

deg <- deg %>%
  mutate(
    canonical_gene_id = sub("\\|.*$", "", gene_id),
    DEG_evidence = ifelse(
      !is.na(padj),
      -log10(pmax(padj, .Machine$double.xmin)),
      NA_real_
    )
  )

# Some DEG rows collapse to the same MSTRG locus.
# Keep the row with the greatest baseMean, matching the earlier POC.
deg_canonical <- deg %>%
  group_by(canonical_gene_id) %>%
  slice_max(order_by = baseMean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(
    canonical_gene_id,
    DEG_gene_id = gene_id,
    DEG_baseMean = baseMean,
    DEG_log2FoldChange = log2FoldChange,
    DEG_pvalue = pvalue,
    DEG_padj = padj,
    DEG_evidence
  )

# ------------------------------------------------------------
# 5. Build Panel D data
# ------------------------------------------------------------

panelD <- det_mapped %>%
  inner_join(
    deg_canonical,
    by = "canonical_gene_id"
  ) %>%
  filter(
    !is.na(DEG_padj),
    !is.na(padj),
    DEG_padj > 0,
    padj > 0
  )

write.csv(
  panelD,
  file.path(OUT, "PanelD_DEG_vs_DET_evidence_data.csv"),
  row.names = FALSE
)

cat("\n===== PANEL D =====\n")
cat("Transcript points plotted:", nrow(panelD), "\n")
cat(
  "Parent MSTRG loci represented:",
  n_distinct(panelD$canonical_gene_id),
  "\n"
)
cat(
  "Foreground manuscript-style DET points:",
  sum(panelD$DET_manuscript_sig),
  "\n"
)

# Count the particularly interesting DET-only statistical region:
# transcript DET q < 0.01 while parent gene DEG q >= 0.01.
det_strong_deg_weak <- panelD %>%
  filter(
    DET_q_sig,
    DEG_padj >= 0.01
  )

cat(
  "DET q<0.01 transcripts with parent DEG q>=0.01:",
  nrow(det_strong_deg_weak),
  "\n"
)
cat(
  "Distinct parent loci in that region:",
  n_distinct(det_strong_deg_weak$canonical_gene_id),
  "\n"
)

# ------------------------------------------------------------
# 6. Continuous Panel D
# ------------------------------------------------------------

q01 <- -log10(0.01)

pD_cont <- ggplot(
  panelD,
  aes(
    x = DEG_evidence,
    y = DET_evidence,
    color = abs_transcript_LFC
  )
) +
  geom_vline(
    xintercept = q01,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = q01,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_point(
    alpha = 0.28,
    size = 0.9
  ) +
  scale_color_viridis_c(
    option = "viridis",
    name = expression("|transcript log"[2]*"FC|")
  ) +
  labs(
    title = "D. Gene-expression vs transcript-expression evidence",
    subtitle = "ValSten: LDS vs BS | Each point is one transcript",
    x = expression(-log[10]("parent-gene DEG adjusted P")),
    y = expression(-log[10]("transcript DET adjusted P"))
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ------------------------------------------------------------
# 7. Foreground-significant Panel D
# ------------------------------------------------------------

pD_sig <- ggplot() +
  geom_vline(
    xintercept = q01,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = q01,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_point(
    data = panelD %>% filter(!DET_manuscript_sig),
    aes(
      x = DEG_evidence,
      y = DET_evidence
    ),
    color = "grey75",
    alpha = 0.22,
    size = 0.8
  ) +
  geom_point(
    data = panelD %>% filter(DET_manuscript_sig),
    aes(
      x = DEG_evidence,
      y = DET_evidence
    ),
    color = "red",
    alpha = 0.90,
    size = 1.35
  ) +
  labs(
    title = "D. Gene-expression vs transcript-expression evidence",
    subtitle = paste0(
      "Red = DET padj < 0.01, P < 0.05, |shrunken log2FC| > 1"
    ),
    x = expression(-log[10]("parent-gene DEG adjusted P")),
    y = expression(-log[10]("transcript DET adjusted P"))
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ------------------------------------------------------------
# 8. Save
# ------------------------------------------------------------

ggsave(
  file.path(OUT, "PanelD_DEG_vs_DET_continuous.pdf"),
  pD_cont,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelD_DEG_vs_DET_continuous.png"),
  pD_cont,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(OUT, "PanelD_DEG_vs_DET_significant_foreground.pdf"),
  pD_sig,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelD_DEG_vs_DET_significant_foreground.png"),
  pD_sig,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

cat("\nPanel D proof of concept finished successfully.\n")
