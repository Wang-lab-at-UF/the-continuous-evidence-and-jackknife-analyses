rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(rtracklayer)
  library(DESeq2)
})

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

DEG_FILE <- file.path(
  ROOT,
  "DESeq2_analysis",
  "alg1",
  "lfc1",
  "DESeq2_shrunkLFC_LDS_vs_BS_allgenes.txt"
)

DTU_FILE <- file.path(
  OUT,
  "05_DTU_full_with_MSTRG_locus.csv"
)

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

# ----------------------------
# 1. Full DEG results
# ----------------------------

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
  dplyr::mutate(
    canonical_gene_id = sub("\\|.*$", "", gene_id),
    abs_gene_LFC = abs(log2FoldChange),
    DEG_evidence = ifelse(
      !is.na(padj),
      -log10(pmax(padj, .Machine$double.xmin)),
      NA_real_
    )
  )

cat("\n===== DEG INPUT =====\n")
cat("Rows in all-gene DEG table:", nrow(deg), "\n")
cat("Unique canonical MSTRG loci:",
    dplyr::n_distinct(deg$canonical_gene_id), "\n")
cat("Non-NA DEG padj:", sum(!is.na(deg$padj)), "\n")

# ----------------------------
# 2. Full DTU results
# ----------------------------

dtu <- read.csv(
  DTU_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_dtu <- c(
  "isoform_id",
  "gene_id",
  "IF1",
  "IF2",
  "dIF",
  "isoform_switch_q_value",
  "gene_switch_q_value",
  "canonical_gene_id"
)

stopifnot(all(required_dtu %in% colnames(dtu)))

cat("\n===== DTU INPUT =====\n")
cat("Isoform rows:", nrow(dtu), "\n")
cat("ISA genes:", dplyr::n_distinct(dtu$gene_id), "\n")
cat("Canonical MSTRG loci:",
    dplyr::n_distinct(dtu$canonical_gene_id), "\n")

# ----------------------------
# 3. One-to-one ISA -> MSTRG
# ----------------------------

isa_to_mstrg <- dtu %>%
  dplyr::distinct(gene_id, canonical_gene_id) %>%
  dplyr::filter(!is.na(canonical_gene_id))

mstrg_mapping_counts <- isa_to_mstrg %>%
  dplyr::group_by(canonical_gene_id) %>%
  dplyr::summarise(
    n_ISA_genes = dplyr::n_distinct(gene_id),
    .groups = "drop"
  )

one_to_one_mstrg <- mstrg_mapping_counts %>%
  dplyr::filter(n_ISA_genes == 1) %>%
  dplyr::pull(canonical_gene_id)

dtu_1to1 <- dtu %>%
  dplyr::filter(canonical_gene_id %in% one_to_one_mstrg)

cat("\n===== CROSS-METHOD MAPPING =====\n")
cat("MSTRG loci with exactly 1 ISA gene:",
    length(one_to_one_mstrg), "\n")
cat("Ambiguous MSTRG loci excluded from Panels A/C:",
    sum(mstrg_mapping_counts$n_ISA_genes > 1), "\n")

# ----------------------------
# 4. Panel A
# ----------------------------

usage_by_isa <- dtu_1to1 %>%
  dplyr::group_by(gene_id, canonical_gene_id) %>%
  dplyr::summarise(
    n_isoforms = dplyr::n(),
    usage_shift = 0.5 * sum(abs(IF2 - IF1), na.rm = TRUE),
    DTU_gene_q = {
      z <- unique(gene_switch_q_value[!is.na(gene_switch_q_value)])
      if (length(z) == 0) NA_real_ else min(z)
    },
    max_abs_dIF = max(abs(dIF), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    DTU_evidence = ifelse(
      !is.na(DTU_gene_q),
      -log10(pmax(DTU_gene_q, .Machine$double.xmin)),
      NA_real_
    )
  )

deg_canonical <- deg %>%
  dplyr::group_by(canonical_gene_id) %>%
  dplyr::slice_max(order_by = baseMean, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

panelA_data <- usage_by_isa %>%
  dplyr::inner_join(
    deg_canonical %>%
      dplyr::select(
        canonical_gene_id,
        DEG_gene_id = gene_id,
        baseMean,
        gene_LFC = log2FoldChange,
        abs_gene_LFC,
        DEG_padj = padj,
        DEG_evidence
      ),
    by = "canonical_gene_id"
  )

cat("\n===== PANEL A =====\n")
cat("Loci plotted:", nrow(panelA_data), "\n")
cat("Usage-shift range:",
    paste(range(panelA_data$usage_shift, na.rm = TRUE),
          collapse = " to "), "\n")
cat("Usage shifts > 1.000001:",
    sum(panelA_data$usage_shift > 1.000001, na.rm = TRUE), "\n")

write.csv(
  panelA_data,
  file.path(OUT, "PanelA_geneLFC_vs_isoform_usage_data.csv"),
  row.names = FALSE
)

pA <- ggplot(
  panelA_data,
  aes(
    x = abs_gene_LFC,
    y = usage_shift,
    color = DTU_evidence
  )
) +
  geom_point(alpha = 0.35, size = 1.25) +
  scale_color_viridis_c(
    option = "viridis",
    na.value = "grey75",
    name = expression(-log[10]("DTU q"))
  ) +
  labs(
    title = "A. Gene-level change vs isoform redistribution",
    subtitle = "ValSten: LDS vs BS",
    x = expression("|apeglm-shrunken gene log"[2]*" fold change|"),
    y = "Total isoform-usage shift"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 5. Panel B
# ----------------------------

tx_counts <- read.csv(
  TX_COUNT_FILE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

samples_BS <- c("11BSrun4", "35BSrun4", "45BSrun4")
samples_LDS <- c("11LDSrun4", "35LDSrun4", "45LDSrun4")
wanted_samples <- c(samples_BS, samples_LDS)

missing_samples <- setdiff(wanted_samples, colnames(tx_counts))
if (length(missing_samples) > 0) {
  stop(
    "Missing expected transcript-count samples: ",
    paste(missing_samples, collapse = ", ")
  )
}

tx6 <- tx_counts[, wanted_samples, drop = FALSE]

# Force each selected sample column to numeric explicitly.
# The StringTie transcript count matrix may contain blank/NA cells
# for transcripts absent from a sample. For count data these represent
# zero observed counts, so replace NA with 0 after numeric conversion.
tx6 <- as.data.frame(
  lapply(tx6, function(z) suppressWarnings(as.numeric(z))),
  check.names = FALSE
)

rownames(tx6) <- rownames(tx_counts)

na_by_sample <- colSums(is.na(tx6))

cat("\nTranscript-count NA values before zero-fill:\n")
print(na_by_sample)

tx6[is.na(tx6)] <- 0

tx6 <- as.matrix(tx6)
storage.mode(tx6) <- "numeric"

if (any(!is.finite(tx6))) {
  stop("Non-finite values remain in transcript count matrix after cleaning.")
}

if (any(tx6 < 0)) {
  stop("Negative values detected in transcript count matrix.")
}

tx6 <- tx6[rowSums(tx6) > 0, , drop = FALSE]
tx6_int <- round(tx6)

meta6 <- data.frame(
  condition = factor(
    c(rep("BS", 3), rep("LDS", 3)),
    levels = c("BS", "LDS")
  ),
  row.names = wanted_samples
)

cat("Remaining NA count after cleaning:", sum(is.na(tx6_int)), "\n")
cat("Transcript rows entering DESeq2:", nrow(tx6_int), "\n")

dds_tx <- DESeqDataSetFromMatrix(
  countData = tx6_int,
  colData = meta6,
  design = ~ condition
)

dds_tx <- estimateSizeFactors(dds_tx)

tx_norm <- counts(
  dds_tx,
  normalized = TRUE
)

cat("\n===== PANEL B NORMALIZATION =====\n")
cat("Transcript rows with >0 counts:", nrow(tx_norm), "\n")
cat("Transcript-level size factors:\n")
print(sizeFactors(dds_tx))

gtf <- import(GTF_FILE)
gtf_tx <- gtf[gtf$type == "transcript"]

tx_map <- data.frame(
  transcript_id = mcols(gtf_tx)$transcript_id,
  canonical_gene_id = mcols(gtf_tx)$gene_id,
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(
    !is.na(transcript_id),
    !is.na(canonical_gene_id)
  ) %>%
  dplyr::distinct(transcript_id, .keep_all = TRUE)

tx_change <- data.frame(
  transcript_id = rownames(tx_norm),
  mean_BS = rowMeans(
    tx_norm[, samples_BS, drop = FALSE],
    na.rm = TRUE
  ),
  mean_LDS = rowMeans(
    tx_norm[, samples_LDS, drop = FALSE],
    na.rm = TRUE
  ),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    delta = mean_LDS - mean_BS
  ) %>%
  dplyr::inner_join(
    tx_map,
    by = "transcript_id"
  )

prefilter_mstrg <- unique(
  dtu$canonical_gene_id[!is.na(dtu$canonical_gene_id)]
)

tx_change <- tx_change %>%
  dplyr::filter(canonical_gene_id %in% prefilter_mstrg)

panelB_data <- tx_change %>%
  dplyr::group_by(canonical_gene_id) %>%
  dplyr::summarise(
    n_expressed_transcripts = dplyr::n(),
    mean_gene_BS = sum(mean_BS, na.rm = TRUE),
    mean_gene_LDS = sum(mean_LDS, na.rm = TRUE),
    visible_gene_change = abs(sum(delta, na.rm = TRUE)),
    total_transcript_movement = sum(abs(delta), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    n_expressed_transcripts >= 2,
    total_transcript_movement > 0
  ) %>%
  dplyr::mutate(
    cancellation_fraction =
      1 - (visible_gene_change / total_transcript_movement),
    cancellation_fraction =
      pmin(pmax(cancellation_fraction, 0), 1)
  )

cat("\n===== PANEL B =====\n")
cat("MSTRG loci plotted:", nrow(panelB_data), "\n")
cat("Median cancellation fraction:",
    median(panelB_data$cancellation_fraction, na.rm = TRUE), "\n")
cat("Loci with cancellation > 0.5:",
    sum(panelB_data$cancellation_fraction > 0.5, na.rm = TRUE), "\n")
cat("Loci with cancellation > 0.9:",
    sum(panelB_data$cancellation_fraction > 0.9, na.rm = TRUE), "\n")

write.csv(
  panelB_data,
  file.path(OUT, "PanelB_transcript_cancellation_data.csv"),
  row.names = FALSE
)

pB <- ggplot(
  panelB_data,
  aes(
    x = visible_gene_change,
    y = total_transcript_movement,
    color = cancellation_fraction
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_point(alpha = 0.35, size = 1.25) +
  scale_color_viridis_c(
    option = "viridis",
    limits = c(0, 1),
    name = "Cancellation\nfraction"
  ) +
  scale_x_continuous(trans = "log1p") +
  scale_y_continuous(trans = "log1p") +
  coord_equal() +
  labs(
    title = "B. Transcript changes concealed by aggregation",
    subtitle = "ValSten: LDS vs BS",
    x = "Visible gene change |sum transcript changes|",
    y = "Total transcript movement sum |transcript changes|"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 6. Panel C
# ----------------------------

panelC_data <- panelA_data %>%
  dplyr::filter(
    !is.na(DEG_padj),
    !is.na(DTU_gene_q),
    DEG_padj > 0,
    DTU_gene_q > 0
  )

cat("\n===== PANEL C =====\n")
cat("Loci with both DEG and DTU q-values:",
    nrow(panelC_data), "\n")

q01_line <- -log10(0.01)

write.csv(
  panelC_data,
  file.path(OUT, "PanelC_DEG_vs_DTU_evidence_data.csv"),
  row.names = FALSE
)

pC <- ggplot(
  panelC_data,
  aes(
    x = DEG_evidence,
    y = DTU_evidence,
    color = usage_shift
  )
) +
  geom_vline(
    xintercept = q01_line,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = q01_line,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_point(alpha = 0.35, size = 1.25) +
  scale_color_viridis_c(
    option = "viridis",
    limits = c(0, 1),
    name = "Isoform-\nusage shift"
  ) +
  labs(
    title = "C. Gene-expression vs transcript-usage evidence",
    subtitle = "Dashed lines: q = 0.01",
    x = expression(-log[10]("DEG adjusted P")),
    y = expression(-log[10]("DTU adjusted P"))
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 7. Save figures
# ----------------------------

ggsave(
  file.path(OUT, "PanelA_geneLFC_vs_isoform_usage.pdf"),
  pA,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelA_geneLFC_vs_isoform_usage.png"),
  pA,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(OUT, "PanelB_transcript_cancellation.pdf"),
  pB,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelB_transcript_cancellation.png"),
  pB,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(OUT, "PanelC_DEG_vs_DTU_evidence.pdf"),
  pC,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelC_DEG_vs_DTU_evidence.png"),
  pC,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

if (requireNamespace("patchwork", quietly = TRUE)) {
  combined <- pA + pB + pC +
    patchwork::plot_layout(nrow = 1)

  ggsave(
    file.path(OUT, "ValSten_LDSvsBS_three_panel_POC.pdf"),
    combined,
    width = 18,
    height = 5.8
  )

  ggsave(
    file.path(OUT, "ValSten_LDSvsBS_three_panel_POC.png"),
    combined,
    width = 18,
    height = 5.8,
    dpi = 300
  )

  cat("\nCombined three-panel figure created with patchwork.\n")
} else {
  cat(
    "\nNOTE: package 'patchwork' is not installed.\n",
    "Individual panels were created successfully.\n",
    sep = ""
  )
}

# ----------------------------
# 8. Summary
# ----------------------------

summary_tbl <- data.frame(
  metric = c(
    "DEG_all_gene_rows",
    "DTU_prefilter_isoforms",
    "DTU_ISA_genes",
    "DTU_MSTRG_loci",
    "one_to_one_MSTRG_loci",
    "ambiguous_MSTRG_loci_excluded_A_C",
    "Panel_A_loci",
    "Panel_B_loci",
    "Panel_B_median_cancellation",
    "Panel_B_cancellation_gt_0.5",
    "Panel_B_cancellation_gt_0.9",
    "Panel_C_loci"
  ),
  value = c(
    nrow(deg),
    nrow(dtu),
    dplyr::n_distinct(dtu$gene_id),
    dplyr::n_distinct(dtu$canonical_gene_id),
    length(one_to_one_mstrg),
    sum(mstrg_mapping_counts$n_ISA_genes > 1),
    nrow(panelA_data),
    nrow(panelB_data),
    median(panelB_data$cancellation_fraction, na.rm = TRUE),
    sum(panelB_data$cancellation_fraction > 0.5, na.rm = TRUE),
    sum(panelB_data$cancellation_fraction > 0.9, na.rm = TRUE),
    nrow(panelC_data)
  )
)

write.csv(
  summary_tbl,
  file.path(OUT, "ValSten_LDSvsBS_POC_summary.csv"),
  row.names = FALSE
)

cat("\n===== FINAL SUMMARY =====\n")
print(summary_tbl)

cat("\nCreated files in:\n", OUT, "\n")
cat("\nProof-of-concept analysis finished successfully.\n")
