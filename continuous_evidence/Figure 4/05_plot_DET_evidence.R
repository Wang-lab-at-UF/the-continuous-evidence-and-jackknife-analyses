rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# ============================================================
# Sister plots for Panel D
# ValSten: LDS vs BS
#
# Uses the already-created Panel D data file:
#   PanelD_DEG_vs_DET_evidence_data.csv
#
# Creates two side-by-side versions of the same DET-vs-DEG
# evidence scatter:
#   D1: color = |transcript log2FC|
#   D2: color = |parent-gene log2FC|
#
# This lets you compare whether high DET evidence occurs mainly
# alongside large transcript effects, small/large parent-gene
# effects, or both.
# ============================================================

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

IN_FILE <- file.path(
  OUT,
  "PanelD_DEG_vs_DET_evidence_data.csv"
)

panelD <- read.csv(
  IN_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_cols <- c(
  "DEG_evidence",
  "DET_evidence",
  "abs_transcript_LFC",
  "DEG_log2FoldChange"
)

stopifnot(all(required_cols %in% colnames(panelD)))

panelD <- panelD %>%
  mutate(
    abs_parent_gene_LFC = abs(DEG_log2FoldChange)
  ) %>%
  filter(
    !is.na(DEG_evidence),
    !is.na(DET_evidence),
    !is.na(abs_transcript_LFC),
    !is.na(abs_parent_gene_LFC)
  )

cat("===== PANEL D SISTER PLOTS =====\n")
cat("Points available:", nrow(panelD), "\n")
cat("Distinct parent loci:", n_distinct(panelD$canonical_gene_id), "\n")
cat("Transcript |log2FC| range:",
    paste(range(panelD$abs_transcript_LFC, na.rm = TRUE), collapse = " to "),
    "\n")
cat("Parent-gene |log2FC| range:",
    paste(range(panelD$abs_parent_gene_LFC, na.rm = TRUE), collapse = " to "),
    "\n")

q01 <- -log10(0.01)

common_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

base_layers <- list(
  geom_vline(xintercept = q01, linetype = "dashed", linewidth = 0.5),
  geom_hline(yintercept = q01, linetype = "dashed", linewidth = 0.5),
  labs(
    x = expression(-log[10]("parent-gene DEG adjusted P")),
    y = expression(-log[10]("transcript DET adjusted P"))
  ),
  common_theme
)

pD_tx <- ggplot(
  panelD,
  aes(
    x = DEG_evidence,
    y = DET_evidence,
    color = abs_transcript_LFC
  )
) +
  base_layers +
  geom_point(alpha = 0.28, size = 0.9) +
  scale_color_viridis_c(
    option = "viridis",
    name = expression("|transcript log"[2]*"FC|")
  ) +
  labs(
    title = "D1. DEG vs DET evidence",
    subtitle = "Color = |transcript log2FC|"
  )

pD_gene <- ggplot(
  panelD,
  aes(
    x = DEG_evidence,
    y = DET_evidence,
    color = abs_parent_gene_LFC
  )
) +
  base_layers +
  geom_point(alpha = 0.28, size = 0.9) +
  scale_color_viridis_c(
    option = "viridis",
    name = expression("|parent-gene log"[2]*"FC|")
  ) +
  labs(
    title = "D2. DEG vs DET evidence",
    subtitle = "Color = |parent-gene log2FC|"
  )

ggsave(
  file.path(OUT, "PanelD1_DEG_vs_DET_color_transcriptLFC.pdf"),
  pD_tx,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelD1_DEG_vs_DET_color_transcriptLFC.png"),
  pD_tx,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(OUT, "PanelD2_DEG_vs_DET_color_parentGeneLFC.pdf"),
  pD_gene,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelD2_DEG_vs_DET_color_parentGeneLFC.png"),
  pD_gene,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

if (requireNamespace("patchwork", quietly = TRUE)) {
  combined <- pD_tx + pD_gene + patchwork::plot_layout(nrow = 1)

  ggsave(
    file.path(OUT, "PanelD_sister_comparison_transcriptLFC_vs_geneLFC.pdf"),
    combined,
    width = 12.8,
    height = 5.8
  )

  ggsave(
    file.path(OUT, "PanelD_sister_comparison_transcriptLFC_vs_geneLFC.png"),
    combined,
    width = 12.8,
    height = 5.8,
    dpi = 300
  )

  cat("Combined side-by-side figure created with patchwork.\n")
} else {
  cat("patchwork not installed; individual figures were created.\n")
}

cat("Finished Panel D sister plots successfully.\n")