rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

IN_FILE <- file.path(
  OUT,
  "PanelA_geneLFC_vs_isoform_usage_data.csv"
)

x <- read.csv(
  IN_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Manuscript thresholds:
# DEG: |log2FC| >= 1
# DTU: |dIF| > 0.10
#
# For Panel A, the y-axis is total isoform-usage shift rather than max |dIF|.
# For a two-isoform gene, total usage shift equals |dIF|.
# For genes with >2 isoforms, a horizontal line at 0.10 is best treated as
# a manuscript-reference threshold, not a mathematically identical DTU cutoff.

DEG_LFC_CUTOFF <- 1
DTU_USAGE_REFERENCE <- 0.10

p <- ggplot(
  x,
  aes(
    x = abs_gene_LFC,
    y = usage_shift,
    color = DTU_evidence
  )
) +
  geom_vline(
    xintercept = DEG_LFC_CUTOFF,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = DTU_USAGE_REFERENCE,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_point(
    alpha = 0.35,
    size = 1.25
  ) +
  scale_color_viridis_c(
    option = "viridis",
    na.value = "grey75",
    name = expression(-log[10]("DTU q"))
  ) +
  annotate(
    "text",
    x = DEG_LFC_CUTOFF,
    y = max(x$usage_shift, na.rm = TRUE),
    label = "|gene log2FC| = 1",
    hjust = -0.05,
    vjust = 1.4,
    size = 3.2
  ) +
  annotate(
    "text",
    x = max(x$abs_gene_LFC, na.rm = TRUE),
    y = DTU_USAGE_REFERENCE,
    label = "usage-shift reference = 0.10",
    hjust = 1.02,
    vjust = -0.5,
    size = 3.2
  ) +
  labs(
    title = "A. Gene-level change vs isoform redistribution",
    subtitle = "ValSten: LDS vs BS | Dashed lines show manuscript reference thresholds",
    x = expression("|apeglm-shrunken gene log"[2]*" fold change|"),
    y = "Total isoform-usage shift"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT, "PanelA_with_manuscript_thresholds.pdf"),
  p,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(OUT, "PanelA_with_manuscript_thresholds.png"),
  p,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

cat("Created Panel A with manuscript-reference dashed lines.\n")
cat("Vertical line: |gene log2FC| = 1\n")
cat("Horizontal line: total isoform-usage shift = 0.10\n")
cat("NOTE: the 0.10 horizontal line is exactly equivalent to |dIF|=0.10 only for two-isoform genes.\n")
