rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)

OUT <- Sys.getenv("FIGURE4_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure4"))

A_FILE <- file.path(OUT, "PanelA_geneLFC_vs_isoform_usage_data.csv")
C_FILE <- file.path(OUT, "PanelC_DEG_vs_DTU_evidence_data.csv")

panelA <- read.csv(A_FILE, stringsAsFactors = FALSE, check.names = FALSE)
panelC <- read.csv(C_FILE, stringsAsFactors = FALSE, check.names = FALSE)

DTU_CUTOFF <- 0.01

panelA <- panelA %>%
  mutate(DTU_significant = !is.na(DTU_gene_q) & DTU_gene_q < DTU_CUTOFF)

panelC <- panelC %>%
  mutate(DTU_significant = !is.na(DTU_gene_q) & DTU_gene_q < DTU_CUTOFF)

cat("===== DTU SIGNIFICANCE HIGHLIGHT =====\n")
cat("Cutoff: q <", DTU_CUTOFF, "\n")
cat("Panel A significant loci:",
    sum(panelA$DTU_significant), "/", nrow(panelA), "\n")
cat("Panel C significant loci:",
    sum(panelC$DTU_significant), "/", nrow(panelC), "\n")

pA_sig <- ggplot() +
  geom_point(
    data = panelA %>% filter(!DTU_significant),
    aes(x = abs_gene_LFC, y = usage_shift),
    color = "grey75",
    alpha = 0.28,
    size = 1.0
  ) +
  geom_point(
    data = panelA %>% filter(DTU_significant),
    aes(x = abs_gene_LFC, y = usage_shift),
    color = "red",
    alpha = 0.9,
    size = 1.6
  ) +
  labs(
    title = "A. Gene-level change vs isoform redistribution",
    subtitle = "ValSten: LDS vs BS | Red = DTU q < 0.01",
    x = expression("|apeglm-shrunken gene log"[2]*" fold change|"),
    y = "Total isoform-usage shift"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

q01_line <- -log10(DTU_CUTOFF)

pC_sig <- ggplot() +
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
  geom_point(
    data = panelC %>% filter(!DTU_significant),
    aes(x = DEG_evidence, y = DTU_evidence),
    color = "grey75",
    alpha = 0.28,
    size = 1.0
  ) +
  geom_point(
    data = panelC %>% filter(DTU_significant),
    aes(x = DEG_evidence, y = DTU_evidence),
    color = "red",
    alpha = 0.9,
    size = 1.6
  ) +
  labs(
    title = "C. Gene-expression vs transcript-usage evidence",
    subtitle = "Red = DTU q < 0.01 | Dashed lines = q = 0.01",
    x = expression(-log[10]("DEG adjusted P")),
    y = expression(-log[10]("DTU adjusted P"))
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(OUT, "PanelA_DTU_significant_foreground.pdf"),
       pA_sig, width = 6.5, height = 5.5)

ggsave(file.path(OUT, "PanelA_DTU_significant_foreground.png"),
       pA_sig, width = 6.5, height = 5.5, dpi = 300)

ggsave(file.path(OUT, "PanelC_DTU_significant_foreground.pdf"),
       pC_sig, width = 6.5, height = 5.5)

ggsave(file.path(OUT, "PanelC_DTU_significant_foreground.png"),
       pC_sig, width = 6.5, height = 5.5, dpi = 300)

if (requireNamespace("patchwork", quietly = TRUE)) {
  combined <- pA_sig + pC_sig + patchwork::plot_layout(nrow = 1)

  ggsave(file.path(OUT, "ValSten_DTU_significant_foreground_AC.pdf"),
         combined, width = 12.5, height = 5.8)

  ggsave(file.path(OUT, "ValSten_DTU_significant_foreground_AC.png"),
         combined, width = 12.5, height = 5.8, dpi = 300)
}

cat("\nCreated alternate foreground-highlighted plots successfully.\n")