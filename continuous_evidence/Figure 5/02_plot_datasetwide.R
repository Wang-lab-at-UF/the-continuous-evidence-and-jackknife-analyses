rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

INFILE <- "datasetwide_33comparison_summary.csv"
OUT <- getwd()

if (!file.exists(INFILE)) stop("Cannot find ", INFILE)

d <- read.csv(INFILE, stringsAsFactors=FALSE, check.names=FALSE)
stopifnot(nrow(d) == 33L)
stopifnot(nrow(unique(d[c("genotype","contrast")])) == 33L)

d$contrast <- factor(d$contrast, levels=c("LDS_vs_BS","Re_vs_LDS","Re_vs_BS"))
d$genotype <- factor(d$genotype, levels=unique(d$genotype))

d <- d %>%
  mutate(
    zero_DTU = n_DTU_q_lt_001 == 0,
    DTU_plot_label = ifelse(
      zero_DTU,
      "0 DTU",
      sprintf("%.1f", pct_DTU_sig_parent_DEG_nonsig)
    )
  )

base_theme <- theme_bw(base_size=11) +
  theme(
    panel.grid.minor=element_blank(),
    axis.text.x=element_text(angle=25,hjust=1),
    plot.title=element_text(face="bold")
  )

boxplot_metric <- function(metric, ylab, title, file, annotate_zero_dtu=FALSE) {
  p <- ggplot(d, aes(x=contrast, y=.data[[metric]])) +
    geom_boxplot(outlier.shape=NA, width=.55, alpha=.25, na.rm=TRUE) +
    geom_point(
      position=position_jitter(width=.10,height=0),
      size=2.2, alpha=.85, na.rm=TRUE
    ) +
    labs(
      title=title,
      subtitle="Each point represents one genotype (n = 11 per contrast)",
      x=NULL, y=ylab
    ) +
    base_theme

  if (annotate_zero_dtu) {
    zr <- d %>% filter(zero_DTU)
    if (nrow(zr) > 0) {
      p <- p +
        geom_text(
          data=zr,
          aes(x=contrast, y=0, label="0 DTU"),
          inherit.aes=FALSE,
          vjust=1.4,
          size=3.1
        ) +
        expand_limits(y=0)
    }
  }

  ggsave(file.path(OUT,paste0(file,"_FINAL.pdf")),p,width=7.5,height=5.5)
  ggsave(file.path(OUT,paste0(file,"_FINAL.png")),p,width=7.5,height=5.5,dpi=300)
  p
}

heat_metric <- function(metric, legend, title, file, dtu_zero=FALSE) {
  if (!dtu_zero) {
    p <- ggplot(d, aes(x=contrast,y=genotype,fill=.data[[metric]])) +
      geom_tile() +
      geom_text(aes(label=sprintf("%.1f",.data[[metric]])),size=3,na.rm=TRUE) +
      scale_fill_viridis_c(option="viridis",name=legend) +
      labs(title=title,x=NULL,y=NULL)
  } else {
    p <- ggplot(d, aes(x=contrast,y=genotype,fill=.data[[metric]])) +
      geom_tile() +
      geom_text(aes(label=DTU_plot_label),size=3) +
      scale_fill_viridis_c(option="viridis",name=legend,na.value="grey85") +
      labs(
        title=title,
        subtitle='"0 DTU" = no loci with DTU q < 0.01; percentage undefined',
        x=NULL,y=NULL
      )
  }

  p <- p +
    theme_bw(base_size=11) +
    theme(
      panel.grid=element_blank(),
      axis.text.x=element_text(angle=25,hjust=1),
      plot.title=element_text(face="bold")
    )

  ggsave(file.path(OUT,paste0(file,"_FINAL.pdf")),p,width=6.5,height=6.8)
  ggsave(file.path(OUT,paste0(file,"_FINAL.png")),p,width=6.5,height=6.8,dpi=300)
  p
}

p1 <- boxplot_metric(
  "median_cancellation",
  "Median cancellation fraction",
  "Transcript cancellation across genotypes",
  "Summary_median_cancellation"
)

p2 <- boxplot_metric(
  "pct_cancellation_gt_050",
  "% loci with cancellation > 0.5",
  "Strong transcript cancellation across genotypes",
  "Summary_pct_cancellation_gt050"
)

p3 <- boxplot_metric(
  "pct_DTU_sig_parent_DEG_nonsig",
  "% DTU q<0.01 loci with parent DEG q >= 0.01",
  "DTU evidence not captured by DEG",
  "Summary_DTU_not_DEG",
  annotate_zero_dtu=TRUE
)

p4 <- boxplot_metric(
  "pct_DET_sig_parent_DEG_nonsig",
  "% significant DET transcripts with parent DEG q >= 0.01",
  "DET evidence not captured by DEG",
  "Summary_DET_not_DEG"
)

h1 <- heat_metric(
  "median_cancellation",
  "Median\ncancellation",
  "Median transcript cancellation",
  "Heatmap_median_cancellation"
)

h2 <- heat_metric(
  "pct_cancellation_gt_050",
  "% > 0.5",
  "Loci with strong transcript cancellation",
  "Heatmap_pct_cancellation_gt050"
)

h3 <- heat_metric(
  "pct_DTU_sig_parent_DEG_nonsig",
  "% DTU-only",
  "DTU evidence without DEG significance",
  "Heatmap_DTU_not_DEG",
  dtu_zero=TRUE
)

h4 <- heat_metric(
  "pct_DET_sig_parent_DEG_nonsig",
  "% DET-only",
  "Significant DETs without parent DEG significance",
  "Heatmap_DET_not_DEG"
)

if (requireNamespace("patchwork",quietly=TRUE)) {
  b <- (p1+p2)/(p3+p4)
  h <- (h1+h2)/(h3+h4)

  ggsave(file.path(OUT,"Datasetwide_contrast_summary_4panel_FINAL.pdf"),b,width=13,height=10)
  ggsave(file.path(OUT,"Datasetwide_contrast_summary_4panel_FINAL.png"),b,width=13,height=10,dpi=300)
  ggsave(file.path(OUT,"Datasetwide_heatmaps_4panel_FINAL.pdf"),h,width=13,height=13)
  ggsave(file.path(OUT,"Datasetwide_heatmaps_4panel_FINAL.png"),h,width=13,height=13,dpi=300)
} else {
  warning("patchwork not installed: individual plots generated, combined 4-panel figures not generated.")
}

cat("\nDONE: plot-only regeneration complete.\n")
cat("No DEG, DET, or DTU analyses were rerun.\n")
cat("Undefined DTU percentages remain undefined and are labeled '0 DTU'.\n")