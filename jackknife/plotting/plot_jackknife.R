#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) {
  stop("Usage: make_jackknife_manuscript_outputs.R JACKKNIFE_OUTPUT_ROOT [MANUSCRIPT_OUTPUT_DIR]")
}

root <- normalizePath(args[1], mustWork = TRUE)
outdir <- if (length(args) == 2L) args[2] else file.path(root, "manuscript_outputs")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

input_path <- file.path(root, "datasetwide_fold_summary.tsv")
failed_path <- file.path(root, "datasetwide_failed_folds.tsv")
if (!file.exists(input_path)) stop("Missing fold summary: ", input_path)
if (!file.exists(failed_path)) stop("Missing failed-fold table: ", failed_path)

suppressPackageStartupMessages(library(ggplot2))

x <- read.delim(input_path, check.names = FALSE)
failed <- read.delim(failed_path, check.names = FALSE)

required <- c(
  "method", "genotype", "algorithm", "comparison", "omitted_library",
  "omitted_condition", "fold_status", "full_n_significant",
  "full_hits_retested", "full_hits_retained", "retention_fraction",
  "direction_concordance_fraction"
)
missing_columns <- setdiff(required, names(x))
if (length(missing_columns)) {
  stop("Fold summary lacks required columns: ", paste(missing_columns, collapse = ", "))
}

method_levels <- c("DEG", "DET", "DTU")
comparison_levels <- c("LDS_vs_BS", "Re_vs_BS", "Re_vs_LDS")
comparison_labels <- c(
  LDS_vs_BS = "LDS vs BS",
  Re_vs_BS = "Recovery vs BS",
  Re_vs_LDS = "Recovery vs LDS"
)

if (nrow(x) != 594L) stop("Expected 594 fold records; found ", nrow(x))
if (nrow(failed) != 0L) stop("Failed-fold table is not empty")
if (!all(x$fold_status == "ok")) stop("At least one fold_status is not 'ok'")
if (!setequal(unique(x$method), method_levels)) stop("Unexpected method values")
if (!setequal(unique(x$comparison), comparison_levels)) stop("Unexpected comparisons")
if (any(is.na(x$retention_fraction) & x$full_n_significant > 0L)) stop("Unexpected NA retention where full-data hits exist")
if (any(x$retention_fraction < 0 | x$retention_fraction > 1, na.rm = TRUE)) {
  stop("Retention fraction falls outside 0-1")
}

expected_counts <- with(x, table(method, comparison))
if (!all(expected_counts[method_levels, comparison_levels] == 66L)) {
  stop("Expected 66 folds for every method x comparison combination")
}

algorithm_number <- suppressWarnings(as.integer(sub("^alg", "", x$algorithm)))
if (anyNA(algorithm_number)) stop("Could not parse algorithm numbers")
genotype_order_table <- unique(data.frame(
  genotype = x$genotype,
  algorithm = x$algorithm,
  algorithm_number = algorithm_number
))
genotype_order_table <- genotype_order_table[order(genotype_order_table$algorithm_number), ]
if (nrow(genotype_order_table) != 11L || anyDuplicated(genotype_order_table$genotype)) {
  stop("Expected a unique genotype for each of 11 algorithms")
}

x$method <- factor(x$method, levels = method_levels)
x$comparison <- factor(x$comparison, levels = comparison_levels)
x$comparison_label <- factor(
  comparison_labels[as.character(x$comparison)],
  levels = unname(comparison_labels[comparison_levels])
)

safe_mean <- function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE)
safe_median <- function(z) if (all(is.na(z))) NA_real_ else median(z, na.rm = TRUE)
safe_quantile <- function(z, probability) {
  if (all(is.na(z))) NA_real_ else unname(quantile(z, probability, na.rm = TRUE))
}
safe_min <- function(z) if (all(is.na(z))) NA_real_ else min(z, na.rm = TRUE)
safe_max <- function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)

summary_groups <- split(
  x,
  interaction(x$method, x$comparison, drop = TRUE, lex.order = TRUE)
)

summary_numeric <- do.call(rbind, lapply(summary_groups, function(z) {
  denominator <- sum(z$full_hits_retested, na.rm = TRUE)
  data.frame(
    method = as.character(z$method[1]),
    comparison = as.character(z$comparison[1]),
    n_folds = sum(!is.na(z$retention_fraction)),
    mean_retention = safe_mean(z$retention_fraction),
    median_retention = safe_median(z$retention_fraction),
    retention_Q1 = safe_quantile(z$retention_fraction, 0.25),
    retention_Q3 = safe_quantile(z$retention_fraction, 0.75),
    weighted_retention = if (denominator > 0) {
      sum(z$full_hits_retained, na.rm = TRUE) / denominator
    } else {
      NA_real_
    },
    minimum_retention = safe_min(z$retention_fraction),
    maximum_retention = safe_max(z$retention_fraction),
    mean_direction_concordance = safe_mean(z$direction_concordance_fraction),
    zero_retention_folds = sum(z$retention_fraction == 0, na.rm = TRUE)
  )
}))
rownames(summary_numeric) <- NULL
summary_numeric$method <- factor(summary_numeric$method, levels = method_levels)
summary_numeric$comparison <- factor(summary_numeric$comparison, levels = comparison_levels)
summary_numeric <- summary_numeric[order(summary_numeric$comparison, summary_numeric$method), ]
summary_numeric$method <- as.character(summary_numeric$method)
summary_numeric$comparison <- as.character(summary_numeric$comparison)

percent1 <- function(z) ifelse(is.na(z), "NA", sprintf("%.1f%%", 100 * z))
summary_formatted <- data.frame(
  Method = summary_numeric$method,
  Comparison = unname(comparison_labels[summary_numeric$comparison]),
  Folds = summary_numeric$n_folds,
  `Mean retention` = percent1(summary_numeric$mean_retention),
  `Median retention [IQR]` = paste0(
    percent1(summary_numeric$median_retention), " [",
    percent1(summary_numeric$retention_Q1), "-",
    percent1(summary_numeric$retention_Q3), "]"
  ),
  `Weighted retention` = percent1(summary_numeric$weighted_retention),
  `Retention range` = paste0(
    percent1(summary_numeric$minimum_retention), "-",
    percent1(summary_numeric$maximum_retention)
  ),
  `Mean direction concordance` = percent1(summary_numeric$mean_direction_concordance),
  `Zero-retention folds` = summary_numeric$zero_retention_folds,
  check.names = FALSE
)

genotype_groups <- split(
  x,
  interaction(
    x$method, x$algorithm, x$genotype, x$comparison,
    drop = TRUE, lex.order = TRUE
  )
)

genotype_summary <- do.call(rbind, lapply(genotype_groups, function(z) {
  data.frame(
    method = as.character(z$method[1]),
    algorithm = z$algorithm[1],
    genotype = z$genotype[1],
    comparison = as.character(z$comparison[1]),
    n_folds = nrow(z),
    mean_retention = safe_mean(z$retention_fraction),
    median_retention = safe_median(z$retention_fraction),
    minimum_retention = safe_min(z$retention_fraction),
    maximum_retention = safe_max(z$retention_fraction),
    mean_direction_concordance = safe_mean(z$direction_concordance_fraction),
    zero_retention_folds = sum(z$retention_fraction == 0, na.rm = TRUE),
    any_zero_retention = any(z$retention_fraction == 0, na.rm = TRUE)
  )
}))
rownames(genotype_summary) <- NULL
if (!all(genotype_summary$n_folds == 6L)) {
  stop("Expected six library-omission folds per genotype x method x comparison")
}

zero_folds <- x[!is.na(x$retention_fraction) & x$retention_fraction == 0, required, drop = FALSE]
zero_folds <- zero_folds[order(
  match(as.character(zero_folds$method), method_levels),
  match(as.character(zero_folds$comparison), comparison_levels),
  suppressWarnings(as.integer(sub("^alg", "", zero_folds$algorithm))),
  zero_folds$omitted_library
), ]

write.table(
  summary_numeric,
  file.path(outdir, "Table_S_LOLO_retention_summary_numeric.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
write.csv(
  summary_numeric,
  file.path(outdir, "Table_S_LOLO_retention_summary_numeric.csv"),
  row.names = FALSE, na = "NA"
)
write.table(
  summary_formatted,
  file.path(outdir, "Table_S_LOLO_retention_summary_formatted.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
write.table(
  genotype_summary,
  file.path(outdir, "Table_S_LOLO_genotype_level_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
write.table(
  zero_folds,
  file.path(outdir, "Table_S_LOLO_zero_retention_folds.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

method_colors <- c(DEG = "#0072B2", DET = "#E69F00", DTU = "#009E73")

set.seed(20260903)
panel_a <- ggplot(x, aes(x = method, y = retention_fraction, color = method)) +
  geom_jitter(width = 0.16, height = 0, alpha = 0.28, size = 1.15) +
  geom_boxplot(
    aes(fill = method), width = 0.52, outlier.shape = NA,
    alpha = 0.72, linewidth = 0.45, color = "#202020"
  ) +
  stat_summary(
    fun = mean, geom = "point", shape = 23, size = 2.6,
    fill = "white", color = "black", stroke = 0.55
  ) +
  facet_grid(. ~ comparison_label) +
  scale_color_manual(values = method_colors, drop = FALSE) +
  scale_fill_manual(values = method_colors, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1), breaks = seq(0, 1, 0.2),
    labels = function(z) paste0(round(100 * z), "%"),
    expand = expansion(mult = c(0, 0.025))
  ) +
  labs(
    tag = "A",
    x = NULL,
    y = "Full-data discoveries retained",
    subtitle = "Each point represents one leave-one-library-out result; diamonds indicate means"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    legend.text = element_text(color = "black"),
    legend.position = "none",
    strip.background = element_rect(fill = "#ECECEC", color = "#B8B8B8"),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(face = "bold"),
    panel.spacing.x = grid::unit(0.8, "lines"),
    plot.subtitle = element_text(size = 9, color = "#444444"),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(7, 9, 6, 9)
  )

genotype_summary$method <- factor(genotype_summary$method, levels = method_levels)
genotype_summary$comparison_label <- factor(
  comparison_labels[genotype_summary$comparison],
  levels = unname(comparison_labels[comparison_levels])
)
genotype_lookup <- setNames(
  paste0(sub("(?i)^batkempf$", "Batkempf", genotype_order_table$genotype, perl = TRUE), " (", genotype_order_table$algorithm, ")"),
  genotype_order_table$genotype
)

bat_label <- grepl("^batkempf?$", names(genotype_lookup), ignore.case = TRUE)
if (!any(bat_label)) stop("Could not identify the Batkempf label")
genotype_lookup[bat_label] <- sub(
  "^[^(]+", "Batkempf ", genotype_lookup[bat_label]
)

genotype_summary$genotype_label <- factor(
  genotype_lookup[genotype_summary$genotype],
  levels = rev(unname(genotype_lookup[genotype_order_table$genotype]))
)
genotype_summary$cell_label <- paste0(
  sprintf("%.0f%%", 100 * genotype_summary$mean_retention),
  ifelse(genotype_summary$any_zero_retention, "  *", "")
)
genotype_summary$text_color <- ifelse(genotype_summary$mean_retention >= 0.53, "white", "black")

panel_b <- ggplot(
  genotype_summary,
  aes(x = method, y = genotype_label, fill = mean_retention)
) +
  geom_tile(color = "white", linewidth = 0.65) +
  geom_text(aes(label = cell_label), color = "black", size = 2.7) +
  facet_grid(. ~ comparison_label, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(
    colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    values = c(0, 0.25, 0.5, 0.75, 1),
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = function(z) paste0(round(100 * z), "%"),
    name = "Mean\nretention"
  ) +
  scale_color_identity() +
  labs(
    tag = "B",
    x = NULL,
    y = NULL,
    subtitle = "Genotype-level mean retention across evaluable omissions; * denotes at least one 0% fold"
  ) +
  theme_classic(base_size = 10.3, base_family = "sans") +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    legend.text = element_text(color = "black"),
    strip.background = element_rect(fill = "#ECECEC", color = "#B8B8B8"),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(size = 8.3),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.spacing.x = grid::unit(0.8, "lines"),
    legend.position = "right",
    legend.key.height = grid::unit(2.6, "lines"),
    plot.subtitle = element_text(size = 9, color = "#444444"),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(7, 9, 7, 9)
  )


direction_summary <- summary_numeric
direction_summary$method <- factor(
  direction_summary$method, levels = rev(method_levels)
)
direction_summary$comparison_label <- factor(
  comparison_labels[direction_summary$comparison],
  levels = unname(comparison_labels[comparison_levels])
)
direction_summary$cell_label <- sprintf(
  "%.1f%%", 100 * direction_summary$mean_direction_concordance
)
direction_summary$text_color <- ifelse(
  direction_summary$mean_direction_concordance >= 0.985, "white", "black"
)

panel_c <- ggplot(
  direction_summary,
  aes(x = comparison_label, y = method, fill = mean_direction_concordance)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = cell_label), color = "black", size = 3.2) +
  scale_fill_gradientn(
    colors = c("#F7FCF5", "#74C476", "#006D2C"),
    limits = c(0.95, 1),
    breaks = c(0.95, 0.975, 1),
    labels = function(z) paste0(sprintf("%.1f", 100 * z), "%"),
    name = "Mean direction\nconcordance"
  ) +
  scale_color_identity() +
  labs(
    tag = "C", x = NULL, y = NULL,
    subtitle = "Mean sign agreement among full-data discoveries that remained testable after omission"
  ) +
  theme_minimal(base_size = 10.3, base_family = "sans") +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    legend.text = element_text(color = "black"),
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    legend.position = "right",
    legend.key.height = grid::unit(1.5, "lines"),
    plot.subtitle = element_text(size = 9, color = "#444444"),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(7, 9, 7, 9)
  )

save_plot <- function(plot, stem, width, height) {
  ggsave(
    file.path(outdir, paste0(stem, ".pdf")), plot,
    width = width, height = height, units = "in", device = grDevices::cairo_pdf
  )
  ggsave(
    file.path(outdir, paste0(stem, ".png")), plot,
    width = width, height = height, units = "in", dpi = 600,
    bg = "white", device = "png"
  )
}

save_plot(panel_a, "Figure_LOLO_Panel_A_retention_distributions", 8.4, 3.8)
save_plot(panel_b, "Figure_LOLO_Panel_B_genotype_heatmap", 8.4, 6.1)
save_plot(panel_c, "Figure_LOLO_Panel_C_direction_concordance", 8.4, 2.0)

draw_combined <- function(path, type = c("pdf", "png")) {
  type <- match.arg(type)
  if (type == "pdf") {
    grDevices::cairo_pdf(path, width = 8.5, height = 11.8)
  } else {
    grDevices::png(
      path, width = 8.5, height = 11.8, units = "in",
      res = 600, bg = "white", type = "cairo-png"
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  layout <- grid::grid.layout(
    nrow = 3, ncol = 1,
    heights = grid::unit(c(0.32, 0.52, 0.16), "npc")
  )
  grid::pushViewport(grid::viewport(layout = layout))
  print(panel_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(panel_c, vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
  print(panel_b, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
}

draw_combined(
  file.path(outdir, "Figure_LOLO_combined.pdf"),
  "pdf"
)
draw_combined(
  file.path(outdir, "Figure_LOLO_combined.png"),
  "png"
)

caption <- paste0(
  "Figure X. Leave-one-library-out stability of differential gene expression (DEG), ",
  "differential transcript expression (DET), and differential transcript usage (DTU) discoveries. ",
  "(A) Retention fractions across library-omission analyses. Features were genes for DEG, ",
  "transcripts for DET, and individual isoforms for DTU. Retention was defined as the proportion ",
  "of full-data significant features that remained significant after omission of one relevant library. ",
  "Each method-by-comparison group contained 66 scheduled folds; 60 DTU folds were evaluable for ",
  "Recovery versus BS and Recovery versus LDS because one genotype in each comparison had no ",
  "significant full-data DTU isoforms. Points represent evaluable omissions, boxes show medians and ",
  "interquartile ranges, and white diamonds show means. (B) Mean retention across evaluable library ",
  "omissions for each genotype, method, and comparison. Gray cells are not estimable because no ",
  "full-data significant features were available. Asterisks identify combinations ",
  "containing at least one genuine zero-retention fold. (C) Mean directional concordance among ",
  "full-data discoveries that remained testable after library omission. Directional concordance was ",
  "defined as agreement in the sign of the estimated effect, regardless of whether the feature remained ",
  "statistically significant. All analyses used unpaired condition contrasts; DTU additionally enabled ",
  "automatic unwanted-effect detection (detectUnwantedEffects = TRUE)."
)
writeLines(caption, file.path(outdir, "Figure_LOLO_caption.txt"))

manifest <- data.frame(
  field = c(
    "version", "created_at", "source", "fold_records", "failed_folds",
    "retention_definition", "panel_A_unit", "panel_B_unit",
    "direction_concordance_presentation"
  ),
  value = c(
    "jackknife-manuscript-presentation-v3",
    format(Sys.time()),
    input_path,
    nrow(x),
    nrow(failed),
    "full-data significant features remaining significant after one relevant library is omitted",
    "one library-omission result",
    "mean across evaluable library omissions per genotype-method-comparison",
    "Panel C and summary table"
  )
)
write.table(
  manifest,
  file.path(outdir, "presentation_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("\n===== MANUSCRIPT RETENTION SUMMARY =====\n")
print(summary_formatted, row.names = FALSE)
cat("\nZero-retention folds: ", nrow(zero_folds), "\n", sep = "")
cat("Created manuscript outputs in: ", outdir, "\n", sep = "")
