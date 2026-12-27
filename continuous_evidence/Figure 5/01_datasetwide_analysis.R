rm(list = ls())

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(rtracklayer)
  library(IsoformSwitchAnalyzeR)
})

# Bioconductor packages export S4 generics named select()/rename() that can
# mask dplyr. Pin the data-manipulation verbs explicitly.
select <- dplyr::select
rename <- dplyr::rename
filter <- dplyr::filter
mutate <- dplyr::mutate
summarise <- dplyr::summarise
group_by <- dplyr::group_by
ungroup <- dplyr::ungroup
inner_join <- dplyr::inner_join
distinct <- dplyr::distinct
pull <- dplyr::pull
slice_max <- dplyr::slice_max
n_distinct <- dplyr::n_distinct

# Dataset-wide validation: 11 genotypes x 3 contrasts.
# DEG/DET reproduce Sandaru's DESeq2 settings; DTU reproduces her
# IsoformSwitchAnalyzeR/DEXSeq settings but retains all tested loci.

ROOT <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) stop("Set PROJECT_ROOT to the input project directory.")
ROOT <- normalizePath(ROOT, mustWork = TRUE)
OUT <- Sys.getenv("FIGURE5_OUTPUT_DIR", unset = file.path(ROOT, "analysis_outputs", "figure5"))
PER <- file.path(OUT, "per_comparison")
dir.create(PER, recursive = TRUE, showWarnings = FALSE)

GENE_FILE <- file.path(ROOT, "DESeq2_analysis", "gene_count_matrix.csv")
TX_FILE <- file.path(ROOT, "Transcript_assembly_for_each_sample", "ballgown", "transcript_count_matrix.csv")
BALLGOWN <- file.path(ROOT, "Transcript_assembly_for_each_sample", "ballgown")
GTF_FILE <- file.path(ROOT, "comparing_ref_and_experiment_gtfs_gffread", "inputs", "merged.gtf")

# Exact sample sets from the master metadata.
geno_sets <- list(
  ValSten=c("11run4","35run4","45run4"),
  `GA-06G`=c("12run4","26run2","26run3"),
  BatSten=c("13run4","20run4","8run4"),
  BatKemp=c("14run4","15run4","55run3"),
  IpaVillo=c("16run4","37run4","85run4"),
  Tiff=c("25run3","46run3","75run3"),
  MagKuhl=c("28run4","32run3","82run3"),
  IpaCor=c("30run4","34run4","5run4"),
  GregSten=c("31run4","47run4","6run4"),
  MagSten=c("32run4","49run4","66run4"),
  `GA-12Y`=c("43run4","4run3","54run3")
)

strip_cond <- function(x) {
  x <- gsub("BS", "", x, fixed=TRUE)
  x <- gsub("LDS", "", x, fixed=TRUE)
  gsub("Re", "", x, fixed=TRUE)
}

infer_genotype <- function(ids) {
  b <- sort(unique(strip_cond(ids)))
  h <- names(geno_sets)[vapply(geno_sets, function(z) setequal(sort(z), b), logical(1))]
  if (length(h) != 1) stop("Could not infer genotype from: ", paste(ids, collapse=", "))
  h
}

read_meta_candidate <- function(f) {
  z <- try(read.table(f, header=TRUE, row.names=1, stringsAsFactors=FALSE, check.names=FALSE), silent=TRUE)
  if (inherits(z, "try-error") || !"condition" %in% colnames(z) || nrow(z) != 9) return(NULL)
  if (!all(c("BS","LDS","Re") %in% unique(as.character(z$condition)))) return(NULL)
  z
}

find_meta <- function(algdir) {
  cand <- unique(c(
    file.path(algdir,"lfc1","meta.txt"),
    list.files(algdir, pattern="meta.*\\.txt$", recursive=TRUE, full.names=TRUE, ignore.case=TRUE)
  ))
  for (f in cand[file.exists(cand)]) {
    z <- read_meta_candidate(f)
    if (!is.null(z)) return(list(file=f, data=z))
  }
  stop("No valid 9-sample metadata in ", algdir)
}

clean_counts <- function(df) {
  z <- as.data.frame(lapply(df, function(v) suppressWarnings(as.numeric(v))), check.names=FALSE)
  rownames(z) <- rownames(df)
  z[is.na(z)] <- 0
  z <- as.matrix(z); storage.mode(z) <- "numeric"
  if (any(!is.finite(z)) || any(z < 0)) stop("Invalid count values")
  round(z)
}

fit_three <- function(mat, meta) {
  mat <- mat[rowSums(mat) >= 10, , drop=FALSE]
  meta <- meta[colnames(mat), , drop=FALSE]
  meta$condition <- factor(meta$condition, levels=c("BS","LDS","Re"))
  dds <- DESeqDataSetFromMatrix(mat, meta, ~condition)
  dds <- DESeq(dds)
  o <- list()
  o$LDS_vs_BS <- list(raw=results(dds, contrast=c("condition","LDS","BS")),
                      shr=lfcShrink(dds, coef="condition_LDS_vs_BS", type="apeglm"))
  o$Re_vs_BS <- list(raw=results(dds, contrast=c("condition","Re","BS")),
                     shr=lfcShrink(dds, coef="condition_Re_vs_BS", type="apeglm"))
  d2 <- dds; d2$condition <- relevel(d2$condition, ref="LDS"); d2 <- DESeq(d2)
  o$Re_vs_LDS <- list(raw=results(d2, contrast=c("condition","Re","LDS")),
                      shr=lfcShrink(d2, coef="condition_Re_vs_LDS", type="apeglm"))
  list(results=o, normalized=counts(dds, normalized=TRUE))
}

res_df <- function(x) {
  r <- as.data.frame(x$raw); s <- as.data.frame(x$shr)
  data.frame(feature_id=rownames(r), baseMean=r$baseMean, log2FoldChange=s$log2FoldChange,
             lfcSE=s$lfcSE, pvalue=r$pvalue, padj=r$padj, stringsAsFactors=FALSE)
}

contrasts <- list(LDS_vs_BS=c("BS","LDS"), Re_vs_LDS=c("LDS","Re"), Re_vs_BS=c("BS","Re"))

cat("Loading global matrices...\n")
gene_all <- read.csv(GENE_FILE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
tx_all <- read.csv(TX_FILE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)

cat("Importing merged GTF...\n")
gtf <- import(GTF_FILE); gt <- gtf[gtf$type == "transcript"]
tx_map <- data.frame(transcript_id=mcols(gt)$transcript_id,
                     canonical_gene_id=mcols(gt)$gene_id,
                     stringsAsFactors=FALSE) %>%
  filter(!is.na(transcript_id), !is.na(canonical_gene_id)) %>%
  distinct(transcript_id, .keep_all=TRUE)
gtf_ids <- unique(tx_map$transcript_id)

# Exact StringTie quantification-file lookup.
# importIsoformExpression(parentDir=..., pattern=...) applies the pattern as a
# regex to the FULL path. Short sample IDs such as "5BSrun4" can therefore
# accidentally match "35BSrun4", etc. To prevent this, discover every
# t_data.ctab once and pass the exact six files via sampleVector.
all_stringtie_files <- list.files(
  BALLGOWN,
  pattern = "^t_data\\.ctab$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = FALSE
)

if (length(all_stringtie_files) == 0) {
  stop("No StringTie t_data.ctab files found under: ", BALLGOWN)
}

stringtie_sample_dirs <- basename(dirname(all_stringtie_files))

get_exact_stringtie_files <- function(requested_samples) {
  idx <- match(
    tolower(requested_samples),
    tolower(stringtie_sample_dirs)
  )

  if (anyNA(idx)) {
    stop(
      "Could not find exact StringTie t_data.ctab file(s) for: ",
      paste(requested_samples[is.na(idx)], collapse = ", ")
    )
  }

  for (s in requested_samples) {
    hits <- which(tolower(stringtie_sample_dirs) == tolower(s))
    if (length(hits) != 1L) {
      stop(
        "Expected exactly one t_data.ctab for sample ", s,
        ", found ", length(hits), "."
      )
    }
  }

  files <- all_stringtie_files[idx]
  names(files) <- requested_samples
  files
}

# Robust historical sample-name matching.
# Several global-matrix headers differ from metadata only by capitalization
# (for example 30LDSRun4 vs 30LDSrun4, and 47BSRun4 vs 47BSrun4).
# We match case-insensitively, then rename selected columns back to the
# metadata spelling so downstream DESeq2 objects stay internally consistent.
select_samples_case_insensitive <- function(df, requested, label="matrix") {
  actual <- colnames(df)
  idx <- match(tolower(requested), tolower(actual))

  if (anyNA(idx)) {
    stop(
      "Missing ", label, " columns after case-insensitive matching: ",
      paste(requested[is.na(idx)], collapse=", ")
    )
  }

  # Protect against pathological duplicate names that differ only by case.
  matched_lower <- tolower(actual[idx])
  if (anyDuplicated(matched_lower)) {
    stop(
      "Ambiguous case-insensitive matching in ", label, " for: ",
      paste(requested, collapse=", ")
    )
  }

  out <- df[, idx, drop=FALSE]
  colnames(out) <- requested
  out
}

# ---------- checkpoint / resume ----------
# A comparison is considered complete only when summary_metrics.csv exists
# and contains exactly one valid row. Existing completed comparisons are loaded
# into the master summary instead of rerunning IsoformSwitchAnalyzeR/DEXSeq.
FORCE_RECOMPUTE <- FALSE

CURRENT_ANALYSIS_VERSION <- "v6_exact_sampleVector"
REQUIRE_CURRENT_VERSION_FOR <- c("alg6", "alg8", "alg9")

read_checkpoint <- function(path, alg, genotype, contrast) {
  if (FORCE_RECOMPUTE || !file.exists(path)) return(NULL)

  z <- try(read.csv(path, stringsAsFactors=FALSE, check.names=FALSE), silent=TRUE)
  if (inherits(z, "try-error") || nrow(z) != 1) return(NULL)

  needed <- c(
    "alg", "genotype", "contrast",
    "median_cancellation",
    "pct_DTU_sig_parent_DEG_nonsig",
    "pct_DET_sig_parent_DEG_nonsig"
  )
  if (!all(needed %in% colnames(z))) return(NULL)

  if (alg %in% REQUIRE_CURRENT_VERSION_FOR) {
    if (!"analysis_version" %in% colnames(z)) return(NULL)
    if (!identical(
      as.character(z$analysis_version[1]),
      CURRENT_ANALYSIS_VERSION
    )) return(NULL)
  }

  if (!identical(as.character(z$alg[1]), alg) ||
      !identical(as.character(z$genotype[1]), genotype) ||
      !identical(as.character(z$contrast[1]), contrast)) {
    return(NULL)
  }

  z
}

save_partial_master <- function(lst) {
  if (length(lst) == 0) return(invisible(NULL))
  tmp <- dplyr::bind_rows(lst)
  write.csv(
    tmp,
    file.path(OUT, "datasetwide_33comparison_summary_PARTIAL.csv"),
    row.names=FALSE
  )
  invisible(NULL)
}

metrics_list <- list(); kk <- 1L

for (a in 1:11) {
  alg <- paste0("alg", a); algdir <- file.path(ROOT,"DESeq2_analysis",alg)
  mo <- find_meta(algdir); meta <- mo$data; ids <- rownames(meta); genotype <- infer_genotype(ids)
  cat("\n==================== ", alg, " / ", genotype, " ====================\n", sep="")

  checkpoint_dirs <- file.path(
    PER,
    paste0(alg, "_", genotype, "_", names(contrasts))
  )
  checkpoint_files <- file.path(checkpoint_dirs, "summary_metrics.csv")

  checkpoint_rows <- lapply(
    seq_along(checkpoint_files),
    function(i) read_checkpoint(
      checkpoint_files[i], alg, genotype, names(contrasts)[i]
    )
  )

  if (all(vapply(checkpoint_rows, function(z) !is.null(z), logical(1)))) {
    cat("All 3 contrasts already complete for ", genotype,
        "; loading checkpoints and skipping DESeq2/DTU reruns.\n", sep="")
    for (z in checkpoint_rows) {
      metrics_list[[kk]] <- z
      kk <- kk + 1L
    }
    save_partial_master(metrics_list)
    next
  }

  gene_selected <- select_samples_case_insensitive(
    gene_all, ids, label="gene-count matrix"
  )
  tx_selected <- select_samples_case_insensitive(
    tx_all, ids, label="transcript-count matrix"
  )

  gene9 <- clean_counts(gene_selected)
  tx9 <- clean_counts(tx_selected)
  gf <- fit_three(gene9, meta)
  tf <- fit_three(tx9, meta)

  for (cn in names(contrasts)) {
    pair <- contrasts[[cn]]; c1 <- pair[1]; c2 <- pair[2]
    cat("\n-- ", genotype, " / ", cn, " --\n", sep="")
    od <- file.path(PER, paste0(alg,"_",genotype,"_",cn))
    dir.create(od, recursive=TRUE, showWarnings=FALSE)

    checkpoint_file <- file.path(od, "summary_metrics.csv")
    checkpoint_row <- read_checkpoint(
      checkpoint_file, alg, genotype, cn
    )

    if (!is.null(checkpoint_row)) {
      cat("Checkpoint found; loading completed comparison and skipping rerun.\n")
      metrics_list[[kk]] <- checkpoint_row
      kk <- kk + 1L
      save_partial_master(metrics_list)
      next
    }

    # DEG
    deg <- res_df(gf$results[[cn]]) %>%
      mutate(canonical_gene_id=sub("\\|.*$","",feature_id), abs_gene_LFC=abs(log2FoldChange),
             DEG_sig=!is.na(padj)&!is.na(pvalue)&padj<0.01&pvalue<0.05&abs_gene_LFC>1)
    deg_can <- deg %>% group_by(canonical_gene_id) %>% slice_max(baseMean,n=1,with_ties=FALSE) %>% ungroup()

    # DET
    det <- res_df(tf$results[[cn]]) %>% dplyr::rename(transcript_id=feature_id) %>%
      mutate(abs_transcript_LFC=abs(log2FoldChange),
             DET_sig=!is.na(padj)&!is.na(pvalue)&padj<0.01&pvalue<0.05&abs_transcript_LFC>1) %>%
      inner_join(tx_map,by="transcript_id") %>%
      inner_join(deg_can %>% dplyr::select(canonical_gene_id,parent_DEG_padj=padj,parent_DEG_sig=DEG_sig),by="canonical_gene_id")

    # Cancellation from the same normalized transcript counts.
    s1 <- rownames(meta)[meta$condition==c1]; s2 <- rownames(meta)[meta$condition==c2]
    nt <- tf$normalized
    tc <- data.frame(transcript_id=rownames(nt),
                     m1=rowMeans(nt[,s1,drop=FALSE]), m2=rowMeans(nt[,s2,drop=FALSE])) %>%
      mutate(delta=m2-m1) %>% inner_join(tx_map,by="transcript_id")
    cancel_all <- tc %>% group_by(canonical_gene_id) %>%
      summarise(n_transcripts=n(), visible=abs(sum(delta)), movement=sum(abs(delta)), .groups="drop") %>%
      filter(n_transcripts>=2,movement>0) %>% mutate(cancellation=pmin(pmax(1-visible/movement,0),1))

    # DTU full continuous rerun.
    ps <- rownames(meta)[meta$condition %in% c(c1,c2)]
    pm <- data.frame(sampleID=ps, condition=as.character(meta[ps,"condition"]), stringsAsFactors=FALSE)
    exact_quant_files <- get_exact_stringtie_files(ps)
    cat(
      "Using exactly ", length(exact_quant_files),
      " StringTie quantification files:\n",
      paste(
        "  ", names(exact_quant_files), " -> ",
        exact_quant_files,
        collapse = "\n"
      ),
      "\n",
      sep = ""
    )

    if (length(exact_quant_files) != 6L) {
      stop(
        "Expected exactly 6 quantification files for ",
        genotype, " / ", cn, ", found ",
        length(exact_quant_files)
      )
    }

    iso <- importIsoformExpression(
      sampleVector = exact_quant_files,
      readLength = 75
    )
    iso$counts$isoform_id <- gsub("^rna\\.","rna-",iso$counts$isoform_id)
    iso$abundance$isoform_id <- gsub("^rna\\.","rna-",iso$abundance$isoform_id)
    iso$counts$isoform_id <- gsub("^gene\\.","gene-",iso$counts$isoform_id)
    iso$abundance$isoform_id <- gsub("^gene\\.","gene-",iso$abundance$isoform_id)
    common <- intersect(iso$counts$isoform_id,gtf_ids)
    sw <- importRdata(isoformCountMatrix=iso$counts[iso$counts$isoform_id %in% common,],
                      isoformRepExpression=iso$abundance[iso$abundance$isoform_id %in% common,],
                      designMatrix=pm, isoformExonAnnoation=GTF_FILE,
                      fixStringTieAnnotationProblem=TRUE)
    sw <- preFilter(sw,geneExpressionCutoff=1,isoformExpressionCutoff=0,removeSingleIsoformGenes=TRUE)
    sw <- isoformSwitchTestDEXSeq(sw,alpha=0.01,dIFcutoff=0.1,reduceToSwitchingGenes=FALSE)
    if (!"isoform_id" %in% colnames(sw$isoformFeatures)) {
      stop("DTU isoformFeatures does not contain an isoform_id column.")
    }
    if (!"transcript_id" %in% colnames(tx_map)) {
      stop("GTF transcript map does not contain a transcript_id column.")
    }

    dtu <- sw$isoformFeatures %>%
      inner_join(tx_map, by = c("isoform_id" = "transcript_id"))

    # One-to-one ISA-gene -> MSTRG population for A/C-style summaries.
    mc <- dtu %>% distinct(gene_id,canonical_gene_id) %>% group_by(canonical_gene_id) %>%
      summarise(n_ISA=n_distinct(gene_id),.groups="drop")
    one <- mc %>% filter(n_ISA==1) %>% pull(canonical_gene_id)
    usage <- dtu %>% filter(canonical_gene_id %in% one) %>% group_by(gene_id,canonical_gene_id) %>%
      summarise(usage_shift=0.5*sum(abs(IF2-IF1),na.rm=TRUE),
                DTU_gene_q={z<-unique(gene_switch_q_value[!is.na(gene_switch_q_value)]); if(length(z)) min(z) else NA_real_},
                .groups="drop")
    cross <- usage %>% inner_join(deg_can %>% dplyr::select(canonical_gene_id,gene_LFC=log2FoldChange,gene_padj=padj),by="canonical_gene_id")

    # Match Panel B to DTU-eligible MSTRG population.
    dp <- unique(dtu$canonical_gene_id[!is.na(dtu$canonical_gene_id)])
    cancel <- cancel_all %>% filter(canonical_gene_id %in% dp)

    n_dtu_sig <- sum(!is.na(cross$DTU_gene_q)&cross$DTU_gene_q<0.01)
    dtu_not_deg <- cross %>% filter(!is.na(DTU_gene_q),DTU_gene_q<0.01,!is.na(gene_padj),gene_padj>=0.01)
    n_det_sig <- sum(det$DET_sig,na.rm=TRUE)
    det_not_deg <- det %>% filter(DET_sig,!is.na(parent_DEG_padj),parent_DEG_padj>=0.01)
    usage_lowgene <- cross %>% filter(usage_shift>0.10,abs(gene_LFC)<1)

    m <- data.frame(
      analysis_version=CURRENT_ANALYSIS_VERSION,
      alg=alg, genotype=genotype, contrast=cn,
      n_DEG_tested=nrow(deg), n_DEG_sig=sum(deg$DEG_sig,na.rm=TRUE),
      n_DET_tested_mapped=nrow(det), n_DET_sig=n_det_sig,
      n_DET_sig_parent_DEG_nonsig=nrow(det_not_deg),
      pct_DET_sig_parent_DEG_nonsig=ifelse(n_det_sig>0,100*nrow(det_not_deg)/n_det_sig,NA),
      n_DET_sig_parent_loci_nonsig=n_distinct(det_not_deg$canonical_gene_id),
      n_DTU_isoforms=nrow(dtu), n_DTU_ISA_genes=n_distinct(dtu$gene_id), n_DTU_MSTRG_loci=n_distinct(dtu$canonical_gene_id),
      n_DTU_one_to_one_loci=length(one), n_DTU_ambiguous_MSTRG=sum(mc$n_ISA>1),
      n_DTU_q_lt_001=n_dtu_sig,
      n_DTU_sig_parent_DEG_nonsig=nrow(dtu_not_deg),
      pct_DTU_sig_parent_DEG_nonsig=ifelse(n_dtu_sig>0,100*nrow(dtu_not_deg)/n_dtu_sig,NA),
      n_usage_gt010_geneLFC_lt1=nrow(usage_lowgene),
      pct_usage_gt010_geneLFC_lt1=ifelse(nrow(cross)>0,100*nrow(usage_lowgene)/nrow(cross),NA),
      n_cancellation_loci=nrow(cancel),
      median_cancellation=median(cancel$cancellation,na.rm=TRUE),
      pct_cancellation_gt_050=100*mean(cancel$cancellation>0.5,na.rm=TRUE),
      pct_cancellation_gt_090=100*mean(cancel$cancellation>0.9,na.rm=TRUE)
    )

    # Write the per-comparison checkpoint atomically: first a temporary file,
    # then rename it only after the write succeeds.
    checkpoint_tmp <- file.path(od, "summary_metrics.csv.tmp")
    checkpoint_final <- file.path(od, "summary_metrics.csv")
    write.csv(m, checkpoint_tmp, row.names=FALSE)
    if (file.exists(checkpoint_final)) file.remove(checkpoint_final)
    if (!file.rename(checkpoint_tmp, checkpoint_final)) {
      stop("Could not finalize checkpoint: ", checkpoint_final)
    }

    metrics_list[[kk]] <- m
    kk <- kk + 1L
    save_partial_master(metrics_list)

    print(m[,c("genotype","contrast","median_cancellation",
              "pct_DTU_sig_parent_DEG_nonsig",
              "pct_DET_sig_parent_DEG_nonsig")])

    rm(iso,sw,dtu); gc()
  }
  rm(gene9,tx9,gf,tf); gc()
}

master <- bind_rows(metrics_list)

# Verify that the resumed/new run assembled exactly one row for each
# of the 11 x 3 genotype-contrast combinations before making final figures.
key <- paste(master$alg, master$genotype, master$contrast, sep="|")
if (nrow(master) != 33L || anyDuplicated(key)) {
  stop(
    "Final checkpoint assembly is incomplete or duplicated: expected 33 unique ",
    "genotype-contrast rows, found ", nrow(master),
    " rows and ", length(unique(key)), " unique keys. ",
    "See datasetwide_33comparison_summary_PARTIAL.csv."
  )
}

master$contrast <- factor(master$contrast,levels=c("LDS_vs_BS","Re_vs_LDS","Re_vs_BS"))
master$genotype <- factor(master$genotype,levels=names(geno_sets))
write.csv(
  master,
  file.path(OUT,"datasetwide_33comparison_summary.csv"),
  row.names=FALSE
)

writeLines(
  c(
    paste0("Current analysis version: ", CURRENT_ANALYSIS_VERSION),
    "Exact sampleVector DTU import is required for alg6, alg8, and alg9.",
    "Existing checkpoints for other algorithms were retained because their prior runs imported exactly 6 quantification files.",
    "All newly computed comparisons use exact StringTie t_data.ctab paths rather than regex pattern matching."
  ),
  file.path(OUT, "datasetwide_analysis_provenance.txt")
)

partial_file <- file.path(OUT, "datasetwide_33comparison_summary_PARTIAL.csv")
if (file.exists(partial_file)) file.remove(partial_file)

# Summary plots: 3 contrasts, each containing all 11 genotypes.
base_theme <- theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=25,hjust=1),plot.title=element_text(face="bold"))
boxplot_metric <- function(metric,ylab,title,file) {
  p <- ggplot(master,aes(x=contrast,y=.data[[metric]]))+
    geom_boxplot(outlier.shape=NA,width=.55,alpha=.25)+
    geom_point(
      position=position_jitter(width=.10,height=0),
      size=2.2,
      alpha=.85
    )+
    labs(
      title=title,
      subtitle="Each point represents one genotype (n = 11 per contrast)",
      x=NULL,
      y=ylab
    )+
    base_theme
  ggsave(file.path(OUT,paste0(file,".pdf")),p,width=7.5,height=5.5)
  ggsave(file.path(OUT,paste0(file,".png")),p,width=7.5,height=5.5,dpi=300); p
}
heat_metric <- function(metric,legend,title,file) {
  p <- ggplot(master,aes(x=contrast,y=genotype,fill=.data[[metric]]))+
    geom_tile()+geom_text(aes(label=sprintf("%.1f",.data[[metric]])),size=3)+
    scale_fill_viridis_c(option="viridis",name=legend)+labs(title=title,x=NULL,y=NULL)+
    theme_bw(base_size=11)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=25,hjust=1),plot.title=element_text(face="bold"))
  ggsave(file.path(OUT,paste0(file,".pdf")),p,width=6.5,height=6.8)
  ggsave(file.path(OUT,paste0(file,".png")),p,width=6.5,height=6.8,dpi=300); p
}

p1 <- boxplot_metric("median_cancellation","Median cancellation fraction","Transcript cancellation across genotypes","Summary_median_cancellation")
p2 <- boxplot_metric("pct_cancellation_gt_050","% loci with cancellation > 0.5","Strong transcript cancellation across genotypes","Summary_pct_cancellation_gt050")
p3 <- boxplot_metric("pct_DTU_sig_parent_DEG_nonsig","% DTU-significant loci with parent DEG q >= 0.01","DTU evidence not captured by DEG","Summary_DTU_not_DEG")
p4 <- boxplot_metric("pct_DET_sig_parent_DEG_nonsig","% significant DET transcripts with parent DEG q >= 0.01","DET evidence not captured by DEG","Summary_DET_not_DEG")

h1 <- heat_metric("median_cancellation","Median\ncancellation","Median transcript cancellation","Heatmap_median_cancellation")
h2 <- heat_metric("pct_cancellation_gt_050","% > 0.5","Loci with strong transcript cancellation","Heatmap_pct_cancellation_gt050")
h3 <- heat_metric("pct_DTU_sig_parent_DEG_nonsig","% DTU-only","DTU-significant loci without DEG significance","Heatmap_DTU_not_DEG")
h4 <- heat_metric("pct_DET_sig_parent_DEG_nonsig","% DET-only","Significant DETs without parent DEG significance","Heatmap_DET_not_DEG")

if (requireNamespace("patchwork",quietly=TRUE)) {
  b <- (p1+p2)/(p3+p4); h <- (h1+h2)/(h3+h4)
  ggsave(file.path(OUT,"Datasetwide_contrast_summary_4panel.pdf"),b,width=13,height=10)
  ggsave(file.path(OUT,"Datasetwide_contrast_summary_4panel.png"),b,width=13,height=10,dpi=300)
  ggsave(file.path(OUT,"Datasetwide_heatmaps_4panel.pdf"),h,width=13,height=13)
  ggsave(file.path(OUT,"Datasetwide_heatmaps_4panel.png"),h,width=13,height=13,dpi=300)
}

cat("\nDONE. Master summary: ",file.path(OUT,"datasetwide_33comparison_summary.csv"),"\n",sep="")
