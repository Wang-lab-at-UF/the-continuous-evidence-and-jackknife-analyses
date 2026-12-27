options(stringsAsFactors = FALSE, warn = 1)
set.seed(12345)

canonical_sample <- function(x) tolower(trimws(as.character(x)))

read_sample_metadata <- function(path) {
  x <- read.delim(path, check.names = FALSE)
  stopifnot(all(c("sample", "condition", "genotype") %in% names(x)))
  if (nrow(x) != 99L || anyDuplicated(canonical_sample(x$sample)))
    stop("Expected 99 uniquely named libraries in sample metadata")
  if (!setequal(unique(x$condition), c("BS", "LDS", "Re")))
    stop("Metadata conditions must be BS, LDS, and Re")
  x$key <- canonical_sample(x$sample)
  x
}

discover_count_matrix <- function(project_dir, alg, method) {
  root <- file.path(project_dir, "DESeq2_analysis", alg)
  files <- list.files(root, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("jackknife|continuous_|normcount", files, ignore.case = TRUE)]
  base <- basename(files)
  if (method == "DEG") {
    keep <- grepl("(^|_)gene_count_matrix\\.csv$", base, ignore.case = TRUE)
    files <- files[keep & !grepl("/(DET|DTE|DTU)/", files)]
  } else {
    keep <- grepl("transcript_(count_matrix|counts)\\.csv$", base, ignore.case = TRUE)
    files <- files[keep]
  }
  # Raw count matrices are duplicated under lfc1/lfc2.
  # Prefer lfc1 because it was used in the validated pilot.
  preferred <- files[grepl("/lfc1/", files, fixed = TRUE)]
  if (length(preferred) == 1L) files <- preferred
  if (length(files) != 1L)
    stop("Expected exactly one ", method, " count matrix for ", alg,
         "; found ", length(files), ": ", paste(files, collapse = ", "))
  normalizePath(files, mustWork = TRUE)
}

metadata_for_counts <- function(counts, metadata, alg) {
  idx <- match(canonical_sample(colnames(counts)), metadata$key)
  if (anyNA(idx)) stop("Unrecognized count columns for ", alg, ": ",
                       paste(colnames(counts)[is.na(idx)], collapse = ", "))
  x <- metadata[idx, c("sample", "condition", "genotype")]
  rownames(x) <- colnames(counts)
  if (nrow(x) != 9L || length(unique(x$genotype)) != 1L ||
      any(table(x$condition) != 3L))
    stop(alg, " must resolve to one genotype with 3 libraries per condition")
  x$condition <- factor(x$condition, levels = c("BS", "LDS", "Re"))
  x
}

fix_isoform_ids <- function(x) {
  x <- gsub("^rna\\.", "rna-", x)
  gsub("^gene\\.", "gene-", x)
}

validate_transcript_na <- function(x, ballgown_dir) {
  cells <- which(is.na(x), arr.ind = TRUE)
  if (!nrow(cells)) return(data.frame(sample = character(), n_NA = integer(),
                                      action = character(), source_validated = logical()))
  audit <- list()
  for (sample in unique(colnames(x)[cells[, "col"]])) {
    rows <- cells[cells[, "col"] == match(sample, colnames(x)), "row"]
    sample_dirs <- list.dirs(ballgown_dir, recursive = FALSE, full.names = TRUE)
    hit <- sample_dirs[canonical_sample(basename(sample_dirs)) == canonical_sample(sample)]
    if (length(hit) != 1L) stop("Cannot uniquely locate Ballgown directory for ", sample)
    source <- file.path(hit, "t_data.ctab")
    if (!file.exists(source)) stop("Missing source file: ", source)
    td <- read.delim(source, check.names = FALSE)
    id_name <- c("t_name", "transcript_id", "t_id")[c("t_name", "transcript_id", "t_id") %in% names(td)][1]
    cov_name <- c("cov", "coverage")[c("cov", "coverage") %in% names(td)][1]
    fpkm_name <- c("FPKM", "fpkm")[c("FPKM", "fpkm") %in% names(td)][1]
    if (anyNA(c(id_name, cov_name, fpkm_name))) stop("Required ID/cov/FPKM columns missing in ", source)
    source_ids <- fix_isoform_ids(as.character(td[[id_name]]))
    target_ids <- fix_isoform_ids(rownames(x)[rows])
    m <- match(target_ids, source_ids)
    valid <- !is.na(m) & !is.na(td[[cov_name]][m]) & !is.na(td[[fpkm_name]][m]) &
      td[[cov_name]][m] == 0 & td[[fpkm_name]][m] == 0
    if (!all(valid)) stop("Transcript NAs for ", sample,
                          " were not all confirmed as coverage=0 and FPKM=0")
    audit[[sample]] <- data.frame(sample = sample, n_NA = length(rows),
                                  action = "replace_NA_with_zero",
                                  source_validated = TRUE)
  }
  do.call(rbind, audit)
}

read_count_matrix <- function(path, method, ballgown_dir = NULL) {
  x <- read.csv(path, header = TRUE, row.names = 1, check.names = FALSE)
  x <- as.matrix(x); storage.mode(x) <- "numeric"
  affected <- rownames(x)[rowSums(is.na(x)) > 0]
  if (method == "DEG" && length(affected)) {
    if (!all(affected == "<class 'str'>"))
      stop("Biological-looking DEG rows contain NA: ", paste(head(affected), collapse = ", "))
    audit <- data.frame(sample = NA_character_, n_NA = sum(is.na(x)),
                        action = "drop_parser_artifact_row", source_validated = TRUE)
    x <- x[!rownames(x) %in% affected, , drop = FALSE]
  } else if (method == "DET" && length(affected)) {
    if (is.null(ballgown_dir)) stop("Ballgown directory is required to validate DET NAs")
    audit <- validate_transcript_na(x, ballgown_dir)
    x[is.na(x)] <- 0
  } else {
    audit <- data.frame(sample = NA_character_, n_NA = 0L, action = "none",
                        source_validated = TRUE)
  }
  if (anyNA(x) || any(x < 0)) stop("Invalid values remain in count matrix")
  if (any(abs(x - round(x)) > 1e-6)) warning("Non-integer counts rounded: ", path)
  list(counts = round(x), audit = audit)
}

is_significant <- function(x, method) {
  cutoff <- if (method == "DTU") 0.1 else 1
  !is.na(x$effect) & !is.na(x$pvalue) & !is.na(x$padj) &
    abs(x$effect) > cutoff & x$pvalue < 0.05 & x$padj < 0.01
}

write_tsv <- function(x, path, gzip = FALSE) {
  tmp <- paste0(path, ".tmp")
  con <- if (gzip) gzfile(tmp, "wt") else file(tmp, "wt")
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  close(con)
  if (!file.rename(tmp, path)) stop("Could not atomically install output: ", path)
}

make_evidence <- function(full, fold, method, genotype, alg, comparison,
                          omitted, omitted_condition, error_message = NA_character_) {
  full_sig <- full[is_significant(full, method), , drop = FALSE]
  ok <- !is.null(fold)
  if (!nrow(full_sig)) {
    evidence <- data.frame(
      method=character(), genotype=character(), algorithm=character(), comparison=character(),
      feature_id=character(), gene_id=character(), omitted_library=character(),
      omitted_condition=character(), fold_status=character(), error_message=character(),
      full_effect=numeric(), full_pvalue=numeric(), full_padj=numeric(),
      fold_tested=logical(), fold_effect=numeric(), fold_pvalue=numeric(), fold_padj=numeric(),
      fold_significant=logical(), direction_concordant=logical())
    summary <- data.frame(method, genotype, algorithm=alg, comparison,
      omitted_library=omitted, omitted_condition, fold_status=if (ok) "ok" else "failed",
      full_n_tested=nrow(full), full_n_significant=0L,
      fold_n_tested=if (ok) nrow(fold) else 0L,
      fold_n_significant_all=if (ok) sum(is_significant(fold, method)) else 0L,
      full_hits_retested=0L, full_hits_retained=0L, retention_fraction=NA_real_,
      direction_concordance_fraction=NA_real_)
    return(list(evidence=evidence, summary=summary))
  }
  idx <- if (ok) match(full_sig$feature_id, fold$feature_id) else rep(NA_integer_, nrow(full_sig))
  fold_effect <- if (ok) fold$effect[idx] else rep(NA_real_, nrow(full_sig))
  fold_pvalue <- if (ok) fold$pvalue[idx] else rep(NA_real_, nrow(full_sig))
  fold_padj <- if (ok) fold$padj[idx] else rep(NA_real_, nrow(full_sig))
  tested <- !is.na(idx)
  fold_sig <- if (ok) is_significant(data.frame(effect=fold_effect,pvalue=fold_pvalue,padj=fold_padj), method) else rep(FALSE, nrow(full_sig))
  evidence <- data.frame(method, genotype, algorithm=alg, comparison,
    feature_id=full_sig$feature_id,
    gene_id=if ("gene_id" %in% names(full_sig)) full_sig$gene_id else full_sig$feature_id,
    omitted_library=omitted, omitted_condition, fold_status=if (ok) "ok" else "failed",
    error_message, full_effect=full_sig$effect, full_pvalue=full_sig$pvalue,
    full_padj=full_sig$padj, fold_tested=tested, fold_effect, fold_pvalue, fold_padj,
    fold_significant=fold_sig,
    direction_concordant=tested & sign(fold_effect) == sign(full_sig$effect))
  summary <- data.frame(method, genotype, algorithm=alg, comparison,
    omitted_library=omitted, omitted_condition, fold_status=if (ok) "ok" else "failed",
    full_n_tested=nrow(full), full_n_significant=nrow(full_sig),
    fold_n_tested=if (ok) nrow(fold) else 0L,
    fold_n_significant_all=if (ok) sum(is_significant(fold, method)) else 0L,
    full_hits_retested=sum(tested), full_hits_retained=sum(fold_sig),
    retention_fraction=if (ok) mean(fold_sig) else NA_real_,
    direction_concordance_fraction=if (any(tested)) mean(evidence$direction_concordant[tested]) else NA_real_)
  list(evidence=evidence, summary=summary)
}

summarize_features <- function(evidence) {
  if (!nrow(evidence)) return(data.frame(
    method=character(), genotype=character(), algorithm=character(), comparison=character(),
    feature_id=character(), gene_id=character(), full_effect=numeric(), full_pvalue=numeric(),
    full_padj=numeric(), successful_folds=integer(), folds_tested=integer(),
    folds_significant=integer(), retention_fraction=numeric(),
    direction_concordance_fraction=numeric()))
  groups <- split(evidence, interaction(evidence$method, evidence$comparison,
                                        evidence$feature_id, drop=TRUE, lex.order=TRUE))
  ans <- lapply(groups, function(x) data.frame(
    method=x$method[1], genotype=x$genotype[1], algorithm=x$algorithm[1],
    comparison=x$comparison[1], feature_id=x$feature_id[1], gene_id=x$gene_id[1],
    full_effect=x$full_effect[1], full_pvalue=x$full_pvalue[1], full_padj=x$full_padj[1],
    successful_folds=sum(x$fold_status == "ok"), folds_tested=sum(x$fold_tested),
    folds_significant=sum(x$fold_significant), retention_fraction=mean(x$fold_significant),
    direction_concordance_fraction=if(any(x$fold_tested)) mean(x$direction_concordant[x$fold_tested]) else NA_real_))
  do.call(rbind, ans)
}

prepare_task_dir <- function(output_root, method, task_name) {
  out <- file.path(output_root, method, task_name)
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  if (file.exists(file.path(out, ".complete"))) {
    message("Task already complete: ", out)
    quit(save="no", status=0)
  }
  out
}

mark_complete <- function(out) {
  writeLines(paste("completed", format(Sys.time()), sep="\t"), file.path(out, ".complete.tmp"))
  if (!file.rename(file.path(out, ".complete.tmp"), file.path(out, ".complete")))
    stop("Could not mark task complete")
}
