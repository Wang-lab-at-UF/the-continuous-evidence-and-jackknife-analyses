# Peanut transcript-resolved differential expression — continuous evidence and jackknife

Companion code for the manuscript *Transcript-Resolved Differential Expression Analysis Reveals Regulatory Complexity Hidden by Gene-Level Aggregation Across Allotetraploid Peanut Genotypes Under Heat Stress*. This repository covers the continuous-evidence analyses (Figures 4–5) and leave-one-library-out jackknife (Figure 6), not the entire RNA-seq processing pipeline.

## Requirements

R with DESeq2, apeglm, IsoformSwitchAnalyzeR, DEXSeq, sva, dplyr, ggplot2, rtracklayer, and patchwork. The recorded jackknife environment used R 4.3.3, DESeq2 1.40.2, apeglm 1.22.1, IsoformSwitchAnalyzeR 2.0.1, DEXSeq 1.46.0, and sva 3.48.0. Versions for the original main differential analysis and continuous evidence must be confirmed independently before treating these as exact environment specifications for those analyses. Slurm and a compatible R environment are required for the jackknife submission scripts; adjust the partition, resource settings and R module to the local cluster.

## Input data

Raw RNA-seq data: NCBI BioProject [PRJNA1557462](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1557462/). The following derived inputs are required and are not distributed in this code archive. They must be obtained or reconstructed using the manuscript's upstream pipeline. `PROJECT_ROOT` refers to the directory containing:

```text
DESeq2_analysis/
  gene_count_matrix.csv
  alg1/ ... alg11/                  # per-genotype raw count matrices and metadata
  alg1/lfc1/meta.txt
  alg1/lfc1/DESeq2_shrunkLFC_LDS_vs_BS_allgenes.txt
  alg1/DTU/alg1_meta_bslds.txt
Transcript_assembly_for_each_sample/
  ballgown/
    transcript_count_matrix.csv
    <sample>/t_data.ctab            # 99 sample directories
comparing_ref_and_experiment_gtfs_gffread/
  inputs/merged.gtf
```

The jackknife sample metadata (99 rows) is supplied in `jackknife/workflow/sample_metadata.tsv`. Preflight validates sample matching, the per-genotype count matrices, the Ballgown directories, and the merged GTF. All sample identifiers and genotype assignments are retained from the original analysis.

## Execution

Run commands from the repository root (Bash/Linux). Use absolute paths for the project and outputs.

### Figure 4: ValSten, LDS versus BS

```bash
export PROJECT_ROOT=/absolute/path/to/input/project
export FIGURE4_OUTPUT_DIR=/absolute/path/to/new/figure4
for script in continuous_evidence/figure4/*.R; do
  Rscript "$script" || exit 1
done
```

The six scripts are numbered in execution order and generate the continuous-evidence panel source tables and panel plots. The original full-gene shrunk-LFC table is an essential input; it is not generated here. Install apeglm before running to avoid the historical fallback to raw transcript fold changes if shrinkage is unavailable.

### Figure 5: dataset-wide analysis

```bash
export PROJECT_ROOT=/absolute/path/to/input/project
export FIGURE5_OUTPUT_DIR=/absolute/path/to/new/figure5
Rscript continuous_evidence/figure5/01_datasetwide_analysis.R
repo="$(pwd)"
(cd "$FIGURE5_OUTPUT_DIR" && Rscript "$repo/continuous_evidence/figure5/02_plot_datasetwide.R")
```

The analysis fits 11 genotypes, each evaluated across three contrasts. The DTU import retains all tested isoforms. Its original automatic unwanted-effect argument was not explicit; no model parameter has been changed in this redistribution. The historical reported summary contains nine exact-sample-vector checkpoint rows and 24 earlier checkpoint rows without version labels. A completely fresh run has not been independently demonstrated to reproduce every historical value. The original summary is supplied to regenerate the reported figure without refitting.

### Figure 6: jackknife

```bash
Rscript jackknife/workflow/preflight_inputs.R "$PROJECT_ROOT"
bash jackknife/workflow/submit_all.sh "$PROJECT_ROOT" /absolute/path/to/new/jackknife
# After all jobs and aggregation complete:
Rscript jackknife/plotting/plot_jackknife.R /absolute/path/to/new/jackknife /absolute/path/to/new/figure6
```

The DEG/DET models fit all nine libraries per genotype, then eight per leave-one-library-out refit, reporting relevant omissions per contrast. The DTU analysis fits six libraries per contrast, then five per refit, with detectUnwantedEffects=TRUE. The workflow comprises 55 tasks (11 DEG, 11 DET, 33 DTU), with 594 contrast-specific fold records. DEG/DET are condition-only unpaired models, and DTU includes automatic unwanted-effect detection, not plant-identity blocking.

### Plot directly using the reported source tables

The small tables in `figure_data/` are included so that Figures 5–6 can be plotted from the reported numerical results without running the upstream models.

```bash
repo="$(pwd)"
(cd figure_data/figure5 && Rscript "$repo/continuous_evidence/figure5/02_plot_datasetwide.R")
Rscript jackknife/plotting/plot_jackknife.R figure_data/figure6 /absolute/path/to/new/figure6
```

The header-only failed-fold table was reconstructed from the archived fold summary (which contains no failed folds).

## Scope and provenance

This package contains the analysis and plotting scripts corresponding to the reported workflow, not debugging scripts, pilot runs or alternative sensitivity analyses. Input/output paths and workflow launch configuration were generalized for redistribution; statistical model logic was retained. The output summary files were checked against the reported results, but the cleaned code has not been independently executed end to end with the full derived input datasets. Author approval, confirmation of the final model and exact input/environment documentation are required before publication.
