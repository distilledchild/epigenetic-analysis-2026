#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 06_scATAC_DAR_report
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.err

set -euo pipefail
trap 'echo "[FATAL] line ${LINENO}: ${BASH_COMMAND}" >&2' ERR

# -----------------------
# environment (HPC + local compatible)
# -----------------------
if command -v module >/dev/null 2>&1; then
  module purge || true
  module load anaconda3/2024.06 || true
fi

if command -v conda >/dev/null 2>&1; then
  ENV_PATH_DEFAULT=/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env
  ENV_PATH=${ENV_PATH:-$ENV_PATH_DEFAULT}
  LOCAL_ENV_NAME=${LOCAL_ENV_NAME:-scatac_dar_env}

  export target_platform="${target_platform:-linux-64}"
  set +u
  source "$(conda info --base)/etc/profile.d/conda.sh"
  if [[ -d "$ENV_PATH" ]]; then
    conda activate "$ENV_PATH" || true
  else
    conda activate "$LOCAL_ENV_NAME" || true
  fi
  set -u
fi

# -----------------------
# paths
# -----------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_HPC=/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq
if [[ -d "$BASE_HPC" ]]; then
  BASE="$BASE_HPC"
else
  BASE="$(cd "$SCRIPT_DIR/.." && pwd)"
fi

LOG_DIR="$BASE/99_logs"
mkdir -p "$LOG_DIR"

# -----------------------
# params
# -----------------------
FDR=${FDR:-0.05}
LOGFC_CUT=${LOGFC_CUT:-1.0}
TOPN=${TOPN:-200}

# -----------------------
# checks
# -----------------------
command -v Rscript >/dev/null || { echo "[FATAL] Rscript not found" >&2; exit 1; }
command -v awk >/dev/null || { echo "[FATAL] awk not found" >&2; exit 1; }
command -v find >/dev/null || { echo "[FATAL] find not found" >&2; exit 1; }

# -----------------------
# find latest valid 05 output
# -----------------------
pick_latest_05_root() {
  local d
  while read -r d; do
    [[ -z "$d" ]] && continue
    [[ -s "$d/results/DAR_contrast_summary.tsv" ]] && { echo "$d"; return 0; }
  done < <(
    find "$BASE" -maxdepth 1 -type d \( -name '05_dar_annotation_motif' -o -name '05_dar_annotation_motif_rerun_*' \) \
      -printf '%T@ %p\n' 2>/dev/null \
      | sort -nr \
      | awk '{print $2}'
  )

  # fallback for systems without find -printf
  for d in $(ls -dt "$BASE"/05_dar_annotation_motif_rerun_* "$BASE"/05_dar_annotation_motif 2>/dev/null || true); do
    [[ -s "$d/results/DAR_contrast_summary.tsv" ]] && { echo "$d"; return 0; }
  done
  return 1
}

INROOT=$(pick_latest_05_root) || {
  echo "[FATAL] no valid 05 output found under $BASE (need results/DAR_contrast_summary.tsv)" >&2
  exit 1
}

# -----------------------
# output root auto-protect
# -----------------------
OUTROOT_BASE="$BASE/06_dar_report"
OUTROOT="$OUTROOT_BASE"
if [[ -e "$OUTROOT_BASE" ]]; then
  TAG=$(date +%Y%m%d_%H%M%S)
  OUTROOT="${OUTROOT_BASE}_rerun_${TAG}"
fi
mkdir -p "$OUTROOT" "$OUTROOT/figures" "$OUTROOT/tables" "$OUTROOT/logs"

echo "[06] base=$BASE"
echo "[06] input_05=$INROOT"
echo "[06] output_06=$OUTROOT"
echo "[06] params: FDR=$FDR LOGFC_CUT=$LOGFC_CUT TOPN=$TOPN"

# -----------------------
# R report builder
# -----------------------
R_SCRIPT="$OUTROOT/logs/06_build_report.R"
cat > "$R_SCRIPT" <<'RS'
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("usage: Rscript 06_build_report.R <inroot> <outroot> <fdr> <logfc> <topn> <annotation_dir_or_NA>")
}

inroot <- args[[1]]
outroot <- args[[2]]
fdr_cut <- as.numeric(args[[3]])
logfc_cut <- as.numeric(args[[4]])
topn <- as.integer(args[[5]])
anno_dir <- args[[6]]

res_dir <- file.path(inroot, "results")
fig_dir <- file.path(outroot, "figures")
tab_dir <- file.path(outroot, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

sum_file <- file.path(res_dir, "DAR_contrast_summary.tsv")
if (!file.exists(sum_file)) stop("missing DAR summary: ", sum_file)
summary_dt <- fread(sum_file)
if (!all(c("contrast", "n_tested", "n_sig", "n_up", "n_down") %in% names(summary_dt))) {
  stop("DAR_contrast_summary.tsv missing required columns")
}

fwrite(summary_dt, file.path(tab_dir, "DAR_contrast_summary.copy.tsv"), sep = "\t")

# Build per-contrast artifacts
for (i in seq_len(nrow(summary_dt))) {
  contrast <- summary_dt$contrast[i]
  all_file <- file.path(res_dir, paste0(contrast, ".all.tsv"))
  sig_file <- file.path(res_dir, paste0(contrast, ".sig.tsv"))

  if (!file.exists(all_file)) next
  dt <- fread(all_file)
  req <- c("peak_id", "chr", "start", "end", "logFC", "PValue", "FDR")
  if (!all(req %in% names(dt))) {
    warning("skip contrast due to missing columns: ", contrast)
    next
  }

  dt[, neglog10FDR := -log10(pmax(FDR, 1e-300))]
  dt[, significant := FDR <= fdr_cut & abs(logFC) >= logfc_cut]

  # Volcano plot
  p <- ggplot(dt, aes(x = logFC, y = neglog10FDR, color = significant)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
    geom_vline(xintercept = c(-logfc_cut, logfc_cut), linetype = "dashed", color = "steelblue") +
    geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "steelblue") +
    labs(title = paste0("Volcano: ", contrast), x = "logFC", y = "-log10(FDR)") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none")
  ggsave(file.path(fig_dir, paste0(contrast, ".volcano.pdf")), p, width = 6.5, height = 5)

  # Top tables
  up <- dt[FDR <= fdr_cut & logFC >= logfc_cut][order(FDR, -logFC)]
  dn <- dt[FDR <= fdr_cut & logFC <= -logfc_cut][order(FDR, logFC)]

  if (nrow(up) > 0) fwrite(up[1:min(topn, .N)], file.path(tab_dir, paste0(contrast, ".top_up.tsv")), sep = "\t")
  if (nrow(dn) > 0) fwrite(dn[1:min(topn, .N)], file.path(tab_dir, paste0(contrast, ".top_down.tsv")), sep = "\t")

  # Optional annotation merge preview
  if (anno_dir != "NA") {
    ann_file <- file.path(anno_dir, paste0(contrast, ".closest_tss.tsv"))
    if (file.exists(ann_file)) {
      ann <- fread(ann_file, header = FALSE)
      # keep raw, user can post-process with official gene model columns
      fwrite(ann, file.path(tab_dir, paste0(contrast, ".closest_tss.copy.tsv")), sep = "\t")
    }
  }
}

# Markdown report
report_md <- file.path(outroot, "06_report.md")
cat("# scATAC DAR Final Report\n\n", file = report_md)
cat("## Inputs\n", file = report_md, append = TRUE)
cat("- 05 root: `", inroot, "`\n", sep = "", file = report_md, append = TRUE)
cat("- FDR cutoff: `", fdr_cut, "`\n", sep = "", file = report_md, append = TRUE)
cat("- |logFC| cutoff: `", logfc_cut, "`\n", sep = "", file = report_md, append = TRUE)
cat("- Top N exported: `", topn, "`\n\n", sep = "", file = report_md, append = TRUE)

cat("## Contrast Summary\n\n", file = report_md, append = TRUE)
cat("|contrast|n_tested|n_sig|n_up|n_down|\n", file = report_md, append = TRUE)
cat("|---|---:|---:|---:|---:|\n", file = report_md, append = TRUE)
for (i in seq_len(nrow(summary_dt))) {
  cat(sprintf("|%s|%d|%d|%d|%d|\n",
              summary_dt$contrast[i], summary_dt$n_tested[i], summary_dt$n_sig[i],
              summary_dt$n_up[i], summary_dt$n_down[i]),
      file = report_md, append = TRUE)
}

cat("\n## Outputs\n", file = report_md, append = TRUE)
cat("- Volcano plots: `figures/*.volcano.pdf`\n", file = report_md, append = TRUE)
cat("- Top DAR tables: `tables/*.top_up.tsv`, `tables/*.top_down.tsv`\n", file = report_md, append = TRUE)
cat("- Copied summary table: `tables/DAR_contrast_summary.copy.tsv`\n", file = report_md, append = TRUE)
RS

ANNO_ARG="NA"
if [[ -d "$INROOT/annotation" ]]; then
  ANNO_ARG="$INROOT/annotation"
fi

Rscript "$R_SCRIPT" "$INROOT" "$OUTROOT" "$FDR" "$LOGFC_CUT" "$TOPN" "$ANNO_ARG" \
  1>"$OUTROOT/logs/06_report.stdout.log" 2>"$OUTROOT/logs/06_report.stderr.log"

echo "[06] done: $OUTROOT"
