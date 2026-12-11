#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 47:59:59
#SBATCH -N 1
#SBATCH -n 14
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 05_scATAC_DAR
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.err

set -euo pipefail
trap 'echo "[FATAL] line ${LINENO}: ${BASH_COMMAND}" >&2' ERR

# -----------------------
# conda
# -----------------------
module purge
module load anaconda3/2024.06
ENV_PATH=${ENV_PATH:-/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env}
export target_platform="${target_platform:-linux-64}"
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PATH"
set -u

# -----------------------
# paths
# -----------------------
BASE=/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq
LOG_DIR=$BASE/99_logs
mkdir -p "$LOG_DIR"

# Required metadata for DAR
# TSV required columns: sample, group
# optional column: batch
META=$BASE/metadata/sample_groups.tsv

# Optional for annotation
ANNOT_TSS_BED=$BASE/rn7_tss.bed

# Optional for motif
HOMER_GENOME=${HOMER_GENOME:-rn7}

# -----------------------
# params
# -----------------------
THREADS=${THREADS:-14}
FDR=${FDR:-0.05}
LOGFC_CUT=${LOGFC_CUT:-1.0}
MIN_CPM=${MIN_CPM:-1}
MIN_SAMPLES=${MIN_SAMPLES:-2}
RUN_ANNOTATION=${RUN_ANNOTATION:-1}
RUN_MOTIF=${RUN_MOTIF:-1}

# -----------------------
# tool checks
# -----------------------
command -v Rscript >/dev/null || { echo "[FATAL] Rscript not found" >&2; exit 1; }
command -v awk >/dev/null || { echo "[FATAL] awk not found" >&2; exit 1; }
command -v sed >/dev/null || { echo "[FATAL] sed not found" >&2; exit 1; }

if [[ "$RUN_ANNOTATION" -eq 1 ]]; then
  command -v bedtools >/dev/null || { echo "[FATAL] bedtools not found (annotation enabled)" >&2; exit 1; }
fi

[[ -s "$META" ]] || {
  echo "[FATAL] metadata not found: $META" >&2
  echo "[HINT] create TSV with columns: sample<TAB>group<TAB>batch(optional)" >&2
  exit 1
}

# -----------------------
# find latest valid 04 output
# -----------------------
INROOT="$BASE/04_consensus_matrix"
if [[ ! -s "$INROOT/peak_count_matrix.tsv" || ! -s "$INROOT/consensus_peaks.bed" ]]; then
  echo "[FATAL] missing 04 outputs in $INROOT (need peak_count_matrix.tsv + consensus_peaks.bed). Run 04 first." >&2
  exit 1
fi

MATRIX=$INROOT/peak_count_matrix.tsv
CONS_BED=$INROOT/consensus_peaks.bed

# -----------------------
# output root auto-protect (no overwrite)
# -----------------------
OUTROOT_BASE=$BASE/05_dar_annotation_motif
OUTROOT=$OUTROOT_BASE
if [[ -e "$OUTROOT_BASE" ]]; then
  TAG=$(date +%Y%m%d_%H%M%S)
  OUTROOT="${OUTROOT_BASE}_rerun_${TAG}"
fi
mkdir -p "$OUTROOT" "$OUTROOT/results" "$OUTROOT/qc" "$OUTROOT/logs"

echo "[05] input_root=$INROOT"
echo "[05] output_root=$OUTROOT"
echo "[05] params: FDR=$FDR LOGFC_CUT=$LOGFC_CUT MIN_CPM=$MIN_CPM MIN_SAMPLES=$MIN_SAMPLES RUN_ANNOTATION=$RUN_ANNOTATION RUN_MOTIF=$RUN_MOTIF HOMER_GENOME=$HOMER_GENOME"

# -----------------------
# R script for DAR (edgeR)
# -----------------------
R_SCRIPT=$OUTROOT/logs/05_dar_edger.R
cat > "$R_SCRIPT" <<'RS'
suppressPackageStartupMessages({
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 8) {
  stop("usage: Rscript 05_dar_edger.R <matrix> <cons_bed> <meta> <outroot> <fdr> <logfc> <min_cpm> <min_samples>")
}

matrix_file <- args[[1]]
cons_file   <- args[[2]]
meta_file   <- args[[3]]
outroot     <- args[[4]]
fdr_cut     <- as.numeric(args[[5]])
logfc_cut   <- as.numeric(args[[6]])
min_cpm     <- as.numeric(args[[7]])
min_samples <- as.integer(args[[8]])

res_dir <- file.path(outroot, "results")
qc_dir  <- file.path(outroot, "qc")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)

# Load matrix (peak_id + sample columns)
mat <- read.delim(matrix_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!("peak_id" %in% colnames(mat))) stop("peak_count_matrix.tsv must include 'peak_id' column")
if (ncol(mat) < 3) stop("need at least 2 samples")

peak_id <- mat$peak_id
cnt <- as.matrix(mat[, setdiff(colnames(mat), "peak_id"), drop = FALSE])
mode(cnt) <- "numeric"
rownames(cnt) <- peak_id
if (anyDuplicated(rownames(cnt))) stop("duplicated peak_id in peak_count_matrix.tsv")
if (anyNA(cnt)) {
  bad <- which(is.na(cnt), arr.ind = TRUE)
  stop(sprintf("NA in count matrix at peak_id=%s sample=%s", rownames(cnt)[bad[1,1]], colnames(cnt)[bad[1,2]]))
}

# Load consensus peaks
cons <- read.delim(cons_file, header = FALSE, stringsAsFactors = FALSE)
if (ncol(cons) < 4) stop("consensus_peaks.bed must have at least 4 cols: chr start end peak_id")
colnames(cons)[1:4] <- c("chr", "start", "end", "peak_id")
cons <- cons[, c("peak_id", "chr", "start", "end")]
if (anyDuplicated(cons$peak_id)) stop("duplicated peak_id in consensus_peaks.bed")

# peak_id integrity check: matrix <-> consensus must match.
if (!all(rownames(cnt) %in% cons$peak_id)) {
  miss <- setdiff(rownames(cnt), cons$peak_id)
  stop(sprintf("matrix peak_id not found in consensus bed: %d missing (e.g., %s)",
               length(miss), paste(head(miss, 5), collapse=",")))
}
if (!all(cons$peak_id %in% rownames(cnt))) {
  miss2 <- setdiff(cons$peak_id, rownames(cnt))
  stop(sprintf("consensus bed peak_id not found in matrix: %d missing (e.g., %s)",
               length(miss2), paste(head(miss2, 5), collapse=",")))
}
# Reorder consensus rows to matrix peak order for deterministic coordinate joins.
cons <- cons[match(rownames(cnt), cons$peak_id), , drop = FALSE]
if (!all(cons$peak_id == rownames(cnt))) stop("failed to align consensus peak_id order to matrix")

# Load metadata
meta <- read.delim(meta_file, check.names = FALSE, stringsAsFactors = FALSE)
req <- c("sample", "group")
if (!all(req %in% colnames(meta))) stop("metadata must contain columns: sample, group")
if (anyDuplicated(meta$sample)) stop("duplicated sample IDs in metadata")

# Keep matrix samples with metadata and enforce identical order
missing_meta <- setdiff(colnames(cnt), meta$sample)
if (length(missing_meta) > 0) {
  stop(sprintf("samples missing in metadata: %s", paste(missing_meta, collapse = ",")))
}
meta <- meta[match(colnames(cnt), meta$sample), , drop = FALSE]
stopifnot(all(meta$sample == colnames(cnt)))

use_batch <- "batch" %in% colnames(meta)
if (use_batch) {
  b <- as.character(meta$batch)
  if (any(is.na(b)) || any(trimws(b) == "")) {
    stop("metadata has 'batch' column but contains NA/empty values; fill values or remove batch column")
  }
}

# Clean group labels for model matrix stability
group_orig <- as.character(meta$group)
group_san <- make.names(group_orig)
# Guard against accidental collapsing (e.g., A-B and A.B -> A.B).
gmap <- split(group_orig, group_san)
if (any(vapply(gmap, function(x) length(unique(x)) > 1, logical(1)))) {
  stop("group label collision after make.names(); rename metadata group labels")
}
group <- factor(group_san)
if (nlevels(group) < 2) stop("need >=2 groups for DAR")

# Filter low peaks
dge0 <- DGEList(counts = cnt)
keep <- rowSums(cpm(dge0) >= min_cpm) >= min_samples
if (sum(keep) < 100) {
  warning(sprintf("Only %d peaks retained after CPM filter; check thresholds", sum(keep)))
}
dge <- DGEList(counts = cnt[keep, , drop = FALSE], samples = meta)
dge <- calcNormFactors(dge, method = "TMM")

# Design (+ optional batch)
if (use_batch) {
  batch <- factor(make.names(as.character(meta$batch)))
  design <- model.matrix(~0 + group + batch)
} else {
  design <- model.matrix(~0 + group)
}

colnames(design) <- make.names(colnames(design))
if (qr(design)$rank < ncol(design)) {
  stop("design matrix is rank-deficient (likely group-batch confounding)")
}

# Dispersion + fit
set.seed(1)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design, robust = TRUE)

# QC outputs
logcpm <- cpm(dge, log = TRUE, prior.count = 2)
write.table(
  cbind(peak_id = rownames(logcpm), logcpm),
  file = file.path(qc_dir, "logCPM_matrix.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

pc <- prcomp(t(logcpm), scale. = TRUE)
pca_df <- data.frame(
  sample = rownames(pc$x),
  PC1 = pc$x[,1],
  PC2 = pc$x[,2],
  group = as.character(group_orig),
  stringsAsFactors = FALSE
)
if (use_batch) pca_df$batch <- as.character(meta$batch)
write.table(pca_df, file = file.path(qc_dir, "PCA_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(qc_dir, "PCA_plot.pdf"), width = 6, height = 5)
plot(pca_df$PC1, pca_df$PC2, pch = 19, col = as.integer(as.factor(pca_df$group)),
     xlab = "PC1", ylab = "PC2", main = "scATAC PCA (logCPM)")
text(pca_df$PC1, pca_df$PC2, labels = pca_df$sample, pos = 3, cex = 0.7)
legend("topright", legend = unique(pca_df$group), col = seq_along(unique(pca_df$group)), pch = 19, cex = 0.8)
dev.off()

# Helper: map cleaned group level -> coefficient name
coef_names <- colnames(design)
group_levels <- levels(group)
group_coef <- setNames(rep(NA_character_, length(group_levels)), group_levels)
for (g in group_levels) {
  hit <- grep(paste0("^group", g, "$"), coef_names, value = TRUE)
  if (length(hit) != 1) stop(sprintf("cannot uniquely map group coefficient for %s", g))
  group_coef[g] <- hit
}

# Build contrasts: all pairwise
pairs <- combn(group_levels, 2, simplify = FALSE)
summary_rows <- list()

for (p in pairs) {
  g1 <- p[[1]]
  g2 <- p[[2]]

  contr <- rep(0, ncol(design))
  names(contr) <- colnames(design)
  contr[group_coef[g2]] <- 1
  contr[group_coef[g1]] <- -1

  qlf <- glmQLFTest(fit, contrast = contr)
  tab <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  tab$peak_id <- rownames(tab)
  tab$contrast <- paste0(g2, "_vs_", g1)

  # merge coordinates
  tab2 <- merge(tab, cons, by = "peak_id", all.x = TRUE, sort = FALSE)
  tab2 <- tab2[, c("peak_id", "chr", "start", "end", "contrast", "logFC", "logCPM", "F", "PValue", "FDR")]

  cname <- paste0(g2, "_vs_", g1)
  out_all <- file.path(res_dir, paste0(cname, ".all.tsv"))
  out_sig <- file.path(res_dir, paste0(cname, ".sig.tsv"))
  out_up  <- file.path(res_dir, paste0(cname, ".up.bed"))
  out_dn  <- file.path(res_dir, paste0(cname, ".down.bed"))
  out_sgb <- file.path(res_dir, paste0(cname, ".sig.bed"))

  write.table(tab2, out_all, sep = "\t", quote = FALSE, row.names = FALSE)

  sig <- tab2[which(tab2$FDR <= fdr_cut & abs(tab2$logFC) >= logfc_cut), , drop = FALSE]
  up  <- sig[which(sig$logFC > 0), , drop = FALSE]
  dn  <- sig[which(sig$logFC < 0), , drop = FALSE]

  write.table(sig, out_sig, sep = "\t", quote = FALSE, row.names = FALSE)

  if (nrow(up) > 0) {
    write.table(up[, c("chr","start","end","peak_id","logFC","FDR")], out_up,
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  } else file.create(out_up)

  if (nrow(dn) > 0) {
    write.table(dn[, c("chr","start","end","peak_id","logFC","FDR")], out_dn,
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  } else file.create(out_dn)

  if (nrow(sig) > 0) {
    write.table(sig[, c("chr","start","end","peak_id","logFC","FDR")], out_sgb,
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  } else file.create(out_sgb)

  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    contrast = cname,
    n_tested = nrow(tab2),
    n_sig = nrow(sig),
    n_up = nrow(up),
    n_down = nrow(dn),
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)
write.table(summary_df, file = file.path(res_dir, "DAR_contrast_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
RS

Rscript "$R_SCRIPT" \
  "$MATRIX" "$CONS_BED" "$META" "$OUTROOT" \
  "$FDR" "$LOGFC_CUT" "$MIN_CPM" "$MIN_SAMPLES" \
  1>"$OUTROOT/logs/05_dar.stdout.log" 2>"$OUTROOT/logs/05_dar.stderr.log"

echo "[05] DAR done"

# -----------------------
# Step 2) Optional annotation (closest TSS)
# -----------------------
if [[ "$RUN_ANNOTATION" -eq 1 ]]; then
  if [[ -s "$ANNOT_TSS_BED" ]]; then
    ANNO_DIR=$OUTROOT/annotation
    mkdir -p "$ANNO_DIR"

    for bed in "$OUTROOT"/results/*.sig.bed; do
      [[ -e "$bed" ]] || continue
      [[ -s "$bed" ]] || continue
      b=$(basename "$bed" .sig.bed)
      bedtools closest -a "$bed" -b "$ANNOT_TSS_BED" -d > "$ANNO_DIR/${b}.closest_tss.tsv"
    done
    echo "[05] annotation done: $ANNO_DIR"
  else
    echo "[05][WARN] annotation skipped (missing TSS bed): $ANNOT_TSS_BED"
  fi
fi

# -----------------------
# Step 3) Optional motif (HOMER)
# -----------------------
if [[ "$RUN_MOTIF" -eq 1 ]]; then
  if command -v findMotifsGenome.pl >/dev/null 2>&1; then
    MOTIF_DIR=$OUTROOT/motif
    mkdir -p "$MOTIF_DIR"

    for bed in "$OUTROOT"/results/*.up.bed "$OUTROOT"/results/*.down.bed; do
      [[ -e "$bed" ]] || continue
      [[ -s "$bed" ]] || continue
      n=$(basename "$bed" .bed)
      od="$MOTIF_DIR/$n"
      mkdir -p "$od"
      TMPBED="$OUTROOT/logs/${n}.homer4col.bed"
      cut -f1-4 "$bed" > "$TMPBED"
      if ! findMotifsGenome.pl "$TMPBED" "$HOMER_GENOME" "$od" -size 200 -p "$THREADS" \
           1>"$OUTROOT/logs/${n}.homer.stdout.log" 2>"$OUTROOT/logs/${n}.homer.stderr.log"; then
        echo "[05][WARN] HOMER failed for $n (check logs)."
      fi
      rm -f "$TMPBED" || true
    done
    echo "[05] motif step attempted: $MOTIF_DIR"
  else
    echo "[05][WARN] motif skipped (findMotifsGenome.pl not found)"
  fi
fi

echo "[05] all done: outroot=$OUTROOT"
