#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 71:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ATAC-seq/%j.log
#SBATCH -J 02_align_filter_dedup_pe

set -euo pipefail

############################################
# 02_align_filter_dedup.sh (PE, rn7 chr1-20/X/Y)
# - bwa mem (PE)
# - sort + index
# - mapq30
# - mark duplicates (Picard MarkDuplicates)  [mark only]
# - create a true duplicate-removed BAM (samtools -F 1024)
# - filter: primary mapped + MAPQ>=30 + rmdup + (optional chrM/MT removal)
# - produce final BAM for downstream peak/bw
############################################

# ===== conda activate =====
ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"

module purge
module load anaconda3/2021.05

export target_platform="${target_platform:-linux-64}"

set +u
source "/sw/isaac/applications/anaconda3/2021.05/rhel8_gcc10.2.0/anaconda3-2021.05/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

# ===== config (do not parameterize; all decided here) =====
THREADS=12
OUTROOT="./out_atac_rn7_pe"

# rn7 reference (your chr-only fasta; no chrM present)
REF_FA="/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr/rn7chr.fa"

# samples
SAMPLES=(
  "SRR13307053"
  "SRR13307057"
  "SRR13307077"
  "SRR13307081"
)

# expected trim outputs from 01 script
trim_r1 () { echo "${OUTROOT}/${1}/trim/${1}.R1.trim.fq.gz"; }
trim_r2 () { echo "${OUTROOT}/${1}/trim/${1}.R2.trim.fq.gz"; }

# functions
ts(){ date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
run(){ log "[RUN] $*"; eval "$@"; }

# tools
command -v bwa >/dev/null 2>&1 || die "bwa not found"
command -v samtools >/dev/null 2>&1 || die "samtools not found"
command -v java >/dev/null 2>&1 || die "java not found"

# Picard (prefer env picard if available; else use java -jar if you have one)
PICARD_BIN=""
if command -v picard >/dev/null 2>&1; then
  PICARD_BIN="picard"
else
  # If your env does not provide `picard`, set the jar path here.
  # (Keep as-is; fail clearly if missing.)
  PICARD_JAR="${PICARD_JAR:-}"
  [[ -n "${PICARD_JAR}" && -f "${PICARD_JAR}" ]] || die "picard not found. Either install `picard` in env or export PICARD_JAR=/path/to/picard.jar"
  PICARD_BIN="java -Xmx16g -jar '${PICARD_JAR}'"
fi

# exclude flags:
# 0x4   unmapped
# 0x100 secondary
# 0x200 QC-fail
# 0x400 duplicate   (we will remove duplicates explicitly later)
# 0x800 supplementary
EXCLUDE_SECONDARY_QCFAIL_SUPP=3328   # 0x100+0x200+0x800
EXCLUDE_FOR_FINAL=3332               # +0x4 (unmapped)

log "Anaconda3 version 2021.05"
log "[START] 02 ALIGN + FILTER + DEDUP (PE)"
log "[INFO] OUTROOT=${OUTROOT}"
log "[INFO] THREADS=${THREADS}"
log "[INFO] REF_FA=${REF_FA}"

[[ -f "${REF_FA}" ]] || die "Reference fasta missing: ${REF_FA}"
[[ -f "${REF_FA}.bwt" || -f "${REF_FA}.0123" ]] || log "[WARN] bwa index files not detected next to REF; make sure REF is indexed"

for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"
  mkdir -p "${OUT}"/{align,logs,qc,tmp}

  R1="$(trim_r1 "${s}")"
  R2="$(trim_r2 "${s}")"
  [[ -f "${R1}" ]] || die "Missing trimmed R1: ${R1} (run 01 first)"
  [[ -f "${R2}" ]] || die "Missing trimmed R2: ${R2} (run 01 first)"

  LOGFILE="${OUT}/logs/02_align_filter_dedup.${s}.log"
  (
    exec > >(tee -a "${LOGFILE}") 2>&1

    on_err() {
      local line="$1"
      local cmd="$2"
      echo "[$(ts)] [ERROR] sample=${s} line ${line}: ${cmd}" >&2
    }
    trap 'on_err "$LINENO" "$BASH_COMMAND"' ERR

    log "============================================================"
    log "[SAMPLE] ${s}"
    log "[TRIM_R1] ${R1}"
    log "[TRIM_R2] ${R2}"
    log "============================================================"

    BAM_SORT="${OUT}/align/${s}.sorted.bam"
    BAM_MAPQ30="${OUT}/align/${s}.mapq30.bam"
    BAM_DEDUP_MARK="${OUT}/align/${s}.dedup.bam"           # marked duplicates
    BAM_RMDUP="${OUT}/align/${s}.rmdup.bam"                # duplicates removed
    BAM_FINAL="${OUT}/align/${s}.final.bam"                # final for downstream
    METRICS="${OUT}/qc/${s}.dup_metrics.txt"

    # 1) align + sort
    log "[ALIGN] bwa mem -> sort"
    run "bwa mem -M -t ${THREADS} '${REF_FA}' '${R1}' '${R2}' \
      | samtools view -b -@ ${THREADS} - \
      | samtools sort -@ ${THREADS} -o '${BAM_SORT}' -"
    run "samtools index -@ ${THREADS} '${BAM_SORT}'"

    # 2) MAPQ30 keep only primary alignments (still keep duplicates for now)
    log "[FILTER] MAPQ>=30 (primary only; keep dup flags for now)"
    run "samtools view -@ ${THREADS} -b -q 30 -F ${EXCLUDE_SECONDARY_QCFAIL_SUPP} '${BAM_SORT}' \
      | samtools sort -@ ${THREADS} -o '${BAM_MAPQ30}' -"
    run "samtools index -@ ${THREADS} '${BAM_MAPQ30}'"

    # 3) mark duplicates (DO NOT remove here; mark only)
    log "[DUP] Picard MarkDuplicates (mark only)"
    run "${PICARD_BIN} MarkDuplicates \
      INPUT='${BAM_MAPQ30}' \
      OUTPUT='${BAM_DEDUP_MARK}' \
      METRICS_FILE='${METRICS}' \
      REMOVE_DUPLICATES=false \
      VALIDATION_STRINGENCY=SILENT \
      ASSUME_SORTED=true \
      TMP_DIR='${OUT}/tmp'"
    run "samtools index -@ ${THREADS} '${BAM_DEDUP_MARK}'"

    # 4) create true duplicate-removed bam (remove 0x400)
    log "[DUP] samtools remove duplicates (-F 1024)"
    run "samtools view -@ ${THREADS} -b -F 1024 '${BAM_DEDUP_MARK}' \
      | samtools sort -@ ${THREADS} -o '${BAM_RMDUP}' -"
    run "samtools index -@ ${THREADS} '${BAM_RMDUP}'"

    # 5) final filter: mapped + primary + no QCfail/supp + keep MAPQ>=30 already satisfied
    # (chrM/MT is not in your reference; nothing to remove)
    log "[FINAL] primary mapped reads (rmdup already done)"
    run "samtools view -@ ${THREADS} -b -F ${EXCLUDE_FOR_FINAL} '${BAM_RMDUP}' \
      | samtools sort -@ ${THREADS} -o '${BAM_FINAL}' -"
    run "samtools index -@ ${THREADS} '${BAM_FINAL}'"

    # QC quick stats
    log "[QC] counts"
    log "  sorted_total=$(samtools view -@ ${THREADS} -c '${BAM_SORT}')"
    log "  mapq30_total=$(samtools view -@ ${THREADS} -c '${BAM_MAPQ30}')"
    log "  dedup_mark_total=$(samtools view -@ ${THREADS} -c '${BAM_DEDUP_MARK}')"
    log "  rmdup_total=$(samtools view -@ ${THREADS} -c '${BAM_RMDUP}')"
    log "  final_mapped=$(samtools view -@ ${THREADS} -c -F 4 '${BAM_FINAL}')"

    log "[DONE] 02 for ${s}"
    log "[OUTPUT] ${BAM_FINAL}"
  )
done

log "[ALL DONE] 02 complete."

