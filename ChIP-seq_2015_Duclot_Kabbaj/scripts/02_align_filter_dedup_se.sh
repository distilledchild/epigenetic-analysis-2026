#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 71:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 02_chip_align_filter_dedup_se
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.err

set -euo pipefail

# -------------------------
# logger + trap
# -------------------------
ts(){ date +"%F %T"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
onerr(){ echo "[$(ts)] [FATAL] failed at line $1 : $2" >&2; }
trap 'onerr ${LINENO} "$BASH_COMMAND"' ERR

# -------------------------
# conda
# -------------------------
module purge
module load anaconda3/2024.06

ENV_PATH=${ENV_PATH:-/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env}

set +u
source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

# -------------------------
# config
# -------------------------
THREADS=${THREADS:-12}
OUTROOT=${OUTROOT:-./out_chip_rn7_se}
REF_FA=${REF_FA:-/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr/rn7chr.fa}
SAMPLE_FILE=${SAMPLE_FILE:-""}

# If SAMPLE_FILE is set, one sample per line.
if [[ -n "${SAMPLE_FILE}" ]]; then
  [[ -s "${SAMPLE_FILE}" ]] || die "SAMPLE_FILE not found or empty: ${SAMPLE_FILE}"
  mapfile -t SAMPLES < <(awk 'NF>0 && $1!~ /^#/{print $1}' "${SAMPLE_FILE}")
else
  SAMPLES=(
    SRR2060203 SRR2060204 SRR2060190 SRR2060195 SRR2060192 SRR2060191
    SRR2060193 SRR2060202 SRR2060194 SRR2060189 SRR2060201 SRR2060196
    SRR2060197 SRR2060198 SRR2060200 SRR2060187 SRR2060188 SRR2060199
  )
fi

[[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples provided"

# Flags:
# 0x100 secondary, 0x200 QC-fail, 0x800 supplementary
EXCLUDE_SECONDARY_QCFAIL_SUPP=3328
# + 0x4 unmapped
EXCLUDE_FOR_FINAL=3332

# tools
command -v bwa >/dev/null 2>&1 || die "bwa not found"
command -v samtools >/dev/null 2>&1 || die "samtools not found"
command -v java >/dev/null 2>&1 || die "java not found"

PICARD_BIN=""
if command -v picard >/dev/null 2>&1; then
  PICARD_BIN="picard"
else
  PICARD_JAR=${PICARD_JAR:-}
  [[ -n "${PICARD_JAR}" && -f "${PICARD_JAR}" ]] || die "picard not found. Install picard in env or export PICARD_JAR=/path/to/picard.jar"
  PICARD_BIN="java -Xmx16g -jar '${PICARD_JAR}'"
fi

[[ -f "${REF_FA}" ]] || die "Reference fasta missing: ${REF_FA}"
[[ -f "${REF_FA}.bwt" || -f "${REF_FA}.0123" ]] || log "[WARN] bwa index files not found next to reference"

mkdir -p "${OUTROOT}" "${OUTROOT}/../99_logs" 2>/dev/null || true
SUMMARY="${OUTROOT}/02_alignment_summary.tsv"
echo -e "sample\ttrim_fastq\tsorted_total\tmapq30_total\tdedup_mark_total\trmdup_total\tfinal_mapped\tfinal_bam" > "${SUMMARY}"

log "[START] 02 ALIGN/FILTER/DEDUP (SE)"
log "[INFO] samples=${#SAMPLES[@]} threads=${THREADS}"
log "[INFO] outroot=${OUTROOT}"
log "[INFO] ref=${REF_FA}"

for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"
  mkdir -p "${OUT}/"{align,logs,qc,tmp}

  IN_FASTQ="${OUT}/trim/${s}.trim.fastq.gz"
  [[ -s "${IN_FASTQ}" ]] || die "Missing trimmed fastq: ${IN_FASTQ} (run 01 first)"

  LOGFILE="${OUT}/logs/02_align_filter_dedup.${s}.log"

  (
    exec > >(tee -a "${LOGFILE}") 2>&1
    trap 'onerr ${LINENO} "$BASH_COMMAND"' ERR

    log "============================================================"
    log "[SAMPLE] ${s}"
    log "[INPUT] ${IN_FASTQ}"
    log "============================================================"

    BAM_SORT="${OUT}/align/${s}.sorted.bam"
    BAM_MAPQ30="${OUT}/align/${s}.mapq30.bam"
    BAM_DEDUP_MARK="${OUT}/align/${s}.dedup_marked.bam"
    BAM_RMDUP="${OUT}/align/${s}.rmdup.bam"
    BAM_FINAL="${OUT}/align/${s}.final.bam"
    METRICS="${OUT}/qc/${s}.dup_metrics.txt"

    log "[ALIGN] bwa mem (SE) -> sort"
    bwa mem -M -t "${THREADS}" "${REF_FA}" "${IN_FASTQ}" \
      | samtools view -b -@ "${THREADS}" - \
      | samtools sort -@ "${THREADS}" -o "${BAM_SORT}" -
    samtools index -@ "${THREADS}" "${BAM_SORT}"

    log "[FILTER] MAPQ>=30 (primary only, keep dup flag)"
    samtools view -@ "${THREADS}" -b -q 30 -F "${EXCLUDE_SECONDARY_QCFAIL_SUPP}" "${BAM_SORT}" \
      | samtools sort -@ "${THREADS}" -o "${BAM_MAPQ30}" -
    samtools index -@ "${THREADS}" "${BAM_MAPQ30}"

    log "[DUP] Picard MarkDuplicates (mark only)"
    eval "${PICARD_BIN} MarkDuplicates INPUT='${BAM_MAPQ30}' OUTPUT='${BAM_DEDUP_MARK}' METRICS_FILE='${METRICS}' REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=SILENT ASSUME_SORTED=true TMP_DIR='${OUT}/tmp'"
    samtools index -@ "${THREADS}" "${BAM_DEDUP_MARK}"

    log "[DUP] remove duplicate flagged reads (-F 1024)"
    samtools view -@ "${THREADS}" -b -F 1024 "${BAM_DEDUP_MARK}" \
      | samtools sort -@ "${THREADS}" -o "${BAM_RMDUP}" -
    samtools index -@ "${THREADS}" "${BAM_RMDUP}"

    log "[FINAL] keep mapped primary reads"
    samtools view -@ "${THREADS}" -b -F "${EXCLUDE_FOR_FINAL}" "${BAM_RMDUP}" \
      | samtools sort -@ "${THREADS}" -o "${BAM_FINAL}" -
    samtools index -@ "${THREADS}" "${BAM_FINAL}"

    sorted_total=$(samtools view -@ "${THREADS}" -c "${BAM_SORT}")
    mapq30_total=$(samtools view -@ "${THREADS}" -c "${BAM_MAPQ30}")
    dedup_mark_total=$(samtools view -@ "${THREADS}" -c "${BAM_DEDUP_MARK}")
    rmdup_total=$(samtools view -@ "${THREADS}" -c "${BAM_RMDUP}")
    final_mapped=$(samtools view -@ "${THREADS}" -c -F 4 "${BAM_FINAL}")

    echo -e "${s}\t${IN_FASTQ}\t${sorted_total}\t${mapq30_total}\t${dedup_mark_total}\t${rmdup_total}\t${final_mapped}\t${BAM_FINAL}" >> "${SUMMARY}"

    log "[DONE] ${s} final_mapped=${final_mapped}"
  )
done

log "[ALL DONE] 02 complete"
log "[SUMMARY] ${SUMMARY}"
