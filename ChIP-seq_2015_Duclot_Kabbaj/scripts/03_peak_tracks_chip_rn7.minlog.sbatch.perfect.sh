#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 71:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 03_chip_peaks_tracks
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.err

set -euo pipefail
trap 'echo "[FATAL] line ${LINENO}: ${BASH_COMMAND}" >&2' ERR

ts(){ date +"%F %T"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }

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
# config / paths
# -----------------------
THREADS=${THREADS:-12}
MAPQ=${MAPQ:-30}
MACS_Q=${MACS_Q:-0.01}
GENOME_SIZE=${GENOME_SIZE:-2.5e9}
PEAK_MODE=${PEAK_MODE:-narrow}   # narrow | broad
BW_BIN=${BW_BIN:-10}

# TF ChIP default: keep duplicates (0)
# histone / broad marks often: remove duplicates (1)
REMOVE_DUP=${REMOVE_DUP:-0}      # 0=keep dup, 1=remove dup

OUTROOT=${OUTROOT:-./out_chip_rn7_se}
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAP_FILE=${MAP_FILE:-${SCRIPT_DIR}/chip_ip_input_map.tsv}
IP_SAMPLE_FILE=${IP_SAMPLE_FILE:-""}
BLACKLIST_BED=${BLACKLIST_BED:-/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/rn7_liftOver_mm10-blacklist.v2.bed}

mkdir -p "${OUTROOT}" "${OUTROOT}/../99_logs" 2>/dev/null || true

# -----------------------
# flags
# - Always exclude: unmapped(0x4), secondary(0x100), QCfail(0x200), supplementary(0x800)
# - Optional exclude: duplicate(0x400) if REMOVE_DUP=1
# -----------------------
BASE_EXCLUDE_FLAG=0xB04
if [[ "${REMOVE_DUP}" -eq 1 ]]; then
  EXCLUDE_FLAG=0xF04
  MODE_TAG="rmdup"
else
  EXCLUDE_FLAG=${BASE_EXCLUDE_FLAG}
  MODE_TAG="keepdup"
fi

# -----------------------
# checks
# -----------------------
command -v samtools >/dev/null || die "samtools not found"
command -v bedtools >/dev/null || die "bedtools not found"
command -v macs2 >/dev/null || die "macs2 not found"
command -v bamCoverage >/dev/null || die "bamCoverage not found"

HAVE_BAMCOMPARE=0
command -v bamCompare >/dev/null 2>&1 && HAVE_BAMCOMPARE=1

[[ -s "${MAP_FILE}" ]] || die "MAP_FILE not found or empty: ${MAP_FILE}"
[[ -s "${BLACKLIST_BED}" ]] || die "BLACKLIST_BED not found or empty: ${BLACKLIST_BED}"

# Optional subset: IP samples only (one per line)
declare -A ALLOW_IP
if [[ -n "${IP_SAMPLE_FILE}" ]]; then
  [[ -s "${IP_SAMPLE_FILE}" ]] || die "IP_SAMPLE_FILE not found or empty: ${IP_SAMPLE_FILE}"
  while IFS= read -r s; do
    s="${s%$'\r'}"
    [[ -z "${s}" || "${s}" =~ ^# ]] && continue
    ALLOW_IP["${s}"]=1
  done < "${IP_SAMPLE_FILE}"
fi

JOB_ID=${SLURM_JOB_ID:-$$}
JOBTMP=/tmp/${JOB_ID}_chip_03
mkdir -p "${JOBTMP}"
chmod 700 "${JOBTMP}" || true

SUMMARY="${OUTROOT}/03_chip_peak_track_summary.${MODE_TAG}.tsv"
echo -e "ip_sample\tinput_sample\tmacs2_format\tremove_dup\tip_input_level\tinput_input_level\tip_in_bam\tinput_in_bam\tip_final_bam\tinput_final_bam\treads_ip_final\treads_input_final\tpeak_mode\tpeak_file\tpeak_count\tip_bw\tinput_bw\tlog2_bw" > "${SUMMARY}"

log "[START] 03 ChIP peak+track (REMOVE_DUP=${REMOVE_DUP}, mode=${MODE_TAG})"
log "[INFO] outroot=${OUTROOT} threads=${THREADS} mapq=${MAPQ} mode=${PEAK_MODE}"
log "[INFO] map_file=${MAP_FILE} blacklist=${BLACKLIST_BED} bamCompare=${HAVE_BAMCOMPARE}"

# -----------------------
# helper: choose input BAM by REMOVE_DUP
# - REMOVE_DUP=0 -> dedup_marked.bam (duplicates retained)
# - REMOVE_DUP=1 -> final.bam (duplicates removed in step02)
# -----------------------
choose_input_bam() {
  local sample="$1"
  local level_var="$2"

  local marked="${OUTROOT}/${sample}/align/${sample}.dedup_marked.bam"
  local final="${OUTROOT}/${sample}/align/${sample}.final.bam"

  if [[ "${REMOVE_DUP}" -eq 0 ]]; then
    [[ -s "${marked}" ]] || die "REMOVE_DUP=0 requires dedup_marked BAM, missing: ${marked}"
    printf -v "${level_var}" '%s' "dedup_marked"
    echo "${marked}"
  else
    [[ -s "${final}" ]] || die "REMOVE_DUP=1 requires final BAM, missing: ${final}"
    printf -v "${level_var}" '%s' "final_rmdup"
    echo "${final}"
  fi
}

# -----------------------
# helper: detect PE vs SE
# -----------------------
detect_macs2_format() {
  local bam="$1"
  local n
  n=$(samtools view -@ "${THREADS}" -c -f 0x1 "${bam}" 2>/dev/null || echo 0)
  if [[ "${n}" -gt 0 ]]; then
    echo "BAMPE"
  else
    echo "BAM"
  fi
}

# -----------------------
# helper: sanitize BAM
# - MAPQ + EXCLUDE_FLAG
# - chrM/MT + chrY/Y removal
# - blacklist subtraction
# - PE: name-sort + fixmate + coord-sort + final re-filter with -f0x2
# - SE: direct re-filter without -f0x2
# -----------------------
sanitize_bam() {
  local in_bam="$1"
  local out_bam="$2"
  local tmp_prefix="$3"
  local log_file="$4"
  local macs_fmt="$5"

  [[ -s "${in_bam}" ]] || die "Input BAM missing: ${in_bam}"
  [[ -s "${in_bam}.bai" ]] || samtools index -@ "${THREADS}" "${in_bam}"

  if [[ ! -s "${out_bam}" ]]; then
    local raw_bam="${tmp_prefix}.raw.bam"

    samtools view -@ "${THREADS}" -bh -q "${MAPQ}" -F "${EXCLUDE_FLAG}" "${in_bam}" \
    | samtools view -@ "${THREADS}" -h - \
    | awk 'BEGIN{OFS="\t"} /^@/ {print; next} { if($3!="chrM" && $3!="MT" && $3!="chrY" && $3!="Y") print }' \
    | samtools view -@ "${THREADS}" -bh - \
    | bedtools intersect -abam - -b "${BLACKLIST_BED}" -v \
    | samtools sort -@ "${THREADS}" -T "${tmp_prefix}.rawsort" -o "${raw_bam}" - \
      1>/dev/null 2>>"${log_file}"

    if [[ "${macs_fmt}" == "BAMPE" ]]; then
      local ns_bam="${tmp_prefix}.ns.bam"
      local fm_bam="${tmp_prefix}.fixmate.bam"
      local ps_bam="${tmp_prefix}.ps.bam"

      samtools sort -@ "${THREADS}" -n -T "${tmp_prefix}.ns" -o "${ns_bam}" "${raw_bam}" 1>/dev/null 2>>"${log_file}"
      samtools fixmate -@ "${THREADS}" -m "${ns_bam}" "${fm_bam}" 1>/dev/null 2>>"${log_file}"
      samtools sort -@ "${THREADS}" -T "${tmp_prefix}.ps" -o "${ps_bam}" "${fm_bam}" 1>/dev/null 2>>"${log_file}"

      samtools view -@ "${THREADS}" -bh -q "${MAPQ}" -F "${EXCLUDE_FLAG}" -f 0x2 "${ps_bam}" \
      | samtools sort -@ "${THREADS}" -T "${tmp_prefix}.final" -o "${out_bam}" - \
        1>/dev/null 2>>"${log_file}"

      rm -f "${ns_bam}" "${fm_bam}" "${ps_bam}" || true
    else
      samtools view -@ "${THREADS}" -bh -q "${MAPQ}" -F "${EXCLUDE_FLAG}" "${raw_bam}" \
      | samtools sort -@ "${THREADS}" -T "${tmp_prefix}.final" -o "${out_bam}" - \
        1>/dev/null 2>>"${log_file}"
    fi

    samtools index -@ "${THREADS}" "${out_bam}" 1>/dev/null 2>>"${log_file}"
    rm -f "${raw_bam}" || true
  else
    [[ -s "${out_bam}.bai" ]] || samtools index -@ "${THREADS}" "${out_bam}" 1>/dev/null 2>>"${log_file}"
  fi
}

while IFS=$'\t' read -r ip ctrl extra; do
  ip="${ip%$'\r'}"
  ctrl="${ctrl%$'\r'}"

  [[ -z "${ip}" || "${ip}" =~ ^# ]] && continue
  [[ -z "${ctrl}" ]] && continue

  if [[ -n "${IP_SAMPLE_FILE}" && -z "${ALLOW_IP[${ip}]:-}" ]]; then
    continue
  fi

  IP_INPUT_LEVEL=""
  CTRL_INPUT_LEVEL=""
  IP_IN_BAM=$(choose_input_bam "${ip}" IP_INPUT_LEVEL)
  CTRL_IN_BAM=$(choose_input_bam "${ctrl}" CTRL_INPUT_LEVEL)

  IP_FMT=$(detect_macs2_format "${IP_IN_BAM}")
  CTRL_FMT=$(detect_macs2_format "${CTRL_IN_BAM}")
  [[ "${IP_FMT}" == "${CTRL_FMT}" ]] || die "Format mismatch IP(${ip})=${IP_FMT}, INPUT(${ctrl})=${CTRL_FMT}"
  MACS_FMT="${IP_FMT}"

  SD="${OUTROOT}/${ip}"
  mkdir -p "${SD}/"{bam,peaks,tracks,qc,logs}

  IP_FINAL="${SD}/bam/${ip}.final.blacklist.${MODE_TAG}.bam"
  CTRL_FINAL="${SD}/bam/${ctrl}.final.blacklist.${MODE_TAG}.bam"

  PEAK_PREFIX="${SD}/peaks/${ip}.macs2.${MODE_TAG}"
  if [[ "${PEAK_MODE}" == "broad" ]]; then
    PEAK_FILE="${PEAK_PREFIX}_peaks.broadPeak"
  else
    PEAK_FILE="${PEAK_PREFIX}_peaks.narrowPeak"
  fi

  IP_BW="${SD}/tracks/${ip}.CPM.${MODE_TAG}.bw"
  CTRL_BW="${SD}/tracks/${ctrl}.CPM.${MODE_TAG}.bw"
  LOG2_BW="${SD}/tracks/${ip}.vs.${ctrl}.log2.${MODE_TAG}.bw"

  TMP="${JOBTMP}/${ip}"
  mkdir -p "${TMP}"
  PAIR_LOG="${SD}/logs/${ip}.pair.${MODE_TAG}.stderr.log"

  log "[PAIR] IP=${ip} INPUT=${ctrl} fmt=${MACS_FMT}"

  sanitize_bam "${IP_IN_BAM}" "${IP_FINAL}" "${TMP}/ip" "${PAIR_LOG}" "${MACS_FMT}"
  sanitize_bam "${CTRL_IN_BAM}" "${CTRL_FINAL}" "${TMP}/ctrl" "${PAIR_LOG}" "${MACS_FMT}"

  READS_IP=$(samtools view -@ "${THREADS}" -c "${IP_FINAL}")
  READS_CTRL=$(samtools view -@ "${THREADS}" -c "${CTRL_FINAL}")
  [[ "${READS_IP}" -gt 0 ]] || die "IP final BAM has 0 reads: ${IP_FINAL}"
  [[ "${READS_CTRL}" -gt 0 ]] || die "Input final BAM has 0 reads: ${CTRL_FINAL}"

  MACS_DUP_OPT=()
  if [[ "${REMOVE_DUP}" -eq 0 ]]; then
    MACS_DUP_OPT=(--keep-dup all)
  fi

  if [[ ! -s "${PEAK_FILE}" ]]; then
    if [[ "${PEAK_MODE}" == "broad" ]]; then
      macs2 callpeak \
        -t "${IP_FINAL}" -c "${CTRL_FINAL}" \
        -f "${MACS_FMT}" -g "${GENOME_SIZE}" \
        -q "${MACS_Q}" \
        --broad --broad-cutoff 0.1 \
        "${MACS_DUP_OPT[@]}" \
        -n "${ip}.macs2.${MODE_TAG}" --outdir "${SD}/peaks" \
        1>/dev/null 2>"${SD}/logs/${ip}.macs2.${MODE_TAG}.stderr.log"
    else
      macs2 callpeak \
        -t "${IP_FINAL}" -c "${CTRL_FINAL}" \
        -f "${MACS_FMT}" -g "${GENOME_SIZE}" \
        -q "${MACS_Q}" \
        --call-summits \
        "${MACS_DUP_OPT[@]}" \
        -n "${ip}.macs2.${MODE_TAG}" --outdir "${SD}/peaks" \
        1>/dev/null 2>"${SD}/logs/${ip}.macs2.${MODE_TAG}.stderr.log"
    fi
  fi

  PEAKS_N=0
  [[ -s "${PEAK_FILE}" ]] && PEAKS_N=$(wc -l < "${PEAK_FILE}" | tr -d ' ')

  BC_DUP_OPT=()
  if [[ "${REMOVE_DUP}" -eq 1 ]]; then
    BC_DUP_OPT=(--ignoreDuplicates)
  fi

  if [[ ! -s "${IP_BW}" ]]; then
    bamCoverage \
      -b "${IP_FINAL}" -o "${IP_BW}" \
      --binSize "${BW_BIN}" \
      --normalizeUsing CPM \
      --numberOfProcessors "${THREADS}" \
      "${BC_DUP_OPT[@]}" \
      1>/dev/null 2>"${SD}/logs/${ip}.bamCoverage.${MODE_TAG}.stderr.log"
  fi

  if [[ ! -s "${CTRL_BW}" ]]; then
    bamCoverage \
      -b "${CTRL_FINAL}" -o "${CTRL_BW}" \
      --binSize "${BW_BIN}" \
      --normalizeUsing CPM \
      --numberOfProcessors "${THREADS}" \
      "${BC_DUP_OPT[@]}" \
      1>/dev/null 2>"${SD}/logs/${ctrl}.bamCoverage.${MODE_TAG}.stderr.log"
  fi

  LOG2_OUT="NA"
  if [[ "${HAVE_BAMCOMPARE}" -eq 1 ]]; then
    if [[ ! -s "${LOG2_BW}" ]]; then
      bamCompare \
        -b1 "${IP_FINAL}" -b2 "${CTRL_FINAL}" \
        -o "${LOG2_BW}" \
        --binSize "${BW_BIN}" \
        --operation log2 \
        --normalizeUsing CPM \
        --pseudocount 1 \
        --numberOfProcessors "${THREADS}" \
        --skipNonCoveredRegions \
        1>/dev/null 2>"${SD}/logs/${ip}.bamCompare.${MODE_TAG}.stderr.log"
    fi
    LOG2_OUT="${LOG2_BW}"
  fi

  echo -e "${ip}\t${ctrl}\t${MACS_FMT}\t${REMOVE_DUP}\t${IP_INPUT_LEVEL}\t${CTRL_INPUT_LEVEL}\t${IP_IN_BAM}\t${CTRL_IN_BAM}\t${IP_FINAL}\t${CTRL_FINAL}\t${READS_IP}\t${READS_CTRL}\t${PEAK_MODE}\t${PEAK_FILE}\t${PEAKS_N}\t${IP_BW}\t${CTRL_BW}\t${LOG2_OUT}" >> "${SUMMARY}"
  log "[DONE] ${ip} peaks=${PEAKS_N}"
done < "${MAP_FILE}"

rm -rf "${JOBTMP}" || true
log "[ALL DONE] summary=${SUMMARY}"
