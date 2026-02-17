#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 71:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 03_chip_peaks_tracks_summary_se
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.err

set -euo pipefail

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
GSIZE=${GSIZE:-2.5e9}
SAMPLE_FILE=${SAMPLE_FILE:-""}
# Optional TSV: sample<TAB>control_sample (overrides default mapping)
CONTROL_MAP=${CONTROL_MAP:-""}
# narrow or broad
PEAK_MODE=${PEAK_MODE:-narrow}

# Default: IP samples only
if [[ -n "${SAMPLE_FILE}" ]]; then
  [[ -s "${SAMPLE_FILE}" ]] || die "SAMPLE_FILE not found or empty: ${SAMPLE_FILE}"
  mapfile -t SAMPLES < <(awk 'NF>0 && $1!~ /^#/{print $1}' "${SAMPLE_FILE}")
else
  SAMPLES=(
    SRR2060204 SRR2060190 SRR2060192 SRR2060194 SRR2060202
    SRR2060196 SRR2060198 SRR2060200 SRR2060188
  )
fi

[[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples provided"

declare -A CTRL_OF
# Default IP->Input mapping from GSE69772 metadata
CTRL_OF[SRR2060204]=SRR2060203
CTRL_OF[SRR2060190]=SRR2060189
CTRL_OF[SRR2060192]=SRR2060191
CTRL_OF[SRR2060194]=SRR2060193
CTRL_OF[SRR2060202]=SRR2060201
CTRL_OF[SRR2060196]=SRR2060195
CTRL_OF[SRR2060198]=SRR2060197
CTRL_OF[SRR2060200]=SRR2060199
CTRL_OF[SRR2060188]=SRR2060187

if [[ -n "${CONTROL_MAP}" ]]; then
  [[ -s "${CONTROL_MAP}" ]] || die "CONTROL_MAP not found or empty: ${CONTROL_MAP}"
  while IFS=$'\t' read -r sample ctrl extra; do
    [[ -z "${sample}" || "${sample}" =~ ^# ]] && continue
    [[ -z "${ctrl}" ]] && continue
    CTRL_OF["${sample}"]="${ctrl}"
  done < "${CONTROL_MAP}"
fi

command -v macs2 >/dev/null 2>&1 || die "macs2 not found"
command -v samtools >/dev/null 2>&1 || die "samtools not found"

HAVE_BAMCOV=0
if command -v bamCoverage >/dev/null 2>&1; then
  HAVE_BAMCOV=1
fi

mkdir -p "${OUTROOT}" "${OUTROOT}/../99_logs" 2>/dev/null || true
SUMMARY="${OUTROOT}/03_peaks_tracks_summary.tsv"
echo -e "sample\tip_bam\tcontrol_sample\tcontrol_bam\tmapped_final\tpeak_mode\tpeaks_called\tbigwig" > "${SUMMARY}"

log "[START] 03 PEAKS+TRACKS (SE)"
log "[INFO] samples=${#SAMPLES[@]} threads=${THREADS} gsize=${GSIZE}"
log "[INFO] peak_mode=${PEAK_MODE} bamCoverage=${HAVE_BAMCOV}"

for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"
  mkdir -p "${OUT}/"{logs,peaks,tracks,qc,tmp,align}

  LOGFILE="${OUT}/logs/03_peaks_tracks_summary.${s}.log"

  (
    exec > >(tee -a "${LOGFILE}") 2>&1
    trap 'onerr ${LINENO} "$BASH_COMMAND"' ERR

    BAM_IN="${OUT}/align/${s}.final.bam"
    [[ -s "${BAM_IN}" ]] || die "Missing final BAM: ${BAM_IN} (run 02 first)"

    mapped_final=$(samtools view -@ "${THREADS}" -c -F 4 "${BAM_IN}")
    [[ "${mapped_final}" -gt 0 ]] || die "0 mapped reads in ${BAM_IN}"

    CTRL_SAMPLE="${CTRL_OF[${s}]:-NA}"
    CTRL_BAM="NA"
    MACS2_CONTROL_ARG=""

    if [[ "${CTRL_SAMPLE}" != "NA" ]]; then
      CTRL_BAM="${OUTROOT}/${CTRL_SAMPLE}/align/${CTRL_SAMPLE}.final.bam"
      [[ -s "${CTRL_BAM}" ]] || die "Control BAM missing: ${CTRL_BAM}"
      MACS2_CONTROL_ARG="-c '${CTRL_BAM}'"
    fi

    log "============================================================"
    log "[SAMPLE] ${s}"
    log "[IP] ${BAM_IN}"
    log "[CTRL] ${CTRL_SAMPLE}"
    log "============================================================"

    if [[ "${PEAK_MODE}" == "broad" ]]; then
      eval "macs2 callpeak -t '${BAM_IN}' ${MACS2_CONTROL_ARG} -f BAM -n '${s}' -g ${GSIZE} --broad --broad-cutoff 0.1 -q 0.01 --outdir '${OUT}/peaks'"
      PEAK_FILE="${OUT}/peaks/${s}_peaks.broadPeak"
    else
      eval "macs2 callpeak -t '${BAM_IN}' ${MACS2_CONTROL_ARG} -f BAM -n '${s}' -g ${GSIZE} -q 0.01 --keep-dup all --outdir '${OUT}/peaks'"
      PEAK_FILE="${OUT}/peaks/${s}_peaks.narrowPeak"
    fi

    peaks_n=0
    [[ -s "${PEAK_FILE}" ]] && peaks_n=$(wc -l < "${PEAK_FILE}")

    BW="NA"
    if [[ "${HAVE_BAMCOV}" -eq 1 ]]; then
      BW="${OUT}/tracks/${s}.CPM.bw"
      bamCoverage -b "${BAM_IN}" -o "${BW}" --normalizeUsing CPM -p "${THREADS}"
    fi

    echo -e "${s}\t${BAM_IN}\t${CTRL_SAMPLE}\t${CTRL_BAM}\t${mapped_final}\t${PEAK_MODE}\t${peaks_n}\t${BW}" >> "${SUMMARY}"
    log "[DONE] ${s} peaks=${peaks_n}"
  )
done

log "[ALL DONE] 03 complete"
log "[SUMMARY] ${SUMMARY}"
