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
#SBATCH -J 03_peaks_tracks_summary

set -euo pipefail

# ===== conda activate =====
ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"

module purge
module load anaconda3/2021.05
export target_platform="${target_platform:-linux-64}"

set +u
source "/sw/isaac/applications/anaconda3/2021.05/rhel8_gcc10.2.0/anaconda3-2021.05/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

ts(){ date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
run(){ log "[RUN] $*"; eval "$@"; }

# ===== config =====
THREADS=12
OUTROOT="./out_atac_rn7_pe"
GSIZE="2.5e9"

SAMPLES=(
  "SRR13307053"
  "SRR13307057"
  "SRR13307077"
  "SRR13307081"
)

region_of () {
  case "$1" in
    SRR13307077|SRR13307053) echo "PFC" ;;
    SRR13307081|SRR13307057) echo "Motor" ;;
    *) echo "NA" ;;
  esac
}

command -v macs2 >/dev/null 2>&1 || die "macs2 not found"
command -v samtools >/dev/null 2>&1 || die "samtools not found"

HAVE_BAMCOV=0
command -v bamCoverage >/dev/null 2>&1 && HAVE_BAMCOV=1

SUMMARY="${OUTROOT}/summary_4samples.tsv"
mkdir -p "${OUTROOT}"
echo -e "sample\tregion\tfinal_bam\tmapped_final\tpeaks_narrow\tbigwig" > "${SUMMARY}"

log "[START] 03 PEAKS + TRACKS + SUMMARY (PE)"
log "[INFO] OUTROOT=${OUTROOT}"
log "[INFO] THREADS=${THREADS}"
log "[INFO] GSIZE=${GSIZE}"
log "[INFO] bamCoverage=${HAVE_BAMCOV}"
log "[INFO] Summary will be written: ${SUMMARY}"

for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"
  mkdir -p "${OUT}"/{logs,peaks,tracks,qc,tmp,align}

  LOGFILE="${OUT}/logs/03_peaks_tracks_summary.${s}.log"

  {
    log "============================================================"
    log "[SAMPLE] ${s}  region=$(region_of "${s}")"
    log "============================================================"

    BAM_IN="${OUT}/align/${s}.final.bam"
    [[ -s "${BAM_IN}" ]] || die "Missing or empty final BAM: ${BAM_IN} (run 02 first)"
    BAM_IN="$(readlink -f "${BAM_IN}")"
    log "[INPUT] ${BAM_IN}"

    mapped_final="$(samtools view -@ "${THREADS}" -c -F 4 "${BAM_IN}")"
    log "[QC] mapped_final=${mapped_final}"
    [[ "${mapped_final}" -gt 0 ]] || die "final.bam has 0 mapped reads: ${BAM_IN}"

    log "[PEAKS] MACS2 callpeak (BAMPE)"
    run "macs2 callpeak -t '${BAM_IN}' -f BAMPE -n '${s}' -g ${GSIZE} --nomodel -q 0.01 -B --outdir '${OUT}/peaks'"

    NARROW="${OUT}/peaks/${s}_peaks.narrowPeak"
    peaks_n=0
    if [[ -f "${NARROW}" ]]; then
      peaks_n="$(wc -l < "${NARROW}")"
    fi

    BW="NA"
    if [[ "${HAVE_BAMCOV}" -eq 1 ]]; then
      BW="${OUT}/tracks/${s}.CPM.bw"
      log "[TRACK] bamCoverage CPM -> ${BW}"
      run "bamCoverage -b '${BAM_IN}' -o '${BW}' --normalizeUsing CPM -p ${THREADS}"
    else
      log "[WARN] bamCoverage not found; skipping bigWig"
    fi

    echo -e "${s}\t$(region_of "${s}")\t${BAM_IN}\t${mapped_final}\t${peaks_n}\t${BW}" >> "${SUMMARY}"
    log "[DONE] 03 for ${s}"
  } 2>&1 | tee -a "${LOGFILE}"

done

log "[ALL DONE] 03 complete."
log "[SUMMARY] ${SUMMARY}"
log "[TIP] column -t ${SUMMARY} | less -S"


