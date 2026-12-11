#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ATAC-seq/%j.log
#SBATCH -J 01_qc_trim_pe

set -euo pipefail

############################################
# 01_qc_trim_pe.sh (PE)
# - Pairing check (normalized read IDs)
# - fastp trimming (R1/R2)
# - optional FastQC + MultiQC
# Output: ./out_atac_rn7_pe/<sample>/{qc_raw,trim,qc_trim,logs,tmp}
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

# ===== config =====
THREADS="${THREADS:-12}"
FASTQ_DIR="./fastq_download"
OUTROOT="./out_atac_rn7_pe"

SAMPLES=(
  "SRR13307053"
  "SRR13307057"
  "SRR13307077"
  "SRR13307081"
)

# Pairing check: number of read headers to compare (fast + enough)
PE_CHECK_HEADERS="${PE_CHECK_HEADERS:-200000}"

ts(){ date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
run(){ log "[RUN] $*"; eval "$@"; }

need(){ command -v "$1" >/dev/null 2>&1 || die "$1 not found in PATH"; }

need fastp
need gzip
need zcat
need awk
need sed

HAVE_FASTQC=0; command -v fastqc  >/dev/null 2>&1 && HAVE_FASTQC=1
HAVE_MULTIQC=0; command -v multiqc >/dev/null 2>&1 && HAVE_MULTIQC=1

mkdir -p "${OUTROOT}"

log "[START] 01 QC + TRIM (PE)"
log "[INFO] FASTQ_DIR=${FASTQ_DIR}"
log "[INFO] OUTROOT=${OUTROOT}"
log "[INFO] THREADS=${THREADS}"
log "[INFO] fastqc=${HAVE_FASTQC} multiqc=${HAVE_MULTIQC}"
log "[INFO] PE_CHECK_HEADERS=${PE_CHECK_HEADERS}"

# Normalize FASTQ header to stable ID for pairing check:
# - take first token (before space)
# - strip leading '@'
# - strip trailing '/1' or '/2' if present
# - strip trailing '.1' or '.2' ONLY if it matches mate suffix pattern at end
#   (e.g., SRRxxxx.12345 -> keep; SRRxxxx/1 -> strip)
norm_id_stream () {
  # $1: gz fastq
  zcat "$1" \
    | sed -n '1~4p' \
    | head -n "${PE_CHECK_HEADERS}" \
    | awk '
      {
        id=$1;
        sub(/^@/,"",id);
        sub(/\/[12]$/,"",id);
        # if ends with ".1" or ".2" AND there is no other "." after SRR, do not strip blindly
        # safer: only strip ".1" or ".2" when it is clearly a mate suffix after a non-dot tail
        # Here we keep as-is; pairing should already match in your new files.
        print id
      }'
}

pair_check () {
  local r1="$1"
  local r2="$2"
  local tmp1="$3"
  local tmp2="$4"

  norm_id_stream "${r1}" > "${tmp1}"
  norm_id_stream "${r2}" > "${tmp2}"

  # quick sanity: same line count
  local n1 n2
  n1="$(wc -l < "${tmp1}")"
  n2="$(wc -l < "${tmp2}")"
  [[ "${n1}" -eq "${n2}" ]] || return 2

  # exact match check
  diff -q "${tmp1}" "${tmp2}" >/dev/null 2>&1
}

for s in "${SAMPLES[@]}"; do
  INDIR="${FASTQ_DIR}/${s}"
  R1="${INDIR}/${s}_R1.fq.gz"
  R2="${INDIR}/${s}_R2.fq.gz"

  [[ -d "${INDIR}" ]] || die "Missing sample dir: ${INDIR}"
  [[ -f "${R1}" ]] || die "Missing R1: ${R1}"
  [[ -f "${R2}" ]] || die "Missing R2: ${R2}"

  OUT="${OUTROOT}/${s}"
  mkdir -p "${OUT}"/{logs,tmp,qc_raw,trim,qc_trim}

  LOGFILE="${OUT}/logs/01_qc_trim.${s}.log"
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
    log "[R1] ${R1}"
    log "[R2] ${R2}"
    log "============================================================"

    # Pairing check (fast, headers only)
    log "[PE-CHECK] comparing first ${PE_CHECK_HEADERS} read IDs (normalized)"
    TMPID1="${OUT}/tmp/${s}.r1.ids.txt"
    TMPID2="${OUT}/tmp/${s}.r2.ids.txt"
    if pair_check "${R1}" "${R2}" "${TMPID1}" "${TMPID2}"; then
      log "[PE-CHECK] OK"
    else
      rc=$?
      if [[ $rc -eq 2 ]]; then
        die "PE-CHECK failed: header counts differ (R1 vs R2) for ${s}"
      else
        # show first mismatch line numbers (up to 5)
        log "[PE-CHECK] MISMATCH detected; showing first mismatches (up to 5)"
        paste "${TMPID1}" "${TMPID2}" | awk '($1!=$2){print NR "\t" $1 "\t" $2; c++; if(c==5) exit}' || true
        die "PE-CHECK failed: R1/R2 IDs mismatch for ${s}"
      fi
    fi

    # Raw FastQC (optional)
    if [[ "${HAVE_FASTQC}" -eq 1 ]]; then
      log "[FASTQC] raw"
      run "fastqc -t ${THREADS} -o '${OUT}/qc_raw' '${R1}' '${R2}'"
    else
      log "[FASTQC] not found; skipping raw fastqc"
    fi

    # fastp trimming (PE)
    TRIM1="${OUT}/trim/${s}.R1.trim.fq.gz"
    TRIM2="${OUT}/trim/${s}.R2.trim.fq.gz"
    JSON="${OUT}/trim/${s}.fastp.json"
    HTML="${OUT}/trim/${s}.fastp.html"

    log "[FASTP] trimming (PE) -> ${TRIM1}, ${TRIM2}"
    run "fastp \
      -i '${R1}' -I '${R2}' \
      -o '${TRIM1}' -O '${TRIM2}' \
      -w ${THREADS} \
      --detect_adapter_for_pe \
      --trim_poly_g \
      --cut_front --cut_tail \
      --cut_window_size 4 --cut_mean_quality 20 \
      --qualified_quality_phred 20 \
      --length_required 20 \
      --json '${JSON}' --html '${HTML}'"

    # Trimmed FastQC (optional)
    if [[ "${HAVE_FASTQC}" -eq 1 ]]; then
      log "[FASTQC] trimmed"
      run "fastqc -t ${THREADS} -o '${OUT}/qc_trim' '${TRIM1}' '${TRIM2}'"
    else
      log "[FASTQC] not found; skipping trimmed fastqc"
    fi

    # MultiQC per-sample (optional)
    if [[ "${HAVE_MULTIQC}" -eq 1 ]]; then
      log "[MULTIQC] per-sample"
      run "multiqc -q -o '${OUT}' '${OUT}/qc_raw' '${OUT}/qc_trim' '${OUT}/trim' || true"
    else
      log "[MULTIQC] not found; skipping per-sample multiqc"
    fi

    log "[DONE] 01 for ${s}"
  )
done

# MultiQC all samples (optional)
if [[ "${HAVE_MULTIQC}" -eq 1 ]]; then
  log "[MULTIQC] project-wide"
  run "multiqc -q -o '${OUTROOT}' '${OUTROOT}'/*/qc_raw '${OUTROOT}'/*/qc_trim '${OUTROOT}'/*/trim || true"
fi

log "[ALL DONE] 01 complete."
log "[OUTROOT] ${OUTROOT}"

