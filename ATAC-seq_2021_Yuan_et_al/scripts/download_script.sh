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
#SBATCH -J fix_fastq_pe_all_from_sra

set -euo pipefail

############################################
# fix_fastq_pe_all_from_sra.sh
# - run in ATAC-seq directory
# - auto-find .sra for 4 SRR samples
# - fasterq-dump -> SRR_1.fastq.gz / SRR_2.fastq.gz
# - verify PE pairing by read IDs
############################################

# ===== conda activate =====
module purge
module load anaconda3/2021.05

ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"
export target_platform="${target_platform:-linux-64}"

set +u
source "/sw/isaac/applications/anaconda3/2021.05/rhel8_gcc10.2.0/anaconda3-2021.05/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

ts(){ date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
run(){ log "[RUN] $*"; eval "$@"; }

# ===== settings =====
THREADS="${THREADS:-12}"
OUT_FASTQ_ROOT="./fastq_download"
PE_CHECK_READS="${PE_CHECK_READS:-200000}"   # check first N reads
SAMPLES=( "SRR13307053" "SRR13307057" "SRR13307077" "SRR13307081" )

# tools
command -v fasterq-dump >/dev/null 2>&1 || die "fasterq-dump not found (SRA toolkit missing in env)"
command -v vdb-validate >/dev/null 2>&1 || log "[WARN] vdb-validate not found (skip validate)"
command -v pigz >/dev/null 2>&1 || die "pigz not found"
command -v zcat >/dev/null 2>&1 || die "zcat not found"

mkdir -p "${OUT_FASTQ_ROOT}"

log "[START] Build PE FASTQ from SRA (auto-find .sra)"
log "[INFO] OUT_FASTQ_ROOT=${OUT_FASTQ_ROOT}"
log "[INFO] THREADS=${THREADS}"
log "[INFO] PE_CHECK_READS=${PE_CHECK_READS}"

find_sra_for_sample() {
  local s="$1"
  # search within current ATAC-seq directory, limited depth-ish by pruning common heavy dirs
  # prefer exact match: */SRRxxxxxxx.sra or */SRRxxxxxxx/*.sra
  local hit
  hit="$(find . \
      \( -path "./out_*" -o -path "./**/out_*" -o -path "./tmp*" -o -path "./**/tmp*" \) -prune -o \
      -type f -name "${s}.sra" -print -quit 2>/dev/null || true)"
  if [[ -z "${hit}" ]]; then
    # fallback: any .sra file containing sample name
    hit="$(find . \
        \( -path "./out_*" -o -path "./**/out_*" -o -path "./tmp*" -o -path "./**/tmp*" \) -prune -o \
        -type f -name "*.sra" -print 2>/dev/null | grep -m1 -F "${s}" || true)"
  fi
  echo "${hit}"
}

extract_id_stream() {
  # read FASTQ from stdin, print read IDs (without leading @ and without trailing /1 or /2)
  # only header lines: 1st of each 4
  # normalize spaces + keep first token
  sed -n '1~4p' \
    | awk '{
        gsub(/^@/,"",$1);
        gsub(/\/[12]$/,"",$1);
        print $1
      }'
}

pe_check() {
  local fq1="$1"
  local fq2="$2"
  local n="$3"

  # compare first n read IDs from each file
  # If mismatch -> fail
  diff -q \
    <(zcat "${fq1}" | head -n $((n*4)) | extract_id_stream) \
    <(zcat "${fq2}" | head -n $((n*4)) | extract_id_stream) \
    >/dev/null
}

for s in "${SAMPLES[@]}"; do
  log "============================================================"
  log "[SAMPLE] ${s}"
  log "============================================================"

  sra_path="$(find_sra_for_sample "${s}")"
  [[ -n "${sra_path}" ]] || die "Cannot find .sra for ${s} under current directory ($(pwd))"

  log "[SRA] ${sra_path}"

  outdir="${OUT_FASTQ_ROOT}/${s}"
  tmpdir="${outdir}/tmp_fasterq"
  mkdir -p "${outdir}" "${tmpdir}"

  fq1="${outdir}/${s}_1.fastq"
  fq2="${outdir}/${s}_2.fastq"
  fq1gz="${outdir}/${s}_1.fastq.gz"
  fq2gz="${outdir}/${s}_2.fastq.gz"

  # clean old partials
  rm -f "${fq1}" "${fq2}" "${fq1gz}" "${fq2gz}"

  # optional validate
  if command -v vdb-validate >/dev/null 2>&1; then
    log "[VALIDATE] vdb-validate ${sra_path}"
    run "vdb-validate '${sra_path}' || true"
  fi

  # fasterq-dump produces files into -O directory
  # Use a dedicated temp dir then move to final names to avoid partials
  log "[FASTERQ] fasterq-dump --split-files"
  run "fasterq-dump '${sra_path}' --split-files -e ${THREADS} -O '${tmpdir}'"

  # expected output names: SRRxxxxxxx_1.fastq and _2.fastq inside tmpdir
  [[ -f "${tmpdir}/${s}_1.fastq" ]] || die "Missing output: ${tmpdir}/${s}_1.fastq"
  [[ -f "${tmpdir}/${s}_2.fastq" ]] || die "Missing output: ${tmpdir}/${s}_2.fastq"

  # move to stable location
  run "mv -f '${tmpdir}/${s}_1.fastq' '${fq1}'"
  run "mv -f '${tmpdir}/${s}_2.fastq' '${fq2}'"

  # compress
  log "[GZIP] pigz"
  run "pigz -p ${THREADS} '${fq1}'"
  run "pigz -p ${THREADS} '${fq2}'"

  [[ -f "${fq1gz}" ]] || die "Missing gz: ${fq1gz}"
  [[ -f "${fq2gz}" ]] || die "Missing gz: ${fq2gz}"

  # PE pairing check
  log "[PE-CHECK] diff first ${PE_CHECK_READS} read IDs (R1 vs R2)"
  if pe_check "${fq1gz}" "${fq2gz}" "${PE_CHECK_READS}"; then
    log "[PE-CHECK] OK"
  else
    die "PE-CHECK failed: R1/R2 IDs mismatch for ${s}"
  fi

  # cleanup tmpdir
  rm -rf "${tmpdir}"

  log "[DONE] ${s} -> ${fq1gz} / ${fq2gz}"
done

log "[ALL DONE] PE FASTQ ready under ${OUT_FASTQ_ROOT}/SRR*/"

