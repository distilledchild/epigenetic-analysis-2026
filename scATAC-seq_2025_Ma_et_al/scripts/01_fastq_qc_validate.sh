#!/usr/bin/env bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 01_scATAC_fastq_qc
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.slurm.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.slurm.err

set -euo pipefail

############################################
# 01_scATAC_fastq_qc (PE, step-01)
# - gzip integrity
# - read count equality (lines/4) for R1/R2
# - header pairing check (normalized IDs, sampled)
# - read length stats (sampled)
# - optional: seqkit stats, fastqc, multiqc
#
# Inputs:
#   BASE/SRA/fastq/${SRR}_1.fastq.gz, ${SRR}_2.fastq.gz
#   BASE/SRA/run_ids/runs_pfc_mc.txt
#
# Outputs:
#   BASE/01_qc/fastq_qc_summary.tsv
#   BASE/01_qc/seqkit_stats.txt (optional)
#   BASE/01_qc/fastqc/* (optional)
#   BASE/99_logs/01_scATAC_fastq_qc.<timestamp>.log
############################################

# -----------------------------
# Conda (ISAAC anaconda3/2024.*)
# -----------------------------
ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"

module purge
module load anaconda3/2024.06

export target_platform="${target_platform:-linux-64}"

# conda should exist after module load
if ! command -v conda >/dev/null 2>&1; then
  echo "[FATAL] conda not found after module load anaconda3/2024.06"
  echo "[FATAL] PATH=${PATH}"
  exit 1
fi

# shellcheck disable=SC1090
set +u
source "/sw/isaac/applications/anaconda3/2021.05/rhel8_gcc10.2.0/anaconda3-2021.05/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u


# -----------------------------
# Config
# -----------------------------
THREADS="${THREADS:-12}"

BASE="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq"
FASTQ_DIR="${BASE}/SRA/fastq"
RUN_LIST="${BASE}/SRA/run_ids/runs_pfc_mc.txt"

OUT_DIR="${BASE}/01_qc"
LOG_DIR="${BASE}/99_logs"
mkdir -p "${OUT_DIR}" "${LOG_DIR}"

# Sampling parameters
PAIR_CHECK_N="${PAIR_CHECK_N:-5000}"
LEN_CHECK_N="${LEN_CHECK_N:-5000}"

# Optional heavy QC toggle
RUN_FASTQC="${RUN_FASTQC:-0}"     # 1 to enable fastqc/multiqc
FASTQC_THREADS="${FASTQC_THREADS:-8}"

timestamp() { date +"%Y-%m-%d_%H%M%S"; }
ts_human() { date +"%Y-%m-%d %H:%M:%S"; }
die() { echo "[$(ts_human)] [ERROR] $*" >&2; exit 1; }
need_cmd() { command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"; }

LOG="${LOG_DIR}/01_scATAC_fastq_qc.$(timestamp).log"
exec > >(tee "${LOG}") 2>&1

echo "[$(ts_human)] [INFO] Job started"
echo "[$(ts_human)] [INFO] SLURM_JOB_ID=${SLURM_JOB_ID:-NA}"
echo "[$(ts_human)] [INFO] BASE=${BASE}"
echo "[$(ts_human)] [INFO] FASTQ_DIR=${FASTQ_DIR}"
echo "[$(ts_human)] [INFO] RUN_LIST=${RUN_LIST}"
echo "[$(ts_human)] [INFO] OUT_DIR=${OUT_DIR}"
echo "[$(ts_human)] [INFO] LOG=${LOG}"
echo "[$(ts_human)] [INFO] THREADS=${THREADS}"
echo "[$(ts_human)] [INFO] PAIR_CHECK_N=${PAIR_CHECK_N}, LEN_CHECK_N=${LEN_CHECK_N}"
echo "[$(ts_human)] [INFO] RUN_FASTQC=${RUN_FASTQC}, FASTQC_THREADS=${FASTQC_THREADS}"
echo "[$(ts_human)] [INFO] CONDA_PREFIX=${CONDA_PREFIX:-NA}"
echo

[[ -d "${FASTQ_DIR}" ]] || die "FASTQ_DIR not found: ${FASTQ_DIR}"
[[ -f "${RUN_LIST}" ]] || die "RUN_LIST not found: ${RUN_LIST}"

need_cmd gzip
need_cmd zcat
need_cmd awk
need_cmd sed
need_cmd head
need_cmd wc
need_cmd paste
need_cmd cut
need_cmd sort
need_cmd tr

# Normalize header:
# - remove leading '@'
# - strip after whitespace
# - strip trailing /1 or /2
normalize_headers() {
  sed -e 's/^@//' -e 's/[[:space:]].*$//' -e 's/\/1$//' -e 's/\/2$//'
}

SUMMARY="${OUT_DIR}/fastq_qc_summary.tsv"
echo -e "SRR\tgzip_R1\tgzip_R2\treads_R1\treads_R2\tpairing_headers_OK\tlenR1_min\tlenR1_mean\tlenR1_max\tlenR2_min\tlenR2_mean\tlenR2_max" > "${SUMMARY}"

# Read SRRs robustly:
# - remove CR (\r)
# - skip empty lines
# - skip comments (#)
mapfile -t SRRS < <(sed 's/\r$//' "${RUN_LIST}" | awk 'NF && $1 !~ /^#/' )

[[ "${#SRRS[@]}" -gt 0 ]] || die "No SRRs found in ${RUN_LIST}"

echo "[$(ts_human)] [INFO] Runs loaded: ${#SRRS[@]}"
printf '%s\n' "${SRRS[@]}" | sed 's/^/[INFO]   /'
echo

for SRR in "${SRRS[@]}"; do
  R1="${FASTQ_DIR}/${SRR}_1.fastq.gz"
  R2="${FASTQ_DIR}/${SRR}_2.fastq.gz"
  [[ -f "${R1}" ]] || die "Missing R1: ${R1}"
  [[ -f "${R2}" ]] || die "Missing R2: ${R2}"

  echo "============================================================"
  echo "[$(ts_human)] [RUN] ${SRR}"
  echo "R1=${R1}"
  echo "R2=${R2}"
  echo "============================================================"

  # 1) gzip integrity
  echo "[$(ts_human)] [STEP] gzip integrity..."
  gzip -t "${R1}" && gz1="OK" || gz1="BAD"
  gzip -t "${R2}" && gz2="OK" || gz2="BAD"
  [[ "${gz1}" == "OK" ]] || die "gzip integrity failed: ${R1}"
  [[ "${gz2}" == "OK" ]] || die "gzip integrity failed: ${R2}"

  # 2) read counts
  echo "[$(ts_human)] [STEP] read counts (lines/4)..."
  L1=$(zcat "${R1}" | wc -l | tr -d ' ')
  L2=$(zcat "${R2}" | wc -l | tr -d ' ')
  (( L1 % 4 == 0 )) || die "R1 lines not divisible by 4: ${L1}"
  (( L2 % 4 == 0 )) || die "R2 lines not divisible by 4: ${L2}"
  N1=$((L1/4))
  N2=$((L2/4))
  echo "R1 reads=${N1}"
  echo "R2 reads=${N2}"
  [[ "${N1}" -eq "${N2}" ]] || die "Pair count mismatch for ${SRR}: R1=${N1}, R2=${N2}"

  # 3) header pairing (sample)
  echo "[$(ts_human)] [STEP] header pairing (sample first ${PAIR_CHECK_N})..."
  set +e
  mismatch_line=$(
    paste \
      <(zcat "${R1}" | sed -n '1~4p' | head -n "${PAIR_CHECK_N}" | cut -d' ' -f1 | normalize_headers) \
      <(zcat "${R2}" | sed -n '1~4p' | head -n "${PAIR_CHECK_N}" | cut -d' ' -f1 | normalize_headers) \
    | awk '{ if ($1 != $2) { print "Mismatch:", $1, $2; exit 1 } }'
  )
  rc=$?
  set -e

  if [[ $rc -eq 0 ]]; then
    pair_ok="YES"
    echo "[$(ts_human)] [OK] header pairing matched (sampled)."
  else
    echo "[$(ts_human)] [ERROR] header pairing mismatch detected: ${mismatch_line}"
    die "Header pairing failed for ${SRR}"
  fi

  # 4) length stats (sample)
  echo "[$(ts_human)] [STEP] read length stats (sample ${LEN_CHECK_N})..."
  read len1_min len1_mean len1_max < <(
    zcat "${R1}" | sed -n '2~4p' | head -n "${LEN_CHECK_N}" \
      | awk '{l=length($0); sum+=l; if(min==""||l<min)min=l; if(max==""||l>max)max=l; n+=1}
             END{ if(n==0)print "NA NA NA"; else printf "%d %.2f %d\n", min, sum/n, max }'
  )
  read len2_min len2_mean len2_max < <(
    zcat "${R2}" | sed -n '2~4p' | head -n "${LEN_CHECK_N}" \
      | awk '{l=length($0); sum+=l; if(min==""||l<min)min=l; if(max==""||l>max)max=l; n+=1}
             END{ if(n==0)print "NA NA NA"; else printf "%d %.2f %d\n", min, sum/n, max }'
  )

  echo "R1 length: min=${len1_min}, mean=${len1_mean}, max=${len1_max}"
  echo "R2 length: min=${len2_min}, mean=${len2_mean}, max=${len2_max}"

  echo -e "${SRR}\t${gz1}\t${gz2}\t${N1}\t${N2}\tYES\t${len1_min}\t${len1_mean}\t${len1_max}\t${len2_min}\t${len2_mean}\t${len2_max}" >> "${SUMMARY}"
done

echo
echo "[$(ts_human)] [INFO] Summary TSV written: ${SUMMARY}"

# Optional: seqkit stats
if command -v seqkit >/dev/null 2>&1; then
  echo "[$(ts_human)] [INFO] seqkit found. Writing stats..."
  SEQKIT_OUT="${OUT_DIR}/seqkit_stats.txt"
  : > "${SEQKIT_OUT}"
  for SRR in "${SRRS[@]}"; do
    seqkit stats "${FASTQ_DIR}/${SRR}_1.fastq.gz" >> "${SEQKIT_OUT}"
    seqkit stats "${FASTQ_DIR}/${SRR}_2.fastq.gz" >> "${SEQKIT_OUT}"
  done
  echo "[$(ts_human)] [INFO] seqkit stats: ${SEQKIT_OUT}"
else
  echo "[$(ts_human)] [INFO] seqkit not found. Skipping."
fi

# Optional: FastQC + MultiQC (heavy)
if [[ "${RUN_FASTQC}" == "1" ]]; then
  if command -v fastqc >/dev/null 2>&1; then
    echo "[$(ts_human)] [INFO] fastqc found. Running..."
    FASTQC_DIR="${OUT_DIR}/fastqc"
    mkdir -p "${FASTQC_DIR}"
    fastqc -t "${FASTQC_THREADS}" -o "${FASTQC_DIR}" "${FASTQ_DIR}"/*.fastq.gz
    echo "[$(ts_human)] [INFO] FastQC outputs: ${FASTQC_DIR}"
  else
    echo "[$(ts_human)] [WARN] fastqc not found. Skipping."
  fi

  if command -v multiqc >/dev/null 2>&1; then
    echo "[$(ts_human)] [INFO] multiqc found. Running..."
    multiqc -o "${OUT_DIR}" "${OUT_DIR}" >/dev/null 2>&1 || true
    echo "[$(ts_human)] [INFO] MultiQC report (if generated) in: ${OUT_DIR}"
  else
    echo "[$(ts_human)] [WARN] multiqc not found. Skipping."
  fi
else
  echo "[$(ts_human)] [INFO] RUN_FASTQC=0, skipping FastQC/MultiQC."
fi

echo "[$(ts_human)] [DONE] 01_scATAC_fastq_qc finished."
EOF

