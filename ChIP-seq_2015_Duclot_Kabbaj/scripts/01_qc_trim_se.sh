#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 01_chip_qc_trim_se
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/ChIP-seq/99_logs/%x_%j.err

set -euo pipefail

# -------------------------
# Minimal logger + crash trap
# -------------------------
ts(){ date +"%F %T"; }
say(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
onerr(){ echo "[$(ts)] [FATAL] failed at line $1 : $2" >&2; }
trap 'onerr ${LINENO} "$BASH_COMMAND"' ERR

# -------------------------
# Conda
# -------------------------
module purge
module load anaconda3/2024.06

ENV_PATH=${ENV_PATH:-/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env}

set +u
source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

# -------------------------
# Params
# -------------------------
THREADS=${THREADS:-12}
FASTQ_ROOT=${FASTQ_ROOT:-./fastq_se}
OUTROOT=${OUTROOT:-./out_chip_rn7_se}

# fastp defaults for SE (safe)
FASTP_Q=${FASTP_Q:-20}
FASTP_MINLEN=${FASTP_MINLEN:-20}

# optional: run fastqc (0/1)
RUN_FASTQC=${RUN_FASTQC:-0}

# -------------------------
# Samples (edit here)
# -------------------------
SAMPLES=(
  SRR2060203 SRR2060204 SRR2060190 SRR2060195 SRR2060192 SRR2060191
  SRR2060193 SRR2060202 SRR2060194 SRR2060189 SRR2060201 SRR2060196
  SRR2060197 SRR2060198 SRR2060200 SRR2060187 SRR2060188 SRR2060199
)

# -------------------------
# Tool checks (fail early)
# -------------------------
command -v gzip   >/dev/null || die "gzip not found"
command -v zcat   >/dev/null || die "zcat not found"
command -v fastp  >/dev/null || die "fastp not found in conda env"
if [[ $RUN_FASTQC -eq 1 ]]; then
  command -v fastqc >/dev/null || die "RUN_FASTQC=1 but fastqc not found"
fi

mkdir -p "$OUTROOT" "$OUTROOT/../99_logs" 2>/dev/null || true
SUMMARY=$OUTROOT/01_fastq_qc_trim.tsv
echo -e "sample\tin_fastq\tin_reads\tout_fastq\tout_reads\tfastqc" > "$SUMMARY"

say "[START] 01 QC+TRIM (SE) samples=${#SAMPLES[@]} threads=$THREADS fastqc=$RUN_FASTQC"

# -------------------------
# Main loop
# -------------------------
for s in "${SAMPLES[@]}"; do
  SD=$OUTROOT/$s
  mkdir -p $SD/{logs,qc,trim,tmp}

  # input path: prefer folder-style, fallback to root-style
  IN_A=$FASTQ_ROOT/$s/$s.fastq.gz
  IN_B=$FASTQ_ROOT/$s.fastq.gz
  if [[ -s $IN_A ]]; then
    IN=$IN_A
  elif [[ -s $IN_B ]]; then
    IN=$IN_B
  else
    die "$s missing input fastq: tried $IN_A and $IN_B"
  fi

  OUT=$SD/trim/$s.trim.fastq.gz
  FP_STDERR=$SD/logs/$s.fastp.stderr.log

  # skip if output exists and is valid gzip
  if [[ -s $OUT ]]; then
    gzip -t $OUT
  else
    # quick input integrity
    gzip -t $IN

    # count input reads (deterministic)
    IN_READS=$(zcat $IN | awk 'END{print int(NR/4)}')
    [[ $IN_READS -gt 0 ]] || die "$s has 0 reads: $IN"

    # run fastp (keep stderr only)
    # NOTE: no /dev/null for stderr; stdout suppressed
    fastp \
      -i $IN -o $OUT -w $THREADS \
      --qualified_quality_phred $FASTP_Q \
      --length_required $FASTP_MINLEN \
      --json $SD/qc/$s.fastp.json \
      --html $SD/qc/$s.fastp.html \
      1>/dev/null 2>$FP_STDERR

    # validate output
    gzip -t $OUT
  fi

  OUT_READS=$(zcat $OUT | awk 'END{print int(NR/4)}')
  [[ $OUT_READS -gt 0 ]] || die "$s output has 0 reads: $OUT"

  FASTQC_DONE=0
  if [[ $RUN_FASTQC -eq 1 ]]; then
    mkdir -p $SD/qc/fastqc
    fastqc -q -t $THREADS -o $SD/qc/fastqc $OUT
    FASTQC_DONE=1
  fi

  # write summary (compute IN_READS if not computed in skip path)
  if [[ -z ${IN_READS:-} ]]; then
    IN_READS=$(zcat $IN | awk 'END{print int(NR/4)}')
  fi
  echo -e "$s\t$IN\t$IN_READS\t$OUT\t$OUT_READS\t$FASTQC_DONE" >> "$SUMMARY"

  # minimal progress line
  echo "[01] $s ok"
done

say "[DONE] summary=$SUMMARY"
