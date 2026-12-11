#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 14
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 03_scATAC_peaks_tracks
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

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PATH"
set -u

# -----------------------
# paths
# -----------------------
BASE=/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq
ALIGN_ROOT=$BASE/02_align
OUTROOT=$BASE/03_peaks_tracks
BL=$BASE/rn7_liftOver_mm10-blacklist.v2.bed

# reference (sanity checks)
RN7_FA=/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr/rn7chr.fa

mkdir -p "$OUTROOT" "$BASE/99_logs"

# -----------------------
# params
# -----------------------
THREADS=${THREADS:-14}
MAPQ=${MAPQ:-30}
MACS_Q=${MACS_Q:-0.01}
GENOME_SIZE=${GENOME_SIZE:-2.5e9}
BW_BIN=${BW_BIN:-10}

# samtools flag filters (explicit & review-friendly)
# -f 0x2   : proper pair only (PE)
# -F 0xF04 : remove (0x100 secondary) + (0x200 QCfail) + (0x400 duplicate) + (0x800 supplementary)
#            keep only primary, pass-QC, non-dup, non-supp
EXCLUDE_FLAG=0xF04

# -----------------------
# tool checks
# -----------------------
command -v samtools    >/dev/null || { echo "[FATAL] samtools not found" >&2; exit 1; }
command -v bedtools    >/dev/null || { echo "[FATAL] bedtools not found" >&2; exit 1; }
command -v macs2       >/dev/null || { echo "[FATAL] macs2 not found" >&2; exit 1; }
command -v bamCoverage >/dev/null || { echo "[FATAL] bamCoverage not found" >&2; exit 1; }

[[ -s "$BL" ]]     || { echo "[FATAL] blacklist bed not found: $BL" >&2; exit 1; }
[[ -s "$RN7_FA" ]] || { echo "[FATAL] rn7 fasta not found: $RN7_FA" >&2; exit 1; }

# -----------------------
# local tmp
# -----------------------
JOBTMP=/tmp/${SLURM_JOB_ID}_scATAC_03
mkdir -p "$JOBTMP"
chmod 700 "$JOBTMP" || true

# -----------------------
# samples (SRR dirs only)
# -----------------------
mapfile -t SRRS < <(
  find "$ALIGN_ROOT" -mindepth 1 -maxdepth 1 -type d -printf "%f\n" \
  | grep -E '^SRR[0-9]+' \
  | sort
)
[[ ${#SRRS[@]} -gt 0 ]] || { echo "[FATAL] no SRR samples in $ALIGN_ROOT" >&2; exit 1; }

# -----------------------
# strict input BAM policy (single standard)
# -----------------------
find_input_bam_strict() {
  local s=$1
  local d=$ALIGN_ROOT/$s/bam
  local bam=$d/$s.rn7chr.nochrMY.dedup.bam
  [[ -s "$bam" ]] && { echo "$bam"; return 0; }
  return 1
}

# -----------------------
# summary
# -----------------------
SUMMARY=$OUTROOT/03_summary.tsv
echo -e "sample\tin_bam\tfinal_bam\treads_total\treads_mapped\treads_proper_pair\tpeaks_narrowPeak\tbigwig" > "$SUMMARY"
echo "[03] start samples=${#SRRS[@]} threads=$THREADS"

# -----------------------
# main
# -----------------------
for s in "${SRRS[@]}"; do
  IN_BAM=$(find_input_bam_strict "$s") || {
    echo "[FATAL] $s missing required BAM: $ALIGN_ROOT/$s/bam/$s.rn7chr.nochrMY.dedup.bam" >&2
    exit 1
  }

  SD=$OUTROOT/$s
  mkdir -p "$SD"/{bam,peaks,tracks,qc,logs}

  FINAL_BAM=$SD/bam/$s.rn7chr.final.blacklist.bam
  FINAL_BAI=$FINAL_BAM.bai
  PEAK_PREFIX=$SD/peaks/$s.macs2
  NARROW=${PEAK_PREFIX}"_peaks.narrowPeak"
  BW=$SD/tracks/$s.CPM.bw

  TMP=$JOBTMP/$s
  mkdir -p "$TMP"

  [[ -s "${IN_BAM}.bai" ]] || samtools index -@ "$THREADS" "$IN_BAM"

  # ------------------------------------------------------------
  # Step 1) Build FINAL_BAM (MAPQ + proper pair + primary + nondup)
  #         then remove chrM/MT and chrY/Y
  #         then subtract blacklist (bedtools -v)
  #         then pair-safe re-filter with -f 0x2
  # ------------------------------------------------------------
  if [[ ! -s "$FINAL_BAM" ]]; then
    samtools view -@ "$THREADS" -bh \
      -q "$MAPQ" \
      -f 0x2 \
      -F "$EXCLUDE_FLAG" \
      "$IN_BAM" \
    | samtools view -@ "$THREADS" -h - \
    | awk 'BEGIN{OFS="\t"} /^@/ {print; next} { if($3!="chrM" && $3!="MT" && $3!="chrY" && $3!="Y") print }' \
    | samtools view -@ "$THREADS" -bh - \
    | bedtools intersect -abam - -b "$BL" -v \
    | samtools view -@ "$THREADS" -bh -f 0x2 -F "$EXCLUDE_FLAG" - \
    | samtools sort -@ "$THREADS" -T "$TMP/sort" -o "$FINAL_BAM" -

    samtools index -@ "$THREADS" "$FINAL_BAM"
  else
    [[ -s "$FINAL_BAI" ]] || samtools index -@ "$THREADS" "$FINAL_BAM"
  fi

  # -----------------------
  # Step 2) minimal QC
  # -----------------------
  READS_TOTAL=$(samtools view -@ "$THREADS" -c "$FINAL_BAM")
  READS_MAPPED=$(samtools view -@ "$THREADS" -c -F 0x4 "$FINAL_BAM")
  READS_PP=$(samtools view -@ "$THREADS" -c -f 0x2 "$FINAL_BAM")

  # -----------------------
  # Step 3) MACS2 peaks (BAMPE; dedup input -> no keep-dup all)
  # -----------------------
  if [[ ! -s "$NARROW" ]]; then
    macs2 callpeak \
      -t "$FINAL_BAM" \
      -f BAMPE \
      -g "$GENOME_SIZE" \
      -q "$MACS_Q" \
      --call-summits \
      -n "$s.macs2" \
      --outdir "$SD/peaks" \
      1>/dev/null 2>"$SD/logs/$s.macs2.stderr.log"
  fi

  if [[ -s "$NARROW" ]]; then
    PEAKS_N=$(wc -l < "$NARROW" | tr -d ' ')
  else
    PEAKS_N=0
  fi

  # -----------------------
  # Step 4) BigWig (CPM; PE -> no --extendReads)
  # -----------------------
  if [[ ! -s "$BW" ]]; then
    bamCoverage \
      -b "$FINAL_BAM" \
      -o "$BW" \
      --binSize "$BW_BIN" \
      --normalizeUsing CPM \
      --numberOfProcessors "$THREADS" \
      --ignoreDuplicates \
      1>/dev/null 2>"$SD/logs/$s.bamCoverage.stderr.log"
  fi

  echo -e "$s\t$IN_BAM\t$FINAL_BAM\t$READS_TOTAL\t$READS_MAPPED\t$READS_PP\t$PEAKS_N\t$BW" >> "$SUMMARY"
  echo "[03] $s ok"
done

rm -rf "$JOBTMP" || true
echo "[03] done summary=$SUMMARY"
