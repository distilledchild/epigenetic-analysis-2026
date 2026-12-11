#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 14
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 04_scATAC_consensus_matrix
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
export target_platform="${target_platform:-linux-64}"
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PATH"
set -u

# -----------------------
# paths
# -----------------------
BASE=/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq
PT_ROOT=$BASE/03_peaks_tracks
OUTROOT_BASE=$BASE/04_consensus_matrix
CHROMSIZES=/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr/chrom.sizes
mkdir -p "$BASE/99_logs"

# -----------------------
# params
# -----------------------
THREADS=${THREADS:-14}
MERGE_DIST=${MERGE_DIST:-0}
MIN_PEAK_LEN=${MIN_PEAK_LEN:-20}
MIN_PEAK_SCORE=${MIN_PEAK_SCORE:-0}
MIN_SUPPORT=2

# For BEDPE stability, remove noisy/non-fragment records:
# 0x004 unmapped + 0x008 mate-unmapped + 0x100 secondary +
# 0x200 QC-fail + 0x400 duplicate + 0x800 supplementary = 0xF0C
BEDPE_EXCLUDE_FLAG=${BEDPE_EXCLUDE_FLAG:-0xF0C}

# Pair retention QC:
# retention = fragments_from_bedpe / expected_pairs_from_filtered_bam
MIN_PAIR_RETENTION=${MIN_PAIR_RETENTION:-0.95}

# -----------------------
# tool checks
# -----------------------
command -v samtools >/dev/null || { echo "[FATAL] samtools not found" >&2; exit 1; }
command -v bedtools >/dev/null || { echo "[FATAL] bedtools not found" >&2; exit 1; }
command -v awk >/dev/null || { echo "[FATAL] awk not found" >&2; exit 1; }
command -v sort >/dev/null || { echo "[FATAL] sort not found" >&2; exit 1; }
[[ -s "$CHROMSIZES" ]] || { echo "[FATAL] chrom.sizes not found: $CHROMSIZES" >&2; exit 1; }

# -----------------------
# output path auto-selection
# -----------------------
OUTROOT="$OUTROOT_BASE"
mkdir -p "$OUTROOT"
mkdir -p "$OUTROOT/logs"

CONS_BED="$OUTROOT/consensus_peaks.bed"
FRIP_TSV="$OUTROOT/frip_summary.tsv"
MATRIX="$OUTROOT/peak_count_matrix.tsv"
COUNTS_DIR="$OUTROOT/counts"

# Always write to a clean fixed output directory (no rerun suffix).
rm -f "$CONS_BED" "$FRIP_TSV" "$MATRIX"
rm -rf "$COUNTS_DIR"

# -----------------------
# local tmp
# -----------------------
JOB_ID=${SLURM_JOB_ID:-$$}
JOBTMP=/tmp/${JOB_ID}_scATAC_04
mkdir -p "$JOBTMP"
chmod 700 "$JOBTMP" || true

# -----------------------
# samples auto-detect
# -----------------------
mapfile -t SRRS < <(find "$PT_ROOT" -mindepth 1 -maxdepth 1 -type d -printf "%f\n" | grep -E '^SRR[0-9]+' | sort)
[[ ${#SRRS[@]} -gt 0 ]] || { echo "[FATAL] no SRR sample dirs under $PT_ROOT" >&2; exit 1; }
[[ "$MIN_SUPPORT" -ge 1 ]] || { echo "[FATAL] MIN_SUPPORT must be >=1: $MIN_SUPPORT" >&2; exit 1; }
[[ "$MIN_SUPPORT" -le "${#SRRS[@]}" ]] || { echo "[FATAL] MIN_SUPPORT($MIN_SUPPORT) > n_samples(${#SRRS[@]})" >&2; exit 1; }

echo "[04] start: samples=${#SRRS[@]} threads=$THREADS"
echo "[04] outroot=$OUTROOT min_pair_retention=$MIN_PAIR_RETENTION min_support=$MIN_SUPPORT"

# -----------------------
# Step 1) consensus peaks
# -----------------------
RAW_PEAKS="$JOBTMP/all_peaks.raw.bed"
SORT_PEAKS="$JOBTMP/all_peaks.sorted.bed"
PEAK_LIST="$JOBTMP/sample_peak_files.list"
declare -A SAMPLE_PEAK_BED

: > "$RAW_PEAKS"
: > "$PEAK_LIST"
for s in "${SRRS[@]}"; do
  NP="$PT_ROOT/$s/peaks/${s}.macs2_peaks.narrowPeak"
  [[ -s "$NP" ]] || { echo "[FATAL] missing narrowPeak: $NP" >&2; exit 1; }
  SP="$JOBTMP/$s.peaks.filtered_merged.bed"

  awk -v minlen="$MIN_PEAK_LEN" -v minscore="$MIN_PEAK_SCORE" 'BEGIN{OFS="\t"}
    ($2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/) {
      len=$3-$2;
      score=$5;
      if(len>=minlen && score>=minscore) print $1,$2,$3
    }' "$NP" \
    | bedtools sort -faidx "$CHROMSIZES" -i - \
    | bedtools merge -i - \
    > "$SP"

  [[ -s "$SP" ]] || { echo "[FATAL] no usable peaks after filtering for $s: $NP" >&2; exit 1; }
  SAMPLE_PEAK_BED["$s"]="$SP"
  echo "$SP" >> "$PEAK_LIST"
  cat "$SP" >> "$RAW_PEAKS"
done

awk 'BEGIN{OFS="\t"}{print $1}' "$CHROMSIZES" > "$JOBTMP/chrom.keep.txt"
if [[ "$MIN_SUPPORT" -eq 1 ]]; then
  grep -F -w -f "$JOBTMP/chrom.keep.txt" "$RAW_PEAKS" \
    | bedtools sort -faidx "$CHROMSIZES" -i - > "$SORT_PEAKS"

  bedtools merge -i "$SORT_PEAKS" -d "$MERGE_DIST" \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' \
    | awk 'BEGIN{OFS="\t"}{id=sprintf("peak_%07d", NR); print $1,$2,$3,id}' \
    > "$CONS_BED"
else
  mapfile -t PEAK_FILES < "$PEAK_LIST"
  bedtools multiinter -i "${PEAK_FILES[@]}" \
    | awk -v mins="$MIN_SUPPORT" 'BEGIN{OFS="\t"} $4>=mins{print $1,$2,$3}' \
    | bedtools sort -faidx "$CHROMSIZES" -i - \
    | bedtools merge -i - -d "$MERGE_DIST" \
    | awk 'BEGIN{OFS="\t"}{id=sprintf("peak_%07d", NR); print $1,$2,$3,id}' \
    > "$CONS_BED"
fi

NPEAKS=$(wc -l < "$CONS_BED" | tr -d ' ')
[[ "$NPEAKS" -gt 0 ]] || { echo "[FATAL] consensus peaks is empty" >&2; exit 1; }
echo "[04] consensus peaks: $NPEAKS -> $CONS_BED"

# -----------------------
# Step 2) sample counts + FRiP + pair-retention QC
# FRiP definition in this script:
#   FRiP_consensus    = fragments overlapping consensus peaks / total_fragments_from_bedpe
#   FRiP_sample_peaks = fragments overlapping each sample's own peak set / total_fragments_from_bedpe
# -----------------------
mkdir -p "$COUNTS_DIR"

echo -e "sample\tfinal_bam\tpp_reads_filtered\texpected_pairs\tfragments_total\tpair_retention\tfragments_in_consensus_peaks\tFRiP_consensus\tfragments_in_sample_peaks\tFRiP_sample_peaks" > "$FRIP_TSV"

for s in "${SRRS[@]}"; do
  FINAL_BAM="$PT_ROOT/$s/bam/${s}.rn7chr.final.blacklist.bam"
  [[ -s "$FINAL_BAM" ]] || { echo "[FATAL] missing final bam: $FINAL_BAM" >&2; exit 1; }

  PE_CNT=$(samtools view -@ "$THREADS" -c -f 0x1 "$FINAL_BAM")
  [[ "$PE_CNT" -gt 0 ]] || { echo "[FATAL] $s appears SE (no paired flag): $FINAL_BAM" >&2; exit 1; }

  [[ -s "${FINAL_BAM}.bai" ]] || samtools index -@ "$THREADS" "$FINAL_BAM"

  FRAG_BED="$JOBTMP/$s.fragments.bed"
  OUT_COUNTS="$COUNTS_DIR/$s.counts.tsv"
  BEDPE_ERR="$OUTROOT/logs/$s.bedpe.stderr.log"
  SAMPLE_PEAKS="${SAMPLE_PEAK_BED[$s]}"

  PP_READS=$(samtools view -@ "$THREADS" -c -f 0x2 -F "$BEDPE_EXCLUDE_FLAG" "$FINAL_BAM")
  EXPECTED_PAIRS=$(( PP_READS / 2 ))
  [[ "$EXPECTED_PAIRS" -gt 0 ]] || { echo "[FATAL] $s has 0 expected pairs after filters (-f 0x2 -F $BEDPE_EXCLUDE_FLAG)" >&2; exit 1; }

  # Collate + fixmate normalize mate relationships before BEDPE conversion.
  samtools view -@ "$THREADS" -bh -f 0x2 -F "$BEDPE_EXCLUDE_FLAG" "$FINAL_BAM" \
    | samtools collate -@ "$THREADS" -O -u - "$JOBTMP/$s.col" \
    | samtools fixmate -m - - \
    | samtools view -@ "$THREADS" -bh -f 0x2 -F "$BEDPE_EXCLUDE_FLAG" - \
    | bedtools bamtobed -bedpe -i - 2> "$BEDPE_ERR" \
    | awk 'BEGIN{OFS="\t"}
      ($1==$4 && $1!="." && $2>=0 && $5>=0){
        ss=($2<$5)?$2:$5;
        ee=($3>$6)?$3:$6;
        if(ee>ss) print $1,ss,ee
      }' \
    | bedtools sort -faidx "$CHROMSIZES" -i - > "$FRAG_BED"

  bedtools coverage -a "$CONS_BED" -b "$FRAG_BED" -counts \
    | awk 'BEGIN{OFS="\t"}{print $4,$NF}' > "$OUT_COUNTS"

  FRAGS_TOTAL=$(wc -l < "$FRAG_BED" | tr -d ' ')
  [[ "$FRAGS_TOTAL" -gt 0 ]] || { echo "[FATAL] $s has 0 valid fragments after BEDPE conversion/filtering" >&2; exit 1; }

  PAIR_RETENTION=$(awk -v a="$FRAGS_TOTAL" -v b="$EXPECTED_PAIRS" 'BEGIN{if(b>0) printf "%.6f", a/b; else print "0"}')
  awk -v r="$PAIR_RETENTION" -v minr="$MIN_PAIR_RETENTION" 'BEGIN{if(r+0 < minr+0) exit 1}' \
    || { echo "[FATAL] $s pair_retention=$PAIR_RETENTION < MIN_PAIR_RETENTION=$MIN_PAIR_RETENTION" >&2; exit 1; }

  BEDPE_WARN_N=$(grep -c "mate does not occur next to it" "$BEDPE_ERR" || true)
  if [[ "$BEDPE_WARN_N" -gt 0 ]]; then
    echo "[04][WARN] $s BEDPE mate-adjacency warnings=$BEDPE_WARN_N (see $BEDPE_ERR)"
  fi

  INPEAK_CONS=$(bedtools intersect -u -a "$FRAG_BED" -b "$CONS_BED" | wc -l | tr -d ' ')
  FRIP_CONS=$(awk -v a="$INPEAK_CONS" -v b="$FRAGS_TOTAL" 'BEGIN{printf "%.6f", a/b}')
  INPEAK_SAMPLE=$(bedtools intersect -u -a "$FRAG_BED" -b "$SAMPLE_PEAKS" | wc -l | tr -d ' ')
  FRIP_SAMPLE=$(awk -v a="$INPEAK_SAMPLE" -v b="$FRAGS_TOTAL" 'BEGIN{printf "%.6f", a/b}')

  echo -e "${s}\t${FINAL_BAM}\t${PP_READS}\t${EXPECTED_PAIRS}\t${FRAGS_TOTAL}\t${PAIR_RETENTION}\t${INPEAK_CONS}\t${FRIP_CONS}\t${INPEAK_SAMPLE}\t${FRIP_SAMPLE}" >> "$FRIP_TSV"
  rm -f "$FRAG_BED" 2>/dev/null || true

  echo "[04] counts done: $s (retention=$PAIR_RETENTION, FRiP_cons=$FRIP_CONS, FRiP_sample=$FRIP_SAMPLE)"
done

# -----------------------
# Step 3) peak x sample matrix
# -----------------------
{
  printf "peak_id"
  for s in "${SRRS[@]}"; do printf "\t%s" "$s"; done
  printf "\n"
} > "$MATRIX"

FIRST="${SRRS[0]}"
FIRST_IDS="$JOBTMP/peak_ids.first.txt"
cut -f1 "$COUNTS_DIR/$FIRST.counts.tsv" > "$FIRST_IDS"

for s in "${SRRS[@]}"; do
  paste "$FIRST_IDS" <(cut -f1 "$COUNTS_DIR/$s.counts.tsv") \
    | awk '($1!=$2){exit 1}' \
    || { echo "[FATAL] peak_id order mismatch in $COUNTS_DIR/$s.counts.tsv" >&2; exit 1; }
done

PASTE_ARGS=()
for s in "${SRRS[@]}"; do
  PASTE_ARGS+=("$COUNTS_DIR/$s.counts.tsv")
done

paste "${PASTE_ARGS[@]}" \
  | awk 'BEGIN{OFS="\t"}{
      id=$1;
      out=id;
      for(i=2;i<=NF;i+=2) out=out OFS $i;
      print out
    }' >> "$MATRIX"

echo "[04] matrix written: $MATRIX"
echo "[04] frip summary:  $FRIP_TSV"

rm -rf "$JOBTMP" || true
echo "[04] all done: outroot=$OUTROOT"
