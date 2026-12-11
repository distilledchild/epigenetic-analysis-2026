#!/usr/bin/env bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 92:59:59
#SBATCH -N 1
#SBATCH -n 14
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 02_scATAC_align_rn7chr
#SBATCH -o /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.out
#SBATCH -e /lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq/99_logs/%x_%j.err

set -euo pipefail

# ---------- conda ----------
ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"
module purge
module load anaconda3/2024.06

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u

# ---------- config ----------
THREADS="${THREADS:-14}"
MAPQ="${MAPQ:-30}"
SORT_MEM="${SORT_MEM:-1G}"            # per-thread

BASE="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A/scATAC-seq"
FASTQ_DIR="${BASE}/SRA/fastq"
RUN_LIST="${BASE}/SRA/run_ids/runs_pfc_mc.txt"
OUT_ROOT="${BASE}/02_align"
mkdir -p "${OUT_ROOT}"

REF_DIR="/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr"
RN7_FA="${REF_DIR}/rn7chr.fa"

# ---------- required tools ----------
command -v bwa >/dev/null 2>&1
command -v samtools >/dev/null 2>&1
command -v picard >/dev/null 2>&1

# ---------- load SRRs ----------
mapfile -t SRRS < <(sed 's/\r$//' "${RUN_LIST}" | awk 'NF && $1 !~ /^#/' )

SUMMARY="${OUT_ROOT}/align_summary.tsv"
echo -e "SRR\treads_in\treads_mapped\tpct_mapped\treads_final_dedup_nochrMY\tfinal_bam" > "${SUMMARY}"

make_keep_contigs() {
  local bam="$1"
  local out_keep="$2"
  samtools view -H "${bam}" \
    | awk -F'\t' '$1=="@SQ"{for(i=2;i<=NF;i++) if($i~/^SN:/){print substr($i,4)}}' \
    | awk '{sn=$0; chk=sn; sub(/^chr/,"",chk); if(chk=="M"||chk=="MT")next; if(chk=="Y")next; print sn}' \
    > "${out_keep}"
  [[ -s "${out_keep}" ]]
}

for SRR in "${SRRS[@]}"; do
  R1="${FASTQ_DIR}/${SRR}_1.fastq.gz"
  R2="${FASTQ_DIR}/${SRR}_2.fastq.gz"
  [[ -f "${R1}" && -f "${R2}" ]]

  SAMPLE_DIR="${OUT_ROOT}/${SRR}"
  BAM_DIR="${SAMPLE_DIR}/bam"
  QC_DIR="${SAMPLE_DIR}/qc"
  mkdir -p "${BAM_DIR}" "${QC_DIR}"

  LOCAL_TMP="/tmp/${SLURM_JOB_ID}_${SRR}"
  mkdir -p "${LOCAL_TMP}"

  SORT_BAM="${BAM_DIR}/${SRR}.rn7chr.sorted.bam"
  FILT_BAM="${BAM_DIR}/${SRR}.rn7chr.filt.bam"
  NOCHRMY_BAM="${BAM_DIR}/${SRR}.rn7chr.nochrMY.bam"
  DEDUP_BAM="${BAM_DIR}/${SRR}.rn7chr.nochrMY.dedup.bam"
  DEDUP_METRICS="${QC_DIR}/${SRR}.markdups.metrics.txt"
  KEEP_CONTIGS="${QC_DIR}/${SRR}.keep_contigs.nochrMY.txt"

  echo "[02] ${SRR} start"

  if [[ -s "${DEDUP_BAM}" && -s "${DEDUP_BAM}.bai" ]]; then
    echo "[02] ${SRR} skip (final exists)"
  else
    # 1) align + sort
    if [[ ! -s "${SORT_BAM}" ]]; then
      bwa mem -t "${THREADS}" -M "${RN7_FA}" "${R1}" "${R2}" \
        | samtools sort -@ "${THREADS}" -m "${SORT_MEM}" -T "${LOCAL_TMP}/${SRR}.sort" -o "${SORT_BAM}" -
      samtools index -@ "${THREADS}" "${SORT_BAM}"
    else
      [[ -s "${SORT_BAM}.bai" ]] || samtools index -@ "${THREADS}" "${SORT_BAM}"
    fi

    # 2) filter
    if [[ ! -s "${FILT_BAM}" ]]; then
      samtools view -@ "${THREADS}" -b -q "${MAPQ}" -F 0x900 "${SORT_BAM}" \
        | samtools sort -@ "${THREADS}" -m "${SORT_MEM}" -T "${LOCAL_TMP}/${SRR}.filt.sort" -o "${FILT_BAM}" -
      samtools index -@ "${THREADS}" "${FILT_BAM}"
    else
      [[ -s "${FILT_BAM}.bai" ]] || samtools index -@ "${THREADS}" "${FILT_BAM}"
    fi

    # 3) remove chrM/MT + chrY/Y
    if [[ ! -s "${NOCHRMY_BAM}" ]]; then
      make_keep_contigs "${FILT_BAM}" "${KEEP_CONTIGS}"
      tr '\n' ' ' < "${KEEP_CONTIGS}" > "${LOCAL_TMP}/${SRR}.keep.one.txt"
      # shellcheck disable=SC2046
      samtools view -@ "${THREADS}" -b "${FILT_BAM}" $(cat "${LOCAL_TMP}/${SRR}.keep.one.txt") \
        | samtools sort -@ "${THREADS}" -m "${SORT_MEM}" -T "${LOCAL_TMP}/${SRR}.nochrMY.sort" -o "${NOCHRMY_BAM}" -
      samtools index -@ "${THREADS}" "${NOCHRMY_BAM}"
    else
      [[ -s "${NOCHRMY_BAM}.bai" ]] || samtools index -@ "${THREADS}" "${NOCHRMY_BAM}"
    fi

    # 4) dedup (ULTRA-STABLE): samtools markdup
    #    PE recommended workflow:
    #      name sort -> fixmate -> position sort -> markdup(-r)
    if [[ ! -s "${DEDUP_BAM}" ]]; then
      NAME_SORT_BAM="${LOCAL_TMP}/${SRR}.namesort.bam"
      FIXMATE_BAM="${LOCAL_TMP}/${SRR}.fixmate.bam"
      POS_SORT_BAM="${LOCAL_TMP}/${SRR}.possort.bam"

      # name sort
      samtools sort -@ "${THREADS}" -n -m "${SORT_MEM}" -T "${LOCAL_TMP}/${SRR}.ns" \
        -o "${NAME_SORT_BAM}" "${NOCHRMY_BAM}"

      # fixmate (adds tags needed by markdup)
      samtools fixmate -@ "${THREADS}" -m "${NAME_SORT_BAM}" "${FIXMATE_BAM}"

      # position sort
      samtools sort -@ "${THREADS}" -m "${SORT_MEM}" -T "${LOCAL_TMP}/${SRR}.ps" \
        -o "${POS_SORT_BAM}" "${FIXMATE_BAM}"

      # markdup: -r removes duplicates (equivalent intent to REMOVE_DUPLICATES=true)
      # remove optical duplicates flag not used here (simple, robust)
      samtools markdup -@ "${THREADS}" -r "${POS_SORT_BAM}" "${DEDUP_BAM}"

      samtools index -@ "${THREADS}" "${DEDUP_BAM}"
    else
      [[ -s "${DEDUP_BAM}.bai" ]] || samtools index -@ "${THREADS}" "${DEDUP_BAM}"
    fi
  fi

  # QC (minimal)
  samtools flagstat -@ "${THREADS}" "${SORT_BAM}"  > "${QC_DIR}/${SRR}.sorted.flagstat.txt"
  samtools flagstat -@ "${THREADS}" "${DEDUP_BAM}" > "${QC_DIR}/${SRR}.final.flagstat.txt"
  samtools idxstats "${DEDUP_BAM}"                 > "${QC_DIR}/${SRR}.final.idxstats.txt"

  reads_in=$(awk 'NR==1{print $1}' "${QC_DIR}/${SRR}.sorted.flagstat.txt")
  reads_mapped=$(awk '/ mapped \(/ {print $1; exit}' "${QC_DIR}/${SRR}.sorted.flagstat.txt" || true)
  pct_mapped=$(awk '/ mapped \(/ {gsub(/[()%]/,"",$5); print $5; exit}' "${QC_DIR}/${SRR}.sorted.flagstat.txt" || true)
  reads_final=$(samtools view -c -@ "${THREADS}" "${DEDUP_BAM}" 2>/dev/null || echo "NA")

  echo -e "${SRR}\t${reads_in:-NA}\t${reads_mapped:-NA}\t${pct_mapped:-NA}\t${reads_final}\t${DEDUP_BAM}" >> "${SUMMARY}"

  rm -rf "${LOCAL_TMP}" || true
  echo "[02] ${SRR} done"
done

echo "[02] all done: ${SUMMARY}"
