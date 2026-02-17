#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p long
#SBATCH -q long
#SBATCH --time 71:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 05_chip_final_integration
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
PEAK_MODE=${PEAK_MODE:-narrow}
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAP_FILE=${MAP_FILE:-${SCRIPT_DIR}/chip_ip_input_map.tsv}

FINAL_DIR="${OUTROOT}/05_final"
TMP_DIR="${FINAL_DIR}/tmp"
mkdir -p "${FINAL_DIR}" "${TMP_DIR}" "${OUTROOT}/../99_logs" 2>/dev/null || true

command -v samtools >/dev/null 2>&1 || die "samtools not found"
command -v macs2 >/dev/null 2>&1 || die "macs2 not found"
HAVE_BEDTOOLS=0
if command -v bedtools >/dev/null 2>&1; then
  HAVE_BEDTOOLS=1
fi

[[ -s "${MAP_FILE}" ]] || die "MAP_FILE not found or empty: ${MAP_FILE}"

# default group labels per IP sample
# male:      M1/M2/M3 IP
# proestrus: F3/F4 IP
# diestrus:  F5/F9/F11/F12 IP
declare -A GROUP_OF
GROUP_OF[SRR2060204]=male
GROUP_OF[SRR2060202]=male
GROUP_OF[SRR2060200]=male
GROUP_OF[SRR2060190]=proestrus
GROUP_OF[SRR2060188]=proestrus
GROUP_OF[SRR2060192]=diestrus
GROUP_OF[SRR2060194]=diestrus
GROUP_OF[SRR2060196]=diestrus
GROUP_OF[SRR2060198]=diestrus

GROUPS=(male proestrus diestrus)

# Prepare list files
ALL_IP_LIST="${TMP_DIR}/all_ip_bams.list"
ALL_CTRL_LIST="${TMP_DIR}/all_ctrl_bams.list"
: > "${ALL_IP_LIST}"
: > "${ALL_CTRL_LIST}"

for g in "${GROUPS[@]}"; do
  : > "${TMP_DIR}/${g}.ip.list"
  : > "${TMP_DIR}/${g}.ctrl.list"
done

# Parse IP->Input map and collect BAM paths
while IFS=$'\t' read -r ip ctrl extra; do
  [[ -z "${ip}" || "${ip}" =~ ^# ]] && continue
  [[ -z "${ctrl}" ]] && continue

  ip_bam="${OUTROOT}/${ip}/align/${ip}.final.bam"
  ctrl_bam="${OUTROOT}/${ctrl}/align/${ctrl}.final.bam"
  [[ -s "${ip_bam}" ]] || die "Missing IP BAM: ${ip_bam}"
  [[ -s "${ctrl_bam}" ]] || die "Missing control BAM: ${ctrl_bam}"

  g="${GROUP_OF[${ip}]:-}" 
  [[ -n "${g}" ]] || die "No group label for IP sample: ${ip}"

  echo "${ip_bam}" >> "${ALL_IP_LIST}"
  echo "${ctrl_bam}" >> "${ALL_CTRL_LIST}"
  echo "${ip_bam}" >> "${TMP_DIR}/${g}.ip.list"
  echo "${ctrl_bam}" >> "${TMP_DIR}/${g}.ctrl.list"
done < "${MAP_FILE}"

merge_sort_index_bams () {
  local list_file="$1"
  local out_bam="$2"
  local tag="$3"

  mapfile -t bams < <(awk 'NF>0' "${list_file}")
  local n="${#bams[@]}"
  [[ "${n}" -gt 0 ]] || die "No BAMs in list: ${list_file}"

  local merged_tmp="${TMP_DIR}/${tag}.merged.unsorted.bam"
  samtools merge -@ "${THREADS}" -f "${merged_tmp}" "${bams[@]}"
  samtools sort -@ "${THREADS}" -o "${out_bam}" "${merged_tmp}"
  samtools index -@ "${THREADS}" "${out_bam}"
  rm -f "${merged_tmp}"
}

POOLED_TSV="${FINAL_DIR}/05_pooled_peak_summary.tsv"
echo -e "group\tn_ip\tn_ctrl\tpooled_ip_bam\tpooled_ctrl_bam\tpeak_file\tpeak_count" > "${POOLED_TSV}"

run_group_peak () {
  local group="$1"
  local ip_list="$2"
  local ctrl_list="$3"

  local n_ip n_ctrl
  n_ip=$(awk 'NF>0{c++} END{print c+0}' "${ip_list}")
  n_ctrl=$(awk 'NF>0{c++} END{print c+0}' "${ctrl_list}")
  [[ "${n_ip}" -gt 0 ]] || return 0
  [[ "${n_ctrl}" -gt 0 ]] || die "No control BAM for group=${group}"

  local pooled_ip="${FINAL_DIR}/${group}.ip.pooled.bam"
  local pooled_ctrl="${FINAL_DIR}/${group}.input.pooled.bam"

  log "[POOL] group=${group} n_ip=${n_ip} n_ctrl=${n_ctrl}"
  merge_sort_index_bams "${ip_list}" "${pooled_ip}" "${group}.ip"
  merge_sort_index_bams "${ctrl_list}" "${pooled_ctrl}" "${group}.ctrl"

  local peak_file
  if [[ "${PEAK_MODE}" == "broad" ]]; then
    macs2 callpeak -t "${pooled_ip}" -c "${pooled_ctrl}" -f BAM -n "${group}" -g "${GSIZE}" --broad --broad-cutoff 0.1 -q 0.01 --outdir "${FINAL_DIR}"
    peak_file="${FINAL_DIR}/${group}_peaks.broadPeak"
  else
    macs2 callpeak -t "${pooled_ip}" -c "${pooled_ctrl}" -f BAM -n "${group}" -g "${GSIZE}" -q 0.01 --keep-dup all --outdir "${FINAL_DIR}"
    peak_file="${FINAL_DIR}/${group}_peaks.narrowPeak"
  fi

  local peak_count=0
  [[ -s "${peak_file}" ]] && peak_count=$(wc -l < "${peak_file}")
  echo -e "${group}\t${n_ip}\t${n_ctrl}\t${pooled_ip}\t${pooled_ctrl}\t${peak_file}\t${peak_count}" >> "${POOLED_TSV}"
}

log "[START] 05 FINAL INTEGRATION"
log "[INFO] outroot=${OUTROOT}"
log "[INFO] final_dir=${FINAL_DIR}"
log "[INFO] map_file=${MAP_FILE}"
log "[INFO] peak_mode=${PEAK_MODE} bedtools=${HAVE_BEDTOOLS}"

for g in "${GROUPS[@]}"; do
  run_group_peak "${g}" "${TMP_DIR}/${g}.ip.list" "${TMP_DIR}/${g}.ctrl.list"
done
run_group_peak "all" "${ALL_IP_LIST}" "${ALL_CTRL_LIST}"

# Build merged consensus bed from per-sample IP peaks produced in step 03
CONSENSUS_BED="${FINAL_DIR}/05_consensus_from_ip_samples.bed"
ALL_SAMPLE_PEAK_LIST="${TMP_DIR}/all_ip_peak_files.list"
: > "${ALL_SAMPLE_PEAK_LIST}"

while IFS=$'\t' read -r ip ctrl extra; do
  [[ -z "${ip}" || "${ip}" =~ ^# ]] && continue
  if [[ "${PEAK_MODE}" == "broad" ]]; then
    p="${OUTROOT}/${ip}/peaks/${ip}_peaks.broadPeak"
  else
    p="${OUTROOT}/${ip}/peaks/${ip}_peaks.narrowPeak"
  fi
  [[ -s "${p}" ]] && echo "${p}" >> "${ALL_SAMPLE_PEAK_LIST}"
done < "${MAP_FILE}"

if [[ "${HAVE_BEDTOOLS}" -eq 1 ]]; then
  n_peak_files=$(awk 'NF>0{c++} END{print c+0}' "${ALL_SAMPLE_PEAK_LIST}")
  if [[ "${n_peak_files}" -gt 0 ]]; then
    cat $(cat "${ALL_SAMPLE_PEAK_LIST}") | sort -k1,1 -k2,2n | bedtools merge -i - > "${CONSENSUS_BED}"
  else
    : > "${CONSENSUS_BED}"
  fi
else
  log "[WARN] bedtools not available; consensus bed skipped"
fi

# Quick pooled overlap matrix (group peak vs group peak)
OVL_TSV="${FINAL_DIR}/05_pooled_group_overlap.tsv"
echo -e "query_group\treference_group\toverlap_count" > "${OVL_TSV}"
if [[ "${HAVE_BEDTOOLS}" -eq 1 ]]; then
  for g1 in male proestrus diestrus; do
    if [[ "${PEAK_MODE}" == "broad" ]]; then
      p1="${FINAL_DIR}/${g1}_peaks.broadPeak"
    else
      p1="${FINAL_DIR}/${g1}_peaks.narrowPeak"
    fi
    [[ -s "${p1}" ]] || continue

    for g2 in male proestrus diestrus; do
      if [[ "${PEAK_MODE}" == "broad" ]]; then
        p2="${FINAL_DIR}/${g2}_peaks.broadPeak"
      else
        p2="${FINAL_DIR}/${g2}_peaks.narrowPeak"
      fi
      if [[ -s "${p2}" ]]; then
        ov=$(bedtools intersect -a "${p1}" -b "${p2}" -u | wc -l | awk '{print $1}')
      else
        ov="NA"
      fi
      echo -e "${g1}\t${g2}\t${ov}" >> "${OVL_TSV}"
    done
  done
else
  echo -e "NA\tNA\tbedtools_not_available" >> "${OVL_TSV}"
fi

# Final manifest from previous steps
MANIFEST="${FINAL_DIR}/05_final_manifest.tsv"
echo -e "artifact\tpath\tstatus" > "${MANIFEST}"

for f in \
  "${OUTROOT}/02_alignment_summary.tsv" \
  "${OUTROOT}/03_peaks_tracks_summary.tsv" \
  "${OUTROOT}/04_qc_core.tsv" \
  "${OUTROOT}/04_frip.tsv" \
  "${OUTROOT}/04_peaks_stats.tsv" \
  "${POOLED_TSV}" \
  "${OVL_TSV}" \
  "${CONSENSUS_BED}"; do
  if [[ -s "${f}" ]]; then
    echo -e "$(basename "${f}")\t${f}\tOK" >> "${MANIFEST}"
  else
    echo -e "$(basename "${f}")\t${f}\tMISSING_OR_EMPTY" >> "${MANIFEST}"
  fi
done

log "[DONE] 05 complete"
log "[OUT] ${POOLED_TSV}"
log "[OUT] ${OVL_TSV}"
log "[OUT] ${MANIFEST}"
log "[OUT] ${CONSENSUS_BED}"
