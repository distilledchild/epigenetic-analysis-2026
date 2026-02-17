#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH -q campus
#SBATCH --time 23:59:59
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pkim11@uthsc.edu
#SBATCH -J 04_chip_postprocessing_se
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

THREADS=${THREADS:-12}
OUTROOT=${OUTROOT:-./out_chip_rn7_se}
SAMPLE_FILE=${SAMPLE_FILE:-""}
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

command -v samtools >/dev/null 2>&1 || die "samtools not found"
HAVE_BEDTOOLS=0
if command -v bedtools >/dev/null 2>&1; then
  HAVE_BEDTOOLS=1
fi

mkdir -p "${OUTROOT}" "${OUTROOT}/../99_logs" 2>/dev/null || true

QC_TSV="${OUTROOT}/04_qc_core.tsv"
FRIP_TSV="${OUTROOT}/04_frip.tsv"
PEAKS_TSV="${OUTROOT}/04_peaks_stats.tsv"

echo -e "sample\tfinal_bam\tmapped\tdup_flagged\tchrM_MT_reads\tpeaks\tFRiP\tbigwig" > "${QC_TSV}"
echo -e "sample\tmapped_total\tin_peaks\tFRiP" > "${FRIP_TSV}"
echo -e "sample\tpeak_count\tmedian_len\tmean_len\tp90_len" > "${PEAKS_TSV}"

log "[START] 04 POSTPROCESSING"
log "[INFO] samples=${#SAMPLES[@]} bedtools=${HAVE_BEDTOOLS} peak_mode=${PEAK_MODE}"

for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"
  BAM="${OUT}/align/${s}.final.bam"
  [[ -s "${BAM}" ]] || die "Missing BAM: ${BAM}"

  if [[ "${PEAK_MODE}" == "broad" ]]; then
    PEAK="${OUT}/peaks/${s}_peaks.broadPeak"
  else
    PEAK="${OUT}/peaks/${s}_peaks.narrowPeak"
  fi

  BW="${OUT}/tracks/${s}.CPM.bw"
  BW_STATUS="NA"
  [[ -s "${BW}" ]] && BW_STATUS="${BW}"

  mapped=$(samtools view -@ "${THREADS}" -c -F 4 "${BAM}")
  dup=$(samtools view -@ "${THREADS}" -c -f 1024 "${BAM}")
  chrm_mt=$(samtools idxstats "${BAM}" | awk '$1=="chrM" || $1=="MT"{sum+=$3} END{print sum+0}')

  peak_count=0
  [[ -s "${PEAK}" ]] && peak_count=$(wc -l < "${PEAK}")

  in_peaks=0
  frip="NA"
  if [[ "${HAVE_BEDTOOLS}" -eq 1 && -s "${PEAK}" && "${mapped}" -gt 0 ]]; then
    in_peaks=$(bedtools intersect -abam "${BAM}" -b "${PEAK}" -u | samtools view -@ "${THREADS}" -c -F 4 -)
    frip=$(awk -v a="${in_peaks}" -v b="${mapped}" 'BEGIN{if(b==0){print "NA"} else {printf "%.4f", a/b}}')
  fi

  echo -e "${s}\t${BAM}\t${mapped}\t${dup}\t${chrm_mt}\t${peak_count}\t${frip}\t${BW_STATUS}" >> "${QC_TSV}"
  echo -e "${s}\t${mapped}\t${in_peaks}\t${frip}" >> "${FRIP_TSV}"

  if [[ -s "${PEAK}" ]]; then
    awk 'BEGIN{OFS="\t"}
    {L=$3-$2; a[++n]=L; sum+=L}
    END{
      if(n==0){print "0","NA","NA","NA"; exit}
      for(i=1;i<=n;i++) for(j=i+1;j<=n;j++) if(a[i]>a[j]){t=a[i];a[i]=a[j];a[j]=t}
      med=a[int((n+1)/2)]
      mean=sum/n
      p90=a[int(n*0.90)]
      print n, med, mean, p90
    }' "${PEAK}" | awk -v s="${s}" 'BEGIN{OFS="\t"}{print s,$0}' >> "${PEAKS_TSV}"
  else
    echo -e "${s}\t0\tNA\tNA\tNA" >> "${PEAKS_TSV}"
  fi

  log "[OK] ${s} mapped=${mapped} peaks=${peak_count} FRiP=${frip}"
done

log "[DONE] 04 complete"
log "[OUT] ${QC_TSV}"
log "[OUT] ${FRIP_TSV}"
log "[OUT] ${PEAKS_TSV}"
