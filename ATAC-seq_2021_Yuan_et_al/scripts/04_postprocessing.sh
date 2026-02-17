#!/usr/bin/env bash
set -euo pipefail

# -----------------------------
# 04_postprocessing.sh
# Post-processing & QC summary using ONLY 03 outputs.
# -----------------------------

ts() { date +"%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
die(){ echo "[$(ts)] [FATAL] $*" >&2; exit 1; }
have(){ command -v "$1" >/dev/null 2>&1; }

# ===== conda activate =====
ENV_PATH="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/enformer_conda_env"

module purge
module load anaconda3/2021.05

export target_platform="${target_platform:-linux-64}"

set +u
source "/sw/isaac/applications/anaconda3/2021.05/rhel8_gcc10.2.0/anaconda3-2021.05/etc/profile.d/conda.sh"
conda activate "${ENV_PATH}"
set -u


OUTROOT="./out_atac_rn7_pe"
THREADS=12
SAMPLES=(SRR13307053 SRR13307057 SRR13307077 SRR13307081)

region_of () {
  case "$1" in
    SRR13307053|SRR13307077) echo "PFC" ;;
    SRR13307057|SRR13307081) echo "Motor" ;;
    *) echo "NA" ;;
  esac
}

# tools
have samtools || die "samtools not found"
have awk     || die "awk not found"
have wc      || die "wc not found"
HAVE_BEDTOOLS=0
have bedtools && HAVE_BEDTOOLS=1

LOGFILE="${OUTROOT}/04_postprocessing.log"
mkdir -p "${OUTROOT}"
exec > >(tee -a "${LOGFILE}") 2>&1

log "[START] 04 POSTPROCESSING"
log "[INFO] OUTROOT=${OUTROOT}"
log "[INFO] THREADS=${THREADS}"
log "[INFO] bedtools=${HAVE_BEDTOOLS}"

QC_TSV="${OUTROOT}/04_qc_core.tsv"
PEAKS_TSV="${OUTROOT}/04_peaks_stats.tsv"
FRIP_TSV="${OUTROOT}/04_frip.tsv"
OVL_TXT="${OUTROOT}/04_overlap_quick.txt"

echo -e "sample\tregion\tfinal_bam\tmapped\tproper_pair\tdup_flagged\tchrM_MT_reads\tpeaks_narrow\tFRiP\tbigwig" > "${QC_TSV}"
echo -e "sample\tregion\tpeaks_n\tmedian_len\tmean_len\tp90_len" > "${PEAKS_TSV}"
echo -e "sample\tregion\tmapped_total\tin_peaks\tFRiP" > "${FRIP_TSV}"

# -----------------------------
# per-sample summaries
# -----------------------------
for s in "${SAMPLES[@]}"; do
  OUT="${OUTROOT}/${s}"

  BAM="${OUT}/align/${s}.final.bam"
  [[ -s "${BAM}" ]] || die "Missing or empty BAM: ${BAM}"

  PEAK="${OUT}/peaks/${s}_peaks.narrowPeak"
  BW="${OUT}/tracks/${s}.CPM.bw"
  BW_STATUS="NA"
  [[ -s "${BW}" ]] && BW_STATUS="${BW}"

  log "============================================================"
  log "[SAMPLE] ${s}  region=$(region_of "${s}")"
  log "[BAM] ${BAM}"
  log "============================================================"

  # core BAM counts
  mapped=$(samtools view -@ "${THREADS}" -c -F 4 "${BAM}")
  proper=$(samtools view -@ "${THREADS}" -c -f 2 -F 4 "${BAM}")
  dup=$(samtools view -@ "${THREADS}" -c -f 1024 "${BAM}")

  # chrM/MT reads if present
  chrm_mt=$(samtools idxstats "${BAM}" | awk '$1=="chrM" || $1=="MT"{sum+=$3} END{print sum+0}')

  # peaks count
  peaks_n=0
  if [[ -s "${PEAK}" ]]; then
    peaks_n=$(wc -l < "${PEAK}" | awk '{print $1}')
  fi

  # FRiP
  frip="NA"
  in_peaks=0
  if [[ "${HAVE_BEDTOOLS}" -eq 1 && -s "${PEAK}" && "${mapped}" -gt 0 ]]; then
    in_peaks=$(bedtools intersect -abam "${BAM}" -b "${PEAK}" -u | samtools view -@ "${THREADS}" -c -F 4 -)
    frip=$(awk -v a="${in_peaks}" -v b="${mapped}" 'BEGIN{if(b==0){print "NA"} else {printf "%.4f", a/b}}')
  fi

  echo -e "${s}\t$(region_of "${s}")\t${BAM}\t${mapped}\t${proper}\t${dup}\t${chrm_mt}\t${peaks_n}\t${frip}\t${BW_STATUS}" >> "${QC_TSV}"
  echo -e "${s}\t$(region_of "${s}")\t${mapped}\t${in_peaks}\t${frip}" >> "${FRIP_TSV}"

  # peak length stats (median/mean/p90)
  if [[ -s "${PEAK}" ]]; then
    awk 'BEGIN{OFS="\t"}{L=$3-$2; a[++n]=L; sum+=L}
    END{
      if(n==0){print "0","NA","NA","NA"; exit}
      # sort (n is typically manageable for awk sorting here)
      for(i=1;i<=n;i++) for(j=i+1;j<=n;j++) if(a[i]>a[j]){t=a[i];a[i]=a[j];a[j]=t}
      med=a[int((n+1)/2)]
      mean=sum/n
      p90=a[int(n*0.90)]
      print n, med, mean, p90
    }' "${PEAK}" | awk -v s="${s}" -v r="$(region_of "${s}")" 'BEGIN{OFS="\t"}{print s,r,$0}' >> "${PEAKS_TSV}"
  else
    echo -e "${s}\t$(region_of "${s}")\t0\tNA\tNA\tNA" >> "${PEAKS_TSV}"
  fi

  log "[OK] ${s} mapped=${mapped} peaks=${peaks_n} FRiP=${frip}"
done

# -----------------------------
# quick overlaps (if bedtools + peaks exist)
# -----------------------------
{
  echo "[OVERLAP QUICK]"
  echo "outroot=${OUTROOT}"
  echo "bedtools=${HAVE_BEDTOOLS}"
  echo

  if [[ "${HAVE_BEDTOOLS}" -eq 1 ]]; then
    P1="${OUTROOT}/SRR13307053/peaks/SRR13307053_peaks.narrowPeak"
    P2="${OUTROOT}/SRR13307077/peaks/SRR13307077_peaks.narrowPeak"
    M1="${OUTROOT}/SRR13307057/peaks/SRR13307057_peaks.narrowPeak"
    M2="${OUTROOT}/SRR13307081/peaks/SRR13307081_peaks.narrowPeak"

    echo "[PFC replicates] SRR13307053 vs SRR13307077"
    if [[ -s "${P1}" && -s "${P2}" ]]; then
      echo -n "overlap_count: "
      bedtools intersect -a "${P1}" -b "${P2}" -u | wc -l
    else
      echo "NA (missing peaks)"
    fi
    echo

    echo "[Motor replicates] SRR13307057 vs SRR13307081"
    if [[ -s "${M1}" && -s "${M2}" ]]; then
      echo -n "overlap_count: "
      bedtools intersect -a "${M1}" -b "${M2}" -u | wc -l
    else
      echo "NA (missing peaks)"
    fi
    echo

    echo "[PFC vs Motor] SRR13307053 vs SRR13307057"
    if [[ -s "${P1}" && -s "${M1}" ]]; then
      echo -n "overlap_count: "
      bedtools intersect -a "${P1}" -b "${M1}" -u | wc -l
    else
      echo "NA (missing peaks)"
    fi
  else
    echo "bedtools not available -> overlap skipped"
  fi
} > "${OVL_TXT}"

log "[DONE] 04 complete."
log "[OUT] ${QC_TSV}"
log "[OUT] ${PEAKS_TSV}"
log "[OUT] ${FRIP_TSV}"
log "[OUT] ${OVL_TXT}"
log "[TIP] column -t ${QC_TSV} | less -S"
log "[TIP] column -t ${FRIP_TSV} | less -S"
log "[TIP] column -t ${PEAKS_TSV} | less -S"
