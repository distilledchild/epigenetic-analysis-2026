#!/usr/bin/env bash
set -euo pipefail

# Batch prepare AlphaGenome input TSVs from rn7 VCFs under:
#   /lustre/.../projects/enformer/2025_A/<SAMPLE>/variant_calling/
#
# Per sample:
# 1) normalize VCF
# 2) high-confidence filtering
# 3) rn7 -> mm10 liftOver
# 4) write AlphaGenome TSV: variant_id, CHROM, POS, REF, ALT

BASE_DIR="/lustre/isaac24/proj/UTHSC0013/panjun_work/projects/enformer/2025_A"
REF_FA="/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/rn7_ucsc/bwa_rn7chr/rn7chr.fa"
CHAIN="${CHAIN:-/lustre/isaac24/proj/UTHSC0013/panjun_work/refs/liftover/rn7ToMm10.over.chain.gz}"

MIN_QUAL=30
MIN_DP=10
VAR_TYPE="snps"        # snps | both
SPLIT_LINES=0          # 0 means no split
FORCE=0                # 1 to overwrite existing alphagenome output

for cmd in bcftools tabix liftOver awk grep wc basename dirname find; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "[FATAL] missing command: $cmd" >&2; exit 1; }
done

[[ -d "$BASE_DIR" ]] || { echo "[FATAL] BASE_DIR not found: $BASE_DIR" >&2; exit 1; }
[[ -s "$REF_FA" ]] || { echo "[FATAL] reference FASTA not found: $REF_FA" >&2; exit 1; }
[[ -s "$CHAIN" ]] || { echo "[FATAL] chain file not found: $CHAIN" >&2; exit 1; }
[[ "$VAR_TYPE" == "snps" || "$VAR_TYPE" == "both" ]] || { echo "[FATAL] VAR_TYPE must be snps|both" >&2; exit 1; }

SUMMARY="$BASE_DIR/alphagenome_mm10_summary.tsv"
echo -e "sample\tinput_vcf\tnorm_vcf\tfiltered_vcf\talphagenome_tsv\tinput_n\tmapped_n\tunmapped_n\tliftover_rate\tstatus" > "$SUMMARY"

process_sample() {
  local sample="$1"
  local vc_dir="$BASE_DIR/$sample/variant_calling"
  local in_vcf=""

  if [[ -s "$vc_dir/${sample}.raw.vcf.gz" ]]; then
    in_vcf="$vc_dir/${sample}.raw.vcf.gz"
  else
    in_vcf="$(find "$vc_dir" -maxdepth 1 -type f -name '*.raw.vcf.gz' | head -n 1 || true)"
  fi

  if [[ -z "$in_vcf" ]]; then
    echo "[WARN] $sample: no *.raw.vcf.gz found, skip"
    echo -e "${sample}\tNA\tNA\tNA\tNA\t0\t0\t0\t0\tskip_no_raw_vcf" >> "$SUMMARY"
    return 0
  fi

  local out_dir="$vc_dir/alphagenome_prep_mm10"
  mkdir -p "$out_dir"

  local prefix
  prefix="$(basename "$in_vcf")"
  prefix="${prefix%.vcf.gz}"
  prefix="${prefix%.vcf}"

  local norm_vcf="$out_dir/${prefix}.norm.vcf.gz"
  local filt_vcf="$out_dir/${prefix}.highconf.${VAR_TYPE}.vcf.gz"
  local bed_rn7="$out_dir/${prefix}.highconf.${VAR_TYPE}.rn7.bed"
  local bed_mm10="$out_dir/${prefix}.highconf.${VAR_TYPE}.mm10.bed"
  local bed_unmap="$out_dir/${prefix}.highconf.${VAR_TYPE}.unmapped.bed"
  local ag_tsv="$out_dir/${prefix}.alphagenome.mm10.tsv"
  local stats_txt="$out_dir/${prefix}.alphagenome.stats.txt"

  if [[ "$FORCE" -eq 0 && -s "$ag_tsv" ]]; then
    echo "[INFO] $sample: output exists, skip ($ag_tsv)"
    local n_map
    n_map="$(($(wc -l < "$ag_tsv") - 1))"
    [[ "$n_map" -lt 0 ]] && n_map=0
    echo -e "${sample}\t${in_vcf}\t${norm_vcf}\t${filt_vcf}\t${ag_tsv}\tNA\t${n_map}\tNA\tNA\tskip_exists" >> "$SUMMARY"
    return 0
  fi

  echo "[INFO] $sample: start"

  bcftools norm -f "$REF_FA" -m -any "$in_vcf" -Oz -o "$norm_vcf"
  tabix -f -p vcf "$norm_vcf"

  local filter_expr="QUAL>=${MIN_QUAL}"
  if bcftools view -h "$norm_vcf" | grep -q '^##INFO=<ID=DP,'; then
    filter_expr="${filter_expr} && INFO/DP>=${MIN_DP}"
  fi

  if [[ "$VAR_TYPE" == "snps" ]]; then
    bcftools view -v snps -i "$filter_expr" "$norm_vcf" -Oz -o "$filt_vcf"
  else
    bcftools view -i "$filter_expr" "$norm_vcf" -Oz -o "$filt_vcf"
  fi
  tabix -f -p vcf "$filt_vcf"

  bcftools query -f '%CHROM\t%POS0\t%POS\t%CHROM:%POS:%REF:%ALT\t%REF\t%ALT\n' "$filt_vcf" > "$bed_rn7"

  if [[ ! -s "$bed_rn7" ]]; then
    echo -e "variant_id\tCHROM\tPOS\tREF\tALT" > "$ag_tsv"
    echo "input_variants_rn7=0" > "$stats_txt"
    echo "mapped_variants_mm10=0" >> "$stats_txt"
    echo "unmapped_variants=0" >> "$stats_txt"
    echo "liftover_rate=0" >> "$stats_txt"
    echo -e "${sample}\t${in_vcf}\t${norm_vcf}\t${filt_vcf}\t${ag_tsv}\t0\t0\t0\t0\tempty_after_filter" >> "$SUMMARY"
    echo "[INFO] $sample: empty after filter"
    return 0
  fi

  liftOver "$bed_rn7" "$CHAIN" "$bed_mm10" "$bed_unmap"

  {
    echo -e "variant_id\tCHROM\tPOS\tREF\tALT"
    awk 'BEGIN{OFS="\t"}{print $4,$1,$3,$5,$6}' "$bed_mm10"
  } > "$ag_tsv"

  local n_in n_map n_unmap rate
  n_in=$(wc -l < "$bed_rn7")
  n_map=$(wc -l < "$bed_mm10")
  n_unmap=$(wc -l < "$bed_unmap")
  rate=$(awk -v a="$n_map" -v b="$n_in" 'BEGIN{if(b>0) printf "%.6f", a/b; else print "0"}')

  {
    echo "input_variants_rn7=${n_in}"
    echo "mapped_variants_mm10=${n_map}"
    echo "unmapped_variants=${n_unmap}"
    echo "liftover_rate=${rate}"
  } > "$stats_txt"

  if [[ "$SPLIT_LINES" -gt 0 ]]; then
    local tmp_body="$out_dir/.ag_body.tmp"
    tail -n +2 "$ag_tsv" > "$tmp_body"
    split -d -l "$SPLIT_LINES" "$tmp_body" "$out_dir/${prefix}.alphagenome.mm10.part."
    for p in "$out_dir/${prefix}.alphagenome.mm10.part."*; do
      [[ -f "$p" ]] || continue
      { head -n 1 "$ag_tsv"; cat "$p"; } > "${p}.tsv"
      rm -f "$p"
    done
    rm -f "$tmp_body"
  fi

  echo -e "${sample}\t${in_vcf}\t${norm_vcf}\t${filt_vcf}\t${ag_tsv}\t${n_in}\t${n_map}\t${n_unmap}\t${rate}\tok" >> "$SUMMARY"
  echo "[INFO] $sample: done (mapped=${n_map}/${n_in})"
}

mapfile -t SAMPLE_DIRS < <(find "$BASE_DIR" -mindepth 2 -maxdepth 2 -type d -name variant_calling | sort)
[[ "${#SAMPLE_DIRS[@]}" -gt 0 ]] || { echo "[FATAL] no variant_calling dirs under $BASE_DIR" >&2; exit 1; }

echo "[INFO] BASE_DIR=$BASE_DIR"
echo "[INFO] REF_FA=$REF_FA"
echo "[INFO] CHAIN=$CHAIN"
echo "[INFO] samples_detected=${#SAMPLE_DIRS[@]}"

for vc in "${SAMPLE_DIRS[@]}"; do
  sample="$(basename "$(dirname "$vc")")"
  process_sample "$sample"
done

echo "[DONE] all samples done"
echo "[OUT] $SUMMARY"
