# ChIP-seq 실제 분석 파이프라인 (01-05 이후)

이 문서는 `/Users/pete/Desktop/playground/epigenetic_analysis/ChIP-seq_2015_Duclot_Kabbaj/scripts`의 `01~05` 실행이 끝난 뒤,
`05_final_integration.sh` 산출물을 기반으로 **실제 생물학적 해석**을 진행하는 절차를 정리한다.

## 1. 분석 목표

- Egr1 ChIP-seq의 조건별(Male / Proestrus / Diestrus) 결합 부위 차이를 정리
- 공통 결합(핵심 regulatory set)과 조건 특이 결합(condition-specific set) 분리
- 각 peak를 유전자(프로모터/근접 유전자)에 연결
- 최종적으로 후보 유전자/구간 우선순위 리스트 생성

## 2. 전제 산출물 (05 완료 기준)

기본 출력 루트: `./out_chip_rn7_se/05_final`

핵심 파일:
- `male_peaks.narrowPeak` (또는 broad 모드면 `male_peaks.broadPeak`)
- `proestrus_peaks.narrowPeak`
- `diestrus_peaks.narrowPeak`
- `all_peaks.narrowPeak`
- `05_pooled_peak_summary.tsv`
- `05_pooled_group_overlap.tsv`
- `05_consensus_from_ip_samples.bed`
- `05_final_manifest.tsv`

이전 단계 요약 파일:
- `./out_chip_rn7_se/03_peaks_tracks_summary.tsv`
- `./out_chip_rn7_se/04_qc_core.tsv`
- `./out_chip_rn7_se/04_frip.tsv`
- `./out_chip_rn7_se/04_peaks_stats.tsv`

## 3. 권장 디렉토리

```bash
cd /Users/pete/Desktop/playground/epigenetic_analysis/ChIP-seq_2015_Duclot_Kabbaj
mkdir -p analysis_after_05/{01_qc_gate,02_peak_sets,03_annotation,04_quantification,05_reports}
```

## 4. Step A: QC Gate (해석 전 필터링)

입력:
- `./out_chip_rn7_se/04_qc_core.tsv`
- `./out_chip_rn7_se/04_frip.tsv`

권장 기준(프로젝트 상황에 따라 조정):
- mapped reads: `>= 5,000,000`
- FRiP: `>= 0.01` (TF ChIP은 실험 품질에 따라 더 높게 기대 가능)

예시(샘플 선별 테이블 생성):

```bash
awk 'BEGIN{FS=OFS="\t"} NR==1{print $0,"pass_mapped"; next} {pass=($3>=5000000)?"PASS":"FAIL"; print $0,pass}' \
  ./out_chip_rn7_se/04_qc_core.tsv \
  > analysis_after_05/01_qc_gate/qc_with_gate.tsv

awk 'BEGIN{FS=OFS="\t"} NR==1{print $0,"pass_frip"; next} {frip=$4+0; pass=(frip>=0.01)?"PASS":"FAIL"; print $0,pass}' \
  ./out_chip_rn7_se/04_frip.tsv \
  > analysis_after_05/01_qc_gate/frip_with_gate.tsv
```

## 5. Step B: 조건별 공통/특이 peak set 만들기

입력:
- `./out_chip_rn7_se/05_final/male_peaks.narrowPeak`
- `./out_chip_rn7_se/05_final/proestrus_peaks.narrowPeak`
- `./out_chip_rn7_se/05_final/diestrus_peaks.narrowPeak`

출력:
- `common_3groups.bed` (3그룹 공통)
- `male_specific.bed`, `proestrus_specific.bed`, `diestrus_specific.bed`

```bash
M=./out_chip_rn7_se/05_final/male_peaks.narrowPeak
P=./out_chip_rn7_se/05_final/proestrus_peaks.narrowPeak
D=./out_chip_rn7_se/05_final/diestrus_peaks.narrowPeak
OUT=analysis_after_05/02_peak_sets
mkdir -p "$OUT"

# 3-group common
bedtools intersect -a "$M" -b "$P" -u | bedtools intersect -a - -b "$D" -u > "$OUT/common_3groups.bed"

# male specific
bedtools intersect -a "$M" -b "$P" -v | bedtools intersect -a - -b "$D" -v > "$OUT/male_specific.bed"

# proestrus specific
bedtools intersect -a "$P" -b "$M" -v | bedtools intersect -a - -b "$D" -v > "$OUT/proestrus_specific.bed"

# diestrus specific
bedtools intersect -a "$D" -b "$M" -v | bedtools intersect -a - -b "$P" -v > "$OUT/diestrus_specific.bed"
```

## 6. Step C: Peak Annotation (유전자 연결)

### 옵션 1: HOMER annotatePeaks.pl 사용

```bash
# 예시: common peak annotation
annotatePeaks.pl analysis_after_05/02_peak_sets/common_3groups.bed rn7 \
  > analysis_after_05/03_annotation/common_3groups.homer_annot.tsv
```

### 옵션 2: ChIPseeker (R) 사용

- 입력 BED를 `annotatePeak()`로 처리
- promoter(예: TSS ±2kb), intron, intergenic 비율 비교

권장 출력:
- `*_annot.tsv` (peak별 nearest gene, distance to TSS)
- 조건별 상위 유전자 리스트

## 7. Step D: Consensus peak 기반 샘플별 signal matrix 생성

목표: 샘플 단위 정량 행렬을 만들어 조건 비교(통계) 가능하게 함.

입력:
- consensus: `./out_chip_rn7_se/05_final/05_consensus_from_ip_samples.bed`
- 샘플 BAM: `./out_chip_rn7_se/<SRR>/align/<SRR>.final.bam`
- IP 샘플 목록: `./scripts/chip_ip_samples.txt`

```bash
CONS=./out_chip_rn7_se/05_final/05_consensus_from_ip_samples.bed
OUT=analysis_after_05/04_quantification
mkdir -p "$OUT"

while read -r s; do
  [[ -z "$s" ]] && continue
  BAM="./out_chip_rn7_se/${s}/align/${s}.final.bam"
  bedtools coverage -a "$CONS" -b "$BAM" -counts > "$OUT/${s}.counts.tsv"
done < ./scripts/chip_ip_samples.txt
```

다음 단계:
- `R`에서 count matrix merge
- 라이브러리 크기 정규화(CPM/TMM)
- 조건별 비교(예: edgeR/DESeq2 유사 접근; peak count matrix 기반)

## 8. Step E: 모티프/기능 해석

### 모티프 분석
- 대상: `male_specific.bed`, `proestrus_specific.bed`, `diestrus_specific.bed`
- 기대: Egr1 motif 및 공조 TF motif 차이 탐지

예시(HOMER):

```bash
findMotifsGenome.pl analysis_after_05/02_peak_sets/male_specific.bed rn7 analysis_after_05/05_reports/motif_male -size given
findMotifsGenome.pl analysis_after_05/02_peak_sets/proestrus_specific.bed rn7 analysis_after_05/05_reports/motif_proestrus -size given
findMotifsGenome.pl analysis_after_05/02_peak_sets/diestrus_specific.bed rn7 analysis_after_05/05_reports/motif_diestrus -size given
```

### 기능 분석
- annotation 결과의 유전자 집합으로 GO/pathway 수행
- Male/Proestrus/Diestrus별 enriched pathway 비교

## 9. 최종 리포트 구성 권장

`analysis_after_05/05_reports/final_summary.md`에 최소 포함:
- 샘플별 QC 표(mapped, FRiP, peak 수)
- 조건별 pooled peak 수
- 공통/특이 peak 수
- 특이 peak top motif
- 조건별 상위 후보 유전자(예: TSS 근접 + 신호 상위)
- 후속 검증 우선순위 10개 구간

## 10. 실제 실행 순서 (요약)

1. `04_qc_core.tsv`, `04_frip.tsv`로 QC gate
2. `05_final/*_peaks.*`로 common/specific peak set 생성
3. peak annotation으로 유전자 연결
4. `05_consensus_from_ip_samples.bed`로 샘플별 count matrix 생성
5. 조건 비교 통계 + motif + pathway 통합
6. 최종 후보 좌표/유전자 리스트 도출

## 11. 참고

- 본 문서는 `scripts/01~05`가 완료되었다는 가정 하에 작성됨
- `PEAK_MODE=broad`로 05를 실행했다면 `.narrowPeak` 대신 `.broadPeak` 파일명을 사용
- bedtools/HOMER/R 패키지는 환경에 따라 추가 설치 필요 가능
