#!/usr/bin/env bash
# benchmark-variants.sh — Compare variant calls across multiple callers
# Supports pairwise concordance (bcftools isec, then the genotypes of the shared
# sites) and truth set benchmarking (hap.py)
# Input: <sample>.vcf.gz in vcf/ (DeepVariant) and in every vcf_*/ directory
# (vcf_gatk, vcf_freebayes, vcf_octopus, vcf_clair3, or one of your own), and
# Strelka2's vcf_strelka2/results/variants/variants.vcf.gz
# Output: comparison tables in $GENOME_DIR/<sample>/benchmark/
#
# Truth sets: --truth VCF (with --regions BED) for any truth set, or
# --giab v4.2.1|v5.0q for one of GIAB's two HG002 GRCh38 small-variant
# benchmarks, downloaded into GENOME_DIR/giab/ on first use (v4.2.1 from GIAB's
# S3 mirror, v5.0q from NCBI, which holds the only copy) and checked by md5:
#   v4.2.1  NISTv4.2.1, chr1-22, mapping-based (the long-standing benchmark)
#   v5.0q   the draft assembly-based set from the T2T HG002 Q100 assembly,
#           with chrX, chrY and harder regions; hap.py gets --gender male
# With --giab, --regions keeps only the set's benchmark regions inside that BED
# (one chromosome, or a slice). Only an HG002 sequencing run gives meaningful
# numbers against either set.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [--truth <vcf> --regions <bed> | --giab v4.2.1|v5.0q [--regions <bed>]]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
shift

# --- Parse optional flags ---
TRUTH_VCF=""
REGIONS_BED=""
GIAB=""
while [ $# -gt 0 ]; do
  case "$1" in
    --truth)
      TRUTH_VCF="${2:?--truth requires a VCF path}"
      shift 2
      ;;
    --regions)
      REGIONS_BED="${2:?--regions requires a BED path}"
      shift 2
      ;;
    --giab)
      GIAB="${2:?--giab requires v4.2.1 or v5.0q}"
      shift 2
      ;;
    *)
      echo "ERROR: Unknown argument: $1" >&2
      echo "Usage: $0 <sample_name> [--truth <vcf> --regions <bed> | --giab v4.2.1|v5.0q [--regions <bed>]]" >&2
      exit 1
      ;;
  esac
done

# --- GIAB HG002 truth sets (--giab) ---
# Each set's VCF, its index and its benchmark-regions BED, with their md5:
# v5.0q's from GIAB's checksum.md5, v4.2.1's (no checksum file) as downloaded
# on 2026-10-07. An explicit --truth or --regions wins over the set's file.
HAPPY_EXTRA=()
if [ -n "$GIAB" ]; then
  [ -z "$TRUTH_VCF" ] || { echo "ERROR: use --giab or --truth, not both." >&2; exit 1; }
  # v4.2.1 comes from GIAB's S3 mirror (the same paths as NCBI's tree). v5.0q
  # has no mirror and comes from NCBI's giab/ftp/ path; NCBI's
  # ReferenceSamples/giab/ path to the same tree has answered 404 since
  # 2026-10-07. Each file is named by its full URL, so the link check requests
  # the files themselves. GIAB_V421_URL or GIAB_V5Q_URL points a set at another
  # copy of its folder; the md5s still decide what is accepted.
  case "$GIAB" in
    v4.2.1)
      GIAB_DIR=${GIAB_V421_URL:-}
      GIAB_FILES=("https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz dc750b3807d4af1f7ffec852e9c2f771"
                  "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi 121e2975fb3ff0317ae6a684d0ce6f2f"
                  "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed 97265e922a97c69a0391cf3f92a89b8b") ;;
    v5.0q)
      GIAB_DIR=${GIAB_V5Q_URL:-}
      GIAB_FILES=("https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz c71acc71069bf7cd7f51eb8fb0c1a1ab"
                  "https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi 58cab2a06e29b74a5bdc190ead079083"
                  "https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed 3366858af85875cbb3c579412ffa4c56") ;;
    *) echo "ERROR: --giab must be v4.2.1 or v5.0q, got '${GIAB}'" >&2; exit 1 ;;
  esac
  for entry in "${GIAB_FILES[@]}"; do
    url=${entry% *}
    f=${url##*/}
    [ -z "$GIAB_DIR" ] || url="${GIAB_DIR%/}/${f}"
    if [ ! -s "${GENOME_DIR}/giab/${f}" ]; then
      echo "Downloading GIAB HG002 ${GIAB}: ${url}"
      fetch "$url" "${GENOME_DIR}/giab/${f}" md5 "${entry#* }"
    elif [ "$(_digest md5 "${GENOME_DIR}/giab/${f}")" != "${entry#* }" ]; then
      # A file put there by hand (an interrupted wget -c leaves part of one)
      # is not the benchmark: stop rather than compare against it.
      echo "ERROR: ${GENOME_DIR}/giab/${f} does not match the md5 of GIAB's ${GIAB} file (${entry#* })." >&2
      echo "Delete it and run again to download it: rm '${GENOME_DIR}/giab/${f}'" >&2
      exit 1
    fi
  done
  TRUTH_VCF="${GENOME_DIR}/giab/$(basename "${GIAB_FILES[0]% *}")"
  SET_BED="${GENOME_DIR}/giab/$(basename "${GIAB_FILES[2]% *}")"
  if [ -n "$REGIONS_BED" ]; then
    # --regions with --giab: the set's benchmark regions inside that BED only.
    [ -f "$REGIONS_BED" ] || { echo "ERROR: Regions BED not found: ${REGIONS_BED}" >&2; exit 1; }
    CUT="${GENOME_DIR}/${SAMPLE}/benchmark/giab_${GIAB}_regions.bed"
    mkdir -p "$(dirname "$CUT")"
    # gzip -cdf reads a .bed.gz and passes a plain BED through; a truncated
    # file stops the step here instead of giving part of the regions.
    gzip -cdf -- "$REGIONS_BED" > "${CUT}.in" || { echo "ERROR: could not read ${REGIONS_BED}" >&2; rm -f "${CUT}.in"; exit 1; }
    awk 'BEGIN {OFS = "\t"} FNR == NR { if ($0 !~ /^(#|track|browser)/ && NF >= 3) { n[$1]++; s[$1, n[$1]] = $2 + 0; e[$1, n[$1]] = $3 + 0 }; next }
      { for (i = 1; i <= n[$1]; i++) { a = ($2 + 0 > s[$1, i] ? $2 + 0 : s[$1, i]); b = ($3 + 0 < e[$1, i] ? $3 + 0 : e[$1, i]); if (a < b) print $1, a, b } }' \
      "${CUT}.in" "$SET_BED" | sort -k1,1 -k2,2n > "$CUT"
    rm -f "${CUT}.in"
    if [ ! -s "$CUT" ]; then
      echo "ERROR: no ${GIAB} benchmark region lies inside ${REGIONS_BED}." >&2
      exit 1
    fi
    echo "Benchmark regions of ${GIAB} inside ${REGIONS_BED}: $(wc -l < "$CUT" | tr -d ' ') intervals"
    REGIONS_BED=$CUT
  else
    REGIONS_BED=$SET_BED
  fi
  # HG002 is male; hap.py does not infer the sex, and v5.0q has chrX and chrY.
  HAPPY_EXTRA=(--gender male)
  echo "Truth set: GIAB HG002 ${GIAB} (${TRUTH_VCF}), regions ${REGIONS_BED}"
fi

BENCHMARK_DIR="${GENOME_DIR}/${SAMPLE}/benchmark"
SUMMARY="${BENCHMARK_DIR}/summary.txt"
TSV="${BENCHMARK_DIR}/comparison.tsv"
REF="$REF_FASTA"

# --- Path validation helper ---
# Canonicalize GENOME_DIR and verify paths are within it (prevents sibling prefix matches)
# realpath is in GNU coreutils and in macOS 13 and later; readlink -f is the
# fallback for an older macOS (12.3 and later), and the path as given the last.
_resolve() {
  realpath -- "$1" 2>/dev/null \
    || readlink -f -- "$1" 2>/dev/null \
    || printf '%s\n' "$1"
}
GENOME_DIR_REAL=$(_resolve "$GENOME_DIR")
[ -d "$GENOME_DIR_REAL" ] || { echo "ERROR: GENOME_DIR does not exist: ${GENOME_DIR}" >&2; exit 1; }

within_genome_dir() {
  local p
  p=$(_resolve "$1")
  [ -e "$p" ] || return 1
  [[ "$p" == "$GENOME_DIR_REAL" || "$p" == "$GENOME_DIR_REAL"/* ]]
}

# --- Discover available caller VCFs ---
declare -a CALLER_NAMES=()
declare -a CALLER_VCFS=()

DV_VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
GATK_VCF="${GENOME_DIR}/${SAMPLE}/vcf_gatk/${SAMPLE}.vcf.gz"
FB_VCF="${GENOME_DIR}/${SAMPLE}/vcf_freebayes/${SAMPLE}.vcf.gz"
SK_VCF="${GENOME_DIR}/${SAMPLE}/vcf_strelka2/results/variants/variants.vcf.gz"
OCT_VCF="${GENOME_DIR}/${SAMPLE}/vcf_octopus/${SAMPLE}.vcf.gz"

if [ -f "$DV_VCF" ]; then
  CALLER_NAMES+=("DeepVariant")
  CALLER_VCFS+=("$DV_VCF")
fi
if [ -f "$GATK_VCF" ]; then
  CALLER_NAMES+=("GATK")
  CALLER_VCFS+=("$GATK_VCF")
fi
if [ -f "$FB_VCF" ]; then
  CALLER_NAMES+=("FreeBayes")
  CALLER_VCFS+=("$FB_VCF")
fi
if [ -f "$SK_VCF" ]; then
  CALLER_NAMES+=("Strelka2")
  CALLER_VCFS+=("$SK_VCF")
fi
if [ -f "$OCT_VCF" ]; then
  CALLER_NAMES+=("Octopus")
  CALLER_VCFS+=("$OCT_VCF")
fi
# Every other vcf_<name>/<sample>.vcf.gz: Clair3 (step 03e) and any caller's
# VCF placed there by hand. The same glob decides in run-all.sh whether
# BENCHMARK=true queues this step, so what queues it is also what it compares.
for vcf in "${GENOME_DIR}/${SAMPLE}"/vcf_*/"${SAMPLE}.vcf.gz"; do
  [ -f "$vcf" ] || continue
  dir=${vcf%/*}
  dir=${dir##*/vcf_}
  case "$dir" in
    gatk|freebayes|octopus) continue ;;
    # Step 03c writes results/variants/variants.vcf.gz; a hand-placed
    # vcf_strelka2/<sample>.vcf.gz counts only when that file is absent.
    strelka2) [ -f "$SK_VCF" ] && continue; name=Strelka2 ;;
    clair3) name=Clair3 ;;
    *[!A-Za-z0-9._-]*|"") echo "WARNING: skipping vcf_${dir}/: the directory name must be letters, digits, '.', '_' or '-'" >&2; continue ;;
    *) name=$dir ;;
  esac
  CALLER_NAMES+=("$name")
  CALLER_VCFS+=("$vcf")
done

NUM_CALLERS=${#CALLER_VCFS[@]}

echo "=== Variant Caller Benchmarking: ${SAMPLE} ==="
echo "Found ${NUM_CALLERS} caller VCF(s):"
for i in $(seq 0 $((NUM_CALLERS - 1))); do
  echo "  - ${CALLER_NAMES[$i]}: ${CALLER_VCFS[$i]}"
done

if [ "$NUM_CALLERS" -lt 2 ] && [ -z "$TRUTH_VCF" ]; then
  echo "" >&2
  echo "ERROR: Need at least 2 caller VCFs for pairwise comparison." >&2
  echo "Found VCFs in these locations:" >&2
  echo "  vcf/           (DeepVariant) — run scripts/03-deepvariant.sh" >&2
  echo "  vcf_gatk/      (GATK)       — run scripts/03a-gatk-haplotypecaller.sh" >&2
  echo "  vcf_freebayes/ (FreeBayes)  — run scripts/03b-freebayes.sh" >&2
  echo "  vcf_strelka2/  (Strelka2)   — run scripts/03c-strelka2-germline.sh" >&2
  echo "  vcf_octopus/   (Octopus)    — run scripts/03d-octopus.sh" >&2
  echo "  vcf_clair3/    (Clair3)     — run scripts/03e-clair3.sh (long reads)" >&2
  echo "  vcf_<name>/    (<name>)     — any other caller's <sample>.vcf.gz" >&2
  echo "" >&2
  echo "Or use --truth <vcf> --regions <bed> for single-caller truth set benchmarking." >&2
  exit 1
fi

if [ -n "$TRUTH_VCF" ] && [ "$NUM_CALLERS" -lt 1 ]; then
  echo "ERROR: Need at least 1 caller VCF for truth set benchmarking." >&2
  exit 1
fi

# Validate index files exist for all caller VCFs
for i in $(seq 0 $((NUM_CALLERS - 1))); do
  vcf="${CALLER_VCFS[$i]}"
  if [ ! -f "${vcf}.tbi" ]; then
    echo "ERROR: Index not found: ${vcf}.tbi" >&2
    echo "Run: bcftools index -t ${vcf}" >&2
    exit 1
  fi
done

# Validate reference FASTA (needed by both pairwise normalization and truth mode)
for f in "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# Validate regions BED (used by both modes)
if [ -n "$REGIONS_BED" ]; then
  if [ ! -f "$REGIONS_BED" ]; then
    echo "ERROR: Regions BED not found: ${REGIONS_BED}" >&2
    exit 1
  fi
  if ! within_genome_dir "$REGIONS_BED"; then
    echo "ERROR: --regions path must be under GENOME_DIR (${GENOME_DIR})." >&2
    echo "The container only mounts GENOME_DIR as /genome." >&2
    exit 1
  fi
fi

# Validate truth mode inputs
if [ -n "$TRUTH_VCF" ]; then
  for f in "$TRUTH_VCF" "${TRUTH_VCF}.tbi"; do
    if [ ! -f "$f" ]; then
      echo "ERROR: File not found: ${f}" >&2
      exit 1
    fi
  done
  if ! within_genome_dir "$TRUTH_VCF"; then
    echo "ERROR: --truth path must be under GENOME_DIR (${GENOME_DIR})." >&2
    echo "The container only mounts GENOME_DIR as /genome." >&2
    exit 1
  fi
fi

mkdir -p "$BENCHMARK_DIR"

# =============================================================================
# TRUTH SET MODE (hap.py)
# =============================================================================
if [ -n "$TRUTH_VCF" ]; then
  echo ""
  echo "=== Truth Set Benchmarking (hap.py) ==="
  echo "Truth VCF: ${TRUTH_VCF}"
  [ -n "$REGIONS_BED" ] && echo "Confident regions: ${REGIONS_BED}"
  echo ""
  echo "WARNING: Truth set benchmarking is only meaningful when the query VCF was"
  echo "generated from the SAME biological sample as the truth set. If the truth set"
  echo "is HG002, the query VCF must also come from HG002 sequencing data. Running"
  echo "hap.py against a non-matching sample produces meaningless precision/recall."
  echo ""
  if [ -z "$REGIONS_BED" ]; then
    echo "WARNING: No --regions BED provided. For GIAB truth sets, you should provide"
    echo "the high-confidence regions BED (e.g., HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed)."
    echo "Without it, variants outside confident regions inflate FP/FN counts and make"
    echo "precision/recall harder to interpret."
    echo ""
  fi

  # Build the TSV header
  printf "Caller\tSNP_TP\tSNP_FP\tSNP_FN\tSNP_Precision\tSNP_Recall\tSNP_F1\tINDEL_TP\tINDEL_FP\tINDEL_FN\tINDEL_Precision\tINDEL_Recall\tINDEL_F1\n" > "$TSV"

  {
    echo "================================================================================"
    echo "  VARIANT CALLER TRUTH SET BENCHMARK"
    echo "  Sample: ${SAMPLE}"
    echo "  Truth:  $(basename "$TRUTH_VCF")${GIAB:+ (GIAB HG002 ${GIAB})}"
    echo "  Generated: $(date -u '+%Y-%m-%d %H:%M UTC')"
    echo "================================================================================"
    echo ""
  } > "$SUMMARY"

  TRUTH_CONTAINER_PATH="${TRUTH_VCF/#$GENOME_DIR//genome}"
  REGIONS_FLAG=""
  if [ -n "$REGIONS_BED" ]; then
    REGIONS_CONTAINER_PATH="${REGIONS_BED/#$GENOME_DIR//genome}"
    REGIONS_FLAG="-f ${REGIONS_CONTAINER_PATH}"
    # hap.py compares chr1-22, chrX and chrY unless told otherwise, and stops
    # on one the reference lacks: give it the contigs of the regions BED.
    # gzip -cdf reads a .bed.gz and passes a plain BED through.
    LOCATIONS=$(gzip -cdf -- "$REGIONS_BED" | awk '$0 !~ /^(#|track|browser)/ && NF >= 3 {print $1}' | awk '!seen[$0]++' | paste -sd, -)
    [ -z "$LOCATIONS" ] || REGIONS_FLAG="${REGIONS_FLAG} -l ${LOCATIONS}"
  fi

  for i in $(seq 0 $((NUM_CALLERS - 1))); do
    CALLER="${CALLER_NAMES[$i]}"
    VCF="${CALLER_VCFS[$i]}"
    VCF_CONTAINER="${VCF/#$GENOME_DIR//genome}"
    PREFIX="/genome/${SAMPLE}/benchmark/happy_${CALLER}"

    echo ""
    echo "=== Running hap.py: ${CALLER} vs truth ==="

    # --root: the hap.py image has not been shown to run as an unprivileged user.
    # RTG Tools (vcfeval) runs ChooseMemory (90% of host RAM) and passes -Xmx on
    # the command line unless RTG_MEM is set; JAVA_TOOL_OPTIONS adds the OOM flag.
    HAPPY_XMX=$(jvm_xmx 8g)
    # shellcheck disable=SC2086
    run_in --root \
      --cpus 4 --memory 8g \
      -e RTG_MEM="${HAPPY_XMX#-Xmx}" \
      -e JAVA_TOOL_OPTIONS="$(jvm_opts 8g)" \
      "${HAPPY_IMAGE}" \
      /opt/hap.py/bin/hap.py \
        "${TRUTH_CONTAINER_PATH}" \
        "${VCF_CONTAINER}" \
        -r "${REF_FASTA_C}" \
        ${REGIONS_FLAG} \
        ${HAPPY_EXTRA[@]+"${HAPPY_EXTRA[@]}"} \
        -o "${PREFIX}" \
        --engine=vcfeval

    # Parse hap.py summary.csv
    HAPPY_CSV="${BENCHMARK_DIR}/happy_${CALLER}.summary.csv"
    if [ ! -f "$HAPPY_CSV" ]; then
      echo "WARNING: hap.py summary not found for ${CALLER}, skipping" >&2
      continue
    fi

    # Extract SNP and INDEL metrics from summary.csv
    # The columns are read by their header names: hap.py 0.3.12 writes FP.al
    # after FP.gt, so fixed positions (an older layout) read FP.al as the
    # recall and the recall as the precision.
    # happy_metric TYPE COLUMN: COLUMN of the PASS row of TYPE (SNP or INDEL).
    happy_metric() {
      awk -F',' -v t="$1" -v c="$2" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == c) k = i; next}
        k && $1 == t && $2 == "PASS" {print $k; exit}' "$HAPPY_CSV"
    }
    SNP_TP=$(happy_metric SNP TRUTH.TP)
    SNP_FP=$(happy_metric SNP QUERY.FP)
    SNP_FN=$(happy_metric SNP TRUTH.FN)
    SNP_PREC=$(happy_metric SNP METRIC.Precision)
    SNP_RECALL=$(happy_metric SNP METRIC.Recall)
    SNP_F1=$(happy_metric SNP METRIC.F1_Score)

    INDEL_TP=$(happy_metric INDEL TRUTH.TP)
    INDEL_FP=$(happy_metric INDEL QUERY.FP)
    INDEL_FN=$(happy_metric INDEL TRUTH.FN)
    INDEL_PREC=$(happy_metric INDEL METRIC.Precision)
    INDEL_RECALL=$(happy_metric INDEL METRIC.Recall)
    INDEL_F1=$(happy_metric INDEL METRIC.F1_Score)

    # Default empty fields to N/A
    for var in SNP_TP SNP_FP SNP_FN SNP_PREC SNP_RECALL SNP_F1 \
               INDEL_TP INDEL_FP INDEL_FN INDEL_PREC INDEL_RECALL INDEL_F1; do
      [ -z "${!var}" ] && printf -v "$var" '%s' 'N/A'
    done

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$CALLER" "$SNP_TP" "$SNP_FP" "$SNP_FN" "$SNP_PREC" "$SNP_RECALL" "$SNP_F1" \
      "$INDEL_TP" "$INDEL_FP" "$INDEL_FN" "$INDEL_PREC" "$INDEL_RECALL" "$INDEL_F1" >> "$TSV"
  done

  # Print results table
  {
    echo "--- SNP Accuracy ---"
    printf "%-14s %10s %10s %10s %10s %10s %10s\n" "Caller" "TP" "FP" "FN" "Precision" "Recall" "F1"
    printf "%-14s %10s %10s %10s %10s %10s %10s\n" "--------------" "----------" "----------" "----------" "----------" "----------" "----------"
    while IFS=$'\t' read -r caller stp sfp sfn sprec srec sf1 _itp _ifp _ifn _iprec _irec _if1; do
      printf "%-14s %10s %10s %10s %10s %10s %10s\n" "$caller" "$stp" "$sfp" "$sfn" "$sprec" "$srec" "$sf1"
    done < <(tail -n +2 "$TSV")
    echo ""
    echo "--- INDEL Accuracy ---"
    printf "%-14s %10s %10s %10s %10s %10s %10s\n" "Caller" "TP" "FP" "FN" "Precision" "Recall" "F1"
    printf "%-14s %10s %10s %10s %10s %10s %10s\n" "--------------" "----------" "----------" "----------" "----------" "----------" "----------"
    while IFS=$'\t' read -r caller _stp _sfp _sfn _sprec _srec _sf1 itp ifp ifn iprec irec if1; do
      printf "%-14s %10s %10s %10s %10s %10s %10s\n" "$caller" "$itp" "$ifp" "$ifn" "$iprec" "$irec" "$if1"
    done < <(tail -n +2 "$TSV")
  } | tee -a "$SUMMARY"

# =============================================================================
# PAIRWISE CONCORDANCE MODE (bcftools isec)
# =============================================================================
else
  echo ""
  echo "=== Pairwise Concordance (bcftools isec) ==="

  # Build the TSV header. Jaccard counts a site as shared when both callers
  # have the same allele there, whatever the genotype; GT_Concordant counts the
  # shared sites where the two genotypes are also the same.
  printf "CallerA\tCallerB\tShared\tA_Unique\tB_Unique\tJaccard\tGT_Concordant\tGT_Concordance\n" > "$TSV"

  {
    echo "================================================================================"
    echo "  VARIANT CALLER PAIRWISE CONCORDANCE"
    echo "  Sample: ${SAMPLE}"
    echo "  Generated: $(date -u '+%Y-%m-%d %H:%M UTC')"
    echo "================================================================================"
    echo ""
  } > "$SUMMARY"

  ISEC_REGIONS_FLAG=""
  if [ -n "$REGIONS_BED" ]; then
    REGIONS_BED_CONTAINER="${REGIONS_BED/#$GENOME_DIR//genome}"
    ISEC_REGIONS_FLAG="-R ${REGIONS_BED_CONTAINER}"
    echo "Restricted to regions BED: ${REGIONS_BED}"
  elif [ -n "${INTERVALS:-}" ]; then
    ISEC_REGIONS_FLAG="-r ${INTERVALS}"
    echo "Restricted to region: ${INTERVALS}"
  fi

  # site_gt VCF: CHROM, POS, REF, ALT and the first sample's genotype of each
  # record of a plain VCF, one line each (. when the record has no GT).
  site_gt() {
    awk -F'\t' '!/^#/ { g = "."; n = split($9, f, ":"); split($10, v, ":")
      for (i = 1; i <= n; i++) if (f[i] == "GT") { g = v[i]; break }
      print $1 "\t" $2 "\t" $4 "\t" $5 "\t" g }' "$1"
  }
  # gt_agree A_FILE B_FILE: the number of shared sites whose genotypes agree.
  # bcftools isec writes the shared records of A (0002) and of B (0003) in the
  # same order, one line per site, so the two files are read side by side and
  # never held in memory. Genotypes are compared unphased and with their
  # alleles sorted (1|0 = 0/1), and a homozygous call equals its haploid form
  # (1/1 = 1), so only a different set of alleles counts as a mismatch. A site
  # with no genotype on both sides (./., ., or no GT field) is not a match.
  gt_agree() {
    paste <(site_gt "$1") <(site_gt "$2") | awk -F'\t' '
      function canon(g,   a, n, i, j, t, same, out) {
        gsub(/\|/, "/", g)
        n = split(g, a, "/")
        for (i = 2; i <= n; i++) for (j = i; j > 1 && (a[j - 1] == "." || (a[j] != "." && a[j - 1] + 0 > a[j] + 0)); j--) { t = a[j]; a[j] = a[j - 1]; a[j - 1] = t }
        same = 1
        for (i = 2; i <= n; i++) if (a[i] != a[1]) same = 0
        if (same) return a[1]
        out = a[1]
        for (i = 2; i <= n; i++) out = out "/" a[i]
        return out
      }
      { if ($1 != $6 || $2 != $7 || $3 != $8 || $4 != $9) bad++
        else if (canon($5) == canon($10) && canon($5) != ".") agree++ }
      END { if (bad) print "WARNING: " bad " shared records of the two callers did not line up; counted as genotype mismatches" > "/dev/stderr"
        print agree + 0 }'
  }

  # Normalise each caller's VCF once (split multiallelics, left-align indels)
  # for a fair comparison; every pair below reads the normalised copies.
  declare -a NORM_VCFS=()
  for i in $(seq 0 $((NUM_CALLERS - 1))); do
    NORM="/genome/${SAMPLE}/benchmark/.norm_${CALLER_NAMES[$i]}.vcf.gz"
    echo "Normalising ${CALLER_NAMES[$i]}..."
    run_in \
      --cpus 2 --memory 4g \
      "${BCFTOOLS_IMAGE}" \
      bash -euo pipefail -c \
        'bcftools norm -m-both -f "$3" "$1" -Oz -o "$2" && bcftools index -f -t "$2"' \
        _ "${CALLER_VCFS[$i]/#$GENOME_DIR//genome}" "$NORM" "${REF_FASTA_C}"
    NORM_VCFS+=("$NORM")
  done

  for i in $(seq 0 $((NUM_CALLERS - 1))); do
    # Not `seq i+1 N-1`: BSD seq (macOS) counts down when i+1 > N-1.
    for ((j = i + 1; j < NUM_CALLERS; j++)); do
      CALLER_A="${CALLER_NAMES[$i]}"
      CALLER_B="${CALLER_NAMES[$j]}"
      ISEC_DIR="/genome/${SAMPLE}/benchmark/isec_${CALLER_A}_vs_${CALLER_B}"
      ISEC_HOST="${BENCHMARK_DIR}/isec_${CALLER_A}_vs_${CALLER_B}"

      echo ""
      echo "=== Comparing ${CALLER_A} vs ${CALLER_B} ==="

      # Clean previous run if present
      rm -rf "$ISEC_HOST"

      NORM_A="${NORM_VCFS[$i]}"
      NORM_B="${NORM_VCFS[$j]}"

      # shellcheck disable=SC2086
      run_in \
        --cpus 2 --memory 4g \
        "${BCFTOOLS_IMAGE}" \
        bcftools isec -p "${ISEC_DIR}" \
          -f .,PASS \
          ${ISEC_REGIONS_FLAG} \
          "${NORM_A}" "${NORM_B}"

      # Count variants in each output file
      # 0000.vcf = unique to A
      # 0001.vcf = unique to B
      # 0002.vcf = shared (from A's perspective)
      # 0003.vcf = shared (from B's perspective)
      A_UNIQUE=$(grep -c '^[^#]' "${ISEC_HOST}/0000.vcf" 2>/dev/null) || A_UNIQUE=0
      B_UNIQUE=$(grep -c '^[^#]' "${ISEC_HOST}/0001.vcf" 2>/dev/null) || B_UNIQUE=0
      SHARED=$(grep -c '^[^#]' "${ISEC_HOST}/0002.vcf" 2>/dev/null) || SHARED=0

      # Jaccard = shared / (A_unique + B_unique + shared)
      DENOM=$((A_UNIQUE + B_UNIQUE + SHARED))
      if [ "$DENOM" -gt 0 ]; then
        JACCARD=$(awk "BEGIN {printf \"%.4f\", ${SHARED} / ${DENOM}}")
      else
        JACCARD="0.0000"
      fi

      # Genotype concordance over the shared sites. Without both shared files
      # (or with no shared site) there is nothing to compare: N/A.
      GT_AGREE="N/A" GT_CONC="N/A"
      if [ "$SHARED" -gt 0 ] && [ -f "${ISEC_HOST}/0002.vcf" ] && [ -f "${ISEC_HOST}/0003.vcf" ]; then
        GT_AGREE=$(gt_agree "${ISEC_HOST}/0002.vcf" "${ISEC_HOST}/0003.vcf")
        GT_CONC=$(awk "BEGIN {printf \"%.4f\", ${GT_AGREE} / ${SHARED}}")
      fi

      echo "  ${CALLER_A} unique: ${A_UNIQUE}"
      echo "  ${CALLER_B} unique: ${B_UNIQUE}"
      echo "  Shared:             ${SHARED}"
      echo "  Jaccard index:      ${JACCARD}"
      echo "  Same genotype:      ${GT_AGREE} of ${SHARED} shared (${GT_CONC})"

      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$CALLER_A" "$CALLER_B" "$SHARED" "$A_UNIQUE" "$B_UNIQUE" "$JACCARD" "$GT_AGREE" "$GT_CONC" >> "$TSV"
    done
  done

  # Clean up the normalised copies
  rm -f "${BENCHMARK_DIR}"/.norm_*.vcf.gz "${BENCHMARK_DIR}"/.norm_*.vcf.gz.tbi

  # Print results table
  {
    echo ""
    printf "%-14s %-14s %12s %12s %12s %10s %10s\n" "Caller A" "Caller B" "Shared" "A Unique" "B Unique" "Jaccard" "GT Concord"
    printf "%-14s %-14s %12s %12s %12s %10s %10s\n" "--------------" "--------------" "------------" "------------" "------------" "----------" "----------"
    while IFS=$'\t' read -r ca cb shared au bu jaccard _gtagree gtconc; do
      printf "%-14s %-14s %12s %12s %12s %10s %10s\n" "$ca" "$cb" "$shared" "$au" "$bu" "$jaccard" "$gtconc"
    done < <(tail -n +2 "$TSV")
    echo ""
    echo "NOTE: Jaccard index = shared / (A_unique + B_unique + shared), where a site is"
    echo "shared when both callers have the same allele at the same position, whatever"
    echo "the genotype. GT Concord = shared sites with the same genotype / shared sites"
    echo "(phase and allele order ignored, 1/1 = 1). Both are computed on PASS and"
    echo "unfiltered (.) variants after normalization (bcftools norm -m-both)."
    echo "They measure agreement between callers, not accuracy: use --truth or --giab"
    echo "for precision and recall."
  } | tee -a "$SUMMARY"
fi

echo ""
echo "=== Benchmarking complete ==="
echo "Summary: ${SUMMARY}"
echo "TSV:     ${TSV}"
