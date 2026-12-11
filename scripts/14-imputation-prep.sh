#!/usr/bin/env bash
# Imputation Prep — Split VCF by chromosome for Michigan Imputation Server upload
# Creates one PASS (and unfiltered) bgzipped, tabix-indexed VCF per chromosome,
# chr1-22 and chrX, in one container and one pass per chromosome.
# NOTE: MIS requires 20+ samples per job. Single WGS = mainly useful for phasing.
# Input: the variant-only VCF, where a site that matches the reference is
# absent, not a confirmed 0/0. With IMPUTATION_SITES (a CHROM<TAB>POS file of
# the reference panel's sites, or a VCF of them, inside GENOME_DIR) and step
# 03's gVCF, the input is instead every panel site genotyped from the gVCF:
# variant calls and 0/0 calls, with uncovered sites left out. A panel of tens
# of millions of sites needs a few GB of memory here.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
validate_sample "$SAMPLE"
VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
GVCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz"
IMPUTATION_SITES=${IMPUTATION_SITES:-}
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/imputation"
MIS_DIR="${OUTPUT_DIR}/mis_ready"

echo "=== Imputation Prep: ${SAMPLE} ==="

if [ ! -f "$VCF" ]; then
  echo "ERROR: File not found: ${VCF}" >&2
  exit 1
fi
if ! variant_input_index "$VCF" >/dev/null; then
  echo "ERROR: No Tabix or CSI index found for ${VCF}" >&2
  exit 1
fi
if [ -n "$IMPUTATION_SITES" ] && [ ! -f "$IMPUTATION_SITES" ]; then
  echo "ERROR: IMPUTATION_SITES needs ${IMPUTATION_SITES}." >&2
  exit 1
fi
mkdir -p "$MIS_DIR"

if [ -n "$IMPUTATION_SITES" ]; then
  prepare_variant_inputs "$VCF" "$GVCF" required "$OUTPUT_DIR"
  GVCF=$CHECKED_GVCF
else
  prepare_variant_inputs "$VCF" "" optional "$OUTPUT_DIR"
fi
INPUT_C=$(cpath "$CHECKED_VCF")
if [ -n "$IMPUTATION_SITES" ]; then
  SITES_C=$(cpath "$IMPUTATION_SITES") || exit 2
  echo "Input: the sites in ${IMPUTATION_SITES}, genotyped from ${GVCF}"
  # Keep the panel VCF private to this invocation. An empty selection
  # must fail before the chromosome loop can replace or remove outputs.
  INPUT_C=$(cpath "${CHECKED_INPUT_DIR}/${SAMPLE}.panel_sites.vcf.gz")
  # shellcheck disable=SC2016  # $1 to $4 belong to the inner bash
  run_in --cpus 2 --memory 8g \
    -v "${PGP_ROOT}/scripts/lib/gvcf-panel-sites.sh:/gvcf-panel-sites.sh:ro" \
    "${BCFTOOLS_IMAGE}" \
    bash -euo pipefail -c '
      bash /gvcf-panel-sites.sh "$1" "$2" "$3" \
        | bcftools view -Oz -o "$4" --write-index=tbi
      if ! bcftools index -s "$4" | awk '\''$3 > 0 && $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X)$/ {found=1} END {exit !found}'\''; then
        echo "ERROR: IMPUTATION_SITES selected no usable records on chr1-22 or chrX. Use the normalized chr-named GRCh38 coordinates." >&2
        exit 1
      fi' \
    _ "${REF_FASTA_C}" "$SITES_C" "$(cpath "$GVCF")" "$INPUT_C"
elif [ -f "$GVCF" ]; then
  echo "Input: ${VCF} (variant sites only). Set IMPUTATION_SITES to the panel's site list"
  echo "  to add the sites where you match the reference, genotyped from ${GVCF}."
fi

# One container for all chromosomes; each file is written under a .part name
# with its index (--write-index) and renamed when both are complete: the old
# index goes first, then the VCF, then its index, so an index never sits
# beside a VCF it was not built from. A chromosome the VCF's index lists no
# record on gets no file (a file left by an earlier run on another input is
# removed), and the log names it (bcftools would stop on a region it cannot
# place).
CHROMS=()
for i in $(seq 1 22) X; do CHROMS+=("chr${i}"); done
run_in --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bash -euo pipefail -c '
    in=$1 out=$2 sample=$3; shift 3
    present=" $(bcftools index -s "$in" | cut -f1 | tr "\n" " ") "
    for chr in "$@"; do
      case "$present" in
        *" ${chr} "*) ;;
        *)
          echo "No records on ${chr}: no file."
          rm -f "${out}/${sample}_${chr}.vcf.gz" "${out}/${sample}_${chr}.vcf.gz.tbi"
          continue ;;
      esac
      echo "MIS-ready ${chr}..."
      part="${out}/${sample}_${chr}.part.vcf.gz"
      final="${out}/${sample}_${chr}.vcf.gz"
      bcftools view -f PASS,. -r "$chr" -Oz --write-index=tbi -o "$part" "$in"
      rm -f "${final}.tbi"
      mv -f "$part" "$final"
      mv -f "${part}.tbi" "${final}.tbi"
    done' \
  _ "$INPUT_C" "/genome/${SAMPLE}/imputation/mis_ready" "$SAMPLE" "${CHROMS[@]}"

echo "=== Imputation prep complete ==="
echo "MIS-ready VCFs: ${MIS_DIR}/${SAMPLE}_chr{1-22,X}.vcf.gz"
echo ""
echo "Next steps:"
echo "  1. Register at https://imputationserver.sph.umich.edu"
echo "  2. Upload the 23 chromosome VCFs (chr1-22 and chrX)"
echo "  3. Select: refpanel=TOPMed r2, population=eur, build=hg38"
echo "  4. Results expire after 7 days — download immediately"
