#!/usr/bin/env bash
# CPSR — Cancer Predisposition Sequencing Reporter
# Input: Germline VCF + PCGR 2.x data bundle + VEP cache
# Output: HTML report + classified variant TSV
# Requires: ~7 GB ref data bundle + VEP cache (download once, reuse for all samples)
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/secondary-findings.sh
. "$(dirname "$0")/lib/secondary-findings.sh"
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
VCF_DIR=${VCF_DIR:-vcf}
VCF="${SAMPLE_DIR}/${VCF_DIR}/${SAMPLE}.vcf.gz"
VEP_DIR="${GENOME_DIR}/vep_cache"
REFDATA_DIR="${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}"
OUTPUT_DIR="${SAMPLE_DIR}/cpsr"

echo "=== CPSR Cancer Predisposition: ${SAMPLE} ==="
echo "Input VCF: ${VCF}"
echo "VEP cache: ${VEP_DIR}"
echo "Ref data bundle: ${REFDATA_DIR}"
echo "Output: ${OUTPUT_DIR}"

# Validate inputs
if [ ! -f "$VCF" ]; then
  echo "ERROR: VCF not found: ${VCF}" >&2
  exit 1
fi

# CPSR runs the VEP release inside the PCGR image (PCGR_VEP_CACHE_RELEASE in
# versions.env), not the one step 13 uses.
if [ ! -f "${VEP_DIR}/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt" ]; then
  echo "ERROR: VEP release-${PCGR_VEP_CACHE_RELEASE} cache not found at ${VEP_DIR}/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/" >&2
  echo "${PCGR_IMAGE} requires the VEP ${PCGR_VEP_CACHE_RELEASE} cache (different from step 13's release-${VEP_CACHE_RELEASE})." >&2
  echo "Install it with: ${PGP_ROOT}/scripts/setup.sh --clinical-data ${GENOME_DIR}" >&2
  # The URL is the table's (og setup source); without og the setup command above is the hint.
  if CACHE_URL=$(vep_cache_url "$PCGR_VEP_CACHE_RELEASE" 2>/dev/null) && [ -n "$CACHE_URL" ]; then
    echo "Or download and extract it by hand:" >&2
    echo "  mkdir -p ${VEP_DIR}" >&2
    echo "  curl -fL -C - -o ${VEP_DIR}/$(basename "$CACHE_URL") ${CACHE_URL}" >&2
    echo "  tar xzf ${VEP_DIR}/$(basename "$CACHE_URL") -C ${VEP_DIR}" >&2
  fi
  exit 1
fi

if [ ! -d "${REFDATA_DIR}/data" ]; then
  echo "ERROR: PCGR 2.x ref data bundle not found at ${REFDATA_DIR}/data/" >&2
  echo "Install it with: ${PGP_ROOT}/scripts/setup.sh --clinical-data ${GENOME_DIR}" >&2
  if BUNDLE_URL=$(source_of pcgr_bundle url 2>/dev/null) && [ -n "$BUNDLE_URL" ]; then
    echo "Or download and extract it by hand:" >&2
    echo "  cd ${GENOME_DIR}/pcgr_data" >&2
    echo "  curl -fL -C - -O ${BUNDLE_URL}" >&2
    echo "  tar xzf ${BUNDLE_URL##*/}" >&2
    echo "  mkdir -p ${PCGR_DATA_BUNDLE} && mv data/ ${PCGR_DATA_BUNDLE}/" >&2
  fi
  exit 1
fi

mkdir -p "$OUTPUT_DIR"

# CPSR stops on a --sample_id outside 3 to 40 characters (PCGR 2.3.2): it gets
# bin/cpsr_sample_id's id, and its files are renamed back to ${SAMPLE}.cpsr.*
# after the run. CPSR's own HTML title then shows that id.
CPSR_ID=$(sh "${PGP_ROOT}/bin/cpsr_sample_id" "$SAMPLE")
[ "$CPSR_ID" = "$SAMPLE" ] \
  || echo "CPSR takes a sample id of 3 to 40 characters: it runs as '${CPSR_ID}', and its files are renamed to ${SAMPLE}.cpsr.*"

# CPSR 2.3 gives every variant in the panel genes its own class
# (CPSR_CLASSIFICATION), so 2.2's --classify_all is gone (2.3 refuses it).
# The final class (CLASSIFICATION, source in ASSERTION_AUTHORITY) is
# ClinVar's unless ClinVar has no record or a conflicted one: the default
# --clinvar_trust_level 0. The reports (og summary collect) count the
# final class and list every row where CPSR's own class and ClinVar's
# disagree on P/LP.

# ACMG secondary findings (genes outside CPSR's cancer panels, such as cardiac
# and metabolic ones) are reported unless CPSR_SECONDARY_FINDINGS=false: some
# people do not want to learn about them. run-all.sh reads the same switch and
# passes --cpsr_secondary_findings false to the Nextflow module.
CPSR_EXTRA=()
SF=$(secondary_findings_setting "$SAMPLE_DIR" "${CPSR_SECONDARY_FINDINGS:-}")
case "$SF" in
  true) CPSR_EXTRA+=(--secondary_findings) ;;
  false) echo "Secondary findings: off (CPSR_SECONDARY_FINDINGS=false)" ;;
  *) echo "ERROR: CPSR_SECONDARY_FINDINGS must be true or false, got '${SF}'" >&2; exit 1 ;;
esac
save_secondary_findings_setting "$SAMPLE_DIR" "$SF" "${CPSR_SECONDARY_FINDINGS:-}"

# CPSR gives bcftools sort its output path as a temporary-directory prefix.
# Put the output below the mount so the sorter can create a sibling as the caller.
CPSR_STAGE=$(mktemp -d "$OUTPUT_DIR/.cpsr.XXXXXX")
trap 'rm -rf -- "$CPSR_STAGE"' EXIT
mkdir "$CPSR_STAGE/report"
run_in --cpus 4 --memory 16g \
  -v "${VEP_DIR}:/mnt/.vep" \
  -v "${REFDATA_DIR}:/mnt/bundle" \
  -v "${SAMPLE_DIR}/${VCF_DIR}:/mnt/inputs" \
  -v "$CPSR_STAGE:/mnt/outputs" \
  "${PCGR_IMAGE}" \
  cpsr \
    --input_vcf "/mnt/inputs/${SAMPLE}.vcf.gz" \
    --vep_dir /mnt/.vep \
    --refdata_dir /mnt/bundle \
    --output_dir /mnt/outputs/report \
    --genome_assembly grch38 \
    --sample_id "${CPSR_ID}" \
    --panel_id 0 \
    ${CPSR_EXTRA[@]+"${CPSR_EXTRA[@]}"} \
    --force_overwrite
sh "${PGP_ROOT}/bin/cpsr_sample_id" --rename "$CPSR_STAGE/report" "$SAMPLE"
for result in "$CPSR_STAGE/report/"*; do
  [ -e "$result" ] || break
  mv -f -- "$result" "$OUTPUT_DIR/"
done

# The cDNA read check of step 06 on CPSR's P/LP rows (final class or CPSR's
# own): spliced cDNA or expression-vector DNA in the sample gives alt reads
# clipped exactly at an exon edge, and CPSR classes a novel variant such a
# construct carries like any other. og cdna check --cpsr reads the rows
# from the classification table and writes ${SAMPLE}_cpsr_cdna_check.tsv,
# which the reports put beside each row. Same BAM and exons as step 06.
CLASS_TSV="${OUTPUT_DIR}/${SAMPLE}.cpsr.grch38.classification.tsv.gz"
CDNA_TSV="${OUTPUT_DIR}/${SAMPLE}_cpsr_cdna_check.tsv"
BAM="${SAMPLE_DIR}/${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam"
EXONS_BED=$(data_file gencode_exons) || true
if [ ! -s "$CLASS_TSV" ]; then
  rm -f "$CDNA_TSV"
  echo "cDNA read check: skipped, CPSR wrote no classification table"
else
  if [ ! -f "$BAM" ] || [ ! -f "${BAM}.bai" ]; then
    CDNA_ARGS=(--skip "no BAM (${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam with its .bai)")
  elif [ ! -s "$EXONS_BED" ]; then
    CDNA_ARGS=(--skip "no GENCODE exons (scripts/setup.sh installs them)")
  else
    CDNA_ARGS=(--bam "$(cpath "$BAM")" --exons "$(cpath "$EXONS_BED")")
  fi
  # og reads the BAM itself and writes a relative path from OUTPUT_DIR.
  run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
    /pgp-bin/og cdna check --cpsr "$(cpath "$CLASS_TSV")" --out "${CDNA_TSV##*/}.part" "${CDNA_ARGS[@]}"
  mv "${CDNA_TSV}.part" "$CDNA_TSV"
fi

echo "=== CPSR complete ==="
echo "HTML report: ${OUTPUT_DIR}/${SAMPLE}.cpsr.grch38.html"
echo "Variant table: ${OUTPUT_DIR}/${SAMPLE}.cpsr.grch38.classification.tsv.gz"
[ ! -f "$CDNA_TSV" ] || echo "cDNA read check: ${CDNA_TSV}"
