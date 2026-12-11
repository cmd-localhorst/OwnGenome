#!/usr/bin/env bash
# Delly — Structural variant caller (paired-end + split-read + read-depth)
# Input: Sorted BAM + reference FASTA, and the sample's sex (male or female)
#   when known. Delly genotypes chrX and chrY by sex; without a sex it infers
#   one from coverage (--sex auto).
# Output: SV VCF (DEL, DUP, INV, BND, INS)
# Runtime: ~2-4 hours per 30X genome
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
SEX=${2:-}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/alignment-provenance.sh
. "$(dirname "$0")/lib/alignment-provenance.sh"
validate_sample "$SAMPLE"
case "$SEX" in
  ''|male|female) ;;
  *) echo "ERROR: sex must be 'male' or 'female' (or left out), got '${SEX}'." >&2; exit 2 ;;
esac
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
BAM="${SAMPLE_DIR}/aligned/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/delly"

echo "=== Delly SV calling: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Output: ${OUTPUT_DIR}"
echo "Sex: ${SEX:-not given (Delly infers it from coverage)}"

# Validate inputs
for f in "$BAM" "${BAM}.bai" "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "$OUTPUT_DIR"

# Delly's GRCh38 exclude map (telomeres, centromeres and every contig beyond
# chr1-22, X, Y and M), from a fixed commit of the Delly repository, installed
# by setup.sh. Without it Delly spends hours in those regions and calls
# artefacts there.
EXCL_ARGS=()
if EXCL=$(data_file delly_exclude); then
  echo "Exclude map: ${EXCL}"
  EXCL_ARGS=(-x "$(cpath "$EXCL")")
else
  echo "WARNING: Delly's exclude map is not installed (${EXCL}); calling without it,"
  echo "  which is slower and calls artefacts in centromeres, telomeres and extra contigs."
  echo "  Install it with: ./scripts/setup.sh ${GENOME_DIR}"
fi

BAM_STAMP=$(alignment_input_stamp "$BAM") || BAM_STAMP=
REF_STAMP=$(alignment_input_stamp "$REF_FASTA") || REF_STAMP=

echo "[1/3] Calling structural variants..."
# Delly 2.3.0 renamed the short-read caller from `delly call` to `delly sr`.
# --sex: the declared sex, or auto (Delly's own default) when none is given.
run_in --cpus 4 --memory 8g \
  "$DELLY_IMAGE" \
  delly sr \
    -g "${REF_FASTA_C}" \
    --sex "${SEX:-auto}" \
    ${EXCL_ARGS[@]+"${EXCL_ARGS[@]}"} \
    -o "/genome/${SAMPLE}/delly/${SAMPLE}_sv.bcf" \
    "/genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"

echo "[2/3] Converting BCF to VCF..."
# Delly uses the BAM read-group sample name. This BCF came from the one
# BAM selected for this run, so bind its single sample to the run's name.
bcf="/genome/${SAMPLE}/delly/${SAMPLE}_sv.bcf"
native_sample=$(run_in "$BCFTOOLS_IMAGE" bcftools query -l "$bcf")
if [[ -z "$native_sample" || "$native_sample" == *$'\n'* ]]; then
  echo "ERROR: Delly output must contain exactly one sample for $SAMPLE." >&2
  exit 2
fi
if [[ "$native_sample" != "$SAMPLE" ]]; then
  name_dir=$(mktemp -d "${OUTPUT_DIR}/.delly-sample.XXXXXXXX")
  trap 'rm -rf -- "$name_dir"' EXIT
  printf '%s\n' "$SAMPLE" > "$name_dir/sample.txt"
  rebound=$(cpath "$name_dir/rebound.bcf")
  run_in "$BCFTOOLS_IMAGE" bcftools reheader -s "$(cpath "$name_dir/sample.txt")" -o "$rebound" "$bcf"
  bcf=$rebound
fi
run_in "$BCFTOOLS_IMAGE" bcftools view "$bcf" \
  -Oz -o "/genome/${SAMPLE}/delly/${SAMPLE}_sv.vcf.gz"

echo "[3/3] Indexing VCF..."
run_in "$BCFTOOLS_IMAGE" \
  bcftools index -f -t \
    "/genome/${SAMPLE}/delly/${SAMPLE}_sv.vcf.gz"

write_alignment_provenance sv-vcf "$BAM" "$REF_FASTA" "${OUTPUT_DIR}/${SAMPLE}_sv.vcf.gz" "$BAM_STAMP" "$REF_STAMP"

echo "=== Delly complete ==="
echo "Results: ${OUTPUT_DIR}/${SAMPLE}_sv.vcf.gz"
echo ""
echo "View PASS variants only:"
echo "  bcftools view -f PASS ${OUTPUT_DIR}/${SAMPLE}_sv.vcf.gz"
echo ""
echo "Count by SV type:"
echo "  bcftools query -f '%INFO/SVTYPE\n' ${OUTPUT_DIR}/${SAMPLE}_sv.vcf.gz | sort | uniq -c"
