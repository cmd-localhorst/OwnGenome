#!/usr/bin/env bash
# 43-archaic.sh — Neanderthal and Denisovan ancestry: the share and the segments you carry
# Usage: ./scripts/43-archaic.sh <sample_name>
#
# Opt-in. IBDmix (Chen et al. 2020, Cell) compares your genome with three
# high-coverage archaic genomes, the Altai and Vindija 33.19 Neanderthals and
# the Altai Denisovan, and calls the stretches you share with one of them.
# It needs the archaic data setup.sh --archaic builds (reference/archaic/):
#   1. og archaic genotypes writes IBDmix's genotype file of each
#      chromosome: the archaic genotypes, yours from the VCF, and 100
#      stand-ins carrying round(AF x 200) ALT alleles of ARCHAIC_POP at each
#      site (IBDmix takes the modern frequency from the modern columns, yours
#      included, and one genome alone gives it none; docs/43-archaic.md says
#      what that does to the score). A site the VCF has no record for is the
#      reference only inside a reference block of the gVCF of step 3
#      (vcf/<sample>.g.vcf.gz), and unknown to IBDmix otherwise: a
#      variant-only VCF cannot tell a reference match from a site without
#      reads;
#   2. IBDmix scores your column against each archaic genome (LOD 4);
#   3. og archaic report keeps the segments of 50 kb or more,
#      merges the two Neanderthals, and writes the share, the segments and
#      the ten longest with their protein-coding genes.
#
# Without the archaic data the step says so in one line and exits 0.
# Env: ARCHAIC_DIR (another data folder inside GENOME_DIR, or none to skip),
# ARCHAIC_POP (the 1000 Genomes group whose frequencies are used: ALL, the
# default, or AFR, AMR, EAS, EUR, SAS), THREADS (default 4).
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
THREADS=${THREADS:-4}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
validate_sample "$SAMPLE"
require_image OG_IMAGE IBDMIX_IMAGE

DATA=${ARCHAIC_DIR:-${GENOME_DIR}/reference/archaic/${ARCHAIC_DATA_VERSION}}
POP=${ARCHAIC_POP:-ALL}
S="${GENOME_DIR}/${SAMPLE}"
VCF="${S}/vcf/${SAMPLE}.vcf.gz"
GVCF="${S}/vcf/${SAMPLE}.g.vcf.gz"
OUT="${S}/archaic"
WORK="${OUT}/work"

if [ "${ARCHAIC_DIR:-}" = none ] || [ ! -s "${DATA}/DONE" ]; then
  echo "Step 43 skipped: no archaic data at ${DATA}; install it with scripts/setup.sh --archaic ${GENOME_DIR}"
  exit 0
fi
case "$POP" in ALL|AFR|AMR|EAS|EUR|SAS) ;; *) echo "ERROR: ARCHAIC_POP must be ALL, AFR, AMR, EAS, EUR or SAS, got '${POP}'" >&2; exit 2 ;; esac
[ -f "$VCF" ] || { echo "ERROR: File not found: ${VCF}" >&2; exit 1; }
[ -f "$GVCF" ] || { echo "ERROR: File not found: ${GVCF}. Step 43 reads the gVCF of step 3 beside the VCF (a variant-only VCF cannot tell a reference match from a site without reads)." >&2; exit 1; }
[ -f "${REF_FASTA}.fai" ] || { echo "ERROR: File not found: ${REF_FASTA}.fai" >&2; exit 1; }
mkdir -p "$OUT"
prepare_variant_inputs "$VCF" "$GVCF" required "$OUT"
GVCF=$CHECKED_GVCF
VCF=$CHECKED_VCF
D=$(cpath "$DATA")

echo "============================================"
echo "  Step 43: Archaic ancestry (IBDmix)"
echo "  Archaic genomes: Altai and Vindija 33.19 Neanderthals, Altai Denisovan"
echo "  Modern frequencies: 1000 Genomes ${POP}"
echo "  Sample: ${SAMPLE}"
echo "  Input:  ${VCF} and ${GVCF}"
echo "  Output: ${OUT}"
echo "============================================"
echo ""

rm -rf "$WORK" "${OUT}/${SAMPLE}_archaic".* "${OUT}/${SAMPLE}_archaic_segments.tsv"
mkdir -p "${WORK}/ibdmix"
W=$(cpath "$WORK")

echo "[1/3] Writing IBDmix's genotype files (your VCF and gVCF, the archaic genomes, the stand-ins)..."
run_in --cpus 1 --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
  /pgp-bin/og archaic genotypes --table-dir "$D" --vcf "$(cpath "$VCF")" \
    --gvcf "$(cpath "$GVCF")" --pop "$POP" --out-dir "${W}/gt"

# One IBDmix run per chromosome and archaic genome, THREADS at a time, with the
# options of Chen et al. 2020 (their j.cell.2020.01.012-workflow/config.yaml),
# and, as there, the genome's mask (-r): the positions where its call is
# masked score nothing except a homozygous mismatch.
echo "[2/3] IBDmix against each archaic genome..."
# shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
run_in --cpus "$THREADS" --memory 8g "$IBDMIX_IMAGE" bash -euo pipefail -c '
    cleanup() {
      local pids p
      pids=$(jobs -p)
      if [ -n "$pids" ]; then
        while IFS= read -r p; do
          [ -n "$p" ] && kill "$p" 2>/dev/null || true
        done <<< "$pids"
        wait 2>/dev/null || true
      fi
    }
    trap cleanup EXIT
    one() {
      local f="$1" w="$2" c="" a pid=""
      trap '\''if [ -n "${pid:-}" ]; then kill "$pid" 2>/dev/null || true; wait "$pid" 2>/dev/null || true; fi; rm -f "$f.txt"; if [ -n "${c:-}" ]; then rm -f "$w/ibdmix/$c."*.txt.part; fi; exit 143'\'' TERM
      c=$(basename "$f" .gt.gz)
      gzip -dc "$f" > "$f.txt" &
      pid=$!
      wait "$pid"
      pid=""
      for a in Altai Vindija Denisova; do
        ibdmix -g "$f.txt" -s "$w/gt/samples.txt" -n "$a" -r "$w/gt/$c.$a.mask.bed" -o "$w/ibdmix/$c.$a.txt.part" \
          -d 4 -m 1 -a 0.01 -e 0.002 -c 2 > "$w/ibdmix/$c.$a.log" 2>&1 &
        pid=$!
        wait "$pid" || { tail -n 20 "$w/ibdmix/$c.$a.log"; exit 1; }
        pid=""
        mv "$w/ibdmix/$c.$a.txt.part" "$w/ibdmix/$c.$a.txt"
      done
      rm -f "$f.txt"
    }
    n=0
    for f in "$2"/gt/chr*.gt.gz; do
      one "$f" "$2" &
      n=$((n + 1))
      if [ "$n" -ge "$1" ]; then wait -n; n=$((n - 1)); fi
    done
    while [ "$n" -gt 0 ]; do wait -n; n=$((n - 1)); done' _ "$THREADS" "$W" \
  || { echo "ERROR: IBDmix failed (log above)" >&2; exit 1; }

echo "[3/3] Writing the segments and the summary..."
echo ""
GENES=$(data_file gencode_genes || true)
GARG=()
if [ -s "$GENES" ]; then
  GARG=(--genes "$(cpath "$GENES")")
else
  echo "  No GENCODE gene file (${GENES}): the segments are listed without their genes (setup.sh installs it)."
fi
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
  /pgp-bin/og archaic report --sample "$SAMPLE" --ibdmix-dir "${W}/ibdmix" \
    --spans "${W}/gt/spans.tsv" --pop "$POP" ${GARG[@]+"${GARG[@]}"} --out-dir "$(cpath "$OUT")"
for f in "${OUT}/${SAMPLE}_archaic.tsv" "${OUT}/${SAMPLE}_archaic_segments.tsv"; do
  [ -s "$f" ] || { echo "ERROR: step 43 wrote no ${f}" >&2; exit 1; }
done
# The genotype files are large (the stand-ins); IBDmix's raw output stays.
cp "${WORK}/gt/spans.tsv" "${WORK}/ibdmix/spans.tsv"
rm -rf "${WORK}/gt"
echo ""
echo "  Summary:  ${OUT}/${SAMPLE}_archaic.tsv and ${SAMPLE}_archaic.txt"
echo "  Segments: ${OUT}/${SAMPLE}_archaic_segments.tsv"
echo "  IBDmix's own output: ${WORK}/ibdmix"
echo "  See docs/43-archaic.md for what the numbers mean and where they end."
