#!/usr/bin/env bash
# 26b-ancestry-fine.sh — Fine-grained ancestry: admixture fractions and a chromosome painting
# Usage: ./scripts/26b-ancestry-fine.sh <sample_name>
#
# Opt-in. Step 26 names the most similar of five continental groups. This
# step goes further against an open reference panel of 80 populations
# (gnomAD's HGDP + 1000 Genomes, phased), installed by
# scripts/setup.sh --ancestry-fine-panel:
#   1. genotypes the panel's SNVs from the gVCF (so the sites where you match
#      the reference count), or from a VCF that holds reference calls;
#   2. og ancestry-fine project projects you on the allele frequencies of the
#      panel's groups at two levels (continental and regional groups; 5 and
#      17 on the default panel, which leaves Oceania out), and a bootstrap of
#      5 cM blocks of the genome and of the reference people gives the spread
#      of each fraction;
#   3. Beagle phases your genotypes against the panel;
#   4. og ancestry-fine paint paints each segment of each haplotype with the
#      continental group it is most similar to (our own local-ancestry model);
#   5. og ancestry-fine report writes the fractions table, the painting
#      (BED and PNG) and a plain-text summary.
# A group name is ours: a set of reference populations, not a nationality.
# docs/26b-ancestry-fine.md says where the resolution ends.
#
# Without the panel the step says so in one line and exits 0.
# Env: ANCESTRY_FINE_DIR (another panel folder inside GENOME_DIR, or none to
# skip), THREADS (default 4), ANCESTRY_FINE_BOOTSTRAP (bootstrap replicates,
# default 100; 0 for none).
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
require_image BCFTOOLS_IMAGE OG_IMAGE BEAGLE_IMAGE

PANEL=${ANCESTRY_FINE_DIR:-${GENOME_DIR}/reference/ancestry_fine/${ANCESTRY_FINE_PANEL}}
S="${GENOME_DIR}/${SAMPLE}"
VCF="${S}/vcf/${SAMPLE}.vcf.gz"
GVCF="${S}/vcf/${SAMPLE}.g.vcf.gz"
OUT="${S}/ancestry_fine"
WORK="${OUT}/work"
BOOT=${ANCESTRY_FINE_BOOTSTRAP:-100}

if [ "${ANCESTRY_FINE_DIR:-}" = none ] || [ ! -s "${PANEL}/model/DONE" ]; then
  echo "Step 26b skipped: no fine-grained ancestry panel at ${PANEL}; install it with scripts/setup.sh --ancestry-fine-panel ${GENOME_DIR}"
  exit 0
fi
P=$(cpath "$PANEL")
for f in "$VCF" "${VCF}.tbi" "$REF_FASTA"; do
  [ -f "$f" ] || { echo "ERROR: File not found: ${f}" >&2; exit 1; }
done
case "$BOOT" in ''|*[!0-9]*) echo "ERROR: ANCESTRY_FINE_BOOTSTRAP must be a whole number, got '${BOOT}'" >&2; exit 2 ;; esac

echo "============================================"
echo "  Step 26b: Fine-grained ancestry (${ANCESTRY_FINE_PANEL})"
echo "  Tools: og (fractions and painting), Beagle"
echo "  Sample: ${SAMPLE}"
echo "  Output: ${OUT}"
echo "============================================"
echo ""

rm -rf "$WORK" "${OUT}/${SAMPLE}_ancestry_fine".* "${OUT}/${SAMPLE}_painting".*
mkdir -p "${WORK}/fractions" "${WORK}/phase" "${WORK}/paint"
W=$(cpath "$WORK")

# --- 1. The panel's SNVs in this sample ---------------------------------------------
# From the gVCF as step 25 does: gvcf2vcf expands each reference block over
# a panel site into a 0/0 record, -T keeps the panel's positions,
# --trim-alt-alleles drops the <*> allele and a no-call is dropped. The awk
# keeps a record only when its REF is the panel's and its ALT is the panel's
# (a 0/0 has none: it gets the panel's), so every record is a genotype of the
# panel's two alleles, and counts them per chromosome with the first and the
# last position.
GENO="${WORK}/genotypes.vcf"
# The awk below reads the first sample column only, so a file with more than
# one sample would give that person's ancestry under this sample's name: the
# inner bash stops first unless the file holds exactly one sample.
prepare_variant_inputs "$VCF" "$GVCF" optional "$OUT"
VCF=$CHECKED_VCF
GVCF=$CHECKED_GVCF
if [ -n "$GVCF" ]; then
  INPUT_KIND=gvcf
  echo "[1/5] Genotyping the panel's SNVs from the gVCF (${GVCF})..."
  # shellcheck disable=SC2016  # $1 to $3 belong to the inner bash
  CMD=(bash -euo pipefail -c 'n=$(bcftools query -l "$3" | wc -l | tr -d " "); [ "$n" -eq 1 ] || { echo "ERROR: $3 holds $n samples; step 26b reads a one-sample file (keep one with bcftools view -s <sample>)." >&2; exit 1; }; bcftools convert --gvcf2vcf -f "$1" -R "$2" -Ou "$3" | bcftools view -f PASS,. -T "$2" --trim-alt-alleles -i "GT!=\"mis\"" -Ov'
       _ "$REF_FASTA_C" "${P}/panel/positions.tsv" "$(cpath "$GVCF")")
else
  INPUT_KIND=vcf
  echo "[1/5] No gVCF beside the VCF: genotyping the panel's SNVs from the VCF (${VCF})..."
  # shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
  CMD=(bash -euo pipefail -c 'n=$(bcftools query -l "$2" | wc -l | tr -d " "); [ "$n" -eq 1 ] || { echo "ERROR: $2 holds $n samples; step 26b reads a one-sample file (keep one with bcftools view -s <sample>)." >&2; exit 1; }; bcftools view -f PASS,. -T "$1" -Ov "$2"' _ "${P}/panel/positions.tsv" "$(cpath "$VCF")")
fi
run_in --cpus 2 --memory 4g "$BCFTOOLS_IMAGE" "${CMD[@]}" \
  | awk -F'\t' -v OFS='\t' -v sites="${PANEL}/panel/sites.tsv" -v counts="${WORK}/counts.tsv" '
      BEGIN { while ((getline l < sites) > 0) { split(l, f, "\t"); ref[f[1] ":" f[2]] = f[3]; alt[f[1] ":" f[2]] = f[4] } }
      /^##/ { if ($0 !~ /^##(INFO|FILTER|FORMAT)=/) print; next }
      /^#CHROM/ { print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"; NF = 10; print; next }
      {
        k = $1 ":" $2
        if (!(k in ref) || (k in seen) || $4 != ref[k]) next
        if ($5 == ".") $5 = alt[k]
        else if ($5 != alt[k]) next
        n = split($9, fmt, ":"); split($10, val, ":"); gt = "."
        for (i = 1; i <= n; i++) if (fmt[i] == "GT") gt = val[i]
        if (gt !~ /^[01][\/|][01]$/) next
        seen[k] = 1; if (!($1 in per)) first[$1] = $2
        per[$1]++; last[$1] = $2; if (gt ~ /^0[\/|]0$/) homref++
        print $1, $2, ".", $4, $5, ".", ".", ".", "GT", gt
      }
      END { for (c in per) print c "\t" per[c] "\t" first[c] "\t" last[c] > counts; print "homref\t" homref + 0 > counts }' > "$GENO"
N_GENO=$(awk -F'\t' '$1 != "homref" {n += $2} END {print n + 0}' "${WORK}/counts.tsv")
N_HOMREF=$(awk -F'\t' '$1 == "homref" {print $2}' "${WORK}/counts.tsv")
N_SITES=$(wc -l < "${PANEL}/panel/sites.tsv" | tr -d ' ')
echo "  ${N_GENO} of the panel's ${N_SITES} SNVs genotyped, ${N_HOMREF} of them as reference (0/0)"
# A VCF without reference calls has only the sites where you differ from the
# reference: fractions from them alone lean toward the groups where those
# alleles are common. Stop rather than report that.
if [ "$INPUT_KIND" = vcf ] && [ "$(( N_HOMREF * 5 ))" -lt "$N_GENO" ]; then
  echo "ERROR: ${VCF} has reference calls (0/0) at only ${N_HOMREF} of the ${N_GENO} panel SNVs it genotypes." >&2
  echo "  Step 26b needs a validated companion gVCF (step 03 writes one) or a VCF that holds reference calls" >&2
  echo "  (chip-to-vcf.sh output does): from variant sites alone the fractions would be biased." >&2
  exit 1
fi
# shellcheck disable=SC2016  # $1 belongs to the inner bash
run_in --cpus 1 --memory 2g "$BCFTOOLS_IMAGE" bash -euo pipefail -c \
  'bcftools view -Oz -o "$1.gz" "$1" && bcftools index -t "$1.gz" && rm -f "$1"' _ "${W}/genotypes.vcf"
# The chromosomes to phase and paint: 100 genotyped SNVs or more spanning
# 5 cM or more (og ancestry-fine chroms, rust/crates/og-ancestry, says why).
CHROMS=$(run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
  /pgp-bin/og ancestry-fine chroms --counts "${W}/counts.tsv" --maps "${P}/maps")

# --- 2. The fractions: projection on the groups' frequencies --------------------
# og ancestry-fine project writes each level's fractions (.Q), its bootstrap
# replicates (.boot.Q) and how the fit went (.fit.tsv). A model made before og
# counted the group frequencies has no ref.geno: the bootstrap then stops
# with one line saying to run setup.sh --ancestry-fine-panel again.
echo "[2/5] Projecting on the groups' frequencies, ${BOOT} bootstrap replicates..."
run_in --cpus "$THREADS" --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
  /pgp-bin/og ancestry-fine project --model "${P}/model" --maps "${P}/maps" --vcf "${W}/genotypes.vcf.gz" \
    --sample "$SAMPLE" --bootstrap "$BOOT" --seed 1 --threads "$THREADS" --out-dir "${W}/fractions" \
  || { echo "ERROR: the projection failed (message above)" >&2; exit 1; }

if [ -z "$CHROMS" ]; then
  echo "[3/5] No chromosome has 100 genotyped SNVs spanning 5 cM: no phasing and no painting."
  echo "[4/5] Skipped."
else
  # --- 3. Beagle: phasing against the panel ------------------------------------------
  echo "[3/5] Phasing with Beagle against the panel (${CHROMS})..."
  # $5 is the -Xmx scripts/lib/jvm-heap.sh allows in the 8 GiB container.
  # shellcheck disable=SC2016  # $1 to $5 belong to the inner bash
  run_in --cpus "$THREADS" --memory 8g "$BEAGLE_IMAGE" bash -euo pipefail -c '
      for c in $4; do
        beagle "$5" -XX:+ExitOnOutOfMemoryError gt="$2/genotypes.vcf.gz" chrom="$c" ref="$1/panel/$c.vcf.gz" map="$1/maps/$c.map" \
          out="$2/phase/$c" impute=false seed=1 nthreads="$3" > "$2/phase/$c.out" 2>&1 \
          || { rc=$?; tail -n 20 "$2/phase/$c.out"; exit "$rc"; }
      done' _ "$P" "$W" "$THREADS" "$CHROMS" "$(jvm_xmx 8g)" \
    || { echo "ERROR: Beagle failed (log above)" >&2; exit 1; }

  # --- 4. og ancestry-fine paint: the painting -----------------------------------------
  # Our own local-ancestry model paints every phased chromosome at once, its
  # parameters fitted over the whole genome and its proportions starting at
  # the continental fractions of step 2 (og ancestry-fine paint,
  # rust/crates/og-ancestry, says how). A chromosome it cannot read is named in
  # paint/failed.txt, which the report lists as not painted, and the others
  # are still painted.
  echo "[4/5] Painting with og ($(wc -l < "${PANEL}/model/paint_map.tsv" | tr -d ' ') reference individuals)..."
  run_in --cpus "$THREADS" --memory 8g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og ancestry-fine paint --phased "${W}/phase" --panel "${P}/panel" --maps "${P}/maps" --model "${P}/model" \
      --fractions "${W}/fractions" --sample "$SAMPLE" --threads "$THREADS" --out-dir "${W}/paint" \
    || { echo "ERROR: the painting failed (message above)" >&2; exit 1; }
  if [ -s "${WORK}/paint/failed.txt" ]; then
    echo "WARNING: the painting failed on $(paste -sd' ' "${WORK}/paint/failed.txt") (reasons above); the report lists them as not painted" >&2
  fi
fi

# --- 5. The report ---------------------------------------------------------------------
echo "[5/5] Writing the fractions, the painting and the summary..."
echo ""
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
  /pgp-bin/og ancestry-fine report --sample "$SAMPLE" --model "${P}/model" \
    --fractions "${W}/fractions" --paint "${W}/paint" --panel "$ANCESTRY_FINE_PANEL" --out "$(cpath "$OUT")"
for f in "${OUT}/${SAMPLE}_ancestry_fine.tsv" "${OUT}/${SAMPLE}_painting.png"; do
  [ -s "$f" ] || { echo "ERROR: step 26b wrote no ${f}" >&2; exit 1; }
done
echo ""
echo "  Input: the ${INPUT_KIND}"
echo "  Fractions: ${OUT}/${SAMPLE}_ancestry_fine.tsv"
echo "  Painting:  ${OUT}/${SAMPLE}_painting.bed and ${SAMPLE}_painting.png"
echo "  Intermediate files (genotypes, fractions and their fit, phased haplotypes, painting): ${WORK}"
echo "  See docs/26b-ancestry-fine.md for what the names mean and where the resolution ends."
