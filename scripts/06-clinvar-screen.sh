#!/usr/bin/env bash
# ClinVar Pathogenic Screen — intersect sample VCF with ClinVar pathogenic/LP variants
# Finds known disease-causing variants the person carries
#
# Output: clinvar/${SAMPLE}_clinvar_hits.vcf — the sample's records that match a
# ClinVar Pathogenic/Likely_pathogenic allele and whose genotype carries it,
# annotated with ClinVar's ID, GENEINFO, CLNSIG and CLNREVSTAT, and with the
# condition ClinVar names for the allele (CLNDN, and its database ids in
# CLNDISDB) when the ClinVar file defines them. Both reports
# (steps 24 and generate-report.sh) read this file and group the hits by ClinVar
# review stars. clinvar/${SAMPLE}_clinvar_hits.tsv holds the same hits, one row each.
# Two neighbouring records that can be one allele are also matched as their
# combined allele (og clinvar join-adjacent): a matched combined record is
# a hit of its own (INFO/PGP_JOINED_FROM) and its parts are marked PGP_PART_OF.
# clinvar/${SAMPLE}_clinvar_cdna_check.tsv says, for each hit, whether its alt
# reads look like spliced cDNA (og cdna check; needs the sample's BAM and
# the GENCODE exons setup.sh installs, and says "not checked" without them).
# A hit at a site of assets/construct_variants.tsv (alleles lab constructs and
# transgenic models carry) is named in its construct_site column and always
# printed with its read counts. clinvar/${SAMPLE}_clinvar_cdna_scan.tsv lists
# the loci where reads jump from one exon to another across the whole genome
# (og cdna scan, same inputs; CDNA_SCAN=false skips it).
# clinvar/${SAMPLE}_clinvar_deep_intronic.tsv gives the sample's call at every
# site of assets/deep_intronic_sites.tsv (known pathogenic deep intronic
# alleles), carrier or not: a genotype, "ref" with the GQ of the record or the
# gVCF block ("ref (low confidence)" for a filtered call or one below the GQ
# floor or without a GQ, "ref (shallow)" below the depth floor), or why there
# is no call (CLINVAR_ALWAYS_REPORT names another list).
# A multiallelic record is split with the other alt allele written as missing
# (1/2 gives 1/. and ./1), so a hit from it never reads as het.
# A hit whose call has a genotype quality below CLINVAR_MIN_GQ (default 30) or
# a depth below CLINVAR_MIN_DP (default 10) is a low-confidence call: it stays
# in the hits, marked, and the reports count it apart from the others. A floor
# other than the default is written into the hits VCF as
# ##PGP_CALL_FLOOR=GQ=..,DP=.., so og clinvar hits and both reports read
# the floor this run used; without the line they use the default.
# clinvar/${SAMPLE}_clinvar_conflicting.tsv lists, apart from the hits, the
# sample's records that match a ClinVar record labelled conflicting where at least
# one lab submitted Pathogenic or Likely_pathogenic (clinvar_conflicting_plp_chr.vcf.gz,
# which setup.sh builds): the submitter split, the stars and the condition, for a
# clinician to review. They are never hits: no count, report section or later
# step that reads the hits sees them. Without that file the table says
# "# not checked: run setup.sh --refresh clinvar", never zero rows.
# The summary counts the sample records whose REF differs from the reference
# (bcftools norm -c w warns REF_MISMATCH and keeps them as written).
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
validate_sample "$SAMPLE"
VCF_DIR=${VCF_DIR:-vcf}
VCF="${GENOME_DIR}/${SAMPLE}/${VCF_DIR}/${SAMPLE}.vcf.gz"
REF="$REF_FASTA"
# Source file built by setup.sh; the normalised copy beside it is built from it.
CLINVAR="${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz"
CLINVAR_NORM="${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.norm.vcf.gz"
CONFLICTING="${GENOME_DIR}/clinvar/clinvar_conflicting_plp_chr.vcf.gz"
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/clinvar"
HITS="${OUTPUT_DIR}/${SAMPLE}_clinvar_hits.vcf"
HITS_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_hits.tsv"
CONFLICTING_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_conflicting.tsv"
CDNA_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_cdna_check.tsv"
BAM="${GENOME_DIR}/${SAMPLE}/${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam"
EXONS_BED=$(data_file gencode_exons) || true
GVCF="${GENOME_DIR}/${SAMPLE}/${VCF_DIR}/${SAMPLE}.g.vcf.gz"
SITES=${CLINVAR_ALWAYS_REPORT:-${PGP_ROOT}/assets/deep_intronic_sites.tsv}
DEEP_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_deep_intronic.tsv"
SCAN_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_cdna_scan.tsv"
MIN_GQ=${CLINVAR_MIN_GQ:-30}
MIN_DP=${CLINVAR_MIN_DP:-10}
for v in "CLINVAR_MIN_GQ=${MIN_GQ}" "CLINVAR_MIN_DP=${MIN_DP}"; do
  [[ "${v#*=}" =~ ^[0-9]+$ ]] || { echo "ERROR: ${v%%=*} must be a whole number, got '${v#*=}'" >&2; exit 1; }
done

echo "=== ClinVar Pathogenic Screen: ${SAMPLE} ==="

# bin/og recheck --refresh-clinvar holds this lock while it replaces the ClinVar files every sample
# shares; the screen holds it shared on fd 7 until it ends, so it waits for a refresh going on and a refresh
# refuses while it reads. Without flock (macOS: brew install flock) nothing waits here.
CVLOCK="${GENOME_DIR}/clinvar/.refresh.lock"
if [ -d "${GENOME_DIR}/clinvar" ] && command -v flock >/dev/null 2>&1; then
  [ -e "$CVLOCK" ] || : 2>/dev/null >> "$CVLOCK" || true
  if [ -r "$CVLOCK" ]; then
    exec 7<"$CVLOCK"
    flock -s -n 7 || { echo "Waiting for the ClinVar refresh that holds ${CVLOCK} to end ..."; flock -s 7; }
  fi
fi

require_clinvar_ready "$GENOME_DIR" || exit 1

for f in "$VCF" "${VCF}.tbi" "$CLINVAR" "${CLINVAR}.tbi" "$REF" "${REF}.fai" "$SITES"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "$OUTPUT_DIR"
prepare_variant_inputs "$VCF" "$GVCF" optional "$OUTPUT_DIR"
VCF=$CHECKED_VCF
GVCF=$CHECKED_GVCF

# bcftools_run [--rw DIR] ARGS...: bcftools in its container.
bcftools_run() {
  local -a opt=()
  if [ "$1" = "--rw" ]; then opt=(--rw "$2"); shift 2; fi
  run_in ${opt[@]+"${opt[@]}"} --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" "$@"
}

# Step 0: the contigs both files hold records on, that the reference has too.
# bcftools norm stops at the first record whose contig the reference lacks (a
# vendor scaffold, ClinVar's NT_ contigs), and a record on a contig the other
# file lacks cannot match anyway. No contig in common would give zero hits that
# look clean, so the step stops and says which file is named the other way.
REF_CONTIGS=$(cut -f1 "${REF}.fai" | sort -u)
SAMPLE_CONTIGS=$(bcftools_run bcftools index -s "$(cpath "$VCF")" | awk '$3 > 0 {print $1}' | sort -u)
CLINVAR_CONTIGS=$(bcftools_run bcftools index -s "$(cpath "$CLINVAR")" | awk '$3 > 0 {print $1}' | sort -u)
# ClinVar's side depends on the reference only, so the normalised copy below
# stays valid for every sample.
CLINVAR_KEEP=$(comm -12 <(printf '%s\n' "$CLINVAR_CONTIGS") <(printf '%s\n' "$REF_CONTIGS") | grep . || true)
SAMPLE_KEEP=$(comm -12 <(printf '%s\n' "$SAMPLE_CONTIGS") <(printf '%s\n' "$CLINVAR_KEEP") | grep . || true)
if [ -z "$SAMPLE_KEEP" ]; then
  echo "ERROR: ${VCF} and ${CLINVAR} have no contig name in common." >&2
  echo "  Sample contigs:  $(printf '%s\n' "$SAMPLE_CONTIGS" | head -3 | tr '\n' ' ')..." >&2
  echo "  ClinVar contigs: $(printf '%s\n' "$CLINVAR_CONTIGS" | head -3 | tr '\n' ' ')..." >&2
  if ! grep -q '^chr' <<< "$SAMPLE_CONTIGS"; then
    echo "  The sample VCF is not chr-named: rename its contigs (docs/vcf-first.md)." >&2
  elif ! grep -q '^chr' <<< "$CLINVAR_CONTIGS"; then
    echo "  Rebuild the ClinVar file with chr-prefixed names (scripts/setup.sh does this)." >&2
  fi
  exit 1
fi
# Targets with a constant end: a header without contig lengths cannot shorten them.
CLINVAR_TARGETS="${OUTPUT_DIR}/${SAMPLE}_clinvar_targets.tsv"
SAMPLE_TARGETS="${OUTPUT_DIR}/${SAMPLE}_sample_targets.tsv"
printf '%s\n' "$CLINVAR_KEEP" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$CLINVAR_TARGETS"
printf '%s\n' "$SAMPLE_KEEP" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$SAMPLE_TARGETS"
SAMPLE_DROPPED=$(comm -23 <(printf '%s\n' "$SAMPLE_CONTIGS") <(printf '%s\n' "$SAMPLE_KEEP") | grep . || true)

# Step 1: normalise ClinVar once (split multiallelics, left-align), rebuilt when the
# source is newer. isec matches on identical REF/ALT, so both sides must be split
# and left-aligned the same way.
# Every sample shares the normalised copy, so one run builds it while the others
# wait, then test it again and find it built. Every run that builds takes the same
# lock, lock_acquire's folder clinvar/.norm.lock.d, whether flock is on its PATH or
# not. Where flock is installed, a run first takes flock on clinvar/.norm.lock, so
# only one run at a time tries to make the folder: a mkdir lock is not exclusive
# with the uutils mkdir of Ubuntu 26.04 (two runs that make the folder at once can
# both succeed). The build goes to a .part file only the lock holder writes. The
# old VCF is removed first and the new index goes in place before the new VCF, so
# a VCF that is newer than the source always has the index of the same write
# beside it, even when a run stops halfway.
# Each pipeline below runs in bash with pipefail: under sh a failed first
# bcftools would go unnoticed when the second one exits 0.
norm_stale() { [ ! -f "$CLINVAR_NORM" ] || [ ! -f "${CLINVAR_NORM}.tbi" ] || [ "$CLINVAR" -nt "$CLINVAR_NORM" ]; }
if norm_stale; then
  if [ ! -w "${GENOME_DIR}/clinvar" ]; then
    echo "ERROR: ${CLINVAR_NORM} must be rebuilt, but ${GENOME_DIR}/clinvar is not writable by you." >&2
    exit 1
  fi
  NORM_LOCK="${GENOME_DIR}/clinvar/.norm.lock"
  if command -v flock >/dev/null 2>&1; then
    # Made readable by everyone (the library's umask is 077) and opened read-only, as
    # the refresh lock above: flock locks a read-only fd, so a .norm.lock another
    # user made does not stop a rebuild, even one made between the test and the append.
    [ -e "$NORM_LOCK" ] || (umask 022; : >> "$NORM_LOCK") 2>/dev/null || true
    if [ ! -r "$NORM_LOCK" ]; then
      echo "ERROR: ${CLINVAR_NORM} must be rebuilt, but you cannot read its lock ${NORM_LOCK}." >&2
      echo "  Its owner can let every user take it: chmod a+r ${NORM_LOCK}" >&2
      exit 1
    fi
    exec 8<"$NORM_LOCK"
    flock -n 8 || { echo "Waiting for the run that builds ${CLINVAR_NORM} ..."; flock 8; }
  fi
  lock_acquire "${NORM_LOCK}.d"
  trap 'lock_release "${NORM_LOCK}.d"; cleanup_input_validation' EXIT
  if norm_stale; then
    echo "Normalising ClinVar into ${CLINVAR_NORM} ..."
    rm -f "${CLINVAR_NORM}.part.vcf.gz" "${CLINVAR_NORM}.part.vcf.gz.tbi"
    # The normalised copy is shared by every sample, so clinvar/ is writable here.
    run_in --rw "$(dirname "$CLINVAR_NORM")" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
      bash -o pipefail -c "set -e; bcftools view -T '$(cpath "$CLINVAR_TARGETS")' -Ou '$(cpath "$CLINVAR")' \
        | bcftools norm -m -any -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "${CLINVAR_NORM}.part.vcf.gz")' -"
    bcftools_run --rw "$(dirname "$CLINVAR_NORM")" bcftools index -t "$(cpath "${CLINVAR_NORM}.part.vcf.gz")"
    rm -f "$CLINVAR_NORM"
    mv "${CLINVAR_NORM}.part.vcf.gz.tbi" "${CLINVAR_NORM}.tbi"
    mv "${CLINVAR_NORM}.part.vcf.gz" "$CLINVAR_NORM"
  fi
  lock_release "${NORM_LOCK}.d"
  trap cleanup_input_validation EXIT
  exec 8<&-
fi

# Step 2: filter the sample. Callers that never write PASS (FILTER '.') would lose
# every record under -f PASS, so fall back to '.,PASS' only when no record is PASS.
HAS_PASS=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  sh -c "bcftools view -H -f PASS '$(cpath "$VCF")' | head -n 1 | wc -l")
if [ "$HAS_PASS" -gt 0 ]; then
  FILTER="PASS"
  echo "Filter mode: PASS records only"
else
  FILTER=".,PASS"
  echo "NOTICE: ${VCF} has no PASS record; using records with FILTER '.' or PASS"
fi

if [ -n "$SAMPLE_DROPPED" ]; then
  DROPPED_REGIONS="${OUTPUT_DIR}/${SAMPLE}_dropped_contigs.tsv"
  printf '%s\n' "$SAMPLE_DROPPED" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$DROPPED_REGIONS"
  LEFT_OUT=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    sh -c "bcftools view -H -f '${FILTER}' -R '$(cpath "$DROPPED_REGIONS")' '$(cpath "$VCF")' | wc -l" | tr -d ' ')
  echo "NOTICE: ${LEFT_OUT:-0} '${FILTER}' records left out: they lie on $(grep -c . <<< "$SAMPLE_DROPPED") contigs that ClinVar or the reference lacks (first ones: $(head -5 <<< "$SAMPLE_DROPPED" | paste -sd, -))"
  rm -f "$DROPPED_REGIONS"
fi

# --multi-overlaps .: the split of a 1/2 record writes 1/. and ./1, not 1/0
# and 0/1. The other copy holds the other alt allele, not the reference, so a
# hit from such a record (one length of a poly-T tract) must not read as het.
# -c w warns REF_MISMATCH for a record whose REF is not the reference's and
# keeps it as written; such a record matches no ClinVar allele, so the
# summary counts them.
PASS_VCF="${OUTPUT_DIR}/${SAMPLE}_pass.vcf.gz"
NORM_LOG="${OUTPUT_DIR}/${SAMPLE}_norm.log"
if ! run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e; bcftools view -f '${FILTER}' -T '$(cpath "$SAMPLE_TARGETS")' -Ou '$(cpath "$VCF")' \
    | bcftools norm -m -any --multi-overlaps . -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "$PASS_VCF")' -
    bcftools index -f -t '$(cpath "$PASS_VCF")'" 2> "$NORM_LOG"; then
  cat "$NORM_LOG" >&2
  rm -f "$NORM_LOG"
  exit 1
fi
cat "$NORM_LOG" >&2
REF_MISMATCH=$(grep -c '^REF_MISMATCH' "$NORM_LOG" || true)
rm -f "$NORM_LOG"

PASS_COUNT=$(bcftools_run bcftools index -n "$(cpath "$PASS_VCF")")
if [ "$PASS_COUNT" -eq 0 ]; then
  echo "ERROR: no records left in ${VCF} after the '${FILTER}' filter; nothing to screen." >&2
  exit 1
fi

# Step 2b: the combined alleles. A caller can write one complex allele (a
# delins) as two records a few bases apart on the same haplotype; matched one by
# one, the parts can hit single-submitter ClinVar records and miss the better
# reviewed record ClinVar holds for the whole allele. bcftools norm -m +any joins
# only records at the same position, so og clinvar join-adjacent builds, for
# each pair of neighbours that can be one allele (the second starts at most 10
# bases after the first ends, same phase set and GT, or the same unphased GT),
# the allele from the first part's start to the second part's end, with the
# reference bases between the parts read from the reference, left-aligned the
# way ClinVar is. The candidates matched below are the split calls plus these.
JOINED="${OUTPUT_DIR}/${SAMPLE}_joined.vcf.gz"
CANDIDATES="${OUTPUT_DIR}/${SAMPLE}_candidates.vcf.gz"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e
    bcftools view '$(cpath "$PASS_VCF")' \
      | /pgp-bin/og clinvar join-adjacent --mode build --fasta '$(cpath "$REF")' \
      | bcftools norm --no-version -c w -d exact -f '$(cpath "$REF")' -Oz -o '$(cpath "$JOINED")' -
    bcftools index -f -t '$(cpath "$JOINED")'
    bcftools concat --no-version -a -Oz -o '$(cpath "$CANDIDATES")' '$(cpath "$PASS_VCF")' '$(cpath "$JOINED")'
    bcftools index -f -t '$(cpath "$CANDIDATES")'"
echo "Combined alleles of neighbouring records: $(bcftools_run bcftools index -n "$(cpath "$JOINED")")"

# Step 3: keep the sample's records whose allele is in ClinVar, then copy ClinVar's
# ID, gene and significance onto them. isec -w1 writes the sample's side, which has
# no GENEINFO/CLNSIG of its own. (annotate -a needs an indexed target, so the
# shared records go to a file first.) Only records whose genotype carries an ALT
# allele are hits: the match is by allele, so after the split above a 0/0 or ./.
# record, the 0/0 half of a multiallelic record and a reference-only ALT '.' row
# would otherwise be listed. The test is a non-zero allele index anywhere in GT,
# not GT="alt", which drops a half call such as ./1 that does carry the ALT allele.
# --no-version keeps command lines out of the header. Last, the tag pass of
# og clinvar join-adjacent marks each part of a matched combined allele
# (PGP_PART_OF), and two hits in one gene that can be one allele but matched no
# combined record (PGP_ONE_ALLELE).
# The condition goes on too: CLNDN (ClinVar's disease name) and CLNDISDB (its
# MONDO, OMIM and MedGen ids). A gene can carry more than one disease, and a
# later step needs to know which one ClinVar asserted for this allele. Every
# ClinVar release defines both; a hand-built ClinVar file without them (bcftools
# annotate stops on a tag the file does not define) gives hits without them.
CLINVAR_COLS="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNREVSTAT$(bcftools_run bcftools view -h "$(cpath "$CLINVAR_NORM")" \
  | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
case "$CLINVAR_COLS" in
  *CLNDN*CLNDISDB) ;;
  *) echo "NOTICE: ${CLINVAR} does not define CLNDN and CLNDISDB; the hits carry no ClinVar condition" ;;
esac
SHARED="${OUTPUT_DIR}/${SAMPLE}_shared.vcf.gz"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e
    bcftools isec --no-version -n=2 -w1 -Oz -o '$(cpath "$SHARED")' '$(cpath "$CANDIDATES")' '$(cpath "$CLINVAR_NORM")'
    bcftools index -f -t '$(cpath "$SHARED")'
    bcftools annotate --no-version -a '$(cpath "$CLINVAR_NORM")' --pair-logic exact \
      -c '${CLINVAR_COLS}' -Ou '$(cpath "$SHARED")' \
      | bcftools view --no-version -i 'GT~\"[1-9]\"' -Ov -o '$(cpath "${HITS}.untagged")'
    /pgp-bin/og clinvar join-adjacent --mode tag '$(cpath "${HITS}.untagged")' > '$(cpath "${HITS}.part")'
    rm -f '$(cpath "${HITS}.untagged")'
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\t%ID\\t%INFO/GENEINFO\\t%INFO/CLNSIG\\t%INFO/CLNREVSTAT\\n' \
      -o '$(cpath "${HITS_TSV}.body")' '$(cpath "${HITS}.part")'"
# Store the producer's record count in the VCF header so step 39 can
# reject a truncated copy that ends on a complete record or header line.
awk -v gq="$MIN_GQ" -v dp="$MIN_DP" '
  NR == FNR { if ($0 !~ /^#/) n++; next }
  /^#CHROM/ {
    print "##PGP_CLINVAR_HIT_COUNT=" n+0
    if (gq != 30 || dp != 10) print "##PGP_CALL_FLOOR=GQ=" gq ",DP=" dp
  }
  { print }
' "${HITS}.part" "${HITS}.part" > "${HITS}.header"
mv "${HITS}.header" "${HITS}.part"
# The same hits as a table, one row per hit.
{
  printf 'chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\n'
  cat "${HITS_TSV}.body"
} > "${HITS_TSV}.part"
mv "${HITS}.part" "$HITS"
mv "${HITS_TSV}.part" "$HITS_TSV"

# Step 3c: the conflicting records some labs call pathogenic, matched the way the
# hits are (the same candidates, a copy of the subset split and left-aligned on
# the same contigs), written to their own table by og clinvar conflicting-hits.
# Nothing above reads them, so the hits stay exactly what they were.
if [ -f "$CONFLICTING" ] && [ -f "${CONFLICTING}.tbi" ]; then
  CONF_COLS="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNSIGCONF,INFO/CLNREVSTAT$(bcftools_run bcftools view -h "$(cpath "$CONFLICTING")" \
    | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
  CONF_NORM="${OUTPUT_DIR}/${SAMPLE}_conflicting_norm.vcf.gz"
  CONF_SHARED="${OUTPUT_DIR}/${SAMPLE}_conflicting_shared.vcf.gz"
  run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bash -o pipefail -c "set -e
      bcftools view -T '$(cpath "$CLINVAR_TARGETS")' -Ou '$(cpath "$CONFLICTING")' \\
        | bcftools norm --no-version -m -any -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "$CONF_NORM")' -
      bcftools index -f -t '$(cpath "$CONF_NORM")'
      bcftools isec --no-version -n=2 -w1 -Oz -o '$(cpath "$CONF_SHARED")' '$(cpath "$CANDIDATES")' '$(cpath "$CONF_NORM")'
      bcftools index -f -t '$(cpath "$CONF_SHARED")'
      bcftools annotate --no-version -a '$(cpath "$CONF_NORM")' --pair-logic exact -c '${CONF_COLS}' -Ou '$(cpath "$CONF_SHARED")' \\
        | bcftools view --no-version -i 'GT~\"[1-9]\"' -Ov \\
        | /pgp-bin/og clinvar conflicting-hits --min-gq '${MIN_GQ}' --min-dp '${MIN_DP}' > '$(cpath "${CONFLICTING_TSV}.part")'"
  rm -f "$CONF_NORM" "${CONF_NORM}.tbi" "$CONF_SHARED" "${CONF_SHARED}.tbi"
else
  run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" \
    /pgp-bin/og clinvar conflicting-hits --skip "run setup.sh --refresh clinvar" > "${CONFLICTING_TSV}.part"
fi
mv "${CONFLICTING_TSV}.part" "$CONFLICTING_TSV"
rm -f "$SHARED" "${SHARED}.tbi" "${HITS_TSV}.body" "$CLINVAR_TARGETS" "$SAMPLE_TARGETS" \
  "$JOINED" "${JOINED}.tbi" "$CANDIDATES" "${CANDIDATES}.tbi"

# Step 3b: the always-report list. Every site of the list gets the sample's
# call: its record in the split PASS records above, else the gVCF record over
# it (a reference block gives "ref" with the block's GQ), else no call, with
# why. og clinvar deep-intronic words the genotype as the hits are, and reads
# the FILTER, GQ and DP of a reference call against the floors above.
# query_format FILE: the bcftools query format og clinvar deep-intronic reads,
# with '.' for a GQ or DP the file's header does not define.
query_format() {
  local h gq=. dp=.
  h=$(bcftools_run bcftools view -h "$(cpath "$1")")
  grep -q '^##FORMAT=<ID=GQ,' <<< "$h" && gq='[%GQ]'
  grep -q '^##FORMAT=<ID=DP,' <<< "$h" && dp='[%DP]'
  printf '%%CHROM\\t%%POS\\t%%END\\t%%REF\\t%%ALT\\t[%%GT]\\t%s\\t%s\\t%%FILTER\\n' "$gq" "$dp"
}
SITES_POS="${OUTPUT_DIR}/${SAMPLE}_sites_pos.tsv"
awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "chrom" && NF >= 7 {print $1, $2}' "$SITES" | sort -k1,1 -k2,2n -u > "$SITES_POS"
bcftools_run bcftools query -T "$(cpath "$SITES_POS")" -f "$(query_format "$PASS_VCF")" \
  -o "$(cpath "${DEEP_TSV}.vcf")" "$(cpath "$PASS_VCF")"
: > "${DEEP_TSV}.gvcf"
HAS_GVCF=no
if [ -n "$GVCF" ]; then
  HAS_GVCF=yes
  bcftools_run bcftools query -R "$(cpath "$SITES_POS")" -f "$(query_format "$GVCF")" \
    -o "$(cpath "${DEEP_TSV}.gvcf")" "$(cpath "$GVCF")"
fi
NO_GVCF=(); [ "$HAS_GVCF" = yes ] || NO_GVCF=(--no-gvcf)
# The list can live outside GENOME_DIR (CLINVAR_ALWAYS_REPORT), so it goes in on stdin.
run_in -i -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" /pgp-bin/og clinvar deep-intronic ${NO_GVCF[@]+"${NO_GVCF[@]}"} \
  --min-gq "$MIN_GQ" --min-dp "$MIN_DP" - "$(cpath "${DEEP_TSV}.vcf")" "$(cpath "${DEEP_TSV}.gvcf")" < "$SITES" > "${DEEP_TSV}.part"
mv "${DEEP_TSV}.part" "$DEEP_TSV"
rm -f "$SITES_POS" "${DEEP_TSV}.vcf" "${DEEP_TSV}.gvcf"

# Step 4: the cDNA read check. Spliced cDNA or expression-vector DNA (a lab
# contaminant) gives reads clipped exactly at an exon edge, with the rest of
# the read on the next exon; a variant it carries is called like any other.
# For each hit, og cdna check counts the alt and ref reads clipped at an
# exon edge and flags the hit when most alt reads are and few ref reads are.
# It reads only the reads at the hits. Then og cdna scan reads the reads over
# every exon and lists the loci with reads across two or more exon junctions
# (the same contamination, or a processed retrocopy, where no ClinVar hit
# is). og reads the BAM itself (docs/rust.md) and writes relative paths
# from OUTPUT_DIR.
if [ ! -f "$BAM" ] || [ ! -f "${BAM}.bai" ]; then
  CDNA_ARGS=(--skip "no BAM (${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam with its .bai)")
elif [ ! -s "$EXONS_BED" ]; then
  CDNA_ARGS=(--skip "no GENCODE exons (scripts/setup.sh installs them)")
else
  CDNA_ARGS=(--bam "$(cpath "$BAM")" --exons "$(cpath "$EXONS_BED")")
fi
SCAN_ARGS=("${CDNA_ARGS[@]}")
[ "${CDNA_SCAN:-true}" = false ] && SCAN_ARGS=(--skip "CDNA_SCAN=false")
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" \
  -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og cdna check --hits "$(cpath "$HITS_TSV")" --out "${CDNA_TSV##*/}.part" \
  --construct /pgp-assets/construct_variants.tsv "${CDNA_ARGS[@]}"
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og cdna scan --out "${SCAN_TSV##*/}.part" "${SCAN_ARGS[@]}"
mv "${SCAN_TSV}.part" "$SCAN_TSV"
mv "${CDNA_TSV}.part" "$CDNA_TSV"

HIT_COUNT=$(grep -c -v '^#' "$HITS" || true)
echo "=== ClinVar screen complete ==="
echo "Hits: ${HITS} (sample records carrying a ClinVar Pathogenic/Likely_pathogenic allele)"
echo "Table: ${HITS_TSV}"
echo "cDNA read check: ${CDNA_TSV}"
echo "cDNA scan of every exon: ${SCAN_TSV}"
echo "Known deep intronic sites, always reported: ${DEEP_TSV}"
awk -F'\t' 'NR > 1 {printf "  %s %s %s:%s %s>%s: %s%s\n", $5, $6, $1, $2, $3, $4, $8, ($9 != "" ? ", " $9 : "")}' "$DEEP_TSV"
echo "Count: ${HIT_COUNT} pathogenic hits"
if grep -q '^# not checked: ' "$CONFLICTING_TSV"; then
  echo "Conflicting records some labs call pathogenic: $(sed -n '1s/^# //p' "$CONFLICTING_TSV")"
else
  echo "Conflicting records some labs call pathogenic (review with a clinician; not hits): $(awk 'NR > 1' "$CONFLICTING_TSV" | grep -c . || true) in ${CONFLICTING_TSV}"
fi
if [ "$HIT_COUNT" -gt 0 ]; then
  HIT_ROWS=$(run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" /pgp-bin/og clinvar hits --with-call-evidence "$(cpath "$HITS")")
  read -r BELOW_COUNT HELD_COUNT < <(awk -F'\t' '$13 == "yes" { if ($14 == ".") below++; else held++ } END { print below+0, held+0 }' <<< "$HIT_ROWS")
  if [ "$HELD_COUNT" -gt 0 ]; then
    echo "Calls needing clinical confirmation among them: ${HELD_COUNT}"
  fi
  if [ "$BELOW_COUNT" -gt 0 ] || [ "$HELD_COUNT" -eq 0 ]; then
    echo "Low-confidence calls among them (GQ below ${MIN_GQ} or DP below ${MIN_DP}): ${BELOW_COUNT}"
  fi
fi
# A zero-star submission counts as a hit like an expert-panel one; the review
# status (CLNREVSTAT, copied on above) says how much weight each deserves.
# og clinvar hits maps it to ClinVar's stars, as both reports do, and its
# 10th column describes combined alleles. Columns 13 and 14 carry the
# low-confidence flag and any clinical confirmation reason.
if [ "$HIT_COUNT" -gt 0 ]; then
  echo "By review status (ClinVar stars):"
  sort -t$'\t' -k1,1nr -k2,2V -k3,3n <<< "$HIT_ROWS" \
    | awk -F'\t' '{n[$1]++; line[$1] = line[$1] sprintf("    %s %s:%s %s>%s %s %s [%s]%s%s\n", $7, $2, $3, $4, $5, $6, $8, $9, ($10 != "." && $10 != "" ? " (" $10 ")" : ""), ($13 != "yes" ? "" : ($14 != "." ? " LOW-CONFIDENCE CALL: " $14 : " LOW-CONFIDENCE CALL (GQ " $12 ", DP " $11 "): check the reads")))}
        END {for (s = 4; s >= 0; s--) if (n[s]) printf "  %d star%s: %d\n%s", s, (s == 1 ? "" : "s"), n[s], line[s]}'
fi
echo "Records whose REF differs from the reference (REF_MISMATCH): ${REF_MISMATCH}"
if [ "$REF_MISMATCH" -gt 0 ]; then
  echo "NOTICE: ${REF_MISMATCH} sample records have a REF that is not the reference's (bcftools norm REF_MISMATCH above): they stay as written and cannot match a ClinVar allele there. Check that the VCF was called on this reference."
fi
