#!/usr/bin/env bash
# Step 40 on the fixture: the 23andMe-layout export of HG002's gVCF (case 21
# called it), with the CI slice of the site table
# (tests/fixtures/consumer_export/sites.tsv.gz: the 23andMe v5 sites dbSNP
# places inside the fixture's regions).
#   1. step 40 writes both zips; the strict reader passes both;
#   2. every site gets the genotype a second, independent reading of the
#      gVCF gives it (each site looked up among all gVCF records, after the
#      reference calls below the D10 floor, GQ under 20 or a FILTER other
#      than PASS, . or RefCall, are made no-calls), almost every site is
#      called, almost none lacks a gVCF record, and the summary counts as
#      weak exactly the sites the floor took;
#   3. a planted hole (the gVCF record over one called site removed) makes
#      that site '--' and changes no other site;
#  3b. a planted weak block (GQ 3 on the reference block over one called
#      site) makes that site '--', and the summary counts as weak exactly the
#      sites the floor takes, so the floor checks hold on any fixture;
#   4. round trip: scripts/chip-to-vcf.sh reads the exported 23andMe file and
#      the AncestryDNA file back (bcftools tsv2vcf on GRCh37, UCSC's
#      hg19ToHg38 chain, Picard LiftoverVcf): each lifted record lands on the
#      table's GRCh38 position and has the alleles of case 21's calls there
#      (hom-ref where case 21 called nothing), but for at most 0.1% of the
#      sites, where the list's GRCh37 position and dbSNP's GRCh38 position
#      fall on two copies of a duplicated region. chrM is left out of both
#      files: chip-to-vcf.sh moves a 23andMe-layout file's MT positions from
#      hg19's chrM numbering to the rCRS, and step 40 already writes rCRS
#      positions, so those sites would land one or two bases off;
#   5. red controls: the table shifted by one GRCh38 position stops the
#      export (reference bases differ); shifted by one GRCh37 position, the
#      export runs and the round trip fails; without its "## table_format: 2"
#      line, as og wrote the table before each site's strand came from the
#      liftover chain, the export stops (exit 2) and names the rebuild;
#   6. the Nextflow module on the same gVCF writes the same files.
. "$(dirname "$0")/lib.sh"

G="$GENOME_DIR"
D="${G}/${SAMPLE}"
GVCF="${D}/vcf/${SAMPLE}.g.vcf.gz"
VCF="${D}/vcf/${SAMPLE}.vcf.gz"
check "case 21 wrote a gVCF" vcf_ok "${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz"
SLICE="${REPO}/tests/fixtures/consumer_export/sites.tsv.gz"
SITES="${G}/reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz"
mkdir -p "$(dirname "$SITES")"
cp "$SLICE" "$SITES"
OG="${REPO}/bin/og"
CHAIN_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
CHAIN_SHA256=5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d

# unz ZIP OUT: the one member of ZIP to OUT
unz() { unzip -p "$1" "$(unzip -Z1 "$1" | head -n 1)" > "$2"; }

# --- 1. step 40 ----------------------------------------------------------------
run_step 40-export-consumer.sh "$SAMPLE" male
check_step_exit 40-export-consumer.sh
OUT="${D}/consumer_export"
Z23="${OUT}/${SAMPLE}_23andme_v5.zip"
ZAN="${OUT}/${SAMPLE}_ancestrydna_layout.zip"
SUM="${OUT}/${SAMPLE}_consumer_export.tsv"
check "the 23andMe zip is written" test -s "$Z23"
check "the AncestryDNA zip is written" test -s "$ZAN"
check "strict reader: the 23andMe layout" "$OG" consumer check --layout 23andme "$Z23"
check "strict reader: the AncestryDNA layout" "$OG" consumer check --layout ancestrydna "$ZAN"
unz "$Z23" "${CASE_TMP}/export_23andme.txt"
unz "$ZAN" "${CASE_TMP}/export_ancestry.txt"
cat "$SUM"
val() { awk -F'\t' -v k="$1" '$1 == k {print $2}' "$2"; }
N_SITES=$(gzip -dc "$SLICE" | grep -vc '^#')
check_eq "every site of the table is in the file" "$(grep -vc '^#' "${CASE_TMP}/export_23andme.txt")" "$N_SITES"

# --- 2. every site against an independent reading of the gVCF --------------------
# expected_calls GVCF SITES: rsid and the letters the gVCF gives each site
# (male rules), looked up among all records with a bisect, not the step's walk:
# '--' inside a non-reference deletion or longer allele; else the variant
# record that starts at the site; else the reference block over it.
expected_calls() { "$OG" dev fixture consumer-expected "$1" "$2" "${REPO}/assets/par_grch38.bed"; }
# weak_as_nocall IN OUT: IN with the GT of every weak reference call (GT all
# 0 with GQ under 20, or a FILTER other than PASS, . or RefCall) set to ./.,
# so expected_calls reads those as no-calls; a missing GQ stays readable (D10).
weak_as_nocall() {
  gzip -dc "$1" | awk -F'\t' -v OFS='\t' '
    /^#/ || NF < 10 { print; next }
    {
      n = split($9, k, ":"); mv = split($10, v, ":"); gi = 0; qi = 0
      for (i = 1; i <= n; i++) { if (k[i] == "GT") gi = i; if (k[i] == "GQ") qi = i }
      if (gi == 0 || gi > mv) { print; next }
      m = split(v[gi], a, /[\/|]/); ref = 1
      for (i = 1; i <= m; i++) if (a[i] != "0") ref = 0
      weak = ($7 != "PASS" && $7 != "." && $7 != "RefCall") || (qi > 0 && v[qi] ~ /^[0-9]+$/ && v[qi] + 0 < 20)
      if (ref && weak) {
        v[gi] = "./."; s = v[1]
        for (i = 2; i <= mv; i++) s = s ":" v[i]
        $10 = s
      }
      print
    }' | gzip -c > "$2"
}
weak_as_nocall "$GVCF" "${CASE_TMP}/floored.g.vcf.gz"
expected_calls "${CASE_TMP}/floored.g.vcf.gz" "$SITES" > "${CASE_TMP}/expected.tsv"
expected_calls "$GVCF" "$SITES" > "${CASE_TMP}/expected_nofloor.tsv"
grep -v '^#' "${CASE_TMP}/export_23andme.txt" | cut -f1,4 > "${CASE_TMP}/exported.tsv"
DIFF=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/expected.tsv") <(LC_ALL=C sort "${CASE_TMP}/exported.tsv") | awk -F'\t' '$2 != $3' | wc -l | tr -d ' ')
head -n 5 < <(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/expected.tsv") <(LC_ALL=C sort "${CASE_TMP}/exported.tsv") | awk -F'\t' '$2 != $3')
check_eq "sites whose exported genotype differs from the independent reading of the gVCF" "$DIFF" 0
FLOORED=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/expected.tsv") <(LC_ALL=C sort "${CASE_TMP}/expected_nofloor.tsv") \
  | awk -F'\t' '$2 == "--" && $3 != "--"' | wc -l | tr -d ' ')
WEAK=$(val 'no_call: weak reference call (GQ below 20, or filtered)' "$SUM")
check_eq "sites the GQ 20 floor makes -- (independent reading) against the summary's weak reference calls" "${WEAK:-0}" "$FLOORED"
CALLED=$(val called "$SUM")
check_ge "sites called, in percent of ${N_SITES}" "$(( ${CALLED:-0} * 100 / N_SITES ))" 90
NOREC=$(val 'no_call: no gVCF record' "$SUM")
check "sites with no gVCF record (${NOREC:-0}) are under 1% of ${N_SITES}" test "$(( ${NOREC:-0} * 100 ))" -lt "$N_SITES"
check_ge "sites homozygous reference from the gVCF's reference blocks" "$(val from_reference_blocks "$SUM")" 1000
check_eq "reference bases that differ from the table" "$(val reference_mismatch "$SUM")" 0
check_ge "reference bases checked against the table" "$(val reference_checked "$SUM")" 100

# --- 3. a planted hole -----------------------------------------------------------
H=HG002CXH
rm -rf "${G:?}/${H}"
mkdir -p "${G}/${H}/vcf"
# The first chr20 site of the table that step 40 called; every chr20 gVCF
# record over it is left out of the copy.
HOLE_SITE=$(awk -F'\t' 'FILENAME == ARGV[1] { if ($2 != "--") called[$1] = 1; next }
  !/^#/ && $2 == "20" && ($1 in called) { print $1 "\t" $5; exit }' "${CASE_TMP}/exported.tsv" <(gzip -dc "$SITES"))
HOLE=""
if [ -n "$HOLE_SITE" ]; then
  HOLE_RECS=$(gzip -dc "$GVCF" | awk -F'\t' -v p="$(cut -f2 <<< "$HOLE_SITE")" -v kept="${G}/${H}/vcf/${H}.g.vcf" '
    !/^#/ && $1 == "chr20" {
      end = $2 + length($4) - 1
      if (match(";" $8, /;END=[0-9]+/)) end = substr(";" $8, RSTART + 5, RLENGTH - 5) + 0
      if ($2 <= p + 0 && p + 0 <= end) { dropped++; next }
    }
    { print > kept }
    END { print dropped + 0 }')
  bcf view -Oz -o "${H}/vcf/${H}.g.vcf.gz" --write-index=tbi "${H}/vcf/${H}.g.vcf"
  check "planted hole has a validated companion pair" \
    fixture_variant_mate "$H" "Variant calls extracted from the fixture after planting the coverage hole"
  HOLE="$(cut -f1 <<< "$HOLE_SITE") ${HOLE_RECS}"
fi
read -r HOLE_ID HOLE_RECS <<< "$HOLE"
echo "planted hole: ${HOLE_ID} (${HOLE_RECS} gVCF record(s) removed)"
run_step 40-export-consumer.sh "$H" male
check_step_exit "40-export-consumer.sh (planted hole)"
unz "${G}/${H}/consumer_export/${H}_23andme_v5.zip" "${CASE_TMP}/hole.txt"
check_eq "the planted hole's site ${HOLE_ID:-none} is --" "$(awk -F'\t' -v r="${HOLE_ID:-none}" '$1 == r {print $4}' "${CASE_TMP}/hole.txt")" "--"
# Only sites the removed record covered may change.
weak_as_nocall "${G}/${H}/vcf/${H}.g.vcf.gz" "${CASE_TMP}/hole_floored.g.vcf.gz"
expected_calls "${CASE_TMP}/hole_floored.g.vcf.gz" "$SITES" > "${CASE_TMP}/hole_expected.tsv"
HDIFF=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/hole_expected.tsv") <(grep -v '^#' "${CASE_TMP}/hole.txt" | cut -f1,4 | LC_ALL=C sort) \
  | awk -F'\t' '$2 != $3' | wc -l | tr -d ' ')
check_eq "planted hole: sites that differ from the independent reading of the holed gVCF" "$HDIFF" 0
CHANGED=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/exported.tsv") <(grep -v '^#' "${CASE_TMP}/hole.txt" | cut -f1,4 | LC_ALL=C sort) \
  | awk -F'\t' '$2 != $3' | wc -l | tr -d ' ')
check "planted hole: 1 to 50 sites changed, all of them to -- (${CHANGED})" test "$CHANGED" -ge 1 -a "$CHANGED" -le 50
rm -rf "${G:?}/${H}"

# --- 3b. a planted weak reference block --------------------------------------------
# The fixture need not hold a weak reference call on a site of the slice, so
# one is planted: GQ 3 on the first chr20 reference block (GQ 20 or more,
# FILTER PASS, . or RefCall) that covers a called site after its first base.
# That site must read -- and count as weak; a reading without the floor
# gives it the reference bases and no weak row.
K=HG002CXW
rm -rf "${G:?}/${K}"
mkdir -p "${G}/${K}/vcf"
awk -F'\t' 'NR == FNR { if ($2 != "--") c[$1] = 1; next } !/^#/ && $2 == "20" && ($1 in c) { print $5 "\t" $1 }' \
  "${CASE_TMP}/exported.tsv" <(gzip -dc "$SITES") | sort -n -k1,1 > "${CASE_TMP}/called_chr20.tsv"
gzip -dc "$GVCF" | awk -F'\t' -v OFS='\t' -v pick="${CASE_TMP}/weak_site.txt" '
  FILENAME == ARGV[1] { sp[++n] = $1; sid[n] = $2; next }
  done || /^#/ || $1 != "chr20" || NF < 10 { print; next }
  {
    while (j < n && sp[j + 1] <= $2) j++
    na = split($5, al, ","); sym = 1
    for (i = 1; i <= na; i++) if (al[i] != "<*>" && al[i] != "<NON_REF>" && al[i] != ".") sym = 0
    nk = split($9, k, ":"); nv = split($10, v, ":"); gi = 0; qi = 0
    for (i = 1; i <= nk; i++) { if (k[i] == "GT") gi = i; if (k[i] == "GQ") qi = i }
    end = $2; if (match($8, /(^|;)END=[0-9]+/)) { e = substr($8, RSTART, RLENGTH); sub(/.*END=/, "", e); end = e + 0 }
    ref = gi > 0 && gi <= nv; m = split(v[gi], a, /[\/|]/)
    for (i = 1; i <= m; i++) if (a[i] != "0") ref = 0
    ok = ($7 == "PASS" || $7 == "." || $7 == "RefCall") && qi > 0 && qi <= nv && v[qi] ~ /^[0-9]+$/ && v[qi] + 0 >= 20
    if (sym && ref && ok && j < n && sp[j + 1] <= end) {
      v[qi] = 3; s = v[1]
      for (i = 2; i <= nv; i++) s = s ":" v[i]
      $10 = s; done = 1
      print sid[j + 1], sp[j + 1], $2, end > pick
    }
    print
  }' "${CASE_TMP}/called_chr20.tsv" - | bcf view -Oz -o "${K}/vcf/${K}.g.vcf.gz" --write-index=tbi -
check "planted weak block has a validated companion pair" \
  fixture_variant_mate "$K" "Variant calls extracted from the fixture after lowering the reference block GQ"
read -r WEAK_ID WEAK_POS WEAK_FROM WEAK_TO < "${CASE_TMP}/weak_site.txt" 2>/dev/null
echo "planted weak block: chr20:${WEAK_FROM:-?}-${WEAK_TO:-?} at GQ 3, over ${WEAK_ID:-no site} (${WEAK_POS:-?})"
check "planted weak block: a block over a called chr20 site was found" test -n "${WEAK_ID:-}"
run_step 40-export-consumer.sh "$K" male
check_step_exit "40-export-consumer.sh (planted weak block)"
unz "${G}/${K}/consumer_export/${K}_23andme_v5.zip" "${CASE_TMP}/weak.txt"
check_eq "planted weak block: the site ${WEAK_ID:-none} is --" "$(awk -F'\t' -v r="${WEAK_ID:-none}" '$1 == r {print $4}' "${CASE_TMP}/weak.txt")" "--"
weak_as_nocall "${G}/${K}/vcf/${K}.g.vcf.gz" "${CASE_TMP}/weak_floored.g.vcf.gz"
expected_calls "${CASE_TMP}/weak_floored.g.vcf.gz" "$SITES" > "${CASE_TMP}/weak_expected.tsv"
expected_calls "${G}/${K}/vcf/${K}.g.vcf.gz" "$SITES" > "${CASE_TMP}/weak_nofloor.tsv"
WDIFF=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/weak_expected.tsv") <(grep -v '^#' "${CASE_TMP}/weak.txt" | cut -f1,4 | LC_ALL=C sort) \
  | awk -F'\t' '$2 != $3' | wc -l | tr -d ' ')
check_eq "planted weak block: sites that differ from the independent reading of the weakened gVCF" "$WDIFF" 0
WFLOORED=$(join -t $'\t' <(LC_ALL=C sort "${CASE_TMP}/weak_expected.tsv") <(LC_ALL=C sort "${CASE_TMP}/weak_nofloor.tsv") \
  | awk -F'\t' '$2 == "--" && $3 != "--"' | wc -l | tr -d ' ')
WWEAK=$(val 'no_call: weak reference call (GQ below 20, or filtered)' "${G}/${K}/consumer_export/${K}_consumer_export.tsv")
check_ge "planted weak block: sites the floor makes --" "$WFLOORED" 1
check_eq "planted weak block: the summary's weak reference calls against the sites the floor makes --" "${WWEAK:-0}" "$WFLOORED"
rm -rf "${G:?}/${K}"

# --- 4. round trip through chip-to-vcf.sh ------------------------------------------
# chip-to-vcf.sh reads GRCh37: a FASTA with the table's GRCh37 base at each
# site (N elsewhere; those bases agree with dbSNP's GRCh37 records, see
# tests/fixtures/consumer_export/README.md) and UCSC's chain.
mkdir -p "${G}/reference_hg19" "${G}/liftover"
"$OG" dev fixture sites-fasta "$SITES" "${G}/reference_hg19/human_g1k_v37.fasta"
if curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o "${G}/liftover/hg19ToHg38.over.chain.gz" "$CHAIN_URL"; then
  check_eq "UCSC's hg19ToHg38 chain has the pinned sha256" \
    "$(sha256sum "${G}/liftover/hg19ToHg38.over.chain.gz" | cut -d' ' -f1)" "$CHAIN_SHA256"
else
  fail "could not download ${CHAIN_URL}"
fi

# roundtrip NAME TXT FORMAT: chip-to-vcf.sh on TXT as sample NAME; prints
# "lifted moved compared nonref mismatches" against case 21's calls.
roundtrip() {
  local n=$1
  rm -rf "${G:?}/${n}"
  mkdir -p "${G}/${n}/raw"
  cp "$2" "${G}/${n}/raw/${n}_raw.txt"
  run_step chip-to-vcf.sh "$n" "$3" >&2
  bcf query -f '%ID\t%CHROM\t%POS[\t%GT]\t%REF\t%ALT\n' "${n}/vcf/${n}.vcf.gz" > "${CASE_TMP}/${n}_lifted.tsv" 2>/dev/null
  bcf query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n' "${SAMPLE}/vcf/${SAMPLE}.vcf.gz" > "${CASE_TMP}/calls.tsv" 2>/dev/null
  "$OG" dev fixture consumer-roundtrip "${CASE_TMP}/${n}_lifted.tsv" "${CASE_TMP}/calls.tsv" "$SITES" "$2"
}

# rt_checks LABEL "called lifted moved compared nonref mismatches"
rt_checks() {
  local called got moved compared nonref bad
  read -r called got moved compared nonref bad <<< "$2"
  echo "$1: ${called:-?} called sites off chrM, ${got:-?} lifted, ${moved:-?} moved, ${compared:-?} compared (${nonref:-?} non-reference), ${bad:-?} mismatches"
  check_ge "$1: lifted records, in percent of the called sites off chrM" "$(( ${got:-0} * 100 / (${called:-0} > 0 ? called : 1) ))" 95
  # The list's GRCh37 position and dbSNP's GRCh38 position can fall on two
  # copies of a duplicated region (one site in SMN1/SMN2 on the slice).
  check "$1: lifted records on another GRCh38 position than the table's (${moved:-?}) are at most 0.1% of ${got:-?}" \
    test "$(( ${moved:-1000000} * 1000 ))" -le "${got:-0}"
  check_ge "$1: non-reference sites compared" "${nonref:-0}" 100
  check_eq "$1: genotypes that differ from case 21's calls" "${bad:-x}" 0
}
R23=$(roundtrip HG002RT "${CASE_TMP}/export_23andme.txt" 23andme)
rt_checks "round trip, 23andMe layout" "$R23"
RAN=$(roundtrip HG002RA "${CASE_TMP}/export_ancestry.txt" ancestrydna)
rt_checks "round trip, AncestryDNA layout" "$RAN"
printf '#### Step 40 on the fixture\n\n%s of %s sites called; round trip (called, lifted, moved, compared, non-reference, mismatches): 23andMe %s, AncestryDNA %s\n\n' \
  "${CALLED:-?}" "$N_SITES" "$R23" "$RAN" >> "$E2E_NOTES"

# --- 5. red controls: the table shifted by one position ------------------------------
S38="${G}/reference/consumer/shift38.tsv.gz"
S37="${G}/reference/consumer/shift37.tsv.gz"
gzip -dc "$SITES" | awk -F'\t' -v OFS='\t' '/^#/ {print; next} {$5 = $5 + 1; print}' | gzip -c > "$S38"
gzip -dc "$SITES" | awk -F'\t' -v OFS='\t' '/^#/ {print; next} {$3 = $3 + 1; print}' | gzip -c > "$S37"
X38=$(docker run --rm --user "$(id -u):$(id -g)" -v "${G}:/genome" -v "${REPO}:/repo:ro" "$PYTHON_IMAGE" /repo/bin/og consumer export \
  --gvcf "/genome/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz" --sites /genome/reference/consumer/shift38.tsv.gz --sample S38 --sex male \
  --par /repo/assets/par_grch38.bed --out-dir /genome/reference/consumer/out38 2>&1; echo "exit=$?")
echo "$X38" | tail -n 3
check "control: the table shifted by one GRCh38 position stops the export" has 'exit=1$' "$X38"
check "control: it names the reference bases" has 'another reference base than the site table' "$X38"
check "control: it writes nothing" test ! -e "${G}/reference/consumer/out38/S38_23andme_v5.zip"
# The table without its format line, as og wrote it before each site's strand came from the liftover chain.
SOLD="${G}/reference/consumer/old-format.tsv.gz"
gzip -dc "$SITES" | grep -v '^## table_format:' | gzip -c > "$SOLD"
XOLD=$(docker run --rm --user "$(id -u):$(id -g)" -v "${G}:/genome" -v "${REPO}:/repo:ro" "$PYTHON_IMAGE" /repo/bin/og consumer export \
  --gvcf "/genome/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz" --sites /genome/reference/consumer/old-format.tsv.gz --sample SOLD --sex male \
  --par /repo/assets/par_grch38.bed --out-dir /genome/reference/consumer/outold 2>&1; echo "exit=$?")
echo "$XOLD" | tail -n 2
check "control: the table without its '## table_format: 2' line stops the export" has 'exit=2$' "$XOLD"
check "control: it names the rebuild" has 'setup\.sh --consumer-sites' "$XOLD"
check "control: it writes nothing" test ! -e "${G}/reference/consumer/outold/SOLD_23andme_v5.zip"
docker run --rm --user "$(id -u):$(id -g)" -v "${G}:/genome" -v "${REPO}:/repo:ro" "$PYTHON_IMAGE" /repo/bin/og consumer export \
  --gvcf "/genome/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz" --sites /genome/reference/consumer/shift37.tsv.gz --sample S37 --sex male \
  --par /repo/assets/par_grch38.bed --out-dir /genome/reference/consumer/out37
unz "${G}/reference/consumer/out37/S37_23andme_v5.zip" "${CASE_TMP}/shift37.txt"
RS=$(roundtrip HG002RS "${CASE_TMP}/shift37.txt" 23andme)
read -r _ s_got _ _ _ s_bad <<< "$RS"
echo "control, GRCh37 positions shifted by one: ${RS}"
check "control: with GRCh37 positions shifted by one the round trip fails (lifted ${s_got:-?} of ${CALLED:-?}, ${s_bad:-?} mismatches)" \
  test "$(( ${s_got:-0} * 100 / (${CALLED:-0} > 0 ? CALLED : 1) ))" -lt 95 -o "${s_bad:-0}" -gt 0
rm -rf "${G:?}/reference/consumer/out38" "${G:?}/reference/consumer/out37" "${G:?}/reference/consumer/outold" "$SOLD" "${G:?}/HG002RT" "${G:?}/HG002RA" "${G:?}/HG002RS" "${G:?}/reference_hg19" "${G:?}/liftover" "$S38" "$S37"

# --- 6. the Nextflow module on the same gVCF ------------------------------------------
if command -v nextflow >/dev/null; then
  NF_OUT="${G}/nf-consumer" WORK="${E2E_WORK}/nf-work-consumer" SHEET="${CASE_TMP}/samplesheet.csv"
  rm -rf "$NF_OUT" "$WORK"
  printf 'sample,vcf,vcf_index,gvcf,gvcf_index,sex\n%s,%s,%s,%s,%s,male\n' "$SAMPLE" "$VCF" "${VCF}.tbi" "$GVCF" "${GVCF}.tbi" > "$SHEET"
  (
    cd "$CASE_TMP" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "$WORK" \
      --input "$SHEET" --reference "${G}/reference/GRCh38_no_alt_analysis_set.fasta" \
      --tools consumer_export --consumer_sites "$SITES" --outdir "$NF_OUT" --max_cpus 4 --max_memory 14.GB
  ) 2>&1 | tee "$STEP_LOG"
  check_eq "nextflow run (consumer_export) exits 0" "${PIPESTATUS[0]}" 0
  NZ="${NF_OUT}/${SAMPLE}/consumer_export/${SAMPLE}_23andme_v5.zip"
  NA="${NF_OUT}/${SAMPLE}/consumer_export/${SAMPLE}_ancestrydna_layout.zip"
  if [ -s "$NZ" ] && [ -s "$NA" ]; then
    unz "$NZ" "${CASE_TMP}/nf_23andme.txt"
    unz "$NA" "${CASE_TMP}/nf_ancestry.txt"
    check "Nextflow and step 40 write the same 23andMe file (the date line aside)" \
      cmp -s <(grep -v '^# Written' "${CASE_TMP}/nf_23andme.txt") <(grep -v '^# Written' "${CASE_TMP}/export_23andme.txt")
    check "Nextflow and step 40 write the same AncestryDNA file (the date line aside)" \
      cmp -s <(grep -v 'Written 20' "${CASE_TMP}/nf_ancestry.txt") <(grep -v 'Written 20' "${CASE_TMP}/export_ancestry.txt")
    check "Nextflow and step 40 write the same summary" cmp -s "${NF_OUT}/${SAMPLE}/consumer_export/${SAMPLE}_consumer_export.tsv" "$SUM"
  else
    fail "the Nextflow run wrote no consumer_export zips under ${NF_OUT}/${SAMPLE}/consumer_export"
  fi
  rm -rf "$NF_OUT" "$WORK"
else
  fail "nextflow is not on PATH"
fi

rm -rf "${OUT:?}" "${SITES:?}"
finish
