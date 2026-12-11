#!/usr/bin/env bash
# Step 49 (clonal haematopoiesis) on HG002's real reads over the CHIP genes.
# The fixture's slices hold none of the CHIP genes, so the case installs
# Ensembl's annotation (setup.sh --chip-data), cuts the coding exons of the
# CHIP genes on the fixture reference's contigs (DNMT3A, SF3B1 and IDH1 on
# chr2, TET2 on chr4, ASXL1 on chr20, GNB1 on chr1) and reads HG002's reads
# there from GIAB's 60x GRCh38 BAM, the file the fixture is cut from, on
# GIAB's S3 mirror. Then:
#   - the reads as they are: no call at DNMT3A R882, a depth row for every gene
#     of the table (the genes on contigs the fixture lacks not_on_reference),
#     and a read-support limit from each base's depth under 10% at about 60x,
#     with nearly every coding base of DNMT3A at 10 reads or more;
#   - the same reads with DNMT3A R882H (chr2:25234373 C>T) planted in every
#     fifth read over it: a chip row R882H at a VAF near 20%, whose note says it
#     is a possible finding, not a diagnosis, and whose reads (a fifth of about
#     60) do not fit an inherited variant. The reads as they are are the
#     negative control of that check;
#   - planted in every second read: likely_germline, not chip;
#   - both reports show the section and the planted call;
#   - the Nextflow CHIP_* processes on the planted reads merged into step 02's BAM
#     write the bash step's two tables for the same BAM.
. "$(dirname "$0")/lib.sh"

G="$GENOME_DIR" T="$CASE_TMP"
REF="${G}/reference/GRCh38_no_alt_analysis_set.fasta"
SRC="https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam"
GFF="${G}/reference/ensembl/Homo_sapiens.GRCh38.${ENSEMBL_GFF_RELEASE}.chr.gff3.gz"
R882=25234373
dk() { local img=$1; shift; docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "${E2E_WORK}:${E2E_WORK}" -w "$T" "$img" "$@"; }
retry() { local i; for i in 1 2 3 4; do "$@" && return 0; [ "$i" -lt 4 ] && { echo "  try ${i} of 4 failed; again in $((i * 15)) s"; sleep $((i * 15)); }; done; return 1; }

# --- the annotation and the exons ------------------------------------------------------
echo "+ scripts/setup.sh --chip-data"
"${REPO}/bin/og" setup install --chip-data "$G" 2>&1 | tee "$STEP_LOG"
check_eq "setup.sh --chip-data exits 0" "${PIPESTATUS[0]}" 0
check "the annotation is installed" test -s "$GFF"
"${REPO}/bin/og" chip prepare --gff "$GFF" --genes "${REPO}/assets/chip_genes.tsv" --fai "${REF}.fai" \
  --out-gff "${T}/chip.gff3" --out-bed "${T}/chip.bed"
check_eq "genes with exons on the fixture's contigs" "$(cut -f4 "${T}/chip.bed" | sort -u | tr '\n' ' ')" "ASXL1 DNMT3A GNB1 IDH1 SF3B1 TET2 "
mapfile -t WINDOWS < <(awk -F'\t' '{print $1 ":" ($2 - 300) "-" ($3 + 300)}' "${T}/chip.bed")

# --- HG002's reads, under the fixture reference's header ----------------------------
check "GIAB's BAM index downloads" retry curl -fsS -o "${T}/src.bai" "${SRC}.bai"
fetch_reads() {
  rm -f "${T}/win.sam"
  docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v /etc/ssl/certs:/etc/ssl/certs:ro \
    -e CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt -v "${E2E_WORK}:${E2E_WORK}" -w "$T" "$SAMTOOLS_IMAGE" \
    samtools view -M -X -o "${T}/win.sam" "$SRC" "${T}/src.bai" "${WINDOWS[@]}"
}
check "HG002's reads over the CHIP exons download" retry fetch_reads
check_ge "reads fetched" "$(wc -l < "${T}/win.sam" 2>/dev/null || echo 0)" 20000

# plant N: the reads as SAM under the fixture's @SQ lines, with C>T at R882 in every
# Nth read whose aligned base there is C (0: none). A mate on another contig loses its
# position, so samtools accepts the record under the shorter header.
plant() {
  "${REPO}/bin/og" dev fixture plant-snv "$1" "${REF}.fai" "${T}/win.sam" "$R882"
}
# sample NAME N: a sample folder with the reads, planted every Nth read.
sample() {
  rm -rf "${G:?}/$1"; mkdir -p "${G}/$1/aligned"
  plant "$2" > "${T}/$1.sam"
  dk "$SAMTOOLS_IMAGE" samtools sort -o "${G}/$1/aligned/$1_sorted.bam" "${T}/$1.sam" \
    && dk "$SAMTOOLS_IMAGE" samtools index "${G}/$1/aligned/$1_sorted.bam"
}
# row NAME POS: the chip table's row at POS, as status,protein_change,vaf
row() { awk -F'\t' -v p="$2" '$3 == p {print $13 "," $7 "," $9}' "${G}/$1/chip/$1_chip.tsv" 2>/dev/null; }
# note NAME POS: the note of that row
note() { awk -F'\t' -v p="$2" '$3 == p {print $15}' "${G}/$1/chip/$1_chip.tsv" 2>/dev/null; }
# depth NAME GENE COLUMN
depth() {
  awk -F'\t' -v g="$2" -v k="$3" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $1 == g {print $c[k]}' \
    "${G}/$1/chip/$1_chip_depth.tsv" 2>/dev/null
}

U="${SAMPLE}chu" P="${SAMPLE}chp" H="${SAMPLE}chh"
check "the reads as they are" sample "$U" 0
check "R882H in every fifth read" sample "$P" 5
check "R882H in every second read" sample "$H" 2
# alt_at NAME: "T reads" over R882 in the sample's BAM.
alt_at() { dk "$SAMTOOLS_IMAGE" samtools view "${G}/$1/aligned/$1_sorted.bam" "chr2:${R882}-${R882}" \
  | "${REPO}/bin/og" dev fixture base-count "$R882" T; }
read -r A0 N0 < <(alt_at "$U"); read -r A5 N5 < <(alt_at "$P")
check_ge "reads over R882" "${N0:-0}" 30
check_eq "no T at R882 in HG002's own reads" "${A0:-x}" 0
check "about a fifth of the reads carry the planted T (${A5} of ${N5})" test "$((A5 * 6))" -ge "$N5" -a "$((A5 * 4))" -le "$N5"

# --- the bash step ---------------------------------------------------------------------
for s in "$U" "$P" "$H"; do run_step 49-chip.sh "$s"; check_step_exit 49-chip.sh; done
check_eq "control: the reads as they are have no row at R882" "$(row "$U" "$R882")" ""
check_eq "a depth row per gene of the table" "$(awk 'END {print NR - 1}' "${G}/${U}/chip/${U}_chip_depth.tsv" 2>/dev/null)" \
  "$(grep -v '^#' "${REPO}/assets/chip_genes.tsv" | awk 'END {print NR - 1}')"
check_eq "DNMT3A is covered" "$(depth "$U" DNMT3A status)" covered
check_eq "JAK2 (chr9, not in the fixture) is not_on_reference" "$(depth "$U" JAK2 status)" not_on_reference
check "DNMT3A's mean depth is about 60x ($(depth "$U" DNMT3A mean_depth))" \
  awk -v d="$(depth "$U" DNMT3A mean_depth)" 'BEGIN {exit !(d >= 35 && d <= 90)}'
check "DNMT3A's read-support limit is under 10% ($(depth "$U" DNMT3A detection_limit_vaf))" \
  awk -v d="$(depth "$U" DNMT3A detection_limit_vaf)" 'BEGIN {exit !(d > 0.02 && d < 0.10)}'
check "DNMT3A has 10 reads or more on 95% of its coding bases ($(depth "$U" DNMT3A callable_fraction))" \
  awk -v d="$(depth "$U" DNMT3A callable_fraction)" 'BEGIN {exit !(d >= 0.95 && d <= 1)}'
check "DNMT3A has a share of bases at the stated limit ($(depth "$U" DNMT3A assessable_fraction))" \
  awk -v d="$(depth "$U" DNMT3A assessable_fraction)" 'BEGIN {exit !(d ~ /^[01]\.[0-9][0-9][0-9]$/ && d > 0)}'
check "the step prints the read-support limit and that it is not a diagnosis" \
  has 'Read-support limit \(median [0-9]+x.*does not rule one out\. Not a diagnosis\.' "$(cat "$STEP_LOG")"
check "the step's count says possible clonal haematopoiesis, not a diagnosis" \
  has ': [0-9]+ CHIP calls? in [0-9]+ genes \(possible clonal haematopoiesis, not a diagnosis; ' "$(cat "$STEP_LOG")"
IFS=, read -r st pc vaf <<< "$(row "$P" "$R882")"
check_eq "planted at a fifth: a chip row" "${st:-none}" chip
check_eq "named R882H on DNMT3A's MANE transcript" "${pc:-none}" R882H
check "its VAF is near 20% (${vaf:-none})" awk -v v="${vaf:-0}" 'BEGIN {exit !(v >= 0.10 && v <= 0.30)}'
check "its note says a possible finding, not a diagnosis ($(note "$P" "$R882"))" \
  has '^possible clonal haematopoiesis \(not a diagnosis\): hotspot R882' "$(note "$P" "$R882")"
check "a fifth of about 60 reads does not fit an inherited variant" lacks 'fit an inherited' "$(note "$P" "$R882")"
check_eq "planted at a half: likely_germline, not chip" "$(row "$H" "$R882" | cut -d, -f1)" likely_germline
check_eq "and the germline-looking call is not counted" \
  "$(awk -F'\t' '$13 == "chip" && $3 == p' p="$R882" "${G}/${H}/chip/${H}_chip.tsv" 2>/dev/null | wc -l | tr -d ' ')" 0

# --- the reports ----------------------------------------------------------------------
"${REPO}/bin/og" report render --assets "${REPO}/assets" --sample "$P" --sample-dir "${G}/${P}" -o "${T}/P.txt" -o "${T}/P.html" >/dev/null
check "the text report has the CHIP section with R882H" has 'DNMT3A R882H: VAF 0\.[0-9]+' "$(cat "${T}/P.txt" 2>/dev/null)"
check "and the read-support limit" has 'Read-support limit: at a VAF of about [0-9]+%' "$(cat "${T}/P.txt" 2>/dev/null)"
check "and the assessable share" has "Share of each gene's coding bases assessable at the stated VAF: .*DNMT3A [0-9]+%" "$(cat "${T}/P.txt" 2>/dev/null)"
check "the HTML report has the CHIP card" has 'Clonal Haematopoiesis \(CHIP\)</h2>' "$(cat "${T}/P.html" 2>/dev/null)"
"${REPO}/bin/og" report render --assets "${REPO}/assets" --sample "$U" --sample-dir "${G}/${U}" -o "${T}/U.txt" >/dev/null
check "control: the unplanted report says no CHIP call" has 'No CHIP call\.' "$(cat "${T}/U.txt" 2>/dev/null)"

# --- Nextflow against the bash step ----------------------------------------------------
command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
# The planted reads merged into the BAM step 02 wrote from the fixture's reads, so the
# pipeline's sex check (INDEXCOV) reads a whole fixture; the bash step runs on the same BAM.
V="${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" BASE="${G}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam" N="${SAMPLE}chn"
check "the VCF of step 03 and the BAM of step 02 are there" test -s "${V}.tbi" -a -s "${BASE}.bai"
rm -rf "${G:?}/${N}"; mkdir -p "${G}/${N}/aligned"
dk "$SAMTOOLS_IMAGE" samtools merge -f -o "${G}/${N}/aligned/${N}_sorted.bam" "$BASE" "${G}/${P}/aligned/${P}_sorted.bam" \
  && dk "$SAMTOOLS_IMAGE" samtools index "${G}/${N}/aligned/${N}_sorted.bam"
run_step 49-chip.sh "$N"; check_step_exit 49-chip.sh
check_eq "the merged BAM keeps the planted chip row" "$(row "$N" "$R882" | cut -d, -f1,2)" "chip,R882H"
SHEET="${T}/samplesheet.csv"
printf 'sample,sex,vcf,vcf_index,bam,bam_index\n%s,male,%s,%s,%s,%s\n' "$N" "$V" "${V}.tbi" \
  "${G}/${N}/aligned/${N}_sorted.bam" "${G}/${N}/aligned/${N}_sorted.bam.bai" > "$SHEET"
NF_OUT="${G}/nf-chip"
echo "+ nextflow run main.nf -profile docker --tools chip"
( cd "$T" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${E2E_WORK}/nf-work-chip" \
    --input "$SHEET" --reference "$REF" --tools chip --chip_gff "$GFF" \
    --sex_check warn --outdir "$NF_OUT" --max_cpus 4 --max_memory 14.GB ) 2>&1 | tee "$STEP_LOG"
check_eq "nextflow run exits 0" "${PIPESTATUS[0]}" 0
cp "${T}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.nextflow.log" 2>/dev/null
for f in chip chip_depth; do
  a="${G}/${N}/chip/${N}_${f}.tsv" b="${NF_OUT}/${N}/chip/${N}_${f}.tsv"
  check "Nextflow wrote ${N}_${f}.tsv" test -s "$b"
  check "Nextflow's ${N}_${f}.tsv is the bash step's" cmp -s "$a" "$b"
  cmp -s "$a" "$b" || diff "$a" "$b" | head -20
done
check "control: the comparison sees a difference" bash -c '! cmp -s "$1" "$2"' _ \
  "${G}/${U}/chip/${U}_chip.tsv" "${NF_OUT}/${N}/chip/${N}_chip.tsv"

# Keep these resources local to the case. The other runs above exercise
# step 49 without a germline resource or a contamination estimate.
chip_contamination() {
  local GENOME_DIR="$T/contamination" mix=chipmix
  export GENOME_DIR
  local S="$GENOME_DIR" C="$GENOME_DIR/somatic"
  local common=small_exac_common_3.hg38.vcf.gz germline=af-only-gnomad.hg38.vcf.gz
  local P="$mix/chip/${mix}_chip" chrom pos ref alt
  local slices="$REPO/tests/e2e/data/chip-contamination"
  mkdir -p "$C" "$S/reference/ensembl" "$S/$mix/aligned"
  rm -f "$C/$common" "$C/$common.tbi"
  ln -f "$REF" "${REF}.fai" "${REF%.fasta}.dict" "$S/reference/" || return 1
  ln -f "$GFF" "$S/reference/ensembl/" || return 1

  # Verify the public slices before building indexes or generating reads.
  (cd "$slices" && sha256sum --quiet -c SHA256SUMS) || return 1
  bcf view -Oz -o "somatic/$germline" --write-index=tbi - < "$slices/${germline%.gz}" || return 1
  # Hold ExAC away from the path step 49 detects until run two.
  bcf view -Oz -o somatic/held.vcf.gz --write-index=tbi - < "$slices/${common%.gz}" || return 1
  bcf query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\n' somatic/held.vcf.gz > "$C/markers.tsv" || return 1
  read -r chrom pos ref alt < <(bcf query -f '%CHROM\t%POS\t%REF\t%ALT\n' "somatic/$germline") || return 1
  awk '$4 == "ASXL1"' "$T/chip.bed" > "$C/asxl1.bed"

  # Generate an aligned read pileup on the public reference. At each common
  # site the background is hom-ref and 20% of the reads are drawn from a
  # mixture with the resource's allele frequency. The focal SNP instead
  # models a heterozygous contaminant, with 10 ALT reads out of 100.
  awk -v OFS='\t' '{print $1, $2, $3, $4, int(20 * $5 + 0.5)}' "$C/markers.tsv" > "$C/mix.tsv"
  printf '%s\t%s\t%s\t%s\t10\n' "$chrom" "$pos" "$ref" "$alt" >> "$C/mix.tsv"
  # Seed high-confidence calls away from the focal SNP so FilterMutectCalls
  # can learn a threshold even after it classifies the focal SNP as contamination.
  awk -v OFS='\t' -v focal="$pos" '
    { for (p = $2 + 150; p < $3 - 150 && count < 3; p += 400) {
        if (p >= focal - 400 && p <= focal + 400) continue
        print $1, p, ".", ".", 25
        count++
      }
    }' "$C/asxl1.bed" >> "$C/mix.tsv"
  awk '{print $1 ":" ($2 - 120) "-" ($2 + 150)}' "$C/mix.tsv" > "$C/windows.txt"
  dk "$SAMTOOLS_IMAGE" samtools faidx -n 0 -r "$C/windows.txt" "$REF" > "$C/bases.fa" || return 1
  {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    awk -v OFS='\t' '{ print "@SQ", "SN:" $1, "LN:" $2 }' "${REF}.fai"
    printf '@RG\tID:mix\tSM:%s\tPL:ILLUMINA\n' "$mix"
    awk -v OFS='\t' '
      FNR == NR {
        key = $1 ":" ($2 - 120) "-" ($2 + 150)
        chr[key] = $1; pos[key] = $2; ref[key] = $3; alt[key] = $4; n[key] = $5
        next
      }
      /^>/ { key = substr($0, 2); next }
      {
        seq = toupper($0)
        center = substr(seq, 121, 1)
        if (length(seq) != 271 || center !~ /^[ACGT]$/) exit 1
        if (ref[key] == ".") alt[key] = (center == "A" ? "C" : "A")
        else if (center != ref[key]) exit 1
        qual = sprintf("%150s", ""); gsub(/ /, "I", qual)
        for (i = 0; i < 100; i++) {
          offset = 121 - i
          read_bases = substr(seq, i + 1, 150)
          if ((i * 37) % 100 < n[key])
            read_bases = substr(read_bases, 1, offset - 1) alt[key] substr(read_bases, offset + 1)
          print "read" FNR "_" i, (i % 2 ? 16 : 0), chr[key], pos[key] - 120 + i, 60, "150M", "*", 0, 0, read_bases, qual, "RG:Z:mix"
        }
      }' "$C/mix.tsv" "$C/bases.fa" || return 1
  } > "$C/mix.sam"
  dk "$SAMTOOLS_IMAGE" samtools sort -o "$S/$mix/aligned/${mix}_sorted.bam" "$C/mix.sam" \
    && dk "$SAMTOOLS_IMAGE" samtools index "$S/$mix/aligned/${mix}_sorted.bam" || return 1

  # Same reads and germline resource in both runs. Turning on common sites
  # must be what turns a passing focal call into a contamination call.
  run_step 49-chip.sh "$mix"
  check_step_exit "49-chip.sh (gnomAD only)"
  focal_filter() {
    bcf query -r "$chrom:$pos-$pos" -f '%REF\t%ALT\t%FILTER\n' "${P}_filtered.vcf.gz" \
      | awk -v r="$ref" -v a="$alt" '$1 == r && $2 == a { print $3 }'
  }
  check_eq "the focal SNP passes with gnomAD alone" "$(focal_filter)" PASS
  mv -f "$C/held.vcf.gz" "$C/$common"
  mv -f "$C/held.vcf.gz.tbi" "$C/$common.tbi"
  run_step 49-chip.sh "$mix"
  check_step_exit "49-chip.sh (gnomAD and common sites)"
  # shellcheck disable=SC2016  # awk program
  check "the estimated contamination is near the planted 20%" \
    awk -v sample="$mix" '$1 == sample && $2 >= 0.15 && $2 <= 0.25 { good = 1 } END { exit !good }' \
      "$S/${P}_contamination.table"
  local header
  header=$(bcf view -h "${P}_filtered.vcf.gz") || return 1
  check "Mutect2 used the gnomAD germline resource" \
    has '^##GATKCommandLine=<ID=Mutect2,.*--germline-resource /genome/somatic/af-only-gnomad\.hg38\.vcf\.gz([[:space:]]|")' "$header"
  check "FilterMutectCalls used the calculated contamination table" \
    has "^##GATKCommandLine=<ID=FilterMutectCalls,.*--contamination-table /genome/${P}_contamination\\.table([[:space:]]|\")" "$header"
  check "the focal SNP is filtered for contamination when both resources are installed" \
    has '(^|;)contamination(;|$)' "$(focal_filter)"
}
chip_contamination || fail "could not prepare the CHIP contamination case"

finish
