#!/usr/bin/env bash
# Step 38 and the Nextflow family workflow (--pedigree) on the GIAB Ashkenazi
# trio: HG002, the fixture's sample, and his parents HG003 and HG004, whose
# reads are streamed from GIAB's GRCh38 BAMs (public, consented samples) over
# ten of the fixture's slices, 2.45 Mb in all, sampled to about 30x, then
# aligned (step 02) and called with their sex (step 03). It all happens in a
# GENOME_DIR of its own, so no later case sees the parents.
#   - the joint call holds the three; somalier measures both parent-child
#     pairs as first degree and the parents as unrelated, and the check
#     passes. The slices hold too few of somalier's own sites, so the sites
#     here are the SNVs of HG001, an unrelated GIAB sample, in those slices;
#   - red control: HG002 and HG003 swapped in the pedigree. Step 38 and the
#     pipeline both stop at the relationship check and name the pair, and
#     nothing is phased;
#   - WhatsHap phases HG002's heterozygous sites by inheritance, and its phase
#     agrees with the parent of origin the genotypes give; on chrX outside the
#     PARs HG002's alleles come from his mother only;
#   - a planted Mendelian violation (one of HG004's heterozygous calls that
#     HG002 inherited, turned into a reference block in a copy of her gVCF)
#     is a de novo candidate of the pipeline's run, and not of the clean run;
#   - the chromosome map: HG002's segments from each parent, as a table and
#     a DNA Painter CSV that parse (a broken copy of the CSV fails the parse),
#     and the report's section about them;
#   - parity: step 38 and the pipeline write the same relationships,
#     inheritance table, segments, DNA Painter CSV, de novo list and joint
#     and phased records;
#   - a single-sample run of HG002 without --pedigree publishes the same
#     files, with the same content, as the trio run publishes for HG002 (same
#     commit, same tools), after dropping the lines that hold a date or a
#     command line: --pedigree adds the family folder and changes nothing
#     else. A planted difference shows that the comparison sees one.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

G0="$GENOME_DIR"
F="${E2E_WORK}/genome-family"
REF_NAME=GRCh38_no_alt_analysis_set
REGIONS=(chr1:109600001-109800000 chr2:233600001-233800000 chr4:68500001-68700000 chr10:94700001-95000000
         chr12:47800001-47950000 chr16:28580001-28630000 chr19:40800001-41050000 chr20:10000001-10500000
         chr22:42000001-42300000 chrX:73700001-74000000)
GIAB=https://giab.s3.amazonaws.com/data/AshkenazimTrio
declare -A BAM_URL=(
  [HG003]="${GIAB}/HG003_NA24149_father/NIST_HiSeq_HG003_Homogeneity-12389378/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG003.GRCh38.60x.1.bam"
  [HG004]="${GIAB}/HG004_NA24143_mother/NIST_HiSeq_HG004_Homogeneity-14572558/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG004.GRCh38.60x.1.bam"
)
declare -A SEX=([HG002]=male [HG003]=male [HG004]=female)

# --- 1. A GENOME_DIR for the trio ---------------------------------------------------------
in_e2e() { docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" "$@"; }
in_e2e rm -rf /w/genome-family
mkdir -p "${F}/reference" "${F}/HG002/aligned"
for f in "${G0}/reference/${REF_NAME}".*; do ln -f "$f" "${F}/reference/" 2>/dev/null || cp -f "$f" "${F}/reference/"; done
for f in "${G0}/HG002/aligned/HG002_sorted.bam" "${G0}/HG002/aligned/HG002_sorted.bam.bai"; do
  ln -f "$f" "${F}/HG002/aligned/" 2>/dev/null || cp -f "$f" "${F}/HG002/aligned/"
done
check "the reference and its minimap2 index are in the trio's GENOME_DIR" \
  test -s "${F}/reference/${REF_NAME}.fasta" -a -s "${F}/reference/${REF_NAME}.sr.mmi"
export GENOME_DIR="$F"

# --- 2. HG003 and HG004: stream, sample to about 30x, align, call ----------------------------------
for s in HG003 HG004; do
  mkdir -p "${F}/${s}/fastq" "${F}/stream"
  curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o "${F}/stream/${s}.bai" "${BAM_URL[$s]}.bai"
  for attempt in 1 2 3; do
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp \
      -v /etc/ssl/certs:/etc/ssl/certs:ro -e CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt \
      -v "${F}:/genome" -w /genome "$SAMTOOLS_IMAGE" sh -c "set -e
        samtools view -M -u -s 7.5 -F 0x900 -X '${BAM_URL[$s]}' stream/${s}.bai ${REGIONS[*]} \
          | samtools collate -u -O - stream/${s}.collate \
          | samtools fastq -n -1 ${s}/fastq/${s}_R1.fastq.gz -2 ${s}/fastq/${s}_R2.fastq.gz -0 /dev/null -s /dev/null -" \
      > "${CASE_TMP}/stream.log" 2>&1
    rc=$?
    [ "$rc" -eq 0 ] && break
    echo "${s} stream attempt ${attempt} failed (exit ${rc}):"
    tail -n 3 "${CASE_TMP}/stream.log"
    [ "$attempt" -lt 3 ] && sleep 30
  done
  check_eq "${s} reads streamed from GIAB" "$rc" 0
  check_ge "${s} read pairs" "$(( $(gzip -dc "${F}/${s}/fastq/${s}_R1.fastq.gz" 2>/dev/null | wc -l) / 4 ))" 100000
  run_step 02-alignment.sh "$s"
  check_step_exit 02-alignment.sh
done
in_e2e rm -rf /w/genome-family/stream
INTERVALS="${REGIONS[*]}"
export INTERVALS
for s in HG002 HG003 HG004; do
  run_step 03-deepvariant.sh "$s" "${SEX[$s]}"
  check_step_exit 03-deepvariant.sh
  check "${s}: gVCF and index" test -s "${F}/${s}/vcf/${s}.g.vcf.gz" -a -s "${F}/${s}/vcf/${s}.g.vcf.gz.tbi"
  echo "${s} depth on the chr20 slice: $(sam coverage -r chr20:10000001-10500000 "${s}/aligned/${s}_sorted.bam" 2>/dev/null | awk 'NR == 2 {print $7}')x"
done
unset INTERVALS

# somalier's sites: GIAB's HG001 benchmark SNVs inside the autosomal slices,
# streamed from GIAB. HG001 is not related to the trio. Sites taken from the
# trio's own calls bias somalier's relatedness down (0.353 and 0.385 for the
# two parent-child pairs, -0.147 for the parents, in the first run of this
# case), because a site is kept only when one of the three carries it.
SITES="${F}/reference/somalier/sites_hg001.vcf"
HG001_VCF=https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
AUTO=$(printf '%s\n' "${REGIONS[@]}" | grep -v '^chrX' | paste -sd, -)
mkdir -p "$(dirname "$SITES")" "${F}/hg001"
# The whole file (126 MB) and its index, then a local query of the slices
curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o "${F}/hg001/hg001.vcf.gz" "$HG001_VCF"
curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o "${F}/hg001/hg001.vcf.gz.tbi" "${HG001_VCF}.tbi"
bcf view -H -v snps -m2 -M2 -r "$AUTO" hg001/hg001.vcf.gz > "${CASE_TMP}/hg001.vcf" 2> "${CASE_TMP}/hg001.log"
check_eq "HG001's benchmark SNVs read from GIAB's file" "$?" 0
cut -f1,2,4,5 "${CASE_TMP}/hg001.vcf" > "${CASE_TMP}/snvs.tsv"
"${REPO}/bin/og" dev fixture sites-vcf "${F}/reference/${REF_NAME}.fasta.fai" "${CASE_TMP}/snvs.tsv" "$SITES"
check_ge "somalier sites: HG001's SNVs in the autosomal slices" "$(grep -vc '^#' "$SITES")" 1500

printf 'sample\tsex\tfather\tmother\tpartner\nHG002\tmale\tHG003\tHG004\t.\nHG003\tmale\t.\t.\tHG004\nHG004\tfemale\t.\t.\tHG003\n' \
  > "${F}/pedigree.tsv"
# HG002 and HG003 swapped: "HG003" is now the child of "HG002" and HG004
printf 'sample\tsex\tfather\tmother\tpartner\nHG003\tmale\tHG002\tHG004\t.\nHG002\tmale\t.\t.\tHG004\nHG004\tfemale\t.\t.\tHG002\n' \
  > "${F}/pedigree_swapped.tsv"

# tval FILE A B COLUMN: COLUMN of the relationships.tsv row of the pair A, B
tval() {
  awk -F'\t' -v a="$2" -v b="$3" -v k="$4" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    ($1 == a && $2 == b) || ($1 == b && $2 == a) {print $c[k]; exit}' "$1" 2>/dev/null
}
between() { [ -n "$1" ] && awk -v x="$1" -v lo="$2" -v hi="$3" 'BEGIN { exit !(x + 0 >= lo && x + 0 <= hi) }'; }

# --- 3. Step 38 ------------------------------------------------------------------------------
export SOMALIER_SITES="$SITES" THREADS=4 GLNEXUS_MEM=8 GLNEXUS_PRESET=DeepVariantWGS
FAM="${F}/trio"
run_step 38-family.sh trio "${F}/pedigree.tsv"
check_step_exit 38-family.sh
check "step 38 records the WGS preset in the joint VCF" \
  has '^##GLnexusConfigName=DeepVariantWGS$' "$(bcf view -h trio/family.vcf.gz)"
check_eq "the joint VCF holds the trio" "$(bcf query -l trio/family.vcf.gz 2>/dev/null | tr '\n' ' ')" "HG002 HG003 HG004 "
check_ge "joint VCF records" "$(vcf_count trio/family.vcf.gz)" 1500
R="${FAM}/relationships.tsv"
cat "$R" 2>/dev/null
for p in "HG002 HG003" "HG002 HG004"; do
  # shellcheck disable=SC2086  # the pair splits on purpose
  check "${p/ / and }: declared parent-child, relatedness $(tval "$R" $p relatedness) is first degree" \
    between "$(tval "$R" $p relatedness)" 0.354 0.707
  # shellcheck disable=SC2086
  check_eq "${p/ / and }: verdict" "$(tval "$R" $p verdict)" ok
  # shellcheck disable=SC2086
  check_ge "${p/ / and }: sites compared" "$(tval "$R" $p sites)" 1000
done
check "HG003 and HG004 (partners): relatedness $(tval "$R" HG003 HG004 relatedness) is unrelated" \
  between "$(tval "$R" HG003 HG004 relatedness)" -1 0.0884
check_eq "HG003 and HG004: verdict" "$(tval "$R" HG003 HG004 verdict)" ok
MD="${FAM}/family_report.md"
PH=$(sed -nE 's/.*WhatsHap phased ([0-9]+) heterozygous sites of HG002 by inheritance\. At ([0-9]+) of them the genotypes also give the origin, and the phase agrees with it at ([0-9]+).*/\1 \2 \3/p' "$MD" 2>/dev/null)
read -r PH_N PH_INF PH_AGREE <<< "${PH:-0 0 0}"
check "WhatsHap wrote the phased VCF" test -s "${FAM}/family.phased.vcf.gz"
check_ge "HG002 heterozygous sites WhatsHap phased by inheritance" "${PH_N:-0}" 300
check "the phase agrees with the genotype origin at 98% or more (${PH_AGREE:-?} of ${PH_INF:-?})" \
  awk -v a="${PH_AGREE:-0}" -v n="${PH_INF:-0}" 'BEGIN { exit !(n >= 300 && a >= 0.98 * n) }'
INH="${FAM}/HG002_inheritance.tsv.gz"
icount() { gzip -dc "$INH" 2>/dev/null | awk -F'\t' "NR > 1 && ($1)" | wc -l | tr -d ' '; }
check_ge "HG002 sites with the father's allele known" "$(icount '$8 != "."')" 500
check_ge "HG002 sites with the mother's allele known" "$(icount '$9 != "."')" 500
check_ge "chrX outside the PARs: alleles from the mother" "$(icount '$1 == "chrX" && $10 == "genotype" && $9 != "."')" 20
check_eq "chrX outside the PARs: none from the father (HG002 is a son)" "$(icount '$1 == "chrX" && $8 != "."')" 0
check "the report states the de novo candidates" has 'De novo candidates \(an allele neither parent has\): [0-9]+' "$(cat "$MD" 2>/dev/null)"
grep -A3 '^De novo' "$MD" 2>/dev/null | head -n 3
DN_CLEAN=$(awk 'END {print NR - 1}' "${FAM}/de_novo.tsv" 2>/dev/null)
echo "family: de novo candidates of the clean trio ${DN_CLEAN}, HG002 phased hets ${PH_N}, agreement ${PH_AGREE}/${PH_INF}" >> "$E2E_NOTES"

# The chromosome map. No grandparent is sequenced, so every segment is
# "from this parent"; each slice is a block of its own (slices sit on
# different chromosomes).
SEG="${FAM}/HG002_segments.tsv"
CSV="${FAM}/HG002_dnapainter.csv"
head -n 4 "$SEG" 2>/dev/null
# seg_parse TSV CSV: segments per side, after checking both files' shape
seg_parse() { "${REPO}/bin/og" dev fixture segments-check "$1" "$2"; }
SEGN=$(seg_parse "$SEG" "$CSV" 2>"${CASE_TMP}/seg.log")
check_eq "HG002's segments table and DNA Painter CSV parse and agree" "$?" 0
cat "${CASE_TMP}/seg.log"
read -r SEG_P SEG_M <<< "${SEGN:-0 0}"
check_ge "HG002 segments from the father" "${SEG_P:-0}" 5
check_ge "HG002 segments from the mother" "${SEG_M:-0}" 5
# shellcheck disable=SC2016  # awk program
check_eq "no segment from the father on chrX (HG002 is a son)" \
  "$(awk_count "$SEG" -F'\t' '$2 == "paternal" && $4 == "chrX"')" 0
sed '1s/^Chr,/Chromosome,/' "$CSV" > "${CASE_TMP}/broken_dnapainter.csv" 2>/dev/null
seg_parse "$SEG" "${CASE_TMP}/broken_dnapainter.csv" > /dev/null 2>&1
check "the parse fails on a copy of the CSV with a broken header" test "$?" -ne 0
check "HG002's map is drawn" has '<svg' "$(head -c 200 "${FAM}/HG002_segments.svg" 2>/dev/null)"
check "the report has the chromosome map section" has 'HG002: from the father \(HG003\): [0-9]+ stretches' "$(cat "$MD" 2>/dev/null)"
echo "family: HG002 segments from the father ${SEG_P}, from the mother ${SEG_M}" >> "$E2E_NOTES"

run_step 38-family.sh trio_swapped "${F}/pedigree_swapped.tsv"
check "step 38, HG002 and HG003 swapped: it stops (exit ${STEP_RC})" test "$STEP_RC" -eq 1
check "and names a pair that disagrees" has 'HG003 and HG004: declared parent-child \(first degree\), but somalier measures (unrelated|third degree)' "$(cat "$STEP_LOG")"
check "and says what it may be" has 'A sample swap' "$(cat "$STEP_LOG")"
check_eq "its relationships.tsv marks the mismatches" "$(grep -c $'\tmismatch\t' "${F}/trio_swapped/relationships.tsv" 2>/dev/null)" 2
check "nothing was phased or reported after the stop" \
  test ! -e "${F}/trio_swapped/family.phased.vcf.gz" -a ! -e "${F}/trio_swapped/family_report.md"

# --- 4. The pipeline ----------------------------------------------------------------------------
# The tools of the trio runs and of the single-sample run of section 5. Not
# clinvar: with it and the partners HG003 and HG004 the trio run would also
# run the couple carrier screen, which case couple-carrier-1 covers.
NF_TOOLS=(--tools roh)
# samplesheet_row SAMPLE [GVCF VCF]: an indexed VCF row with its companion.
samplesheet_row() {
  local g=${2:-${F}/$1/vcf/$1.g.vcf.gz} v=${3:-${F}/$1/vcf/$1.vcf.gz}
  printf '%s,%s,%s,%s,%s,%s\n' "$1" "$v" "${v}.tbi" "$g" "${g}.tbi" "${SEX[$1]}"
}

# nf_family NAME PEDIGREE [HG004_GVCF HG004_VCF]: the trio and its companions.
nf_family() {
  local name=$1 ped=$2 hg004_gvcf=${3:-${F}/HG004/vcf/HG004.g.vcf.gz}
  local hg004_vcf=${4:-${F}/HG004/vcf/HG004.vcf.gz} dir="${CASE_TMP}/$1"
  rm -rf "$dir"
  mkdir -p "$dir"
  {
    echo 'sample,vcf,vcf_index,gvcf,gvcf_index,sex'
    samplesheet_row HG002
    samplesheet_row HG003
    samplesheet_row HG004 "$hg004_gvcf" "$hg004_vcf"
  } > "${dir}/samplesheet.csv"
  OUT="${dir}/out"
  echo "+ nextflow run main.nf (${name}) --pedigree ${ped##*/}"
  ( cd "$dir" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false \
      -work-dir "${F}/nfwork" --input "${dir}/samplesheet.csv" \
      --reference "${F}/reference/${REF_NAME}.fasta" "${NF_TOOLS[@]}" \
      --pedigree "$ped" --somalier_sites "$SITES" --glnexus_preset DeepVariantWGS \
      --outdir "$OUT" --max_cpus 4 --max_memory 14.GB ) > "${dir}/run.log" 2>&1
  RC=$?
  LOG="${dir}/run.log"
  grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "$LOG"
  cp "${dir}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.${name}.nextflow.log" 2>/dev/null
}

nf_family clean "${F}/pedigree.tsv"
check_eq "pipeline, the trio: exit" "$RC" 0
TRIO_OUT=$OUT
NF="${OUT}/family"
check "Nextflow records the WGS preset in the joint VCF" \
  has '^##GLnexusConfigName=DeepVariantWGS$' "$(gzip -dc "${NF}/family.vcf.gz" | sed -n '/^##GLnexusConfigName=/p')"
cmp_items=(relationships.tsv HG002_inheritance.tsv.gz HG002_segments.tsv HG002_dnapainter.csv de_novo.tsv)
for f in "${cmp_items[@]}"; do
  check "parity: ${f} of step 38 and of the pipeline are the same bytes" cmp -s "${FAM}/${f}" "${NF}/${f}"
done
records() { gzip -dc "$1" 2>/dev/null | grep -v '^#' | md5sum | cut -d' ' -f1; }
check_ge "the pipeline's joint VCF has records" "$(gzip -dc "${NF}/family.vcf.gz" 2>/dev/null | grep -vc '^#')" 1500
check_ge "the pipeline's phased VCF has records" "$(gzip -dc "${NF}/family.phased.vcf.gz" 2>/dev/null | grep -vc '^#')" 1500
check_eq "parity: the joint VCF records" "$(records "${NF}/family.vcf.gz")" "$(records "${FAM}/family.vcf.gz")"
check_eq "parity: the phased VCF records" "$(records "${NF}/family.phased.vcf.gz")" "$(records "${FAM}/family.phased.vcf.gz")"
check "parity check sees a difference: a planted one is caught" \
  sh -c "gzip -dc '${FAM}/HG002_inheritance.tsv.gz' | sed '2s/\$/x/' | gzip -n > '${CASE_TMP}/planted.tsv.gz'; ! cmp -s '${CASE_TMP}/planted.tsv.gz' '${NF}/HG002_inheritance.tsv.gz'"
check "the pipeline published somalier's tables under family/somalier" test -s "${NF}/somalier/family.pairs.tsv"

nf_family swapped "${F}/pedigree_swapped.tsv"
check "pipeline, HG002 and HG003 swapped: the run stops (exit ${RC})" test "$RC" -ne 0
# Both read from files, never from the console: Nextflow's console shows only
# the tail of a failed task's stderr, and in one run the task's stdout lines
# overwrote the start of it there, so the ERROR lines were gone. The run's
# .nextflow.log names the failed process in full.
check "FAMILY_CHECK is the task that failed (.nextflow.log)" \
  grep -qE "Error executing process > '([A-Za-z_]+:)*FAMILY:FAMILY_CHECK" "${CASE_TMP}/swapped/.nextflow.log"
# The pair message, read from the failed FAMILY_CHECK task's own .command.err.
FC_ERR=""
for d in "${F}"/nfwork/*/*/; do
  grep -q 'og family check' "${d}.command.sh" 2>/dev/null || continue
  [ "$(cat "${d}.exitcode" 2>/dev/null)" = 0 ] && continue
  FC_ERR="${d}.command.err"
done
check "a failed FAMILY_CHECK task was found" test -n "$FC_ERR"
PAIR_MSG='HG003 and HG004: declared parent-child \(first degree\), but somalier measures (unrelated|third degree)'
check "the failed FAMILY_CHECK task's error names a pair that disagrees (${FC_ERR:-no failed task found})" \
  has "$PAIR_MSG" "$(cat "$FC_ERR" 2>/dev/null)"
check "no report and no phasing after the stop" test ! -e "${OUT}/family/family_report.md" -a ! -e "${OUT}/family/family.phased.vcf.gz"

# A planted de novo: turn a site inherited from HG004 (child 0/1 and other
# parent 0/0, all with GQ at least 30) into a reference block in her gVCF and
# remove the same alternate call from the paired variant-only VCF.
SITE=$(bcf query -s HG002,HG003,HG004 -i 'TYPE="snp"' -f '%CHROM\t%POS[\t%GT\t%GQ]\n' -r chr20 trio/family.vcf.gz 2>/dev/null \
  | awk -F'\t' '$3 == "0/1" && $5 == "0/0" && $7 == "0/1" && $4 >= 30 && $6 >= 30 && $8 >= 30 {print $1 "\t" $2; exit}')
read -r P_CHR P_POS <<< "${SITE:-none 0}"
check "a site HG002 inherited from HG004 to plant at (${P_CHR}:${P_POS})" test "$P_POS" -gt 0
# shellcheck disable=SC2016  # awk program
check_eq "it is not a de novo candidate of the clean run" \
  "$(awk_count "${NF}/de_novo.tsv" -F'\t' -v c="$P_CHR" -v p="$P_POS" '$2 == c && $3 == p')" 0
PLANTED=planted/HG004/vcf
mkdir -p "${F}/${PLANTED}" "${F}/planted/reference"
cp "${F}/reference/${REF_NAME}.fasta.fai" "${F}/planted/reference/"
gzip -dc "${F}/HG004/vcf/HG004.g.vcf.gz" | awk -F'\t' -v OFS='\t' -v c="$P_CHR" -v p="$P_POS" '
  !/^#/ && $1 == c && $2 == p { print $1, $2, ".", $4, "<*>", "0", ".", "END=" p, "GT:GQ:MIN_DP:PL", "0/0:50:30:0,90,990"; n++; next }
  { print }
  END { if (n != 1) exit 1 }' > "${F}/${PLANTED}/HG004.g.vcf"
check "HG004's record at the site became a reference block" test "$?" -eq 0
bcf view -Oz -o "${PLANTED}/HG004.g.vcf.gz" "${PLANTED}/HG004.g.vcf"
bcf index -t "${PLANTED}/HG004.g.vcf.gz"
bcf view -e "CHROM=\"${P_CHR}\" && POS=${P_POS}" -Oz -o "${PLANTED}/HG004.vcf.gz" HG004/vcf/HG004.vcf.gz
bcf index -t "${PLANTED}/HG004.vcf.gz"
GENOME_DIR="${F}/planted" bind_fixture_pair HG004 "This case plants the same change in both members of the synthetic call pair."
nf_family planted "${F}/pedigree.tsv" "${F}/${PLANTED}/HG004.g.vcf.gz" "${F}/${PLANTED}/HG004.vcf.gz"
check_eq "pipeline, the planted trio: exit" "$RC" 0
DN=$(awk -F'\t' -v c="$P_CHR" -v p="$P_POS" '$1 == "HG002" && $2 == c && $3 == p' "${OUT}/family/de_novo.tsv" 2>/dev/null)
echo "${DN:-no row}"
check "the planted site is a de novo candidate of HG002" test -n "$DN"
check_eq "with both parents homozygous reference" "$(cut -f7,8 <<< "$DN" | cut -d: -f1 | tr '\t' ' ')" "0/0 0/0"

# --- 5. A single-sample run is what the trio run publishes for the sample --------------------
# norm DIR: one line per published file (outside pipeline_info), its path and
# the md5 of its text without the lines that hold a date or a command line.
# An index (.tbi, .csi) is listed by name only: it holds byte offsets into the
# compressed file, and those move when the dated header compresses to another
# size, so two runs with the same records give different indexes. The run's
# publication files (logs/run_snapshot.json, logs/run_status.tsv) are listed
# by name only: they hold the run's own id and times.
norm() {
  ( cd "$1" && find . -type f ! -path './pipeline_info/*' | LC_ALL=C sort | while read -r f; do
      case "$f" in
        *.tbi|*.csi) printf '%s index\n' "$f" ;;
        */logs/run_snapshot.json|*/logs/run_status.tsv) printf '%s run\n' "$f" ;;
        *) printf '%s %s\n' "$f" "$(gzip -cdf "$f" | grep -avE 'Date=|^##[A-Za-z_]*[Cc]ommand(line)?=|^# The command line' | md5sum | cut -d' ' -f1)" ;;
      esac
    done )
}
# The same commit both times, so a pull request that changes a single-sample
# output on purpose changes it in both runs alike.
SINGLE="${CASE_TMP}/single"
rm -rf "$SINGLE"
mkdir -p "$SINGLE"
{ echo 'sample,vcf,vcf_index,gvcf,gvcf_index,sex'; samplesheet_row HG002; } > "${SINGLE}/samplesheet.csv"
( cd "$SINGLE" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${F}/nfwork" \
    --input "${SINGLE}/samplesheet.csv" --reference "${F}/reference/${REF_NAME}.fasta" "${NF_TOOLS[@]}" \
    --outdir "${SINGLE}/out" --max_cpus 4 --max_memory 14.GB ) > "${SINGLE}/run.log" 2>&1
check_eq "one sample, no --pedigree: exit" "$?" 0
grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "${SINGLE}/run.log" | tail -n 5
# HG002's folder only: a file at the top of --outdir may sum up every sample.
norm "${SINGLE}/out" | grep '^\./HG002/' > "${SINGLE}/files.txt"
norm "$TRIO_OUT" > "${CASE_TMP}/trio-files.txt"
check_ge "files the single-sample run publishes for HG002" "$(wc -l < "${SINGLE}/files.txt" | tr -d ' ')" 2
# The trio run publishes more (HG003, HG004, family/): compare the files the
# single-sample run publishes, so a missing or changed one fails.
check "the trio run publishes every file the single-sample run does for HG002, with the same content" \
  diff "${SINGLE}/files.txt" <(awk 'NR == FNR {keep[$1]; next} $1 in keep' "${SINGLE}/files.txt" "${CASE_TMP}/trio-files.txt")
check "no family/ folder without --pedigree" test ! -e "${SINGLE}/out/family"
# Not a .gz file: norm() reads through gzip -cdf, which drops trailing
# garbage after a gzip stream, so a line added to one would not show.
F1=$(awk '$2 != "index" && $2 != "run" && $1 !~ /\.gz$/ {print $1; exit}' "${SINGLE}/files.txt")
rm -rf "${CASE_TMP}/single-planted"
cp -r "${SINGLE}/out" "${CASE_TMP}/single-planted"
echo "planted" >> "${CASE_TMP}/single-planted/${F1#./}"
norm "${CASE_TMP}/single-planted" | grep '^\./HG002/' > "${CASE_TMP}/single-planted.txt"
check "the comparison sees a planted difference (a line added to ${F1})" \
  bash -c '! diff -q "$1" <(awk "NR == FNR {keep[\$1]; next} \$1 in keep" "$1" "$2") > /dev/null' \
  _ "${CASE_TMP}/single-planted.txt" "${CASE_TMP}/trio-files.txt"
in_e2e rm -rf /w/genome-family
finish
