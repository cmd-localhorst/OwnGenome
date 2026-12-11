#!/usr/bin/env bash
# Steps 03a (GATK HaplotypeCaller) and 03b (FreeBayes) on chr20 and chr22 of
# the fixture, scattered (one container per chromosome) and in one process
# (SCATTER=false): both runs must give the same records. A copy of the sample
# (the BAM hard-linked) keeps case 22's vcf_gatk/ as it is.
# All four alternative callers then check male ploidy on chrX and chrY.
# The hap.py control checks the same query through two caller paths.
. "$(dirname "$0")/lib.sh"

if ! memory_bytes=$(docker info --format '{{.MemTotal}}') ||
   ! [[ "$memory_bytes" =~ ^[1-9][0-9]*$ ]]; then
  fail "Docker did not report its memory in bytes"
  finish
fi
# Two 8 GiB workers fit only when Docker reports at least 16 GiB.
workers=2
if (( memory_bytes < 16 * 1024 * 1024 * 1024 )); then workers=1; fi

T="${SAMPLE}sc"
mkdir -p "${GENOME_DIR}/${T}/aligned"
ln -f "${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam" "${GENOME_DIR}/${T}/aligned/${T}_sorted.bam"
ln -f "${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam.bai" "${GENOME_DIR}/${T}/aligned/${T}_sorted.bam.bai"
records() { bcf query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n' "$1" 2>/dev/null; }

for step in 03a-gatk-haplotypecaller.sh:vcf_gatk 03b-freebayes.sh:vcf_freebayes; do
  s=${step%%:*} dir=${step#*:}
  VCF="${T}/${dir}/${T}.vcf.gz"
  INTERVALS="chr20 chr22" SCATTER_JOBS=2 run_step "$s" "$T"
  check_step_exit "$s (scattered)"
  check "${s}: two units, ${workers} at a time" has "2 unit\\(s\\), ${workers} at a time" "$(cat "$STEP_LOG")"
  records "$VCF" > "${CASE_TMP}/${dir}-scattered.tsv"
  INTERVALS="chr20 chr22" SCATTER=false run_step "$s" "$T"
  check_step_exit "$s (one process)"
  check "${s}: one unit" has '1 unit\(s\), 1 at a time' "$(cat "$STEP_LOG")"
  records "$VCF" > "${CASE_TMP}/${dir}-single.tsv"
  N=$(grep -c . "${CASE_TMP}/${dir}-single.tsv" || true)
  check_ge "${s}: records on chr20 and chr22" "$N" 200
  check_ge "${s}: of them on chr22" "$(grep -c '^chr22' "${CASE_TMP}/${dir}-single.tsv" || true)" 50
  check "${s}: the scattered run has the same records" cmp -s "${CASE_TMP}/${dir}-scattered.tsv" "${CASE_TMP}/${dir}-single.tsv"
  diff "${CASE_TMP}/${dir}-scattered.tsv" "${CASE_TMP}/${dir}-single.tsv" | head -n 10
done

# Require called genotypes and the expected ploidy in each non-PAR window.
# PAR1 is a diploid control. Strelka2 can emit haploid genotypes there
# on the allele opposite a spanning deletion.
X=chrX:73700000-74000000
Y=chrY:2800000-3000000
PAR=chrX:1000000-1200000
AUTO=chr20:10000000-10500000
# shellcheck disable=SC2329  # called by check
called_ploidy() {
  bcf query -r "$2" -f '[%GT\n]' "$1" | awk -v ploidy="$3" -v match_mode="${4:-all}" '
    /^[.\/|]+$/ { next }
    {
      n = split($0, allele, /[\/|]/)
      if (n == ploidy && $0 ~ /^[0-9]+([\/|][0-9]+)*$/) { called++; next }
      if (match_mode == "all") {
        print "Expected a fully called genotype of ploidy " ploidy ", got " $0 > "/dev/stderr"
        exit 1
      }
    }
    END { if (!called) exit 1 }'
}

# Configure the real Strelka2 caller for the fixture's three covered windows.
# Step 03c still builds and passes the ploidy VCF and runs the workflow.
strelka_input() {
  local region bounds
  for region in "$PAR" "$X" "$Y"; do
    bounds=${region#*:}
    printf '%s\t%d\t%d\n' "${region%%:*}" "$((${bounds%-*} - 1))" "${bounds#*-}"
  done | in_genome "$BCFTOOLS_IMAGE" bgzip -c > "${GENOME_DIR}/$STRELKA_REGIONS" || return 1
  in_genome "$BCFTOOLS_IMAGE" tabix -f -p bed "$STRELKA_REGIONS"
}
STRELKA_REGIONS="${T}/strelka-regions.bed.gz"
STRELKA_CASE_DOCKER=$(command -v docker)
STRELKA_CASE_PATH=$PATH
mkdir -p "${CASE_TMP}/strelka-bin"
cat > "${CASE_TMP}/strelka-bin/docker" <<'DOCKER'
#!/usr/bin/env bash
for arg; do
  if [ "$arg" = configureStrelkaGermlineWorkflow.py ]; then
    set -- "$@" --exome --callRegions "$STRELKA_CASE_REGIONS"
    break
  fi
done
PATH="$STRELKA_CASE_PATH" exec "$STRELKA_CASE_DOCKER" "$@"
DOCKER
chmod +x "${CASE_TMP}/strelka-bin/docker"

for step in 03a-gatk-haplotypecaller.sh:vcf_gatk 03b-freebayes.sh:vcf_freebayes \
            03c-strelka2-germline.sh:vcf_strelka2 03d-octopus.sh:vcf_octopus; do
  s=${step%%:*} dir=${step#*:}
  if [ "$dir" = vcf_strelka2 ]; then
    if ! strelka_input; then
      fail "could not prepare the Strelka2 regions BED"
      continue
    fi
    PATH="${CASE_TMP}/strelka-bin:$PATH" STRELKA_CASE_DOCKER="$STRELKA_CASE_DOCKER" \
      STRELKA_CASE_PATH="$STRELKA_CASE_PATH" \
      STRELKA_CASE_REGIONS="/genome/$STRELKA_REGIONS" run_step "$s" "$T" male
  else
    INTERVALS="$X $Y $PAR $AUTO" run_step "$s" "$T" male
  fi
  check_step_exit "$s (male)"
  VCF="${T}/${dir}/${T}.vcf.gz"
  if [ "$dir" = vcf_strelka2 ]; then VCF="${T}/${dir}/results/variants/variants.vcf.gz"; fi
  check "${s}: haploid GTs in non-PAR chrX" called_ploidy "$VCF" "$X" 1
  check "${s}: haploid GTs in non-PAR chrY" called_ploidy "$VCF" "$Y" 1
  check "${s}: a fully called diploid GT in chrX PAR1" called_ploidy "$VCF" "$PAR" 2 any
done

# A small synthetic reference keeps the RTG template independent of caller
# output. The query has a passing truth match, a filtered truth match, and
# a filtered false positive. Both caller paths get the same indexed query.
B="${T}bench"
mkdir -p "${GENOME_DIR}/${B}/"{vcf_gatk,vcf_octopus}
TRUTH="${B}/truth.vcf.gz"
QUERY="${B}/vcf_octopus/${B}.vcf.gz"
GATK_QUERY="${GENOME_DIR}/${B}/vcf_gatk/${B}.vcf.gz"
REGIONS="${GENOME_DIR}/${B}/regions.bed"
BENCH_REF="$B/chr20.fa"
awk 'BEGIN {
  print ">chr20"
  state = 7
  for (i = 1; i <= 1000; i++) {
    state = (16807 * state) % 2147483647
    printf "%s", substr("ACGT", 1 + state % 4, 1)
  }
  print ""
}' > "${GENOME_DIR}/$BENCH_REF"
printf 'chr20\t0\t1000\n' > "$REGIONS"
awk -v OFS='\t' '
  BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr20,length=1000>"
    print "##FILTER=<ID=E2EFiltered,Description=\"Rejected control\">"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "fixture"
  }
  NR == 2 {
    for (pos = 100; pos <= 500; pos += 200) {
      ref = substr($0, pos, 1)
      alt = ref == "A" ? "C" : "A"
      print "chr20", pos, ".", ref, alt, 60, (pos == 100 ? "PASS" : "E2EFiltered"), ".", "GT", "0/1"
    }
  }' "${GENOME_DIR}/$BENCH_REF" > "${GENOME_DIR}/$B/query.vcf"
awk -v OFS='\t' '/^#/ {print; next} $2 != 500 {$7 = "PASS"; print}' \
  "${GENOME_DIR}/$B/query.vcf" > "${GENOME_DIR}/$B/truth.vcf"
if ! sam faidx "$BENCH_REF" \
  || ! bcf view -Oz -o "$TRUTH" --write-index=tbi "$B/truth.vcf" \
  || ! bcf view -Oz -o "$QUERY" --write-index=tbi "$B/query.vcf" \
  || ! cp -f "${GENOME_DIR}/$QUERY" "$GATK_QUERY" \
  || ! cp -f "${GENOME_DIR}/$QUERY.tbi" "$GATK_QUERY.tbi"; then
  fail "could not prepare the hap.py controls"
  finish
fi
REF_FASTA="${GENOME_DIR}/$BENCH_REF" run_step benchmark-variants.sh "$B" --truth "${GENOME_DIR}/$TRUTH" --regions "$REGIONS"
check_step_exit "benchmark-variants.sh (GATK and Octopus)"

BENCH="${GENOME_DIR}/$B/benchmark"
for caller in GATK Octopus; do
  check_eq "$caller PASS SNP TP, FP, FN and recall" \
    "$(awk -F'\t' -v c="$caller" '$1 == c { print $2 "," $3 "," $4 "," ($6 + 0) }' "$BENCH/comparison.tsv")" \
    "1,0,1,0.5"
  check_eq "$caller ALL SNP TP, FP and FN" \
    "$(awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
      $1 == "SNP" && $2 == "ALL" { print $(col["TRUTH.TP"]) "," $(col["QUERY.FP"]) "," $(col["TRUTH.FN"]) }' \
      "$BENCH/happy_${caller}.summary.csv")" "2,1,0"
done

finish
