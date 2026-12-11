#!/usr/bin/env bash
# The SV steps:
#   TIDDIT (04a): with only a BWA-MEM2 index next to the reference, assembly
#     is skipped and the log says so (TIDDIT's assembly calls classic bwa);
#     with the classic index it runs with assembly. When TIDDIT exits 0
#     without a VCF, as it does when one of its own checks fails, the step
#     fails and prints the end of TIDDIT's log.
#   GRIDSS (04b): runs with --workingdir sv_gridss/work, removed once the VCF
#     is written; it is skipped, with the reason, when Docker has less memory
#     than GRIDSS_MIN_MEM_GB (default 32; the fake Docker reports 16 GiB).
#     After the raw VCF it writes sv_gridss/<sample>_gridss.high.vcf.gz with
#     bcftools and GRIDSS's high-confidence rule (QUAL>=1000 && INFO/AS>0 &&
#     INFO/RAS>0), and its index, and says its calls are left out of the SV
#     consensus (step 22 does not convert them). A second run finds the raw
#     VCF, skips GRIDSS and writes the high-confidence file again from it.
#   Delly (19): gets -x with the exclude map setup.sh installs; without it,
#     runs as before and warns.
#   Sniffles2 (04c): stops with exit 1, before Sniffles2, when the first
#     primary reads of the BAM average under 1,000 bp (Sniffles2 finds no SV
#     in short reads and exits 0 with an empty VCF), or when it has none;
#     gets --tandem-repeats with the tandem-repeat map setup.sh installs;
#     without it, runs as before and says so.
#   duphold (15): writes duphold/<sample>_sv_filtered.vcf.gz with the filter
#     expression of the Nextflow DUPHOLD_FILTER, and its index.
#   AnnotSV (05): builds its input from that file, the input of the Nextflow
#     ANNOTSV, and annotates it; without it, or when Manta's calls are newer,
#     from Manta's calls with a note.
#     It passes the MANE Select list as -txFile, and stops before AnnotSV
#     when that list or gnomAD-SV's stamp is missing.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
use_output_hook
cat > "${CASE_WORK}/sv-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
case "$args" in
  *"samtools view -F 0x900 "*)
    # Step 04c's read-length check: reads read, and their mean length.
    printf '%s\n' "${FAKE_READS:-10000 15000}" ;;
  *" sniffles "*)
    v=$(sed -n 's/.* -v \([^ ]*\) .*/\1/p' <<<"$args")
    h=$(host_path "$v")
    mkdir -p "$(dirname "$h")"
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c > "$h"
    : > "${h}.tbi" ;;
  *" tiddit "*)
    if [ "${FAKE_TIDDIT_NO_VCF:-}" = 1 ]; then
      echo "fake TIDDIT: the BAM index does not match the BAM; stopping"
      exit 0
    fi
    o=$(sed -n 's/.* -o \([^ ]*\) .*/\1/p' <<<"$args")
    h=$(host_path "$o")
    if ! mkdir "${h}_tiddit" 2>/dev/null; then
      echo "fake TIDDIT: output folder exists"
      exit 0
    fi
    printf '##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' > "${h}.vcf" ;;
  *" gridss "*|*"gridss.sh "*|*"/gridss "*)
    w=$(sed -n 's/.* --workingdir \([^ ]*\) .*/\1/p' <<<"$args")
    if [ -n "$w" ]; then mkdir -p "$(host_path "$w")"; : > "$(host_path "$w")/intermediate.bam"; fi ;;
  *" bcftools query -l "*"_sv.bcf "*)
    printf '%s\n' sample1 ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t1\n' ;;
  *" bcftools view -e "*)
    # The expression and the files of a filter call, one per line
    printf '%s\n' "${5}" "${*: -1}" > "${CASE_WORK}/bcftools-filter" ;;
  *" bcftools view -i "*)
    # The expression and the input of an include call, one per line
    printf '%s\n' "${5}" "${*: -1}" > "${CASE_WORK}/bcftools-include" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/sv-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/sv-hook"

# --- TIDDIT ---------------------------------------------------------------------------
: > "${REF}.bwt.2bit.64"
TIDDIT_MEM=32 run_expect 2 tiddit-preflight "${SCRIPTS}/04a-tiddit.sh" sample1
output_has tiddit-preflight 'TIDDIT.*32 GiB.*reports 17\.18 GB.*TIDDIT_MEM'
: > "$FAKE_DOCKER_LOG"
run_expect 0 tiddit-mem2 "${SCRIPTS}/04a-tiddit.sh" sample1
output_has tiddit-mem2 'assembly skipped'
docker_log_has '^run image=[^ ]*tiddit.* --skip_assembly ' "TIDDIT ran without --skip_assembly although only a BWA-MEM2 index exists"
tiddit_bad=0
if ! grep -qE '^run image=[^ ]*tiddit.* --memory 16g .* tiddit --sv ' "$FAKE_DOCKER_LOG"; then
  echo "FAIL: TIDDIT's default container did not get 16 GB"
  tiddit_bad=1
fi
for ext in amb ann bwt pac sa; do : > "${REF}.${ext}"; done
OUT="${GENOME_DIR}/sample1/sv_tiddit"
: > "${OUT}/keep.txt"
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=34359738368 TIDDIT_MEM=20 run_rc tiddit-bwa "${SCRIPTS}/04a-tiddit.sh" sample1
if [ "$RC" -ne 0 ]; then
  echo "FAIL: TIDDIT could not rerun with its previous work directory present"
  tiddit_bad=1
fi
if ! grep -qE '^run image=[^ ]*tiddit.* --memory 20g .* tiddit --sv ' "$FAKE_DOCKER_LOG"; then
  echo "FAIL: TIDDIT_MEM=20 did not reach the TIDDIT container"
  tiddit_bad=1
fi
[ "$tiddit_bad" -eq 0 ] || fail "TIDDIT rerun or memory limit"
if [ ! -f "${OUT}/keep.txt" ] || [ ! -f "${OUT}/sample1_sv.vcf.gz.tbi" ]; then
  fail "TIDDIT lost a sibling file or did not index the rerun"
fi
output_has tiddit-bwa 'local assembly enabled'
if grep -q -- '--skip_assembly' "$FAKE_DOCKER_LOG"; then fail "TIDDIT skipped assembly although the classic BWA index exists"; fi
FAKE_TIDDIT_NO_VCF=1 run_rc tiddit-no-vcf "${SCRIPTS}/04a-tiddit.sh" sample1
[ "$RC" -ne 0 ] || fail "step 04a exited 0 although TIDDIT wrote no VCF"
output_has tiddit-no-vcf 'the BAM index does not match'
output_lacks tiddit-no-vcf 'sv_tiddit/\.tiddit\.[[:alnum:]]+'
output_has tiddit-no-vcf 'By default, TIDDIT removes the workspace'
output_has tiddit-no-vcf 'TIDDIT_KEEP_WORK=true to keep it and its full log'

# --- GRIDSS ---------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 gridss-low-mem "${SCRIPTS}/04b-gridss.sh" sample1
output_has gridss-low-mem 'SKIPPED: Docker has [0-9]+ GB of memory; GRIDSS needs 32 GB'
if awk '/^run / && /gridss/ { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; then
  fail "GRIDSS was started although Docker has less memory than it needs"
fi
GRIDSS_MIN_MEM_GB=8 run_expect 0 gridss "${SCRIPTS}/04b-gridss.sh" sample1
docker_log_has '^run image=[^ ]*gridss.* --workingdir /genome/sample1/sv_gridss/work ' "GRIDSS ran without --workingdir sv_gridss/work"
docker_log_has "^run image=[^ ]*gridss.* -t ${THREADS:-8} " "GRIDSS did not get THREADS"
[ ! -e "${GENOME_DIR}/sample1/sv_gridss/work" ] || fail "step 04b kept sv_gridss/work after GRIDSS wrote its VCF"
# Step 22 leaves GRIDSS out, and the step says so instead of sending you there.
output_has gridss 'left out of the SV consensus'
output_lacks gridss 'converts and integrates'
# GRIDSS's own high-confidence rule, applied with the pinned bcftools to the raw
# VCF, which stays beside the filtered one.
G=/genome/sample1/sv_gridss
[ "$(sed -n 1p "${CASE_WORK}/bcftools-include" 2>/dev/null)" = 'QUAL>=1000 && INFO/AS>0 && INFO/RAS>0' ] \
  || fail "step 04b did not filter with GRIDSS's high-confidence rule: $(sed -n 1p "${CASE_WORK}/bcftools-include" 2>/dev/null)"
[ "$(sed -n 2p "${CASE_WORK}/bcftools-include" 2>/dev/null)" = "${G}/sample1_gridss.vcf.gz" ] \
  || fail "step 04b did not filter GRIDSS's raw VCF"
docker_log_has "^run image=[^ ]*bcftools[^ ]* :: .* bcftools view -i .* -o ${G//./\\.}/sample1_gridss\\.high\\.vcf\\.gz " \
  "step 04b did not write sv_gridss/sample1_gridss.high.vcf.gz with BCFTOOLS_IMAGE"
docker_log_has "^run image=[^ ]*bcftools.* bcftools index -f -t ${G//./\\.}/sample1_gridss\\.high\\.vcf\\.gz" \
  "step 04b did not index the high-confidence VCF"
H="${GENOME_DIR}/sample1/sv_gridss/sample1_gridss"
[ -f "${H}.vcf.gz" ] && [ -f "${H}.high.vcf.gz" ] && [ -f "${H}.high.vcf.gz.tbi" ] \
  || fail "step 04b did not leave the raw VCF, the high-confidence VCF and its index"
output_has gridss 'High confidence: .*sample1_gridss\.high\.vcf\.gz'
# A second run finds the raw VCF: it skips GRIDSS and writes the high-confidence
# file again from that VCF. The raw VCF is a finished one, ending with the BGZF
# end-of-file block as htslib writes it, so the step takes it as done.
{ printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
  printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "${H}.vcf.gz"
: > "$FAKE_DOCKER_LOG"
rm -f "${H}.high.vcf.gz" "${H}.high.vcf.gz.tbi"
GRIDSS_MIN_MEM_GB=8 run_expect 0 gridss-skip "${SCRIPTS}/04b-gridss.sh" sample1
output_has gridss-skip 'skipping GRIDSS'
if awk '/^run image=[^ ]*gridss/ { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; then
  fail "step 04b ran GRIDSS again although its VCF exists"
fi
[ -f "${H}.high.vcf.gz" ] && [ -f "${H}.high.vcf.gz.tbi" ] \
  || fail "step 04b did not write the high-confidence VCF and its index from the existing raw VCF"
output_has gridss-skip 'High confidence: .*sample1_gridss\.high\.vcf\.gz'

# --- Delly ----------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 delly-no-map "${SCRIPTS}/19-delly.sh" sample1
output_has delly-no-map "WARNING: Delly's exclude map is not installed"
if awk '/^run / && /delly sr/ && / -x / { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; then
  fail "Delly got -x although no exclude map is installed"
fi
printf 'chr1\t0\t10000\ttelomere\n' > "${GENOME_DIR}/reference/delly_human.hg38.excl.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 delly "${SCRIPTS}/19-delly.sh" sample1
docker_log_has '^run image=[^ ]*delly.* delly sr .*-x /genome/reference/delly_human\.hg38\.excl\.tsv ' "Delly ran without its exclude map"

# --- Sniffles2 ------------------------------------------------------------------------
mkdir -p "${GENOME_DIR}/sample1/aligned_longread"
cp "${GENOME_DIR}/sample1/aligned/"* "${GENOME_DIR}/sample1/aligned_longread/"
sniffles_ran() { awk '/^run image=[^ ]*sniffles/ && / sniffles / { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; }
# A short-read BAM: the step stops before Sniffles2 and names the fix.
: > "$FAKE_DOCKER_LOG"
FAKE_READS='10000 151' run_rc sniffles-short "${SCRIPTS}/04c-sniffles2.sh" sample1
expect_rc sniffles-short 1
output_has sniffles-short 'average 151 bp'
output_has sniffles-short 'Point ALIGN_DIR at the long-read BAM'
docker_log_has '^run image=[^ ]*samtools[^ ]* .*samtools.*view.*-F.*0x900' "step 04c did not read the read lengths with samtools"
if sniffles_ran; then fail "step 04c ran Sniffles2 on a short-read BAM"; fi
# No primary read with a sequence: an empty BAM, or one samtools cannot read.
: > "$FAKE_DOCKER_LOG"
FAKE_READS='0 0' run_rc sniffles-no-reads "${SCRIPTS}/04c-sniffles2.sh" sample1
expect_rc sniffles-no-reads 1
output_has sniffles-no-reads 'no primary read'
if sniffles_ran; then fail "step 04c ran Sniffles2 on a BAM with no read"; fi
# Long reads without the tandem-repeat map: Sniffles2 runs without it, with a note.
: > "$FAKE_DOCKER_LOG"
run_expect 0 sniffles-no-tr "${SCRIPTS}/04c-sniffles2.sh" sample1
sniffles_ran || fail "step 04c did not run Sniffles2 on a long-read BAM"
output_has sniffles-no-tr 'NOTE: no tandem-repeat map'
if grep -q -- '--tandem-repeats' "$FAKE_DOCKER_LOG"; then fail "Sniffles2 got --tandem-repeats although no map is installed"; fi
# With the map setup.sh installs (the name of TANDEM_REPEATS_URL, unpacked).
printf 'chr1\t10000\t11014\n' > "${GENOME_DIR}/reference/GRCh38_AllTandemRepeats.bed"
: > "$FAKE_DOCKER_LOG"
run_expect 0 sniffles-tr "${SCRIPTS}/04c-sniffles2.sh" sample1
docker_log_has '^run image=[^ ]*sniffles[^ ]* .* sniffles .*--tandem-repeats /genome/reference/GRCh38_AllTandemRepeats\.bed( |$)' \
  "Sniffles2 ran without the tandem-repeat map setup.sh installs"
output_lacks sniffles-tr 'NOTE: no tandem-repeat map'

# --- duphold --------------------------------------------------------------------------
mkdir -p "${GENOME_DIR}/sample1/manta/results/variants"
printf 'placeholder\n' > "${GENOME_DIR}/sample1/manta/results/variants/diploidSV.vcf.gz"
run_expect 0 duphold "${SCRIPTS}/15-duphold.sh" sample1
D="${GENOME_DIR}/sample1/duphold"
[ -f "${D}/sample1_sv_filtered.vcf.gz" ] && [ -f "${D}/sample1_sv_filtered.vcf.gz.tbi" ] \
  || fail "step 15 did not write duphold/sample1_sv_filtered.vcf.gz with its index"
# The same expression as DUPHOLD_FILTER, on the annotated VCF
WANT=$(awk -F"'" '/^ *-e .*SVTYPE/ {print $2; exit}' "${REPO_ROOT}/modules/local/duphold/main.nf")
[ -n "$WANT" ] || fail "no filter expression found in modules/local/duphold/main.nf"
[ "$(sed -n 1p "${CASE_WORK}/bcftools-filter" 2>/dev/null)" = "$WANT" ] \
  || fail "step 15 did not filter with DUPHOLD_FILTER's expression (${WANT}): $(sed -n 1p "${CASE_WORK}/bcftools-filter" 2>/dev/null)"
[ "$(sed -n 2p "${CASE_WORK}/bcftools-filter" 2>/dev/null)" = /genome/sample1/duphold/sample1_sv_duphold.vcf ] \
  || fail "step 15 did not filter duphold's annotated VCF"
output_has duphold 'Filtered: .*sample1_sv_filtered\.vcf\.gz'

# --- AnnotSV --------------------------------------------------------------------------
ANN="${GENOME_DIR}/annotsv_annotations"
mkdir -p "${ANN}/Annotations_Human/Genes/GRCh38"
# Without the two files setup.sh adds to the bundle, step 05 stops before AnnotSV.
: > "$FAKE_DOCKER_LOG"
run_expect 1 annotsv-no-mane "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-no-mane 'mane_select_refseq\.txt not found'
output_has annotsv-no-mane 'setup\.sh --annotsv-data'
if grep -q annotsv "$FAKE_DOCKER_LOG"; then fail "step 05 ran AnnotSV without the MANE Select list"; fi
printf 'NM_000001.1\n' > "${ANN}/mane_select_refseq.txt"
run_expect 1 annotsv-no-gnomad "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-no-gnomad 'gnomad-sv\.installed not found'
mkdir -p "${ANN}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38"
printf 'gnomAD-SV fixture\n' > "${ANN}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed"
: > "$FAKE_DOCKER_LOG"
run_expect 0 annotsv "${SCRIPTS}/05-annotsv.sh" sample1
docker_log_has '^run image=[^ ]*annotsv.*/og sv svlen-fix .* /genome/sample1/duphold/sample1_sv_filtered\.vcf\.gz ' \
  "step 05 did not build AnnotSV's input from step 15's filtered calls"
docker_log_has '^run image=[^ ]*annotsv.* -SVinputFile /genome/sample1/annotsv/sample1_annotsv_input\.vcf ' \
  "step 05 did not annotate the input it built"
docker_log_has '^run image=[^ ]*annotsv.* -txFile /genome/annotsv_annotations/mane_select_refseq\.txt' \
  "step 05 did not pass the MANE Select list as -txFile"
output_lacks annotsv 'NOTE:'
# Manta's calls newer than the filtered ones: Manta's, with a note.
touch -t 209901010000 "${GENOME_DIR}/sample1/manta/results/variants/diploidSV.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 0 annotsv-stale "${SCRIPTS}/05-annotsv.sh" sample1
docker_log_has '^run image=[^ ]*annotsv.*/og sv svlen-fix .* /genome/sample1/manta/results/variants/diploidSV\.vcf\.gz ' \
  "step 05 annotated filtered calls older than Manta's"
output_has annotsv-stale 'NOTE: .*older than Manta'
# No filtered calls at all: Manta's, with a note.
rm -f "${D}/sample1_sv_filtered.vcf.gz" "${D}/sample1_sv_filtered.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 annotsv-no-duphold "${SCRIPTS}/05-annotsv.sh" sample1
docker_log_has '^run image=[^ ]*annotsv.*/og sv svlen-fix .* /genome/sample1/manta/results/variants/diploidSV\.vcf\.gz ' \
  "step 05 did not fall back to Manta's calls without step 15"
output_has annotsv-no-duphold 'NOTE: no duphold-filtered calls'
# SV_VCF still wins.
mkdir -p "${GENOME_DIR}/sample1/sniffles"
printf 'placeholder\n' > "${GENOME_DIR}/sample1/sniffles/sv.vcf.gz"
: > "$FAKE_DOCKER_LOG"
SV_VCF="${GENOME_DIR}/sample1/sniffles/sv.vcf.gz" run_expect 0 annotsv-sv-vcf "${SCRIPTS}/05-annotsv.sh" sample1
docker_log_has '^run image=[^ ]*annotsv.*/og sv svlen-fix .* /genome/sample1/sniffles/sv\.vcf\.gz ' "SV_VCF did not pick step 05's input"
