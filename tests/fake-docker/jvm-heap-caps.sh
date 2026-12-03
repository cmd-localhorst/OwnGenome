#!/usr/bin/env bash
# Every Bash step that starts a JVM gives it an explicit heap no larger than
# scripts/lib/jvm-heap.sh allows for its container (75% of --memory, less
# 256 MiB). The fake docker refuses a JVM launch with no heap or a larger one
# in every case (JVM_HEAP); this case reaches the steps no other case reaches
# and checks the exact heap of each:
#   chip-to-vcf.sh  Picard LiftoverVcf, a measured 4 GiB in --memory 8g, its
#                   sort buffer spilled to a private temp folder
#   04b-gridss.sh   GRIDSS in --memory 32g: --jvmheap and JAVA_TOOL_OPTIONS
#                   both 24320m
#   51-mocha.sh     Beagle in --memory 16g: -Xmx12032m
#   12-mito-haplogroup.sh  HaploGrep 3 (its wrapper hard-codes -Xmx10G, so
#                   _JAVA_OPTIONS) and haplocheck (JAVA_TOOL_OPTIONS) in
#                   --memory 2g: 1280m
#   07-pharmacogenomics.sh  PharmCAT in --memory 4g: java -Xmx2816m
#   48-exomiser.sh  Exomiser's JAVA_OPTS in EXOMISER_MEM: 12032m at 16 GB,
#                   2816m at 4 GB
#   26b-ancestry-fine.sh  Beagle in --memory 8g: -Xmx5888m
#   38-family.sh    (FAMILY_IBD_ONLY=true) Beagle and hap-ibd in --memory 8g:
#                   -Xmx5888m
#   20-mtoolbox.sh  with no sequence dictionary: GATK CreateSequenceDictionary
#                   in --memory 4g: JAVA_TOOL_OPTIONS=-Xmx2816m
# The other GATK calls of steps 03a, 20, 29 and 49 and setup.sh's
# CreateSequenceDictionary are reached by other cases, where the fake docker
# checks their heap.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/lib/jvm-heap.sh
. "${REPO_ROOT}/scripts/lib/jvm-heap.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
for ext in amb ann bwt pac sa; do
  : > "${G}/reference/GRCh38_no_alt_analysis_set.fasta.${ext}"
done
printf 'chr1\t0\t1000\n' > "${G}/reference/ENCFF356LFX.bed"

# The rule's heap for each container size this case meets.
[ "$(jvm_xmx 2g) $(jvm_xmx 4g) $(jvm_xmx 8g) $(jvm_xmx 16g) $(jvm_xmx 32g)" = "-Xmx1280m -Xmx2816m -Xmx5888m -Xmx12032m -Xmx24320m" ] \
  || fail "scripts/lib/jvm-heap.sh changed: update this case's heaps"

# run_line PATTERN: the docker log's `run` line whose image matches PATTERN.
run_line() { grep -E "^run image=[^ ]*$1[^ ]* :: " "$FAKE_DOCKER_LOG" | tail -n 1; }
# has_heap NAME PATTERN WANT: NAME's run line holds WANT (a literal) as one word.
has_heap() {
  local line
  line=$(run_line "$2")
  [ -n "$line" ] || fail "$1: no docker run of an image matching '$2'"
  grep -qF -- "$3" <<<"$line" \
    || fail "$1 did not run with ${3}: ${line}"
}

# --- 1. chip-to-vcf.sh: Picard LiftoverVcf inside --memory 8g ----------------
mkdir -p "${G}/reference_hg19" "${G}/liftover" "${G}/chip1/raw"
printf 'placeholder\n' > "${G}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${G}/reference_hg19/human_g1k_v37.fasta.fai"
mkdir -p "${G}/chip1/raw/liftover_tmp"
: > "${G}/chip1/raw/liftover_tmp/keep"
printf 'chain\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"
printf 'rs1\t1\t100\tAG\n' > "${G}/chip1/raw/chip1_raw.txt"

cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "$*" in
  *"bcftools convert --tsv2vcf"*)
    printf 'Het RA:\t10\nHet AA:\t0\n' >&2
    exit 0 ;;
  *LiftoverVcf*)
    printf '%s\n' "$@" > "${CASE_WORK}/chip-liftover-args"
    for arg in "$@"; do
      case "$arg" in
        TMP_DIR=*) test -d "$(host_path "${arg#TMP_DIR=}")" || exit 2 ;;
      esac
    done
    exit 1 ;;
  *" gridss "*)
    printf '%s\n' "$@" > "${CASE_WORK}/gridss-args"
    exit 1 ;;
  *"family.vcf.gz"*"chroms.txt"*)
    # 38-family.sh: the autosomes with enough panel SNVs, in its ibd folder ($3).
    while [ "$1" != _ ]; do shift; done
    h=$(host_path "$4")
    mkdir -p "$h"
    printf 'chr20\n' > "${h}/chroms.txt"
    exit 0 ;;
  *"chroms.txt"*)
    while [ "$1" != _ ]; do shift; done
    h=$(host_path "$3")
    mkdir -p "$h"
    printf 'chr20\n' > "${h}/chroms.txt"
    exit 0 ;;
  *"og ancestry-fine chroms"*)
    echo chr20
    exit 0 ;;
  *"beagle "*)
    printf '%s\n' "$@" > "${CASE_WORK}/beagle-args"
    exit 1 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

: > "$FAKE_DOCKER_LOG"
run_expect 1 chip-liftover "${SCRIPTS}/chip-to-vcf.sh" chip1
[ -s "${CASE_WORK}/chip-liftover-args" ] || fail "chip-to-vcf.sh did not invoke Picard LiftoverVcf"
docker_log_has 'run image=[^ ]*picard[^ ]* :: .* --cpus 2 --memory 8g .* LiftoverVcf ' \
  "chip-to-vcf.sh did not run Picard LiftoverVcf with --cpus 2 --memory 8g"
grep -qxF -- '-Xmx4g' "${CASE_WORK}/chip-liftover-args" \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not pass -Xmx4g (got: $(tr '\n' ' ' < "${CASE_WORK}/chip-liftover-args"))"
grep -qxF -- '-XX:+ExitOnOutOfMemoryError' "${CASE_WORK}/chip-liftover-args" \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not pass -XX:+ExitOnOutOfMemoryError"
grep -qxF -- 'MAX_RECORDS_IN_RAM=50000' "${CASE_WORK}/chip-liftover-args" \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not pass MAX_RECORDS_IN_RAM=50000"
[ -f "${G}/chip1/raw/liftover_tmp/keep" ] \
  || fail "chip-to-vcf.sh deleted an existing raw folder"
tmp=$(sed -n 's|^TMP_DIR=/genome/chip1/raw/||p' "${CASE_WORK}/chip-liftover-args")
[[ $tmp =~ ^\.liftover\.[[:alnum:]]{6}$ ]] \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not use a private temp folder"
[ ! -e "${G}/chip1/raw/$tmp" ] \
  || fail "chip-to-vcf.sh left its temp folder after Picard failed"

# --- 2. 04b-gridss.sh: --jvmheap and JAVA_TOOL_OPTIONS 24320m in 32g ---------
: > "$FAKE_DOCKER_LOG"
GRIDSS_MIN_MEM_GB=8 run_expect 1 gridss "${SCRIPTS}/04b-gridss.sh" sample1
[ -s "${CASE_WORK}/gridss-args" ] || fail "04b-gridss.sh did not invoke gridss"
docker_log_has 'run image=[^ ]*gridss[^ ]* :: .* --memory 32g -e JAVA_TOOL_OPTIONS=-Xmx24320m\\ -XX:\+ExitOnOutOfMemoryError ' \
  "04b-gridss.sh did not run GRIDSS with --memory 32g and JAVA_TOOL_OPTIONS=-Xmx24320m -XX:+ExitOnOutOfMemoryError"
awk 'prev == "--jvmheap" && $0 == "24320m" { ok = 1 } { prev = $0 } END { exit !ok }' "${CASE_WORK}/gridss-args" \
  || fail "04b-gridss.sh did not pass --jvmheap 24320m (got: $(tr '\n' ' ' < "${CASE_WORK}/gridss-args"))"

# --- 3. 51-mocha.sh: Beagle -Xmx12032m in --memory 16g -----------------------
MOCHA_DIR="${G}/reference/mocha-${MOCHA_PANEL_VERSION}"
mkdir -p "${MOCHA_DIR}/panel" "${MOCHA_DIR}/maps"
printf 'ok\n' > "${MOCHA_DIR}/DONE"
printf 'chr20\t0\t1000\n' > "${MOCHA_DIR}/cnps.bed"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${MOCHA_DIR}/panel/chr20.vcf.gz"
printf 'chr20 . 0 100\n' > "${MOCHA_DIR}/maps/chr20.map"
: > "$FAKE_DOCKER_LOG"
rm -f "${CASE_WORK}/beagle-args"
run_expect 1 mocha "${SCRIPTS}/51-mocha.sh" sample1
[ -s "${CASE_WORK}/beagle-args" ] || fail "51-mocha.sh did not invoke Beagle"
docker_log_has 'run image=[^ ]*beagle[^ ]* :: .* --memory 16g ' "51-mocha.sh did not run Beagle with --memory 16g"
# shellcheck disable=SC2016  # the literal $5 of the inner script
grep -qF -- 'beagle "$5" -XX:+ExitOnOutOfMemoryError ' "${CASE_WORK}/beagle-args" || fail "51-mocha.sh's Beagle does not take its heap from \$5"
[ "$(tail -n 1 "${CASE_WORK}/beagle-args")" = -Xmx12032m ] \
  || fail "51-mocha.sh did not give Beagle -Xmx12032m (got: $(tr '\n' ' ' < "${CASE_WORK}/beagle-args"))"

# --- 4. 12-mito-haplogroup.sh: HaploGrep 3 and haplocheck in --memory 2g -----
mkdir -p "${G}/sample1/mito"
printf 'placeholder\n' > "${G}/sample1/mito/sample1_chrM_filtered.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_rc haplogroup "${SCRIPTS}/12-mito-haplogroup.sh" sample1
has_heap "12-mito-haplogroup.sh's HaploGrep 3" 'haplogrep3' '_JAVA_OPTIONS=-Xmx1280m\ -XX:+ExitOnOutOfMemoryError'
has_heap "12-mito-haplogroup.sh's haplocheck" 'haplocheck' 'JAVA_TOOL_OPTIONS=-Xmx1280m\ -XX:+ExitOnOutOfMemoryError'

# --- 5. 07-pharmacogenomics.sh: PharmCAT in --memory 4g ----------------------
: > "$FAKE_DOCKER_LOG"
run_rc pharmcat "${SCRIPTS}/07-pharmacogenomics.sh" sample1
docker_log_has 'run image=[^ ]*pharmcat[^ ]* :: .* java -Xmx2816m -XX:\+ExitOnOutOfMemoryError -jar /pharmcat/pharmcat\.jar ' \
  "07-pharmacogenomics.sh did not run PharmCAT with java -Xmx2816m -XX:+ExitOnOutOfMemoryError"

# --- 6. 48-exomiser.sh: JAVA_OPTS for EXOMISER_MEM ---------------------------
EX="${G}/reference/exomiser-${EXOMISER_DATA_VERSION}"
mkdir -p "${EX}/2602_phenotype" "${EX}/2602_hg38"
: > "$FAKE_DOCKER_LOG"
HPO=HP:0001250 run_rc exomiser "${SCRIPTS}/48-exomiser.sh" sample1
has_heap "48-exomiser.sh (EXOMISER_MEM 16)" 'exomiser' 'JAVA_OPTS=-Xmx12032m\ -XX:+ExitOnOutOfMemoryError'
docker_log_has 'run image=[^ ]*exomiser[^ ]* :: .* --memory 16g ' "48-exomiser.sh did not run Exomiser with --memory 16g"
: > "$FAKE_DOCKER_LOG"
EXOMISER_MEM=4 HPO=HP:0001250 run_rc exomiser-4 "${SCRIPTS}/48-exomiser.sh" sample1
has_heap "48-exomiser.sh (EXOMISER_MEM 4)" 'exomiser' 'JAVA_OPTS=-Xmx2816m\ -XX:+ExitOnOutOfMemoryError'

# --- 7. 26b-ancestry-fine.sh: Beagle -Xmx5888m in --memory 8g ----------------
AF="${G}/reference/ancestry_fine/${ANCESTRY_FINE_PANEL}"
mkdir -p "${AF}/model" "${AF}/panel" "${AF}/maps"
printf 'ok\n' > "${AF}/model/DONE"
printf 'ok\n' > "${AF}/panel/DONE"
: > "${AF}/panel/sites.tsv"
: > "${AF}/panel/positions.tsv"
: > "$FAKE_DOCKER_LOG"
rm -f "${CASE_WORK}/beagle-args"
run_rc ancestry-fine "${SCRIPTS}/26b-ancestry-fine.sh" sample1
[ -s "${CASE_WORK}/beagle-args" ] || fail "26b-ancestry-fine.sh did not invoke Beagle"
docker_log_has 'run image=[^ ]*beagle[^ ]* :: .* --memory 8g ' "26b-ancestry-fine.sh did not run Beagle with --memory 8g"
# shellcheck disable=SC2016  # the literal $5 of the inner script
grep -qF -- 'beagle "$5" -XX:+ExitOnOutOfMemoryError ' "${CASE_WORK}/beagle-args" || fail "26b-ancestry-fine.sh's Beagle does not take its heap from \$5"
[ "$(tail -n 1 "${CASE_WORK}/beagle-args")" = -Xmx5888m ] \
  || fail "26b-ancestry-fine.sh did not give Beagle -Xmx5888m (got: $(tr '\n' ' ' < "${CASE_WORK}/beagle-args"))"

# --- 8. 38-family.sh (shared segments only): Beagle and hap-ibd in 8g -------
mkdir -p "${G}/fam1"
printf 'sample\tsex\tfather\tmother\nsample1\tmale\t.\t.\n' > "${CASE_WORK}/pedigree.tsv"
printf 'placeholder\n' > "${G}/fam1/family.vcf.gz"
printf 'placeholder\n' > "${G}/fam1/family.vcf.gz.tbi"
cat > "${CASE_WORK}/hook-38" <<'HOOK'
#!/usr/bin/env bash
case "$*" in *"beagle "*) printf '%s\n' "$@" > "${CASE_WORK}/beagle-args"; exit 0 ;; esac
case "$*" in *"hap-ibd "*) printf '%s\n' "$@" > "${CASE_WORK}/hapibd-args"; exit 1 ;; esac
exec "${CASE_WORK}/hook" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-38"
: > "$FAKE_DOCKER_LOG"
rm -f "${CASE_WORK}/beagle-args"
FAMILY_IBD_ONLY=true FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-38" run_rc family "${SCRIPTS}/38-family.sh" fam1 "${CASE_WORK}/pedigree.tsv"
for t in beagle hapibd; do
  [ -s "${CASE_WORK}/${t}-args" ] || fail "38-family.sh did not invoke ${t}"
  [ "$(tail -n 1 "${CASE_WORK}/${t}-args")" = -Xmx5888m ] \
    || fail "38-family.sh did not give ${t} -Xmx5888m (got: $(tr '\n' ' ' < "${CASE_WORK}/${t}-args"))"
done
# shellcheck disable=SC2016  # the literal $5 of the inner script
grep -qF -- 'beagle "$5" -XX:+ExitOnOutOfMemoryError ' "${CASE_WORK}/beagle-args" || fail "38-family.sh's Beagle does not take its heap from \$5"
# shellcheck disable=SC2016  # the literal $5 of the inner script
grep -qF -- 'hap-ibd "$5" -XX:+ExitOnOutOfMemoryError ' "${CASE_WORK}/hapibd-args" || fail "38-family.sh's hap-ibd does not take its heap from \$5"

# --- 9. 20-mtoolbox.sh with no sequence dictionary: GATK builds it in 4g ----
mv "${G}/reference/GRCh38_no_alt_analysis_set.dict" "${CASE_WORK}/dict.keep"
: > "$FAKE_DOCKER_LOG"
run_rc mtoolbox-dict "${SCRIPTS}/20-mtoolbox.sh" sample1
docker_log_has 'run image=[^ ]*gatk[^ ]* :: .* --memory 4g -e JAVA_TOOL_OPTIONS=-Xmx2816m\\ -XX:\+ExitOnOutOfMemoryError .* gatk CreateSequenceDictionary ' \
  "20-mtoolbox.sh did not build the dictionary with --memory 4g and JAVA_TOOL_OPTIONS=-Xmx2816m -XX:+ExitOnOutOfMemoryError"
mv "${CASE_WORK}/dict.keep" "${G}/reference/GRCh38_no_alt_analysis_set.dict"

# --- 10. benchmark-variants.sh: hap.py / RTG Tools in --memory 8g ------------
printf '##fileformat=VCFv4.2\n' | gzip -c > "${G}/truth.vcf.gz"
: > "${G}/truth.vcf.gz.tbi"
printf 'chr1\t0\t1000\n' > "${G}/truth.bed"
: > "$FAKE_DOCKER_LOG"
run_rc benchmark-variants "${SCRIPTS}/benchmark-variants.sh" sample1 --truth "${G}/truth.vcf.gz" --regions "${G}/truth.bed"
has_heap "benchmark-variants.sh RTG_MEM" 'hap\.py' 'RTG_MEM=5888m'
has_heap "benchmark-variants.sh JAVA_TOOL_OPTIONS" 'hap\.py' 'JAVA_TOOL_OPTIONS=-Xmx5888m\ -XX:+ExitOnOutOfMemoryError'

echo "PASS jvm-heap-caps: benchmark-variants hap.py RTG_MEM=5888m in 8g; chip-to-vcf -Xmx4g in 8g; GRIDSS 24320m in 32g; Beagle 12032m in 16g (51) and 5888m in 8g (26b, 38); hap-ibd 5888m in 8g; HaploGrep 3 and haplocheck 1280m in 2g; PharmCAT 2816m in 4g; Exomiser 12032m in 16g and 2816m in 4g; GATK CreateSequenceDictionary 2816m in 4g (20)"
