#!/usr/bin/env bash
# Exercise the manifest dispatcher and the new indexed-data and BWA installers.
# Use a short manifest and pinned synthetic downloads.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

COPY="${CASE_WORK}/checkout"
mkdir -p "${COPY}/scripts" "${COPY}/rust" "${COPY}/assets"
ln -s "${REPO_ROOT}/scripts/lib" "${COPY}/scripts/lib"
ln -s "${REPO_ROOT}/scripts/ci" "${COPY}/scripts/ci"
ln -s "${REPO_ROOT}/bin" "${COPY}/bin"
cp "${REPO_ROOT}/assets/everything.tsv" "${REPO_ROOT}/assets/pgs_scores.tsv" "${REPO_ROOT}/assets/data-sources.tsv" "${COPY}/assets/"
cp "${REPO_ROOT}/versions.env" "${COPY}/versions.env"
cat > "${COPY}/rust/og.sh" <<'OG'
#!/usr/bin/env bash
exit 0
OG
chmod +x "${COPY}/rust/og.sh"
ln -s "${SCRIPTS}/setup.sh" "${COPY}/scripts/setup.sh"
SETUP="${COPY}/scripts/setup.sh"
export OG="${REPO_ROOT}/bin/og"
# Each opt-in's separate test covers its downloads. This fixture runs the
# rows that test dispatch ordering, shared downloads, and retry.
awk -F '\t' '$1 != "setup" || $2 ~ /^--(cnvpytor-data|pypgx-data|annotation-scores|somatic-data|bwa-index|prs-academic)$/' \
  "${REPO_ROOT}/assets/everything.tsv" > "${COPY}/assets/everything.tsv"

# Pin the exact bytes served by fake wget. Keep the real fetch and digest
# code, including the SpliceAI range checks. The largest fixture is about two MiB.
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
export FAKE_DOWNLOAD_DIR="${CASE_WORK}/downloads"
export FETCH_TRIES=1 FETCH_WAIT=0
mkdir -p "$FAKE_DOWNLOAD_DIR"
seed_pins() {
  local base=$1 key file kind pin dest keys=()
  read -r -a keys <<< "$2"
  for key in "${keys[@]}"; do
    read -r file kind _ <<< "${!key}"
    dest="${FAKE_DOWNLOAD_DIR}/${file}"
    fake_body "${base}/${file}" > "${dest}.seed"
    mv "${dest}.seed" "$dest"
    case "$kind" in
      sha256) pin=$(sha256sum "$dest" | awk '{print $1}') ;;
      md5) pin=$(fake_md5 < "$dest") ;;
      gzip-ends)
        pin=$(sha256sum "$dest" | awk '{print $1}')
        pin="$(wc -c < "$dest"):${pin}:${pin}" ;;
      *) fail "unknown fixture pin kind $kind" ;;
    esac
    printf '%s="%s %s %s"\n' "$key" "$file" "$kind" "$pin"
  done
}
for spec in CADD SPLICEAI_MASKED SOMATIC_DATA CNVPYTOR_DATA; do
  base_var="${spec}_BASE_URL" files_var="${spec}_FILES"
  seed_pins "${!base_var}" "${!files_var}" >> "${COPY}/versions.env"
done
# REVEL's download is a zip in its release CSV's layout. og converts it
# before calling bgzip and tabix via the container engine.
printf '%s\n' 'chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid' \
  '2,30,40,C,T,R,W,0.75,ENST2' '1,20,30,A,G,K,E,0.5,ENST1' '1,25,.,A,C,K,Q,0.2,ENST1' \
  '10,5,9,G,A,V,I,0.1,ENST3' 'X,7,8,T,C,L,P,0.9,ENST4' > "${CASE_WORK}/revel.csv"
stored_zip revel_with_transcript_ids "${CASE_WORK}/revel.csv" "${FAKE_DOWNLOAD_DIR}/revel-v1.3_all_chromosomes.zip"
# REVEL's and AlphaMissense's URL and sha256 are rows of assets/data-sources.tsv.
TABLE="${COPY}/assets/data-sources.tsv"
for id in revel alphamissense; do
  url=$(awk -F'\t' -v id="$id" '$1 == id {print $6}' "$TABLE")
  [ -n "$url" ] || fail "assets/data-sources.tsv has no row ${id}"
  sum=$(fake_body "$url" | sha256sum | awk '{print $1}')
  awk -F'\t' -v OFS='\t' -v id="$id" -v sum="$sum" '$1 == id {$8 = sum} {print}' "$TABLE" > "${TABLE}.new"
  mv "${TABLE}.new" "$TABLE"
done

G="${CASE_WORK}/data"
seed_reference "$G"
seed_clinvar "$G"
printf 'dict\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${G}/gnomad_mito"
printf 'fixture\n' > "${G}/gnomad_mito/${GNOMAD_MITO_URL##*/}"
printf 'GNOMAD_MITO_SHA256="%s"\n' "$(sha256sum "${G}/gnomad_mito/${GNOMAD_MITO_URL##*/}" | awk '{print $1}')" >> "${COPY}/versions.env"
mkdir -p "${G}/roh_af"
printf 'fixture\n' > "${G}/roh_af/${ROH_AF_PANEL_URL##*/}"
printf 'ROH_AF_PANEL_SHA256="%s"\n' "$(sha256sum "${G}/roh_af/${ROH_AF_PANEL_URL##*/}" | awk '{print $1}')" >> "${COPY}/versions.env"
repeat_map="${G}/reference/${TANDEM_REPEATS_URL##*/}"
printf 'fixture\n' > "${repeat_map%.gz}"
gzip -nc "${repeat_map%.gz}" > "$repeat_map"
printf 'TANDEM_REPEATS_SHA256="%s"\n' "$(sha256sum "$repeat_map" | awk '{print $1}')" >> "${COPY}/versions.env"
export NXF_HOME="${CASE_WORK}/nextflow-home"
mkdir -p "${NXF_HOME}/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}" "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}"
printf 'fixture\n' > "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}/main.nf"

# Reuse the paths the unmodified base setup checks. Each file is a preinstalled fixture.
# shellcheck disable=SC2016  # the inner Bash resolves the installed paths
while read -r file; do
  mkdir -p "${file%/*}"
  printf 'fixture\n' > "$file"
done < <(GENOME_DIR="$G" bash -c '. "$1"; for name in delly_exclude cytoband hla_dat gencode_genes gencode_exons; do data_file "$name" || :; done' _ "${COPY}/scripts/lib/common.sh")

ln -s "${REPO_ROOT}/assets/reference" "${COPY}/assets/reference"

export SETUP_FIXTURE_DIR="$G"
use_output_hook
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tool"
cat > "$FAKE_DOCKER_RUN_HOOK" <<'TOOL'
#!/usr/bin/env bash
set -eu
# A container's umask, not the one setup.sh runs under.
umask 022
image=$1
shift
host() { printf '%s%s' "$SETUP_FIXTURE_DIR" "${1#/genome}"; }
case "$1" in
  bcftools) exec "${CASE_WORK}/hook-outputs" "$image" "$@" ;;
  bash)
    case " $* " in
      *conflicting-subset*) exec "${CASE_WORK}/hook-outputs" "$image" "$@" ;;
    esac ;;
  bgzip)
    if [ -n "${FAKE_REVEL_BGZIP_READY:-}" ]; then
      : > "$FAKE_REVEL_BGZIP_READY"
      exec /bin/sleep 30
    fi
    # Like bgzip, a new file in the container's mode, not the input's.
    file=$(host "$3")
    gzip -nc "$file" > "${file}.gz" && rm -f "$file" ;;
  tabix) printf 'index\n' > "$(host "${@: -1}").tbi" ;;
  bwa)
    [ "$2/$3" = index/-p ]
    prefix=$(host "$4")
    for ext in amb ann bwt pac sa; do printf 'index\n' > "${prefix}.${ext}"; done ;;
esac
TOOL
chmod +x "$FAKE_DOCKER_RUN_HOOK"


# Replace Git's external download with a tagged checkout of the pinned commit.
mkdir -p "${CASE_WORK}/test-bin"
export FAKE_PYPGX_COMMIT="$PYPGX_BUNDLE_COMMIT"
cat > "${CASE_WORK}/test-bin/git" <<'GIT'
#!/usr/bin/env bash
set -eu
case "$1" in
  clone)
    dest=${@: -1}
    mkdir -p "$dest"
    printf '%s\n' "$FAKE_PYPGX_COMMIT" > "${dest}/commit" ;;
  -C)
    # Git accepts the checkout created by this setup process. The existing
    # bundle below requires an explicit safe.directory override.
    [[ "$2" = */.pypgx.*/bundle ]] && [ "$3 $4" = 'rev-parse HEAD' ] || exit 1
    cat "${2}/commit" ;;
  -c)
    [ "$2" = "safe.directory=$4" ] && [ "$3 $5 $6" = '-C rev-parse HEAD' ] || exit 1
    cat "${4}/commit" ;;
  *) exit 1 ;;
esac
GIT
chmod +x "${CASE_WORK}/test-bin/git"
export PATH="${CASE_WORK}/test-bin:$PATH"

# Use the actual fake wget path, including its resume and failure handling.
hide_commands curl
run_expect 3 plain "$SETUP" "$G"
output_has plain '^  Setup finished: core ready, .* items missing$'
[ ! -e "${G}/annotations" ] && [ ! -e "${G}/somatic" ] || fail 'plain setup installed opt-in data'
[ ! -e "${G}/reference/GRCh38_no_alt_analysis_set.fasta.sa" ] || fail 'plain setup built a classic BWA index'
output_lacks plain '^  (CADD|SpliceAI precomputed scores|REVEL|AlphaMissense|Cyrius|PGS000014):'
author_scores=$(find "${G}/prs_scores" -name 'PGS*.txt.gz' | wc -l)
for id in PGS000014 PGS000016 PGS000017 PGS000027; do
  [ ! -e "${G}/prs_scores/${id}.txt.gz" ] || fail "plain setup installed ${id}"
done

# Force one download to fail. The other score files and later installers
# still finish, and retrying the same directory only fetches the failed pair.
: > "$FAKE_DOCKER_LOG"
FAKE_DOWNLOAD_FAIL='whole_genome_SNVs\.tsv\.gz$' run_expect 3 partial "$SETUP" --everything "$G"
sed -n 's/^=== Everything installer: \(.*\) ===$/\1/p' "${CASE_WORK}/partial.out" > "${CASE_WORK}/ran"
awk -F'\t' '$1=="setup" {print $2}' "${COPY}/assets/everything.tsv" > "${CASE_WORK}/expected"
diff -u "${CASE_WORK}/expected" "${CASE_WORK}/ran"
for name in CADD 'SpliceAI precomputed scores' REVEL AlphaMissense Cyrius PGS000014 PGS000016 PGS000017 PGS000027; do
  [ "$(grep -c "^  ${name}:" "${CASE_WORK}/partial.out")" -eq 1 ] || fail "expected one licence line for $name"
done
output_has partial '^  - --annotation-scores '
[ "$(grep -c '^  - ' "${CASE_WORK}/partial.out")" -eq 1 ] || fail 'unexpected missing items'
output_lacks partial '^Everything setup complete!$'
[ ! -e "${G}/annotations/whole_genome_SNVs.tsv.gz.tbi" ] || fail 'index published without its data'
for f in gnomad.genomes.r4.0.indel.tsv.gz spliceai_scores.masked.snv.hg38.vcf.gz spliceai_scores.masked.indel.hg38.vcf.gz revel_grch38.tsv.gz AlphaMissense_hg38.tsv.gz; do
  [ -s "${G}/annotations/${f}" ] && [ -s "${G}/annotations/${f}.tbi" ] || fail "missing annotation pair $f"
done
for f in af-only-gnomad 1000g_pon small_exac_common_3; do
  [ -s "${G}/somatic/${f}.hg38.vcf.gz" ] && [ -s "${G}/somatic/${f}.hg38.vcf.gz.tbi" ] || fail "missing somatic pair $f"
done
for ext in amb ann bwt pac sa; do
  [ -s "${G}/reference/GRCh38_no_alt_analysis_set.fasta.${ext}" ] || fail "missing BWA .$ext"
done
[ -s "${G}/reference/cnvpytor/gc_hg38.pytor" ] || fail "CNVpytor did not install"
[ -s "${G}/reference/pypgx-bundle/commit" ] || fail "PyPGx did not install"
# --prs-academic runs its real installer: the four academic-only PGS scores, and no other score.
for id in PGS000014 PGS000016 PGS000017 PGS000027; do
  [ -s "${G}/prs_scores/${id}.txt.gz" ] || fail "--prs-academic did not install ${id}"
done
[ "$(find "${G}/prs_scores" -name 'PGS*.txt.gz' | wc -l)" -eq "$((author_scores + 4))" ] ||
  fail '--prs-academic installed more than the four academic scores'
docker_log_has '^wget .*/revel-v1.3_all_chromosomes.zip .*\.part$' 'REVEL did not use resumable fake wget'

: > "$FAKE_DOCKER_LOG"
run_expect 0 retry "$SETUP" --everything "$G"
output_has retry '^Everything setup complete!$'
[ "$(grep -c '^wget ' "$FAKE_DOCKER_LOG")" -eq 2 ] || fail 'retry downloaded more than the missing CADD pair'
[ -s "${G}/annotations/whole_genome_SNVs.tsv.gz.tbi" ] || fail 'retry did not finish CADD'
output_has retry 'Classic BWA index already present'

scores() {
  run_expect "$1" "$2" "$SETUP" --annotation-scores "$G"
}

# Force the score preflight to run one KiB short. The same free space
# suffices after a one-KiB partial download is present.
cadd="${G}/annotations/whole_genome_SNVs.tsv.gz"
rm -f "$cadd" "${cadd}.tbi"
printf 'CADD_SNV_BYTES=2048\n' >> "${COPY}/versions.env"
export NORMAL_DF
NORMAL_DF=$(command -v df)
cat > "${CASE_WORK}/test-bin/df" <<'DF'
#!/usr/bin/env bash
if [ -n "${FAKE_SCORE_FREE_KIB:-}" ]; then
  printf 'Filesystem 1024-blocks Used Available Capacity Mounted on\n'
  printf 'fakefs 2147483648 0 %s 0%% /\n' "$FAKE_SCORE_FREE_KIB"
else
  exec "$NORMAL_DF" "$@"
fi
DF
chmod +x "${CASE_WORK}/test-bin/df"
export PATH="${CASE_WORK}/test-bin:$PATH"
: > "$FAKE_DOCKER_LOG"
space_margin=$((5 * 1048576))
space_with_margin=$((space_margin + 1))
FAKE_SCORE_FREE_KIB=$space_with_margin scores 1 low-space
output_has low-space '^\[WARN\] Skipping annotation scores: needs 2048 more bytes for CADD and SpliceAI plus a 5 GiB margin\.$'
output_has low-space '^  Install later: .*setup\.sh --annotation-scores '
[ ! -s "$FAKE_DOCKER_LOG" ] || fail 'low-space preflight started a download'
head -c 1024 /dev/zero > "${cadd}.part"
FAKE_SCORE_FREE_KIB=$space_with_margin scores 0 resume-with-space
[ -s "$cadd" ] && [ -s "${cadd}.tbi" ] || fail 'resumed download did not publish the CADD pair'
[ ! -e "${cadd}.part" ] || fail 'resumed download left a .part'

# With room for the margin alone, a size-matching score needs only its index.
# og setup fetch says once per check that a file already there matches its
# md5, so a duplicate content check fails the case.
rm -f "${cadd}.tbi"
printf 'CADD_SNV_BYTES="%s"\n' "$(stat -c %s "$cadd")" >> "${COPY}/versions.env"
: > "$FAKE_DOCKER_LOG"
FAKE_SCORE_FREE_KIB=$space_margin scores 0 retry-index-only
[ -s "${cadd}.tbi" ] || fail 'index retry did not publish the CADD index'
docker_log_has '^wget .*/whole_genome_SNVs\.tsv\.gz\.tbi ' 'index retry did not fetch the CADD index'
[ "$(grep -c '^wget ' "$FAKE_DOCKER_LOG")" -eq 1 ] || fail 'index retry fetched more than the CADD index'
cadd_checks=$(grep -cF "${cadd} is already here and matches its md5" "${CASE_WORK}/retry-index-only.out" || true)
[ "$cadd_checks" -eq 1 ] || fail "index retry checked CADD data $cadd_checks times, expected 1"

# The outer gzip members each span more than one MiB. Recompress each with
# one input byte flipped so it can replace just one end of the stream.
fixture="${CASE_WORK}/spliceai-gzip"
mkdir "$fixture"
for member in first last; do
  input="${fixture}/${member}.raw"
  head -c 1048576 /dev/urandom > "$input"
  gzip -n < "$input" > "${fixture}/${member}.gz"
  member_size=$(stat -c %s "${fixture}/${member}.gz")
  [ "$member_size" -gt 1048576 ] || fail 'gzip member must span more than one MiB'
  byte=$(od -An -tu1 -j 524288 -N 1 "$input")
  printf '%b' "\\$(printf '%03o' "$((byte ^ 1))")" |
    dd of="$input" bs=1 seek=524288 conv=notrunc status=none
  gzip -n < "$input" > "${fixture}/${member}-alt.gz"
  [ "$(stat -c %s "${fixture}/${member}-alt.gz")" -eq "$member_size" ] || fail "$member gzip variant changed size"
done
printf 'SpliceAI test payload\n' | gzip -n > "${fixture}/middle.gz"
cat "${fixture}/first.gz" "${fixture}/middle.gz" "${fixture}/last.gz" > "${fixture}/good.gz"
size=$(stat -c %s "${fixture}/good.gz")
first=$(head -c 1048576 "${fixture}/good.gz" | sha256sum | awk '{print $1}')
last=$(tail -c 1048576 "${fixture}/good.gz" | sha256sum | awk '{print $1}')
read -r snv _ <<< "$SPLICEAI_MASKED_SNV_PIN"
printf 'SPLICEAI_MASKED_SNV_PIN="%s gzip-ends %s:%s:%s"\n' "$snv" "$size" "$first" "$last" >> "${COPY}/versions.env"

cat "${fixture}/first-alt.gz" "${fixture}/middle.gz" "${fixture}/last.gz" > "${fixture}/first-end.gz"
cat "${fixture}/first.gz" "${fixture}/middle.gz" "${fixture}/last-alt.gz" > "${fixture}/last-end.gz"
gzip -t "${fixture}/first-end.gz" "${fixture}/last-end.gz" || fail 'gzip end variants must be valid'

# Corrupt the middle CRC or drop its member to isolate the gzip and size checks.
cp "${fixture}/good.gz" "${fixture}/bad-crc.gz"
crc_offset=$(( $(stat -c %s "${fixture}/first.gz") + $(stat -c %s "${fixture}/middle.gz") - 8 ))
crc_byte=$(od -An -tu1 -j "$crc_offset" -N 1 "${fixture}/good.gz")
printf '%b' "\\$(printf '%03o' "$((crc_byte ^ 1))")" |
  dd of="${fixture}/bad-crc.gz" bs=1 seek="$crc_offset" conv=notrunc status=none
cat "${fixture}/first.gz" "${fixture}/last.gz" > "${fixture}/missing-member.gz"
head -c "$((size - 1))" "${fixture}/good.gz" > "${fixture}/truncated.gz"

masked="${G}/annotations/${snv}"
for body in bad-crc missing-member truncated first-end last-end good; do
  rm -f "$masked" "${masked}.tbi"
  cp "${fixture}/${body}.gz" "${FAKE_DOWNLOAD_DIR}/${snv}"
  if [ "$body" = good ]; then
    scores 0 "gzip-${body}"
    cmp "${fixture}/good.gz" "$masked"
    [ -s "${masked}.tbi" ] || fail 'valid gzip is missing its index'
  else
    scores 1 "gzip-${body}"
    output_has "gzip-${body}" 'failed its pinned size, SHA-256 range or gzip check'
    [ ! -e "$masked" ] && [ ! -e "${masked}.tbi" ] || fail "published the invalid SpliceAI pair ($body)"
  fi
  [ ! -e "${masked}.part" ] || fail "left a SpliceAI .part ($body)"
done

# A complete raw SNV pair replaces only masked SNVs. Without a raw indel
# index, setup still installs the masked indel pair.
read -r indel _ <<< "$SPLICEAI_MASKED_INDEL_PIN"
masked_indel="${G}/annotations/${indel}"
raw_snv="${masked/.masked./.raw.}"
raw_indel="${masked_indel/.masked./.raw.}"
mv "$masked" "$raw_snv"
mv "${masked}.tbi" "${raw_snv}.tbi"
mv "$masked_indel" "$raw_indel"
rm -f "${masked_indel}.tbi"
FAKE_SCORE_FREE_KIB=$space_with_margin scores 0 prefer-raw
output_has prefer-raw '^\[OK\] SpliceAI raw scores already present: .*spliceai_scores\.raw\.snv\.hg38\.vcf\.gz and .*spliceai_scores\.raw\.snv\.hg38\.vcf\.gz\.tbi$'
[ ! -e "$masked" ] && [ ! -e "${masked}.tbi" ] || fail 'downloaded masked SNVs despite a complete raw pair'
[ -s "$masked_indel" ] && [ -s "${masked_indel}.tbi" ] || fail 'incomplete raw indels blocked the masked pair'


# A manifest row with no handler must fail and be named in the summary.
printf 'setup\t--missing-installer\tvcfanno\t-\tplanted test row\n' >> "${COPY}/assets/everything.tsv"
run_expect 3 unknown "$SETUP" --everything "$G"
output_has unknown '^ERROR: unknown setup flag: --missing-installer$'
output_has unknown '^  - --missing-installer \(planted test row\)$'

# Ctrl-C (SIGINT to the process group) during REVEL staging must stop the
# whole run, remove the stage, and leave AlphaMissense unstarted.
rm -f "${G}/annotations/revel_grch38.tsv.gz" "${G}/annotations/revel_grch38.tsv.gz.tbi" \
  "${G}/annotations/AlphaMissense_hg38.tsv.gz" "${G}/annotations/AlphaMissense_hg38.tsv.gz.tbi"
ready="${CASE_WORK}/revel-sigint.ready"
rm -f "$ready"
: > "$FAKE_DOCKER_LOG"
setsid env --default-signal=INT FAKE_REVEL_BGZIP_READY="$ready" \
  "$SETUP" --annotation-scores "$G" > "${CASE_WORK}/revel-sigint.out" 2>&1 &
pgid=$!
waited=0
while [ ! -e "$ready" ] && kill -0 "$pgid" 2>/dev/null; do
  if [ "$waited" -ge 200 ]; then
    kill -KILL -- "-$pgid" 2>/dev/null || true
    fail 'REVEL staging did not reach bgzip'
  fi
  /bin/sleep 0.05
  waited=$((waited + 1))
done
[ -e "$ready" ] || fail "REVEL staging exited before bgzip: $(cat "${CASE_WORK}/revel-sigint.out")"
kill -INT -- "-$pgid"
rc=0
wait "$pgid" || rc=$?
[ "$rc" -eq 130 ] || fail "SIGINT during REVEL staging exited ${rc}, expected 130: $(cat "${CASE_WORK}/revel-sigint.out")"
leftover=$(find "${G}/annotations" -maxdepth 1 -name '.revel.*')
[ -z "$leftover" ] || fail "SIGINT during REVEL staging left stage behind: ${leftover}"
[ ! -e "${G}/annotations/.setup-scores.lock" ] || fail 'SIGINT during REVEL staging left .setup-scores.lock behind'
[ ! -e "${G}/annotations/AlphaMissense_hg38.tsv.gz" ] && [ ! -e "${G}/annotations/AlphaMissense_hg38.tsv.gz.tbi" ] \
  || fail 'SIGINT during REVEL staging continued to AlphaMissense'
if grep -q 'AlphaMissense' "$FAKE_DOCKER_LOG" || grep -q 'Could not install REVEL' "${CASE_WORK}/revel-sigint.out"; then
  fail "SIGINT during REVEL staging did not stop the run: $(cat "${CASE_WORK}/revel-sigint.out")"
fi
