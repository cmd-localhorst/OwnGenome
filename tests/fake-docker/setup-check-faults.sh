#!/usr/bin/env bash
# Plant one setup fault at a time so another check cannot mask it.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
fasta="$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
validator="${SCRIPTS}/validate-setup.sh"
check=("$validator")

run_expect 2 removed-bash-check env OG_SETUP=bash "$REPO_ROOT/bin/og" setup check
run_expect 2 removed-bash-wrapper env OG_SETUP=bash "$validator"
for case_name in removed-bash-check removed-bash-wrapper; do
  output_has "$case_name" 'The Bash setup check has been removed.*Unset OG_SETUP'
  output_lacks "$case_name" 'System Requirements|\[OK\]'
done

if [ "$(id -u)" -ne 0 ]; then
  chmod 000 "$fasta"
  run_expect 1 unreadable-fasta "${check[@]}"
  output_has unreadable-fasta 'cannot read reference FASTA.*Permission denied'
  output_lacks unreadable-fasta '\[OK\].*GRCh38 FASTA:'
  chmod 600 "$fasta"

  chmod 000 "$fasta.fai"
  run_expect 2 unreadable-index "${check[@]}"
  output_has unreadable-index 'cannot read FASTA index.*Permission denied'
  output_lacks unreadable-index 'FASTA index \(\.fai\) present|Reference has no ALT'
  chmod 600 "$fasta.fai"
fi

engine="${CASE_WORK}/engine"
cat > "$engine" <<'ENGINE'
#!/usr/bin/env bash
if [ "$1" = --version ]; then
  echo 'unusable client'
  exit 42
fi
exec docker "$@"
ENGINE
chmod +x "$engine"
run_expect 0 engine-info "$engine" info
CONTAINER_ENGINE=$engine run_expect 42 failed-version "${check[@]}"
output_lacks failed-version 'Docker installed|Docker daemon is running'

# Bash runs a shebang-free shell executable and preserves pipefail for
# a version client that gets SIGPIPE when head closes the pipe.
no_shebang="${CASE_WORK}/no-shebang"
printf 'exit 42\n' > "$no_shebang"
chmod +x "$no_shebang"
verbose="${CASE_WORK}/verbose-engine"
cat > "$verbose" <<'ENGINE'
#!/usr/bin/env bash
if [ "$1" = --version ]; then
  echo 'client version'
  # Restore default SIGPIPE so runners that start steps with SIGPIPE ignored still exit 141.
  exec env --default-signal=PIPE sh -c 'head -c 1048576 /dev/zero | tr "\000" x'
fi
exec docker "$@"
ENGINE
chmod +x "$verbose"
run_expect 42 "og-no-shebang" env CONTAINER_ENGINE="$no_shebang" "$validator"
run_expect 141 "og-verbose-version" env CONTAINER_ENGINE="$verbose" "$validator"
run_expect 1 "og-malformed-arches" env OG_ARCHES=bad-arch "$validator"
output_has "og-malformed-arches" 'OG_ARCHES may name x86_64 and aarch64'

raw=$(printf '\377')
raw_engine="$engine-$raw"
cp -p "$engine" "$raw_engine"
for setting in CONTAINER_ENGINE OG_ARCHES TOOLS THREADS READ_COUNT_CHECK HLA_DB_RELEASE GENOME_DIR REF_FASTA OG_DOWNLOADS NXF_WORK PATH; do
  value=$raw
  case "$setting" in
    CONTAINER_ENGINE) value=$raw_engine ;;
    PATH) value="$PATH/$raw:$PATH" ;;
  esac
  n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
  run_expect 1 "raw-$setting" env "$setting=$value" "${check[@]}"
  output_has "raw-$setting" "setup check configuration: $setting is not valid UTF-8"
  output_lacks "raw-$setting" 'System Requirements|\[OK\]'
  [ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "$setting was checked after an engine call"
done
raw_checkout="${CASE_WORK}/checkout-$raw"
ln -s "$REPO_ROOT" "$raw_checkout"
run_expect 1 raw-checkout-og "$raw_checkout/scripts/validate-setup.sh"
output_has raw-checkout-og 'setup check configuration: PGP_ROOT is not valid UTF-8'
output_lacks raw-checkout-og 'System Requirements|\[OK\]'

dict="${fasta%.fasta}.dict"
printf '@SQ\tSN:chr2\tLN:1234\n' > "$dict"
run_expect 1 dictionary-mismatch "${check[@]}"
grep -Fx "  [FAIL]  The sequence dictionary $dict does not list the names and lengths of $fasta.fai: it was made from another FASTA" \
  "$CASE_WORK/dictionary-mismatch.out" || fail 'the dictionary diagnostic did not name the FASTA index path'
cp "$fasta.fai" "$fasta.fai-original"
printf 'chr\377\t248956422\t6\t60\t61\n' > "$fasta.fai"
printf '@SQ\tSN:chr\376\tLN:248956422\n' > "$dict"
run_expect 1 dictionary-bytes-og "${check[@]}"
# gawk can also warn about invalid multibyte input in a UTF-8 locale.
grep -Fx "  [FAIL]  The sequence dictionary $dict does not list the names and lengths of $fasta.fai: it was made from another FASTA" \
  "$CASE_WORK/dictionary-bytes-og.out" || fail "og did not diagnose the byte mismatch"
mv "$fasta.fai-original" "$fasta.fai"
if [ "$(id -u)" -ne 0 ]; then
  printf '@SQ\tSN:chr1\tLN:248956422\n' > "$dict"
  chmod 000 "$dict"
  run_expect 2 dictionary-unreadable-og "${check[@]}"
  output_has dictionary-unreadable-og 'cannot read sequence dictionary.*Permission denied'
  output_lacks dictionary-unreadable-og 'does not list the names and lengths'
fi
rm -f "$dict"

# With no build in this header, an inconclusive reference comparison must
# not hide the planted REF mismatch, even when the FASTA contains a quote.
mkdir -p "$GENOME_DIR/sample1/vcf"
printf 'fixture\n' > "$GENOME_DIR/sample1/vcf/sample1.vcf.gz"
touch "$GENOME_DIR/sample1/vcf/sample1.vcf.gz.tbi"
quoted_fasta="$GENOME_DIR/reference/GRCh38's.fasta"
ln -s "$fasta" "$quoted_fasta"
ln -s "$fasta.fai" "$quoted_fasta.fai"
cat > "${CASE_WORK}/vcf-hook" <<'HOOK'
#!/usr/bin/env bash
shift
case "$1:$2:$3" in
  bcftools:view:-h)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  sh:-c:*)
    sh -n -c "$3" || exit
    [ "${5:-}" = /genome/sample1/vcf/sample1.vcf.gz ] || exit 3
    [ "${6:-}" = "/genome/reference/GRCh38's.fasta" ] || exit 4
    echo '1000 262' ;;
esac
HOOK
chmod +x "${CASE_WORK}/vcf-hook"
run_expect 1 "apostrophe-og" env \
  REF_FASTA="$quoted_fasta" FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vcf-hook" "$validator" sample1
output_has "apostrophe-og" 'VCF REF bases differ from the reference in 738 of the first 1000 records'

copy="${CASE_WORK}/checkout"
mkdir -p "$copy/scripts" "$copy/assets" "$copy/rust"
cp -R "${SCRIPTS}/lib" "$copy/scripts/"
cp "${SCRIPTS}/validate-setup.sh" "$copy/scripts/"
cp "$REPO_ROOT/assets/pgs_scores.tsv" "$copy/assets/"
cp "$REPO_ROOT/rust/og.sh" "$copy/rust/"
ln -s "$REPO_ROOT/bin" "$copy/bin"
check_copy=(env PGP_ROOT="$copy" "$REPO_ROOT/bin/og" setup check)

for pin in ROH_AF_PANEL_URL KIR_DB_RELEASE; do
  sed "/^$pin=/d" "$REPO_ROOT/versions.env" > "$copy/versions.env"
  run_expect 1 "$pin" "${check_copy[@]}"
  output_has "$pin" "setup check configuration: $pin"
  output_lacks "$pin" '\[OK\]|Setup validation'
done
cp "$REPO_ROOT/versions.env" "$copy/"
printf '# bad config comment: \377\n' >> "$copy/versions.env"
run_expect 1 raw-settings-file "${check_copy[@]}"
output_has raw-settings-file 'setup check configuration: cannot read .*versions.env'
output_lacks raw-settings-file 'System Requirements|\[OK\]'
cp "$REPO_ROOT/versions.env" "$copy/"

run_expect 2 raw-sample "${check[@]}" "sample-$raw"
LC_ALL=C grep -aqF "invalid sample name 'sample-$raw'" "$CASE_WORK/raw-sample.out" ||
  fail 'the invalid sample name was not reported'

if [ "$(id -u)" -ne 0 ]; then
  chmod 000 "$copy/assets/pgs_scores.tsv"
  run_expect 0 "unreadable-pgs-og" env "$copy/scripts/validate-setup.sh"
  output_has "unreadable-pgs-og" '\[WARN\].*PGS Catalog manifest missing or unreadable:.*assets/pgs_scores\.tsv'
  output_lacks "unreadable-pgs-og" 'all 0 of assets/pgs_scores.tsv'
  chmod 600 "$copy/assets/pgs_scores.tsv"
fi
rm -f "$copy/assets/pgs_scores.tsv"
run_expect 0 "missing-pgs-og" env "$copy/scripts/validate-setup.sh"
output_has "missing-pgs-og" '\[WARN\].*PGS Catalog manifest missing or unreadable:.*assets/pgs_scores\.tsv'
output_lacks "missing-pgs-og" 'all 0 of assets/pgs_scores.tsv'

# The compatibility wrapper passes --help to og.
run_expect 0 "help-og" env OG_SETUP=bash "$validator" --help
output_has "help-og" 'usage: og setup check \[SAMPLE\]'

# Preserve the trailing newline in REF_FASTA and catch the REF mismatch.
nl_fasta="$GENOME_DIR/reference/GRCh38_nl.fasta"$'\n'
ln -s "$fasta" "$nl_fasta"
ln -s "$fasta.fai" "${nl_fasta}.fai"
cat > "${CASE_WORK}/vcf-nl-hook" <<'HOOK'
#!/usr/bin/env bash
shift
case "$1:$2:$3" in
  bcftools:view:-h)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  sh:-c:*)
    want="/genome/reference/GRCh38_nl.fasta"$'\n'
    [ "${6:-}" = "$want" ] || exit 4
    echo '5 1' ;;
esac
HOOK
chmod +x "${CASE_WORK}/vcf-nl-hook"
run_expect 1 "trailing-nl-ref-og" env     REF_FASTA="$nl_fasta" FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vcf-nl-hook" "$validator" sample1
output_has "trailing-nl-ref-og" 'VCF REF bases differ from the reference in 4 of the first 5 records'

# Reject a non-UTF-8 resolved work directory before probing the engine.
raw_fe=$(printf '\376')
mkdir -p "${CASE_WORK}/wdir-${raw}" "${CASE_WORK}/wdir-${raw_fe}"
touch "${CASE_WORK}/wdir-${raw_fe}/task1"
ln -s "${CASE_WORK}/wdir-${raw}" "${CASE_WORK}/wlink-a"
ln -s "${CASE_WORK}/wdir-${raw_fe}" "${CASE_WORK}/wlink-b"
n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
run_expect 1 "raw-workdir-og" env NXF_WORK="${CASE_WORK}/wlink-b" "$validator" sample1
output_has "raw-workdir-og" 'setup check configuration: work directory is not valid UTF-8'
output_lacks "raw-workdir-og" 'System Requirements|\[OK\]'
[ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "raw-workdir-og called engine before refusal"

# Invalid UTF-8 in a settings file precedes outside REF_FASTA (exit 1, not 2).
printf '# bad config comment: \377\n' >> "$copy/versions.env"
n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
run_expect 1 raw-settings-before-ref env REF_FASTA="/outside/ref.fasta" "${check_copy[@]}"
output_has raw-settings-before-ref 'setup check configuration: cannot read .*versions.env'
output_lacks raw-settings-before-ref 'outside GENOME_DIR'
[ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "raw-settings-before-ref called engine before refusal"
cp "${REPO_ROOT}/versions.env" "$copy/versions.env"

# A stale index with a non-UTF-8 filename still produces a warning.
mkdir -p "$GENOME_DIR/sample1/aligned"
touch -d '2020-01-01 00:00:00 UTC' "$GENOME_DIR/sample1/aligned/bad-${raw}.bam.bai"
printf 'bam\n' > "$GENOME_DIR/sample1/aligned/bad-${raw}.bam"
run_expect 0 "stale-raw-index-og" env "$validator" sample1
LC_ALL=C grep -aqF "Index older than its data file: sample1/aligned/bad-${raw}.bam.bai" "$CASE_WORK/stale-raw-index-og.out" ||
  fail "stale-raw-index-og did not warn for raw-byte stale index"
rm -f "$GENOME_DIR/sample1/aligned/bad-${raw}.bam" "$GENOME_DIR/sample1/aligned/bad-${raw}.bam.bai"
