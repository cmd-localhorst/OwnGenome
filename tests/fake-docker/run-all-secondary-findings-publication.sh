#!/usr/bin/env bash
# Rejected and overlapping shell launches must not release a saved opt-out.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="$CASE_WORK/genome" SKIP_VALIDATION=true TOOLS=clinvar
custom="$CASE_WORK/custom"
primary_pref="$GENOME_DIR/sample1/.owngenome-secondary-findings"
custom_pref="$custom/sample1/.owngenome-secondary-findings"
launcher="$SCRIPTS/run-all.sh"
export FAKE_NEXTFLOW="$REPO_ROOT/scripts/ci/fake-docker/nextflow"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
mkdir -p "$custom/sample1" "$CASE_WORK/bin"
export PATH="$CASE_WORK/bin:$PATH"

misses=0
check_choice() {
  if ! grep -qx "$2" "$primary_pref" || ! grep -qx "$2" "$custom_pref"; then
    echo "ASSERT FAIL: $1: expected $2 in both preference files" >&2
    misses=$((misses + 1))
  fi
}

printf 'false\n' > "$primary_pref"
printf 'false\n' > "$custom_pref"
refresh="$GENOME_DIR/clinvar/.refresh-incomplete"
touch "$refresh"
run_expect 1 incomplete-opt-in "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
output_has incomplete-opt-in 'ClinVar refresh is incomplete'
check_choice incomplete-opt-in false

printf 'true\n' > "$primary_pref"
printf 'true\n' > "$custom_pref"
run_expect 1 incomplete-opt-out "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings false
output_has incomplete-opt-out 'ClinVar refresh is incomplete'
check_choice incomplete-opt-out false
rm -f "$refresh"

printf 'false\n' > "$primary_pref"
printf 'false\n' > "$custom_pref"
run_expect 2 unknown-tool env TOOLS=not_a_tool "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
output_has unknown-tool 'unknown step'
check_choice unknown-tool false

# An equals-form output directory may contain text that resembles a flag.
flag_in_path="$CASE_WORK/project:--cpsr_secondary_findings=true"
run_expect 2 preference-text-in-path env TOOLS=not_a_tool "$launcher" sample1 male "--outdir=$flag_in_path"
output_has preference-text-in-path 'unknown step'
grep -qx false "$flag_in_path/sample1/.owngenome-secondary-findings" \
  || fail "the literal output directory did not inherit the opt-out"

# If mkdir fails without a competing lock, the launcher must report an
# error. Abort the old retry loop immediately so the fixture cannot hang.
cat > "$CASE_WORK/bin/mkdir" <<'MOCK'
#!/usr/bin/env bash
if [ "${*: -1}" = "$GENOME_DIR/sample1/.run-all.lock" ]; then
  exit 1
fi
exec /bin/mkdir "$@"
MOCK
cat > "$CASE_WORK/bin/sleep" <<'MOCK'
#!/usr/bin/env bash
echo 'unexpected lock retry' >&2
exit 98
MOCK
chmod +x "$CASE_WORK/bin/mkdir" "$CASE_WORK/bin/sleep"
run_expect 1 failed-launch-lock "$launcher" sample1 male --outdir "$custom"
output_has failed-launch-lock 'ERROR: Cannot create lock directory .*\.run-all\.lock'
rm -f "$CASE_WORK/bin/mkdir" "$CASE_WORK/bin/sleep"

# A failed opt-in must leave the previous run record and facts intact.
status="$GENOME_DIR/sample1/logs/run_status.tsv"
facts="$GENOME_DIR/sample1/facts/sample1_genome_facts.json"
mkdir -p "$(dirname "$status")" "$(dirname "$facts")"
printf 'meta\tswitches\tTOOLS CPSR_SECONDARY_FINDINGS\nmeta\tcommand\tcd /run && TOOLS=clinvar ./scripts/run-all.sh sample1 male\n' > "$CASE_WORK/previous-status.tsv"
cp "$CASE_WORK/previous-status.tsv" "$status"
printf '{}\n' > "$facts"
check_publication() {
  if ! cmp -s "$CASE_WORK/previous-status.tsv" "$status" || [ ! -f "$facts" ]; then
    echo "ASSERT FAIL: rejected opt-in changed the previous run status or facts" >&2
    misses=$((misses + 1))
  fi
}

if grep -qE '^nextflow :: |/pgp-bin/og report publish (start|progress) ' "$FAKE_DOCKER_LOG"; then
  fail "a preflight rejection started publication or Nextflow"
fi

# A publisher start that cannot take its lock must leave the old snapshot
# and its opt-out in place. Check the choices from inside the fake publisher
# too, so restoring them after a failed start cannot pass the test.
snapshot="${status%/*}/run_snapshot.json"
printf '%s\n' '{"run_id":"old","html":"synthetic previous report"}' > "$CASE_WORK/previous-snapshot.json"
cp "$CASE_WORK/previous-snapshot.json" "$snapshot"
publish_lock="${status%/*}/.publication.lock"
mkdir "$publish_lock"
export OUTPUT_HOOK=$FAKE_DOCKER_RUN_HOOK
cat > "$CASE_WORK/bin/publisher-hook" <<'MOCK'
#!/usr/bin/env bash
if [ "${2:-} ${3:-} ${4:-} ${5:-}" = '/pgp-bin/og report publish start' ] && [ -d "$GENOME_DIR/sample1/logs/.publication.lock" ]; then
  if grep -qx true "$GENOME_DIR/sample1/.owngenome-secondary-findings" \
    || grep -qx true "$CASE_WORK/custom/sample1/.owngenome-secondary-findings"; then
    touch "$CASE_WORK/premature-opt-in"
  fi
  echo 'injected publisher start failure' >&2
  exit 1
fi
exec "$OUTPUT_HOOK" "$@"
MOCK
chmod +x "$CASE_WORK/bin/publisher-hook"
run_expect 1 failed-publisher-start env FAKE_DOCKER_RUN_HOOK="$CASE_WORK/bin/publisher-hook" \
  "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
output_has failed-publisher-start 'injected publisher start failure|Is a directory'
if [ -e "$CASE_WORK/premature-opt-in" ]; then
  echo "ASSERT FAIL: the publisher observed the opt-in before starting" >&2
  misses=$((misses + 1))
fi
check_choice failed-publisher-start false
check_publication
cmp -s "$CASE_WORK/previous-snapshot.json" "$snapshot" || fail "failed publisher start replaced the previous snapshot"
rmdir "$publish_lock"

if grep -q '^nextflow :: ' "$FAKE_DOCKER_LOG"; then fail "a failed publisher start called Nextflow"; fi
rm -f "$snapshot"

check_unpublished_opt_in() {
  if grep -qE '^meta[[:space:]]command[[:space:]].*--cpsr_secondary_findings true' "$status"; then
    echo "ASSERT FAIL: $1: a failed run published the opt-in command" >&2
    misses=$((misses + 1))
  fi
}

printf 'false\n' > "$primary_pref"
printf 'false\n' > "$custom_pref"
run_expect 7 failed-pipeline env FAKE_NEXTFLOW_RC=7 "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
check_choice failed-pipeline false
check_unpublished_opt_in failed-pipeline

# Old samples may carry the opt-out only in the run status. Replacing that
# record during a failed attempt must preserve the effective choice.
rm -f "$primary_pref" "$custom_pref"
printf 'meta\tcpsr_secondary_findings\tfalse\n' > "$status"
run_expect 7 failed-legacy-pipeline env FAKE_NEXTFLOW_RC=7 "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
[ ! -e "$primary_pref" ] && [ ! -e "$custom_pref" ] || fail "failed legacy attempt left a preference file"
grep -qx $'meta\tcpsr_secondary_findings\tfalse' "$status" || fail "failed legacy attempt lost the recorded opt-out"
check_unpublished_opt_in failed-legacy-pipeline

# Fail each final rename in turn. Both directories must stay opted out.
cat > "$CASE_WORK/bin/mv" <<'MOCK'
#!/usr/bin/env bash
if [ -n "${FAIL_PREFERENCE:-}" ] && [ "${*: -1}" = "$FAIL_PREFERENCE" ]; then
  printf '%s\n' "$FAIL_PREFERENCE" > "$CASE_WORK/failed-rename"
  if [ "$FAIL_PREFERENCE" = "$GENOME_DIR/sample1/.owngenome-secondary-findings" ] \
    && grep -qx true "$CASE_WORK/custom/sample1/.owngenome-secondary-findings"; then
    printf '%s\n' 'custom preference was true' >> "$CASE_WORK/failed-rename"
  fi
  exit 1
fi
exec /bin/mv "$@"
MOCK
chmod +x "$CASE_WORK/bin/mv"
for target in "$primary_pref" "$custom_pref"; do
  printf 'false\n' > "$primary_pref"
  printf 'false\n' > "$custom_pref"
  rm -f "$CASE_WORK/failed-rename"
  run_expect 1 failed-preference-write env FAIL_PREFERENCE="$target" "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
  grep -Fqx "$target" "$CASE_WORK/failed-rename" || fail "the rename failure was not injected at $target"
  if [ "$target" = "$primary_pref" ]; then
    grep -qx 'custom preference was true' "$CASE_WORK/failed-rename" || fail "the custom preference was never published before rollback"
  fi
  check_choice "failed-preference-write $(dirname "$target")" false
  check_unpublished_opt_in failed-preference-write
done

# An older partial run may have no saved choice. Publishing the attempted
# command would tell readers that this sample opted in despite the failure.
rm -f "$primary_pref" "$custom_pref" "$CASE_WORK/failed-rename"
run_expect 1 failed-without-preference env FAIL_PREFERENCE="$primary_pref" "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
grep -Fqx "$primary_pref" "$CASE_WORK/failed-rename" || fail "the rename failure was not injected without a prior preference"
grep -qx 'custom preference was true' "$CASE_WORK/failed-rename" || fail "the new custom preference was never published before rollback"
[ ! -e "$primary_pref" ] && [ ! -e "$custom_pref" ] || fail "rejected opt-in left a preference file"
check_unpublished_opt_in failed-without-preference

# The custom target gets the same attempt identity before Nextflow replaces
# its files. Closing its snapshot keeps the independent status record.
printf 'meta\tcpsr_secondary_findings\tfalse\n' > "$CASE_WORK/custom-status.tsv"
mkdir -p "$custom/sample1/logs"
cp "$CASE_WORK/custom-status.tsv" "$custom/sample1/logs/run_status.tsv"
printf '%s\n' '{"run_id":"old-custom","html":"old report"}' > "$custom/sample1/logs/run_snapshot.json"

# Keep the first launcher inside Nextflow while the second asks to opt in.
cat > "$CASE_WORK/bin/nextflow" <<'MOCK'
#!/usr/bin/env bash
[ "${OWNGENOME_DEFER_SECONDARY_FINDINGS:-}" = true ] || exit 96
if [ -n "${NEXTFLOW_GATE:-}" ]; then
  touch "$NEXTFLOW_GATE/entered"
  for ((i = 0; i < 250; i++)); do
    [ ! -e "$NEXTFLOW_GATE/release" ] || break
    /bin/sleep .04
  done
  [ -e "$NEXTFLOW_GATE/release" ] || exit 99
fi
if [ -n "${INHERIT_PREFERENCE:-}" ]; then
  . "$REPO_ROOT/scripts/lib/common.sh"
  . "$REPO_ROOT/scripts/lib/secondary-findings.sh"
  save_secondary_findings_setting "$INHERIT_PREFERENCE" false ""
fi
if [ -n "${WITHDRAW_PREFERENCE:-}" ]; then
  replacement=$(mktemp "$WITHDRAW_PREFERENCE.XXXXXXXX") || exit 1
  printf 'false\n' > "$replacement" && mv -f "$replacement" "$WITHDRAW_PREFERENCE" || exit 1
fi
exec "$FAKE_NEXTFLOW" "$@"
MOCK
chmod +x "$CASE_WORK/bin/nextflow"
first_gate="$CASE_WORK/first"
second_gate="$CASE_WORK/second"
mkdir -p "$first_gate" "$second_gate"
env NEXTFLOW_GATE="$first_gate" "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings false > "$CASE_WORK/active.out" 2>&1 &
active=$!
competing=""
trap 'touch "$first_gate/release" "$second_gate/release"; wait "$active" "${competing:-$active}" || true' EXIT
for ((i = 0; i < 250; i++)); do
  [ ! -e "$first_gate/entered" ] || break
  kill -0 "$active" 2>/dev/null || break
  /bin/sleep .04
done
[ -e "$first_gate/entered" ] || { cat "$CASE_WORK/active.out"; fail "first launch did not reach Nextflow"; }
env NEXTFLOW_GATE="$second_gate" "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true > "$CASE_WORK/competing.out" 2>&1 &
competing=$!
for ((i = 0; i < 250; i++)); do
  [ ! -e "$second_gate/entered" ] || break
  ! grep -q 'Waiting for .*\.run-all\.lock' "$CASE_WORK/competing.out" || break
  kill -0 "$competing" 2>/dev/null || break
  /bin/sleep .04
done
if [ -e "$second_gate/entered" ]; then
  echo "ASSERT FAIL: the competing launch reached Nextflow while the first was active" >&2
  misses=$((misses + 1))
else
  output_has competing 'Waiting for .*\.run-all\.lock'
fi
check_choice competing-opt-in false
touch "$first_gate/release"
wait "$active" || { cat "$CASE_WORK/active.out"; fail "first launch failed"; }
for ((i = 0; i < 250; i++)); do
  [ ! -e "$second_gate/entered" ] || break
  kill -0 "$competing" 2>/dev/null || break
  /bin/sleep .04
done
[ -e "$second_gate/entered" ] || { cat "$CASE_WORK/competing.out"; fail "queued launch did not reach Nextflow"; }
check_choice running-opt-in false
check_unpublished_opt_in running-opt-in
touch "$second_gate/release"
wait "$competing" || { cat "$CASE_WORK/competing.out"; fail "queued launch failed"; }
trap - EXIT
check_choice accepted-opt-in true
if grep -q '/pgp-bin/og report publish start /publication/sample1 ' "$FAKE_DOCKER_LOG"; then
  # Both roots have the same basename in the fallback mounts. The mount
  # source distinguishes the custom publisher from the primary publisher.
  grep -F "$custom/sample1:/publication/sample1" "$FAKE_DOCKER_LOG" | grep '/pgp-bin/og report publish start ' >/dev/null \
    || fail "the custom publisher did not start a new attempt"
  grep -F "$custom/sample1:/publication/sample1" "$FAKE_DOCKER_LOG" | grep -- '--snapshot-only' >/dev/null \
    || fail "the custom publisher did not close its snapshot"
else
  custom_snapshot="$custom/sample1/logs/run_snapshot.json"
  grep -q 'finished_utc' "$custom_snapshot" || fail "the custom publication is still active"
  if grep -q 'old-custom\|old report' "$custom_snapshot"; then fail "the custom publication survived the new run"; fi
fi
cmp -s "$CASE_WORK/custom-status.tsv" "$custom/sample1/logs/run_status.tsv" \
  || fail "closing the custom snapshot changed its saved status"
awk '/^nextflow :: / {line = $0} END {exit line !~ /--cpsr_secondary_findings true/}' "$FAKE_DOCKER_LOG" \
  || fail "Nextflow did not receive the accepted opt-in"
# Another launcher inheriting the saved opt-out for this output must not
# change its revision while an explicit opt-in is in flight.
printf 'false\n' > "$primary_pref"
printf 'false\n' > "$custom_pref"
run_expect 0 inherited-opt-out env INHERIT_PREFERENCE="$custom/sample1" \
  "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
check_choice inherited-opt-out true

# A standalone writer can refresh the same false choice while this launch
# is running. The earlier request must yield to that newer choice.
for target in "$primary_pref" "$custom_pref"; do
  printf 'false\n' > "$primary_pref"
  printf 'false\n' > "$custom_pref"
  run_expect 0 later-opt-out env WITHDRAW_PREFERENCE="$target" \
    "$launcher" sample1 male --outdir "$custom" --cpsr_secondary_findings true
  check_choice "later-opt-out $(dirname "$target")" false
  check_unpublished_opt_in later-opt-out
done
[ "$misses" -eq 0 ] || fail "$misses preference publication or serialization checks failed"
