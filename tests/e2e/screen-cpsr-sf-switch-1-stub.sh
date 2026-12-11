#!/usr/bin/env bash
# Resume the same stub workflow while changing the secondary-findings preference.
# Only CPSR and HTML_REPORT consume the setting. CPSR's cDNA check can also
# run again when the classification table it reads comes from a new task.
# shellcheck source=lib.sh
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
unset OWNGENOME_DEFER_SECONDARY_FINDINGS

ST="$REPO/assets/stub"
DIR="$CASE_TMP/resume"
SAMPLE_DIR="$DIR/out/sf1"
PREFERENCE="$SAMPLE_DIR/.owngenome-secondary-findings"
STATUS="$SAMPLE_DIR/logs/run_status.tsv"
mkdir -p "$DIR"
printf 'sample,bam,bam_index,vcf,vcf_index,sex\nsf1,%s,%s,%s,%s,male\n' \
  "$ST/sample.bam" "$ST/sample.bam.bai" "$ST/sample.vcf.gz" "$ST/sample.vcf.gz.tbi" > "$DIR/samplesheet.csv"

stub_run() {
  local name=$1
  shift
  TRACE="$DIR/$name.trace"
  echo "+ nextflow stub ($name) $*"
  ( cd "$DIR" && OWNGENOME_RUN_ID=0123456789abcdef0123456789abcdef nextflow run "$REPO/main.nf" -profile test_all -stub -ansi-log false \
      -with-trace "$TRACE" -work-dir "$DIR/work" --input "$DIR/samplesheet.csv" \
      --outdir "$DIR/out" --tools cpsr,hla_typing,clinvar,vep,vcfanno,clinical_filter,slivar,html_report "$@" ) > "$DIR/run.log" 2>&1
  RC=$?
  LOG=$(cat "$DIR/run.log")
  echo "$LOG"
  cp "$DIR/.nextflow.log" "$E2E_WORK/logs/$CASE_NAME.$name.nextflow.log" 2>/dev/null
  CPSR_SH=/dev/null
  if [ -f "$TRACE" ]; then
    local hash
    hash=$(task_hash "$TRACE" CPSR)
    for script in "$DIR/work/$hash"*/.command.sh; do
      if [ -f "$script" ]; then CPSR_SH=$script; break; fi
    done
  fi
}

# shellcheck disable=SC2329  # called through check
cpsr_has_sf() { grep -q -- '--panel_id 0 --secondary_findings --force_overwrite' "$CPSR_SH"; }
# shellcheck disable=SC2329  # called through check
cpsr_without_sf() { grep -q -- '--panel_id 0  --force_overwrite' "$CPSR_SH"; }

task_hash() { awk -F '\t' -v task="$2" '$4 ~ (":" task " \\(") { print $2 }' "$1"; }

# shellcheck disable=SC2329  # called through check
unrelated_tasks_cached() {
  awk -F '\t' '
    NR > 1 && $4 !~ /:(CPSR|HTML_REPORT|CPSR_CDNA_CHECK) \(/ {
      tasks++
      if ($5 != "CACHED") { print "Unexpected cache miss: " $4 " " $5; miss = 1 }
    }
    END { exit (miss || !tasks) }
  ' "$1"
}

stub_run default
check_eq "default: the run exits 0" "$RC" 0
check "default: CPSR gets --secondary_findings" cpsr_has_sf
default_trace=$TRACE

stub_run off -resume --cpsr_secondary_findings false
check_eq "off: the run exits 0" "$RC" 0
check "off: CPSR keeps panel 0 and drops --secondary_findings" cpsr_without_sf
check "off: publishes the filtered report" grep -qx 'secondary_findings=false' "$SAMPLE_DIR/sf1_report.html"
check "off: publishes CPSR without --secondary_findings" grep -qx '' "$SAMPLE_DIR/cpsr/sf1.cpsr.grch38.html"
check "off: every unrelated process stays cached" unrelated_tasks_cached "$TRACE"
for task in CPSR HTML_REPORT; do
  before=$(task_hash "$default_trace" "$task")
  after=$(task_hash "$TRACE" "$task")
  check "off: $task changes task key" test -n "$before" -a -n "$after" -a "$before" != "$after"
done

stub_run partial -resume
check_eq "partial: the run exits 0" "$RC" 0
check "partial: CPSR keeps the saved opt-out" cpsr_without_sf
check "partial: the preference is false" grep -qx false "$PREFERENCE"

# Turn the preference back on from an old status file without a preference file.
rm -f "$PREFERENCE"
mkdir -p "$(dirname "$STATUS")"
printf 'meta\tcommand\tcd /run && ./scripts/run-all.sh sf1 male --cpsr_secondary_findings false\n' > "$STATUS"
stub_run legacy -resume
check_eq "legacy: the run exits 0" "$RC" 0
check "legacy: CPSR honors the recorded command" cpsr_without_sf
check "legacy: an unchanged opt-out is saved" grep -qx false "$PREFERENCE"

# Another standalone writer can save a choice after the legacy status was
# read but before migration acquires the preference lock.
rm -f "$PREFERENCE"
mkdir -p "$DIR/bin"
cat > "$DIR/bin/mkdir" <<'MOCK'
#!/usr/bin/env bash
if [ "${*: -1}" = "$MIGRATING_PREFERENCE.lock" ] && [ ! -e "$MIGRATING_PREFERENCE" ]; then
  printf 'true\n' > "$MIGRATING_PREFERENCE"
  : > "$MIGRATING_PREFERENCE.race"
fi
exec /bin/mkdir "$@"
MOCK
chmod +x "$DIR/bin/mkdir"
PATH="$DIR/bin:$PATH" MIGRATING_PREFERENCE="$PREFERENCE" stub_run legacy-raced -resume
check_eq "legacy-raced: the run exits 0" "$RC" 0
check "legacy-raced: a new choice appeared before migration took the lock" test -f "$PREFERENCE.race"
check "legacy-raced: migration keeps the new explicit opt-in" grep -qx true "$PREFERENCE"

rm -f "$PREFERENCE"
printf 'meta\tcpsr_secondary_findings\tfalse\n' > "$STATUS"
stub_run on -resume --cpsr_secondary_findings true
check_eq "on: the run exits 0" "$RC" 0
check "on: CPSR gets --secondary_findings again" cpsr_has_sf
check "on: republishes the opt-in report" grep -qx 'secondary_findings=true' "$SAMPLE_DIR/sf1_report.html"
check "on: republishes the opt-in CPSR report" grep -qx -- '--secondary_findings' "$SAMPLE_DIR/cpsr/sf1.cpsr.grch38.html"
check "on: every unrelated process stays cached" unrelated_tasks_cached "$TRACE"
check "on: true is saved over the old status file" grep -qx true "$PREFERENCE"
for task in CPSR HTML_REPORT; do
  before=$(task_hash "$default_trace" "$task")
  after=$(task_hash "$TRACE" "$task")
  check "on: $task reuses the original task key" test -n "$before" -a "$before" = "$after"
done

# run-all.sh owns persistence. CPSR still honors its requested task
# argument while the saved choice stays in force for publication.
printf 'false\n' > "$PREFERENCE"
OWNGENOME_DEFER_SECONDARY_FINDINGS=true stub_run managed -resume --cpsr_secondary_findings true
check_eq "managed: the run exits 0" "$RC" 0
check "managed: CPSR gets the requested --secondary_findings" cpsr_has_sf
check "managed: Nextflow leaves the saved opt-out in place" grep -qx false "$PREFERENCE"

stub_run bad -resume --cpsr_secondary_findings no
check "bad: the run stops (exit $RC)" test "$RC" -ne 0
check "bad: the message names the parameter" has "--cpsr_secondary_findings must be true or false, got 'no'" "$LOG"

finish
