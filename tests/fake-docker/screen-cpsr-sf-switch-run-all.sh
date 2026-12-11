#!/usr/bin/env bash
# run-all.sh reads CPSR_SECONDARY_FINDINGS as scripts/17-cpsr.sh does, so a
# user can turn CPSR's secondary findings off on the default path too.
# Runs with TOOLS=cpsr and CPSR's data in place:
#   1. unset: no --cpsr_secondary_findings on the nextflow command line (the
#      module's default, true, passes --secondary_findings);
#   2. CPSR_SECONDARY_FINDINGS=false: --cpsr_secondary_findings false reaches
#      nextflow, the console says so, and logs/run_status.tsv keeps the switch
#      in 'meta switches' and its value in 'meta command' (og recheck --rerun
#      replays that command);
#   3. CPSR_SECONDARY_FINDINGS=true: pass an explicit opt-in;
#   4. A ClinVar-only rerun keeps the opt-out, even without an explicit switch.
#   5. CPSR_SECONDARY_FINDINGS=no: exit 2 before nextflow, naming the switch.
# A fake nextflow stands in (scripts/ci/fake-docker/nextflow logs its arguments).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
ST="${G}/sample1/logs/run_status.tsv"
seed_clinvar "$G"
seed_sample "$G" sample1
use_output_hook   # the reports at the end read the files their containers write
# CPSR's data where run-all.sh looks for it (its plan line for step 17)
mkdir -p "${G}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38" "${G}/pcgr_data/${PCGR_DATA_BUNDLE}/data"
printf 'placeholder\n' > "${G}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt"

MISSES=0
miss() { echo "ASSERT FAIL: $*" >&2; MISSES=$((MISSES + 1)); }
nf_line() { awk '/^nextflow :: / {l = $0} END {print l}' "$FAKE_DOCKER_LOG"; }
nf_calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }
meta() { awk -F'\t' -v k="$1" '$1 == "meta" && $2 == k {print $3}' "$ST"; }

# 1. unset: the default
run_expect 0 sf-default env TOOLS=cpsr "${SCRIPTS}/run-all.sh" sample1 male
output_has sf-default '^  17 CPSR +runs$'
if nf_line | grep -q -- '--cpsr_secondary_findings'; then miss "sf-default: nextflow was given --cpsr_secondary_findings: $(nf_line)"; fi
output_lacks sf-default 'CPSR_SECONDARY_FINDINGS=false'
meta switches | tr ' ' '\n' | grep -qx CPSR_SECONDARY_FINDINGS || miss "sf-default: 'meta switches' does not name CPSR_SECONDARY_FINDINGS: $(meta switches)"
if meta command | grep -q 'CPSR_SECONDARY_FINDINGS='; then miss "sf-default: 'meta command' sets CPSR_SECONDARY_FINDINGS: $(meta command)"; fi

# 2. false: off on the Nextflow path, and recorded for the replay
run_expect 0 sf-off env TOOLS=cpsr CPSR_SECONDARY_FINDINGS=false "${SCRIPTS}/run-all.sh" sample1 male
output_has sf-off '^  17 CPSR +runs$'
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-off: nextflow was not given --cpsr_secondary_findings false: $(nf_line)"
output_has sf-off 'CPSR_SECONDARY_FINDINGS=false: CPSR reports the cancer genes only'
meta switches | tr ' ' '\n' | grep -qx CPSR_SECONDARY_FINDINGS || miss "sf-off: 'meta switches' does not name CPSR_SECONDARY_FINDINGS: $(meta switches)"
meta command | grep -q ' CPSR_SECONDARY_FINDINGS=false [^ ]*/run-all.sh sample1 male$' \
  || miss "sf-off: 'meta command' does not carry CPSR_SECONDARY_FINDINGS=false: $(meta command)"

# A different tool list without the previous run_status.tsv uses the preference file.
PREFERENCE="$G/sample1/.owngenome-secondary-findings"
grep -qx false "$PREFERENCE" || miss "sf-off: the preference file was not saved"
rm "$ST"
run_expect 0 sf-partial env TOOLS=clinvar "${SCRIPTS}/run-all.sh" sample1 male
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-partial: nextflow lost the saved opt-out"
[ "$(meta cpsr_secondary_findings)" = false ] || miss "sf-partial: run status lost the saved opt-out"

# Without a preference file, both forms of the recorded command still work.
rm -f "$PREFERENCE"
printf 'meta\tcommand\tcd /run && ./scripts/run-all.sh sample1 male --cpsr_secondary_findings=false\n' > "$ST"
run_expect 0 sf-legacy env TOOLS=clinvar "${SCRIPTS}/run-all.sh" sample1 male
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-legacy: nextflow lost the recorded switch"
rm -f "$PREFERENCE"
printf 'meta\tcommand\t%s\n' "cd /run && CPSR_SECONDARY_FINDINGS=false \$'/a\\tb/scripts/run-all.sh' sample1 male" > "$ST"
run_expect 0 sf-quoted-launcher env TOOLS=clinvar "${SCRIPTS}/run-all.sh" sample1 male
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-quoted-launcher: nextflow lost the recorded switch"

# 3. Explicit opt-in also replaces a choice in a custom output directory.
run_expect 0 sf-on env TOOLS=cpsr CPSR_SECONDARY_FINDINGS=true "${SCRIPTS}/run-all.sh" sample1 male
nf_line | grep -q -- ' --cpsr_secondary_findings true' || miss "sf-on: nextflow was not given the explicit opt-in"

grep -qx true "$PREFERENCE" || miss "sf-on: the opt-in did not override the old command"
CUSTOM="${CASE_WORK}/custom-out"
mkdir -p "$CUSTOM/sample1"
printf 'false\n' > "$CUSTOM/sample1/.owngenome-secondary-findings"
run_expect 0 sf-custom env TOOLS=cpsr CPSR_SECONDARY_FINDINGS=true "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM"
nf_line | grep -q -- ' --cpsr_secondary_findings true' || miss "sf-custom: nextflow lost the explicit opt-in"
grep -qx true "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "sf-custom: the outdir preference was not updated"
run_expect 0 sf-custom-off env TOOLS=cpsr CPSR_SECONDARY_FINDINGS=false "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM"
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-custom-off: nextflow lost the opt-out"
grep -qx false "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "sf-custom-off: the outdir still opts in"
grep -qx false "$PREFERENCE" || miss "sf-custom-off: the primary sample reports still opt in"

printf 'true\n' > "$CUSTOM/sample1/.owngenome-secondary-findings"
run_expect 0 sf-custom-legacy env TOOLS=clinvar "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM"
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-custom-legacy: an older outdir choice overrode the primary opt-out"
grep -qx false "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "sf-custom-legacy: the outdir opt-out was not restored"

printf 'true\n' > "$PREFERENCE"
run_expect 0 sf-custom-saved-off env TOOLS=clinvar "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM"
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-custom-saved-off: nextflow lost the outdir opt-out"
grep -qx false "$PREFERENCE" || miss "sf-custom-saved-off: the primary sample reports still opt in"

# Explicit command-line choices override the saved preference in either form.
run_expect 0 sf-cli-on env TOOLS=cpsr "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM" --cpsr_secondary_findings true
nf_line | grep -q -- ' --cpsr_secondary_findings true' || miss "sf-cli-on: nextflow lost the explicit opt-in"
grep -qx true "$PREFERENCE" || miss "sf-cli-on: the primary sample reports still opt out"
grep -qx true "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "sf-cli-on: the outdir still opts out"
run_expect 0 sf-cli-off env TOOLS=cpsr "${SCRIPTS}/run-all.sh" sample1 male --cpsr_secondary_findings=false --outdir "$CUSTOM"
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-cli-off: nextflow lost the explicit opt-out"
grep -qx false "$PREFERENCE" || miss "sf-cli-off: the primary sample reports still opt in"
grep -qx false "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "sf-cli-off: the outdir still opts in"

# 4. false with CPSR skipped: the report still needs the preference.
run_expect 0 sf-nocpsr env TOOLS=pharmcat CPSR_SECONDARY_FINDINGS=false "${SCRIPTS}/run-all.sh" sample1 male
output_has sf-nocpsr '^  17 CPSR +skipped +\(not in TOOLS\)$'
nf_line | grep -q -- ' --cpsr_secondary_findings false' || miss "sf-nocpsr: nextflow lost the opt-out when CPSR was skipped"

# 5. anything else: refused before nextflow
before=$(nf_calls)
run_expect 2 sf-bad env TOOLS=cpsr CPSR_SECONDARY_FINDINGS=no "${SCRIPTS}/run-all.sh" sample1 male
output_has sf-bad "CPSR_SECONDARY_FINDINGS must be true or false, got 'no'"
[ "$(nf_calls)" = "$before" ] || miss "sf-bad: nextflow ran with CPSR_SECONDARY_FINDINGS=no"

run_expect 2 sf-bare env TOOLS=cpsr "${SCRIPTS}/run-all.sh" sample1 male --outdir "$CUSTOM" --cpsr_secondary_findings
output_has sf-bare "CPSR_SECONDARY_FINDINGS must be true or false, got ''"
run_expect 2 sf-bare-middle env TOOLS=cpsr "${SCRIPTS}/run-all.sh" sample1 male --cpsr_secondary_findings --outdir "$CUSTOM"
output_has sf-bare-middle "CPSR_SECONDARY_FINDINGS must be true or false, got '--outdir'"
[ "$(nf_calls)" = "$before" ] || miss "a bare option reached nextflow"
grep -qx false "$PREFERENCE" || miss "a bare option changed the primary preference"
grep -qx false "$CUSTOM/sample1/.owngenome-secondary-findings" || miss "a bare option changed the outdir preference"

[ "$MISSES" -eq 0 ] || fail "${MISSES} result(s) above are wrong"
echo "CPSR_SECONDARY_FINDINGS=false reaches the pipeline as --cpsr_secondary_findings false and is kept for the replay."
