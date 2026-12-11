#!/usr/bin/env bash
# The PGx steps of package pgx-outside-calls-and-paralogs, against the fake docker:
#   setup.sh --cyrius   installs Cyrius from scripts/cyrius-constraints.txt
#                       with hashes (--require-hashes --no-deps
#                       --only-binary), with network, into tools/cyrius-<v>
#   step 21             refuses to run before that install, and after it runs
#                       every container with --network none (Cyrius from the
#                       install, not from PyPI)
#   step 36             writes the outside calls with og pgx outside-calls
#   step 07             gives PharmCAT -po with a non-empty outside-call file,
#                       and no -po with an empty one
#   step 35             refuses to run before its data is installed, and says
#                       how to install it
#   steps 21 and 32     run the CYP2D6 depth check with og (og pgx cyp2d6-bed,
#                       -measure in step 32, -check) from their output
#                       directory with relative outputs. The bed and check
#                       use OG_IMAGE. The measurement runs in PYPGX_IMAGE.
#                       Mark a CYP2D6 call when the depth check fails. A
#                       caller that stops after writing its result leaves no
#                       call where step 36 reads it
#   step 27             passes step 36's table, even a missing one, to the
#                       parser when PharmCAT's report has outside calls, so
#                       outside calls step 36 no longer confirms get no
#                       drug guidance
# Files in CASE_WORK steer the hook: depth-status (the depth check's verdict,
# ok by default) and interrupt (the caller writes its result, then fails).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args="${*:2}"
opt() {
  local -a w
  read -r -d '' -a w <<<"$args" || true
  local i
  for ((i = 0; i < ${#w[@]} - 1; i++)); do
    if [ "${w[i]}" = "$1" ]; then printf '%s' "${w[i + 1]//[\'\"]/}"; return 0; fi
  done
  return 1
}
put() {
  local h p=$1
  # A relative path is relative to the container's -w, which only the log
  # line of this call (the last one) shows: the hook gets no docker options.
  case "$p" in /*) ;; *) p="$(tail -n 1 "$FAKE_DOCKER_LOG" | sed -n 's/.* -w \([^ ]*\) .*/\1/p')/${p}" ;; esac
  h=$(host_path "$p")
  mkdir -p "$(dirname "$h")"
  printf '%b' "$2" > "$h"
}
case "$args" in
  *"/pgp-bin/og pgx cyp2d6-check "*)
    put "$(opt --out)" "metric\\tvalue\\nstatus\\t$(cat "${CASE_WORK}/depth-status" 2>/dev/null || echo ok)\\nmessage\\tfake\\n" ;;
  *"-m cyrius"*)
    # bash -c SCRIPT _ INSTALL BAM PREFIX OUTDIR
    if [ -e "${CASE_WORK}/interrupt" ]; then
      called='*1/*2'
      put "${@: -1}${@: -2:1}.tsv" "Sample\\tGenotype\\tFilter\\nsample1\\t${called}\\tPASS\\n"
      exit 1
    fi
    put "${@: -1}${@: -2:1}.tsv" 'Sample\tGenotype\tFilter\nsample1\tNone\tNot_assigned_to_haplotypes\n' ;;
  *"og pgx step36-outside"*)
    # The lister on the report: the real one, OG or the host's bin/og (the
    # Guard fake-docker job builds it into bin/.og).
    exec "${OG:-${REPO_ROOT}/bin/og}" pgx step36-outside --report "$(host_path "$(opt --report)")" ;;
  *"/pgp-bin/og pgx pypgx-summary "*)
    # Step 32's summary, at the path it names with --out.
    put "$(opt --out)" \
      'Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\nCYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\n'
    [ ! -e "${CASE_WORK}/interrupt" ] || exit 1 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"
run_lines() { grep "^run image=[^ ]*$1" "$FAKE_DOCKER_LOG" || true; }

# --- Cyrius: nothing before the install, then the hash-locked install --------------
run_expect 1 noinstall "${SCRIPTS}/21-cyrius.sh" sample1
output_has noinstall "Cyrius ${CYRIUS_VERSION} is not installed"
output_has noinstall 'scripts/setup.sh --cyrius '
cyrius_image=python
if [ -n "$(run_lines "$cyrius_image")" ]
then
  fail "step 21 started a container before Cyrius was installed"
fi

: > "$FAKE_DOCKER_LOG"
run_expect 0 install "${SCRIPTS}/setup.sh" --cyrius "$G"
output_has install 'PolyForm Strict'
INSTALL=$(run_lines "$cyrius_image")
if [ "$(grep -c . <<<"$INSTALL")" -ne 1 ]; then
  fail "setup.sh --cyrius ran $(grep -c . <<<"$INSTALL") containers for the interpreter image, expected 1"
fi
grep -qE -- '--require-hashes --no-deps --only-binary :all: --target /genome/tools/cyrius-[0-9.]+\.part -r /lock\.txt' <<<"$INSTALL" \
  || fail "the install is not hash-locked from the lock file: ${INSTALL}"
grep -qE -- "-v ${REPO_ROOT}/scripts/cyrius-constraints\.txt:/lock\.txt:ro" <<<"$INSTALL" \
  || fail "the install does not read scripts/cyrius-constraints.txt: ${INSTALL}"
! grep -q -- '--network none' <<<"$INSTALL" || fail "the install has no network to download with"
[ -s "${G}/tools/cyrius-${CYRIUS_VERSION}/INSTALLED" ] || fail "no INSTALLED stamp"
grep -c -- '--hash=sha256:' "${REPO_ROOT}/scripts/cyrius-constraints.txt" >/dev/null || fail "the lock file has no hashes"
run_expect 0 again "${SCRIPTS}/setup.sh" --cyrius "$G"
output_has again 'already installed'

: > "$FAKE_DOCKER_LOG"
run_expect 0 cyrius "${SCRIPTS}/21-cyrius.sh" sample1
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
[ "$(grep -c . <<<"$RUNS")" -ge 4 ] || fail "step 21 ran fewer containers than the depth check and Cyrius need: ${RUNS}"
if grep -v -- '--network none' <<<"$RUNS"; then fail "a container of step 21 had network"; fi
grep -q 'mosdepth' <<<"$RUNS" || fail "step 21 ran no depth check before Cyrius"
if ! grep -q -- 'python3 -m cyrius' <<<"$RUNS"
then
  fail "step 21 did not run Cyrius from the install"
fi
if grep -q 'pip install' <<<"$RUNS"
then
  fail "grep found that step 21 still installs with pip"
fi
og_runs() {  # og_runs STEP OUTDIR: the depth check runs og from OUTDIR, never the Python
  local verb
  for verb in bed check; do
    grep -Fq -- "-w ${2} ${OG_IMAGE} /pgp-bin/og pgx cyp2d6-${verb} " <<<"$RUNS" \
      || fail "$1 did not run og pgx cyp2d6-${verb} from ${2} in OG_IMAGE: ${RUNS}"
  done
  grep -q -- "--all cyp2d6_depth/q0.regions.bed.gz --mapq1 cyp2d6_depth/q1.regions.bed.gz" <<<"$RUNS" \
    || fail "$1 did not give og pgx cyp2d6-check relative inputs"
  if grep -q 'cyp2d6_depth_check\.py' <<<"$RUNS"; then fail "$1 still calls bin/cyp2d6_depth_check.py"; fi
}
og_runs "step 21" /genome/sample1/cyrius

# --- step 36 and step 07 ----------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 consensus "${SCRIPTS}/36-pgx-consensus.sh" sample1
grep -q "^run image=${OG_IMAGE//./\\.} :: .*/pgp-bin/og pgx outside-calls --calls /genome/sample1/pgx_consensus/sample1_outside_calls\.tsv" \
  "$FAKE_DOCKER_LOG" || fail "step 36 did not run og pgx outside-calls"
grep -q -- '--cyrius /genome/sample1/cyrius/sample1_cyp2d6.tsv' "$FAKE_DOCKER_LOG" || fail "step 36 did not read Cyrius's TSV"

OUT="${G}/sample1/pgx_consensus/sample1_outside_calls.tsv"
: > "$OUT"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pharmcat-empty "${SCRIPTS}/07-pharmacogenomics.sh" sample1
if grep 'pharmcat.jar' "$FAKE_DOCKER_LOG" | grep -q -- ' -po '; then fail "an empty outside-call file reached PharmCAT"; fi
printf 'HLA-A\t*02:01/*24:02\n' > "$OUT"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pharmcat-po "${SCRIPTS}/07-pharmacogenomics.sh" sample1
grep 'pharmcat.jar' "$FAKE_DOCKER_LOG" | grep -q -- "-v ${OUT}:/outside_calls.tsv:ro .*-po /outside_calls.tsv" \
  || fail "PharmCAT did not get the outside calls: $(grep pharmcat.jar "$FAKE_DOCKER_LOG")"

# --- opt-in data not installed ---------------------------------------------------
run_expect 1 paralogs "${SCRIPTS}/35-paralogs.sh" sample1
output_has paralogs 'scripts/setup.sh --parascopy-data '
# --- a failed depth check marks the call; a caller that stops publishes nothing -------
CY_TSV="${G}/sample1/cyrius/sample1_cyp2d6.tsv"
echo unreliable > "${CASE_WORK}/depth-status"
run_expect 0 cyrius-unreliable "${SCRIPTS}/21-cyrius.sh" sample1
[ "$(awk -F'\t' 'NR == 2 {print $3}' "$CY_TSV" 2>/dev/null)" = CYP2D6_depth_unreliable ] \
  || fail "step 21 did not mark the Cyrius call after a failed depth check: $(cat "$CY_TSV" 2>/dev/null)"
[ ! -e "${G}/sample1/cyrius/partial" ] || fail "step 21 left its partial directory behind"
touch "${CASE_WORK}/interrupt"
run_rc cyrius-interrupted "${SCRIPTS}/21-cyrius.sh" sample1
[ "$RC" -ne 0 ] || fail "step 21 exited 0 when Cyrius failed"
[ ! -e "$CY_TSV" ] || fail "Cyrius stopped after writing its TSV and step 21 left that unchecked call for step 36: $(cat "$CY_TSV")"
rm -f "${CASE_WORK}/interrupt"

BUNDLE="${G}/reference/pypgx-bundle"
mkdir -p "$BUNDLE"
git -C "$BUNDLE" -c user.name=case -c user.email=case@example.invalid -c init.defaultBranch=main init -q
git -C "$BUNDLE" -c user.name=case -c user.email=case@example.invalid commit -q --allow-empty -m bundle
git -C "$BUNDLE" tag "$PYPGX_BUNDLE_VERSION"
SUMMARY="${G}/sample1/pypgx/sample1_pypgx_summary.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pypgx-unreliable "${SCRIPTS}/32-pypgx.sh" sample1
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
og_runs "step 32" /genome/sample1/pypgx
grep -Fq -- "-v ${REPO_ROOT}/bin:/pgp-bin:ro -w /genome/sample1/pypgx/cyp2d6_depth ${PYPGX_IMAGE} /pgp-bin/og pgx cyp2d6-measure --bam /genome/sample1/aligned/sample1_sorted.bam --out mapq_shares.tsv" <<<"$RUNS" \
  || fail "step 32 did not run og pgx cyp2d6-measure in the pypgx image from cyp2d6_depth: ${RUNS}"
[ "$(awk -F'\t' '$1 == "CYP2D6" {print $2 "|" $6}' "$SUMMARY" 2>/dev/null)" = "Indeterminate|no call (CYP2D6 depth check)" ] \
  || fail "step 32 did not mark CYP2D6 Indeterminate after a failed depth check: $(cat "$SUMMARY" 2>/dev/null)"
[ ! -e "${SUMMARY}.partial" ] || fail "step 32 left its partial summary behind"
touch "${CASE_WORK}/interrupt"
run_rc pypgx-interrupted "${SCRIPTS}/32-pypgx.sh" sample1
[ "$RC" -ne 0 ] || fail "step 32 exited 0 when its summary failed"
[ ! -e "$SUMMARY" ] || fail "step 32 stopped after writing its summary and left that unchecked CYP2D6 call for step 36: $(cat "$SUMMARY")"
rm -f "${CASE_WORK}/interrupt" "${CASE_WORK}/depth-status"

# --- step 27 after a caller step ran again (step 36's table removed) ---------------
CONS="${G}/sample1/pgx_consensus/sample1_pgx_consensus.tsv"
REPORT_JSON="${G}/sample1/pharmcat/sample1.report.json"
rm -f "$CONS" "${G}"/sample1/pharmcat/*.report.json "${G}"/sample1/pharmcat/*_pharmcat.json "${G}"/sample1/vcf/*.report.json
mkdir -p "${G}/sample1/pharmcat"
printf '{"genes": {"HLA-B": {"callSource": "MATCHER"}}}\n' > "$REPORT_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-no-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -q -- '--consensus'; then
  fail "step 27 passed a consensus table that does not exist for a report without outside calls"
fi
# outside_report GENE LABEL: a report whose only gene is an outside call of GENE.
outside_report() {
  printf '{"genes": {"%s": {"callSource": "OUTSIDE", "sourceDiplotypes": [{"label": "%s", "phenotypes": ["n/a"], "allele1": {"name": "%s"}, "allele2": null}]}}}\n' \
    "$1" "$2" "$2" > "$REPORT_JSON"
}
outside_report HLA-B '*57:01'
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-stale-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -q -- '--consensus /genome/sample1/pgx_consensus/sample1_pgx_consensus.tsv' \
  || fail "step 27 did not pass step 36's missing table for a report with outside calls: $(grep "og pgx" "$FAKE_DOCKER_LOG")"
output_has cpic-stale-outside "PharmCAT's report has outside calls from step 36 \\(HLA-B\\), but step 36's consensus is missing"
# MT-RNR1's outside call comes from step 20's chrM calls (step 07), never from
# step 36: it does not ask for step 36 or pass its missing table.
outside_report MT-RNR1 m.1555A\>G
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-mtrnr1-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -q -- '--consensus'; then
  fail "step 27 passed step 36's missing table for a report whose only outside call is MT-RNR1"
fi
output_lacks cpic-mtrnr1-outside "consensus is missing"
# A report the lister cannot read still reaches the parser, which writes the
# PARSING FAILED report, instead of stopping the step before it.
printf 'not json\n' > "$REPORT_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-unreadable-report "${SCRIPTS}/27-cpic-lookup.sh" sample1
grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG" \
  || fail "step 27 stopped before the parser on a report step36-outside cannot read"

# A sample directory can retain a report from each execution mode. The
# shell lookup and summary should agree when either layout is the newest.
BASH_JSON="${G}/sample1/vcf/sample1.report.json"
PHENO="${G}/sample1/cpic/sample1_phenotypes.tsv"
REC="${G}/sample1/cpic/sample1_cpic_recommendations.txt"
PGX_SUMMARY="${CASE_WORK}/pgx-summary.json"
printf '{"genes":{"CYP2C19":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}\n' > "$REPORT_JSON"
printf '{"genes":{"CYP2C19":{"sourceDiplotypes":[{"label":"*1/*2","phenotypes":["Intermediate Metabolizer"]}]}}}\n' > "$BASH_JSON"
touch -t 202601011200 "$REPORT_JSON"
touch -t 202601011203 "$BASH_JSON"

collect_pgx() {
  "${OG:-${REPO_ROOT}/bin/og}" summary collect --sample sample1 --sample-dir "${G}/sample1" \
    --only b --out "$PGX_SUMMARY"
}

mkdir -p "$(dirname "$PHENO")"
printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
touch -t 202601011201 "$PHENO"
collect_pgx
jq -e '.sections.pharmcat.source == "vcf/sample1.report.json"
       and .sections.cpic.state == "unreadable"
       and (.sections.cpic.note | contains("predates the selected PharmCAT report"))' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not select the newer Bash report and discard CPIC from before it"
summary="${G}/sample1/pypgx/sample1_pypgx_summary.tsv"
mkdir -p "${summary%/*}"
printf 'Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\tIndeterminate\tIndeterminate (CYP2C19 rs4244285-A needs diplotype review)\trs4244285-A observed (1 copy)\n' > "$summary"
# The documented order 32, 36, 07, 27 leaves the summary older than the
# report. With step 32's BAM and VCF unchanged since, it is current: step 27
# passes it, and with it the CYP2C19 review hold.
BAM="${G}/sample1/aligned/sample1_sorted.bam"
VCF="${G}/sample1/vcf/sample1.vcf.gz"
touch -t 202601011100 "$BAM" "$VCF"
touch -t 202601011202 "$summary"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-bash-newer "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-bash-newer 'Input: .*vcf/sample1\.report\.json$'
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 dropped a PyPGx summary made from unchanged inputs before the PharmCAT report"
# A BAM or VCF newer than the summary makes it stale. Step 27 stops before
# the parser and removes its earlier CYP2C19 result (here a normal one),
# so no result is left without the summary's review hold.
for input in "$VCF" "$BAM"; do
  name="cpic-stale-pypgx-${input##*.}"
  printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
  printf 'CPIC recommendations\n' > "$REC"
  touch -t 202601011203 "$input"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$name" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  output_has "$name" "PyPGx summary .* is older than its input ${input}"
  output_has "$name" 'Run step 32 again'
  if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
    fail "step 27 ran the parser with a PyPGx summary older than ${input}"
  fi
  [ ! -e "$PHENO" ] && [ ! -e "$REC" ] \
    || fail "step 27 left an earlier CYP2C19 result after refusing a PyPGx summary older than ${input}"
  touch -t 202601011100 "$input"
done
touch -t 202601011204 "$summary"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-current-pypgx "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 dropped a current PyPGx summary"

# A replaced VCF invalidates an older PharmCAT report even without step 36
# and regardless of whether step 32 just refreshed the comparison inputs.
COMPARISON="${summary%/*}/sample1_pharmcat_comparison.tsv"
mv -f "$summary" "$summary.saved"
touch -t 202601011206 "$VCF"
for mode in absent refreshed; do
  if [ "$mode" = refreshed ]; then
    mv -f "$summary.saved" "$summary"
    touch -t 202601011207 "$summary"
  fi
  name="cpic-stale-pharmcat-$mode"
  printf 'earlier CPIC output\n' > "$PHENO"
  printf 'earlier recommendations\n' > "$REC"
  printf 'earlier comparison\n' > "$COMPARISON"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$name" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  output_has "$name" 'PharmCAT report .* is older than its input VCF'
  output_has "$name" 'Run step 07 again before step 27'
  if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
    fail "step 27 ran the parser with a PharmCAT report from before the VCF"
  fi
  [ ! -e "$PHENO" ] && [ ! -e "$REC" ] && [ ! -e "$COMPARISON" ] \
    || fail "step 27 left an earlier CPIC result or comparison after refusing stale PharmCAT"
done
touch -t 202601011208 "$BASH_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-fresh-pharmcat "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 did not resume with a fresh report and a current PyPGx summary"
touch -t 202601011100 "$VCF"
touch -t 202601011203 "$BASH_JSON"
touch -t 202601011204 "$summary"

printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*2\tIntermediate Metabolizer\tnon-normal\n' > "$PHENO"
printf 'CPIC recommendations\n' > "$REC"
touch -t 202601011204 "$PHENO" "$REC"
collect_pgx
jq -e '.sections.cpic.data.genes[0].diplotype == "*1/*2"' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not read CPIC from after the selected PharmCAT report"

touch -t 202601011205 "$REPORT_JSON"
collect_pgx
jq -e '.sections.pharmcat.source == "pharmcat/sample1.report.json"
       and .sections.cpic.state == "unreadable"' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not select the newer Nextflow report after switching back"
run_expect 0 cpic-nextflow-newer "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-nextflow-newer 'Input: .*pharmcat/sample1\.report\.json$'

touch -r "$REPORT_JSON" "$BASH_JSON"
printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
collect_pgx
jq -e '.sections.pharmcat.state == "unreadable" and .sections.cpic.state == "unreadable"' \
  "$PGX_SUMMARY" > /dev/null || fail "summary used reports that tie for newest but disagree"
run_expect 1 cpic-tied-reports "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-tied-reports 'Conflicting PharmCAT reports have the same newest modification time'
[ ! -e "$PHENO" ] || fail "step 27 left an old phenotype table after refusing the tied reports"

echo "Cyrius installs hash-locked with network and runs without; step 07 passes only non-empty outside calls."
