#!/usr/bin/env bash
# A container killed for memory (exit 137, the SIGKILL of the kernel's
# out-of-memory killer) is reported, never swallowed:
#   1. run_in (scripts/lib/common.sh) prints one ERROR line naming the step,
#      the image, the --memory limit of the call and "out of memory", and
#      returns 137. A step under set -e used to stop with no word in its log.
#      Controls: exit 1 and exit 0 print no such line; a -m in the tool's own
#      arguments is not taken for the limit; an image that is no *_IMAGE of
#      versions.env is named "a container", with no limit.
#   2. scripts/53-locityper.sh writes its table and then exits 137 (or 143)
#      when Locityper is killed. It used to write the kill into the table
#      and exit 0, so whoever ran it saw a step that passed.
#      Controls: Locityper exiting 1 (an error, not a kill) and 0 still end
#      the step with 0 and the table.
# The fake docker runs nothing: a hook (FAKE_DOCKER_RUN_HOOK) gives each
# container the exit code the case asks for, and writes og locityper
# report's table.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

HOOK="${CASE_WORK}/hook.sh"
cat > "$HOOK" <<'SH'
#!/usr/bin/env bash
# The container's command: og locityper report writes a one-row table at
# --out (a /genome path, mapped back to GENOME_DIR); Locityper (bash -c) and
# every other tool exit with HOOK_RC.
shift
if [ "${1:-}" = /pgp-bin/og ]; then
  out=""
  while [ $# -gt 0 ]; do case "$1" in --out) out=$2; shift ;; esac; shift; done
  out="${GENOME_DIR}${out#/genome}"
  printf 'locus\tregion\tstatus\tgenotype\thaplotype_1\thaplotype_2\tquality\ttotal_reads\tunexplained_reads\tweighted_distance\twarnings\tfilter\treason\n' > "$out"
  printf 'CYP2D6\tchr22:42122285-42152960\tnot called\t.\t.\t.\t.\t.\t.\t.\t.\t.\tLocityper stopped\n' >> "$out"
  exit 0
fi
exit "${HOOK_RC:-0}"
SH
chmod +x "$HOOK"
export FAKE_DOCKER_RUN_HOOK="$HOOK"

# --- 1. run_in ------------------------------------------------------------------
STEP="${CASE_WORK}/oom-step.sh"
cat > "$STEP" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
SAMPLE=sample1
. "${REPO_ROOT}/scripts/lib/common.sh"
# shellcheck disable=SC2086  # MEM_OPT is one or two words
run_in --cpus 2 ${MEM_OPT:---memory 3g} "${IMG:-$BCFTOOLS_IMAGE}" bcftools view -m 2 -o /genome/sample1/x.vcf /genome/sample1/vcf/sample1.vcf.gz
echo "after the container"
SH
chmod +x "$STEP"
BCFTOOLS_IMAGE=$(sed -n 's/^BCFTOOLS_IMAGE="\([^"]*\)".*/\1/p' "${REPO_ROOT}/versions.env")
[ -n "$BCFTOOLS_IMAGE" ] || fail "cannot read BCFTOOLS_IMAGE from versions.env"
IMG_RE=$(printf '%s' "$BCFTOOLS_IMAGE" | sed 's/[][\.*^$+?(){}|/]/\\&/g')

HOOK_RC=137 run_rc kill137 "$STEP"
expect_rc kill137 137
output_has kill137 "^ERROR: oom-step\.sh: the container of ${IMG_RE} was killed \(exit 137\), most likely out of memory \(its --memory limit of 3g, "
output_lacks kill137 'after the container'
[ "$(grep -c '^ERROR' "${CASE_WORK}/kill137.out")" -eq 1 ] || fail "kill137: not exactly one ERROR line"
HOOK_RC=137 MEM_OPT=--memory=5g run_rc kill137eq "$STEP"
expect_rc kill137eq 137
output_has kill137eq 'its --memory limit of 5g, '
HOOK_RC=137 MEM_OPT=--init run_rc kill137nomem "$STEP"
expect_rc kill137nomem 137
output_has kill137nomem 'most likely out of memory \(its --memory limit, '
output_lacks kill137nomem 'limit of'
HOOK_RC=137 IMG=example/tool:1.0 run_rc kill137other "$STEP"
expect_rc kill137other 137
output_has kill137other '^ERROR: oom-step\.sh: a container was killed \(exit 137\), most likely out of memory \(its --memory limit, '
HOOK_RC=1 run_rc fail1 "$STEP"
expect_rc fail1 1
output_lacks fail1 'out of memory'
HOOK_RC=0 run_rc ok0 "$STEP"
expect_rc ok0 0
output_has ok0 'after the container'
output_lacks ok0 '^ERROR'
echo "PASS run_in names the step, the image, its limit and out of memory on exit 137, and only then"

# --- 2. step 53 -----------------------------------------------------------------
PANEL=$(sed -n 's/^LOCITYPER_PANEL_VERSION="\([^"]*\)".*/\1/p' "${REPO_ROOT}/versions.env")
[ -n "$PANEL" ] || fail "cannot read LOCITYPER_PANEL_VERSION from versions.env"
REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
DATA="${GENOME_DIR}/reference/locityper-${PANEL}"
mkdir -p "$DATA"
rm -f "$REF"
printf '>chr1\nACGT\n' > "$REF"
printf 'chr1\t4\t6\t4\t5\n' > "${REF}.fai"
echo x > "${DATA}/counts.jf"
printf 'chr22\t42122285\t42152960\tCYP2D6\n' > "${DATA}/loci.bed"
command -v sha256sum >/dev/null 2>&1 || fail "no sha256sum on this machine"
printf 'fai=%s fasta=%s image=x panel=y loci=z\n' "$(sha256sum "${REF}.fai" | cut -d' ' -f1)" "$(sha256sum "$REF" | cut -d' ' -f1)" > "${DATA}/DONE"
TABLE="${GENOME_DIR}/sample1/locityper/sample1_locityper.tsv"

step53() {
  HOOK_RC=$2 run_rc "$1" env HOME="${CASE_WORK}/home53" LOCITYPER_MEM=8 bash "${SCRIPTS}/53-locityper.sh" sample1
}
step53 l137 137
expect_rc l137 137
[ -s "$TABLE" ] || fail "l137: no table written before the step failed"
output_has l137 '^Table: '
output_has l137 '^ERROR: 53-locityper\.sh: the container of [^ ]*locityper[^ ]* was killed \(exit 137\), most likely out of memory \(its --memory limit of [0-9]+g, '
output_has l137 '^ERROR: 53-locityper\.sh: Locityper was killed \(exit 137\), most likely out of memory, so the loci it did not finish read "not called"'
output_has l137 "Run this step again with LOCITYPER_MEM above 8 \\(GiB, at most what docker has\\), or run step 53 through run-all\\.sh"
step53 l143 143
expect_rc l143 143
[ -s "$TABLE" ] || fail "l143: no table written before the step failed"
output_has l143 '^ERROR: 53-locityper\.sh: Locityper was killed \(exit 143\), so the loci'
output_lacks l143 'out of memory'
output_lacks l143 "LOCITYPER_MEM above"
step53 l1 1
expect_rc l1 0
[ -s "$TABLE" ] || fail "l1: no table"
output_lacks l1 '^ERROR'
step53 l0 0
expect_rc l0 0
output_lacks l0 '^ERROR'
echo "PASS step 53 writes its table and fails with Locityper's code on a kill, and passes on an error or success"
