#!/usr/bin/env bash
# Stale locks stop before running TIDDIT. A failed call removes only its
# private workspace unless the caller asks to keep it for debugging.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
cat > "${CASE_WORK}/failure-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
if [ "${2:-}" = tiddit ]; then
  while [ "$1" != -o ]; do shift; done
  prefix=$(host_path "$2")
  mkdir "${prefix}_tiddit"
  echo "intentional TIDDIT failure"
  exit 1
fi
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/failure-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/failure-hook"

step="${SCRIPTS}/04a-tiddit.sh"
out="${GENOME_DIR}/sample1/sv_tiddit"
mkdir -p "${out}/.tiddit-publish.lock" "${out}/.tiddit.legacy"
printf 'previous VCF\n' > "${out}/sample1_sv.vcf.gz"
printf 'previous index\n' > "${out}/sample1_sv.vcf.gz.tbi"
run_rc stale-lock "$step" sample1
bad=0
if [ "$RC" -ne 1 ] || ! grep -Fq "${out}/.tiddit-publish.lock" "${CASE_WORK}/stale-lock.out" || grep -qE '^run .* tiddit --sv ' "$FAKE_DOCKER_LOG"; then
  echo "FAIL: stale lock did not stop TIDDIT before starting the tool and name the lock"
  bad=1
fi
rmdir "${out}/.tiddit-publish.lock"
# Separate the stale-lock probe from checks of workspaces in the failure path.
# On a broken head the stale-lock probe may already have left a directory.
workspaces() { find "$out" -mindepth 1 -maxdepth 1 -name '.tiddit.*' -type d ! -name '.tiddit.legacy' | wc -l; }
before=$(workspaces)
run_expect 1 failed "$step" sample1
if [ "$(workspaces)" -ne "$before" ]; then
  echo "FAIL: a failed invocation left its private workspace"
  bad=1
fi
before=$(workspaces)
TIDDIT_KEEP_WORK=true run_expect 1 keep-failed "$step" sample1
if [ "$(workspaces)" -ne "$((before + 1))" ] || ! grep -q 'kept.*workspace' "${CASE_WORK}/keep-failed.out"; then
  echo "FAIL: TIDDIT_KEEP_WORK did not keep and name the failed workspace"
  bad=1
fi
[ -d "${out}/.tiddit.legacy" ] || fail "the legacy directory was removed"
[ "$(cat "${out}/sample1_sv.vcf.gz")" = 'previous VCF' ] || fail "failed call replaced the previous VCF"
[ "$(cat "${out}/sample1_sv.vcf.gz.tbi")" = 'previous index' ] || fail "failed call replaced the previous index"
[ "$bad" -eq 0 ] || fail "TIDDIT stale-lock or cleanup behavior"
