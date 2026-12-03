#!/usr/bin/env bash
# Pause one publisher after its VCF rename. Without the common lock, the
# other publisher completes and the first leaves its index beside that VCF.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
cat > "${CASE_WORK}/publish-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${2:-} ${3:-}" in
  'tiddit --sv'|'bcftools view')
    kind=$2
    while [ "$1" != -o ]; do shift; done
    target=$(host_path "$2")
    if [ "$kind" = tiddit ]; then
      printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "${target}.vcf"
    else
      printf '%s\n' "$CALL_TAG" | gzip -c > "$target"
    fi ;;
  'bcftools index')
    target=$(host_path "${*: -1}")
    printf '%s\n' "$CALL_TAG" > "${target}.tbi" ;;
  'bcftools stats') printf 'SN\t0\tnumber of records:\t1\n' ;;
esac
HOOK
chmod +x "${CASE_WORK}/publish-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/publish-hook"
mkdir "${CASE_WORK}/shims"
REAL_MV=$(command -v mv)
REAL_MKDIR=$(command -v mkdir)
export REAL_MV REAL_MKDIR

cat > "${CASE_WORK}/shims/mv" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
"$REAL_MV" "$@"
if [ "$CALL_TAG" = first ] && [ "${*: -1}" = ./sample1_sv.vcf.gz ]; then
  touch "${CASE_WORK}/first-vcf"
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/release-first" ] || exit 0
    sleep 0.05
  done
  exit 1
fi
SHIM
cat > "${CASE_WORK}/shims/mkdir" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
if "$REAL_MKDIR" "$@"; then exit 0; else rc=$?; fi
if [ "${CALL_TAG:-}" = second ] && [[ "${*: -1}" == *tiddit-publish.lock* ]]; then
  touch "${CASE_WORK}/second-blocked"
fi
exit "$rc"
SHIM
chmod +x "${CASE_WORK}/shims/mv" "${CASE_WORK}/shims/mkdir"
export PATH="${CASE_WORK}/shims:${PATH}"

wait_for() {
  local i
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/$1" ] && [ ! -e "${CASE_WORK}/${2:-unused}" ] || return 0
    sleep 0.05
  done
  fail "timed out waiting for $*"
}
step="${SCRIPTS}/04a-tiddit.sh"
CALL_TAG=first "$step" sample1 > "${CASE_WORK}/first.out" 2>&1 &
first=$!
second=
trap 'touch "${CASE_WORK}/release-first"; wait "$first" || true; if [ -n "$second" ]; then wait "$second" || true; fi' EXIT
wait_for first-vcf
(
  CALL_TAG=second "$step" sample1 > "${CASE_WORK}/second.out" 2>&1
  touch "${CASE_WORK}/second-done"
) &
second=$!
# A real contender waits for the lock. With the lock removed, it publishes
# the whole second pair while the first is still stopped between renames.
wait_for second-blocked second-done
touch "${CASE_WORK}/release-first"
wait "$first" || { cat "${CASE_WORK}/first.out"; fail "first publisher failed"; }
wait "$second" || { cat "${CASE_WORK}/second.out"; fail "second publisher failed"; }
trap - EXIT

vcf="${GENOME_DIR}/sample1/sv_tiddit/sample1_sv.vcf.gz"
vcf_tag=$(gzip -dc "$vcf")
index_tag=$(cat "${vcf}.tbi")
[ "$vcf_tag" = "$index_tag" ] || fail "mixed TIDDIT pair: VCF from $vcf_tag, index from $index_tag"
[ "$vcf_tag" = second ] || fail "the waiting publisher did not publish its pair"
