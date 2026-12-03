#!/usr/bin/env bash
# A symlinked parent must not redirect TIDDIT writes, and two calls on
# the same sample must work in separate directories.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
for sample in sample1 sample2; do seed_sample "$GENOME_DIR" "$sample"; done
use_output_hook
cat > "${CASE_WORK}/tiddit-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${2:-} ${3:-}" in
  'tiddit --sv')
    while [ "$1" != -o ]; do shift; done
    prefix=$(host_path "$2")
    mkdir "${prefix}_tiddit"
    if [ -n "${CALL_TAG:-}" ]; then
      sentinel="${prefix}_tiddit/sentinel"
      printf '%s\n' "$CALL_TAG" > "$sentinel"
      printf '%s\n' "$sentinel" > "${CASE_WORK}/${CALL_TAG}-ready"
      for ((i=0; i<200; i++)); do
        [ ! -e "${CASE_WORK}/release-${CALL_TAG}" ] || break
        sleep 0.05
      done
      [ -f "${CASE_WORK}/release-${CALL_TAG}" ]
      token=$(cat "$sentinel" 2>/dev/null || true)
      if [ "$token" != "$CALL_TAG" ]; then
        echo "LOST: $CALL_TAG workspace now holds '${token}'"
        exit 1
      fi
    fi
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "${prefix}.vcf"
    exit ;;
  'bcftools stats') printf 'SN\t0\tnumber of records:\t1\n'; exit ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tiddit-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tiddit-hook"

step="${SCRIPTS}/04a-tiddit.sh"
external="${CASE_WORK}/outside"
output="${GENOME_DIR}/sample1/sv_tiddit"
mkdir -p "${external}/sample1_tiddit" "${GENOME_DIR}/sample1/sv_tiddit/sample1_tiddit"
: > "${external}/sample1_tiddit/keep"
: > "${output}/sample1_tiddit/keep"
ln -s "$external" "${GENOME_DIR}/sample2/sv_tiddit"
mkdir -p "${external}/sample2_tiddit"
: > "${external}/sample2_tiddit/keep"
had_failure=0
run_rc linked-output "$step" sample2
if [ "$RC" -ne 2 ] || [ ! -f "${external}/sample2_tiddit/keep" ] || [ -e "${external}/sample2.vcf" ]; then
  echo "FAIL: symlinked output allowed a write outside the sample"
  had_failure=1
fi
ln -s "${GENOME_DIR}/sample1" "${GENOME_DIR}/alias"
mkdir -p "${GENOME_DIR}/sample1/aligned" "${output}/alias_tiddit"
: > "${output}/alias_tiddit/keep"
touch "${GENOME_DIR}/sample1/aligned/alias_sorted.bam"{,.bai}
run_rc linked-sample "$step" alias
if [ "$RC" -ne 2 ] || [ ! -f "${output}/alias_tiddit/keep" ] || [ -e "${output}/alias.vcf" ]; then
  echo "FAIL: symlinked sample allowed a write into another sample"
  had_failure=1
fi

wait_ready() {
  local tag=$1 pid=$2 i
  for ((i=0; i<200; i++)); do
    [ ! -s "${CASE_WORK}/${tag}-ready" ] || return 0
    kill -0 "$pid" 2>/dev/null || break
    sleep 0.05
  done
  cat "${CASE_WORK}/${tag}.out"
  fail "$tag TIDDIT call did not enter its workspace"
}
CALL_TAG=first "$step" sample1 > "${CASE_WORK}/first.out" 2>&1 &
first=$!
second=
trap 'touch "${CASE_WORK}/release-first" "${CASE_WORK}/release-second"; wait "$first" || true; if [ -n "$second" ]; then wait "$second" || true; fi' EXIT
wait_ready first "$first"
CALL_TAG=second "$step" sample1 > "${CASE_WORK}/second.out" 2>&1 &
second=$!
wait_ready second "$second"
for tag in first second; do
  sentinel=$(cat "${CASE_WORK}/${tag}-ready")
  if [ "$(cat "$sentinel" 2>/dev/null)" != "$tag" ]; then
    echo "FAIL: $tag TIDDIT call lost its workspace token"
    had_failure=1
  fi
done
for tag in second first; do
  touch "${CASE_WORK}/release-${tag}"
  if ! wait "${!tag}"; then
    cat "${CASE_WORK}/${tag}.out"
    echo "FAIL: $tag TIDDIT call could not finish"
    had_failure=1
  fi
done
trap - EXIT
if [ ! -f "${output}/sample1_tiddit/keep" ]; then
  echo "FAIL: the run touched a workspace left by an earlier version"
  had_failure=1
fi
[ "$had_failure" -eq 0 ] || fail "TIDDIT did not isolate its workspace"
if [ ! -s "${output}/sample1_sv.vcf.gz" ] || [ ! -f "${output}/sample1_sv.vcf.gz.tbi" ]; then
  fail "the published VCF or index is missing"
fi
if compgen -G "${output}/.tiddit.*" >/dev/null; then fail "a successful TIDDIT call left its private workspace"; fi
