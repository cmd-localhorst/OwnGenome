#!/usr/bin/env bash
# scripts/04-manta.sh must pass -g 16 to runWorkflow.py so Manta pyflow respects
# the container's --memory 16g cap instead of reading host /proc/meminfo.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

cat > "${CASE_WORK}/manta-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
shift   # the image
host() { printf '%s%s' "${GENOME_DIR:?}" "${1#/genome}"; }
case "${1##*/}" in
  configManta.py)
    run_dir=""
    while [ $# -gt 1 ]; do
      if [ "$1" = "--runDir" ]; then run_dir=$2; fi
      shift
    done
    d=$(host "$run_dir")
    mkdir -p "$d"
    : > "${d}/runWorkflow.py"
    ;;
  runWorkflow.py)
    printf '%s\n' "$*" > "${CASE_WORK:?}/manta-run-args"
    d="$(dirname "$(host "$1")")/results/variants"
    mkdir -p "$d"
    for f in diploidSV candidateSV candidateSmallIndels; do
      printf '##fileformat=VCFv4.1\n' | gzip -c > "${d}/${f}.vcf.gz"
      : > "${d}/${f}.vcf.gz.tbi"
    done
    ;;
esac
HOOK
chmod +x "${CASE_WORK}/manta-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/manta-hook"

run_expect 0 manta-mem-cap "${SCRIPTS}/04-manta.sh" sample1
MANTA_ARGS=$(cat "${CASE_WORK}/manta-run-args" 2>/dev/null || true)
case " ${MANTA_ARGS} " in
  *" -g 16 "*) ;;
  *) fail "scripts/04-manta.sh did not pass -g 16 to runWorkflow.py (got: ${MANTA_ARGS})" ;;
esac
