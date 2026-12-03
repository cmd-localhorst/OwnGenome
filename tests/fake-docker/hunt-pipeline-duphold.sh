#!/usr/bin/env bash
# scripts/15-duphold.sh must map MANTA_VCF through cpath instead of sed, so a
# GENOME_DIR containing "|" or regex metacharacters like "[1]" works cleanly.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/gen|me[1]"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/sample1/manta/results/variants"
printf '##fileformat=VCFv4.1\n' | gzip -c > "${GENOME_DIR}/sample1/manta/results/variants/diploidSV.vcf.gz"

cat > "${CASE_WORK}/duphold-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
shift   # the image
host() { printf '%s%s' "${GENOME_DIR:?}" "${1#/genome}"; }
case "${1:-}" in
  duphold)
    shift
    vcf="" out=""
    while [ $# -gt 0 ]; do
      case "$1" in
        -v) vcf=$2; shift ;;
        -o) out=$2; shift ;;
      esac
      shift
    done
    printf '%s\n' "$vcf" > "${CASE_WORK:?}/duphold-vcf-arg"
    mkdir -p "$(dirname "$(host "$out")")"
    printf '##fileformat=VCFv4.1\n' > "$(host "$out")"
    ;;
  bcftools)
    shift
    if [ "${1:-}" = view ]; then
      out=""
      while [ $# -gt 0 ]; do
        case "$1" in
          -o) out=$2; shift ;;
        esac
        shift
      done
      if [ -n "$out" ]; then
        mkdir -p "$(dirname "$(host "$out")")"
        printf '##fileformat=VCFv4.1\n' > "$(host "$out")"
      fi
    elif [ "${1:-}" = index ]; then
      target="${*: -1}"
      : > "$(host "$target").tbi"
    fi
    ;;
esac
HOOK
chmod +x "${CASE_WORK}/duphold-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/duphold-hook"

run_expect 0 duphold-special-dir "${SCRIPTS}/15-duphold.sh" sample1
GOT_VCF=$(cat "${CASE_WORK}/duphold-vcf-arg" 2>/dev/null || true)
[ "$GOT_VCF" = "/genome/sample1/manta/results/variants/diploidSV.vcf.gz" ] \
  || fail "scripts/15-duphold.sh passed wrong -v path for special GENOME_DIR: ${GOT_VCF}"

# Also check the manta2/ fallback with the same special GENOME_DIR
rm -rf "${GENOME_DIR}/sample1/manta" "${CASE_WORK}/duphold-vcf-arg"
mkdir -p "${GENOME_DIR}/sample1/manta2/results/variants"
printf '##fileformat=VCFv4.1\n' | gzip -c > "${GENOME_DIR}/sample1/manta2/results/variants/diploidSV.vcf.gz"

run_expect 0 duphold-manta2-special-dir "${SCRIPTS}/15-duphold.sh" sample1
GOT_VCF2=$(cat "${CASE_WORK}/duphold-vcf-arg" 2>/dev/null || true)
[ "$GOT_VCF2" = "/genome/sample1/manta2/results/variants/diploidSV.vcf.gz" ] \
  || fail "scripts/15-duphold.sh passed wrong -v path for manta2 fallback: ${GOT_VCF2}"
