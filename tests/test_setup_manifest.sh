#!/usr/bin/env bash
# The end-check harness compares a new installation with the supplied reference.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
export TEST_OG=${OG:-$root/bin/og}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/reference"
printf 'installed\n' > "$work/reference/probe"
"$TEST_OG" dev install-manifest "$work/reference" > "$work/reference.tsv"
cat > "$work/og" <<'SHIM'
#!/usr/bin/env bash
set -eu
case "$*" in
  'setup install --everything '*)
    printf '%s\n' "${TEST_CONTENT:-installed}" > "$4/probe" ;;
  'setup check')
    test -f "$GENOME_DIR/probe"
    test "${TEST_CHECK_FAIL:-0}" = 0 ;;
  'dev install-manifest '*) exec "$TEST_OG" "$@" ;;
  *) exit 23 ;;
esac
SHIM
chmod +x "$work/og"
export OG="$work/og"
"$root/tests/setup/ab.sh" "$work/reference.tsv" "$work/pass" --everything
if TEST_CONTENT=changed "$root/tests/setup/ab.sh" "$work/reference.tsv" "$work/diff" --everything; then
  echo 'FAIL: the manifest comparison accepted different bytes' >&2
  exit 1
fi
grep -q $'^DIFF\tcontent\tprobe\t' "$work/diff/compare.log"
if TEST_CHECK_FAIL=1 "$root/tests/setup/ab.sh" "$work/reference.tsv" "$work/check" --everything; then
  echo 'FAIL: an unsuccessful setup check passed' >&2
  exit 1
fi
