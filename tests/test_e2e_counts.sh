#!/usr/bin/env bash
# vcf_count and awk_count in tests/e2e/lib.sh, plus red_hg002.txt in
# tests/smoke/locityper.sh: a missing, empty, or failing input must not read as
# 0 and pass a check_eq ... 0 assertion. Planted cases, no docker, no network.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
mkdir -p "${T}/work" "${T}/genome" "${T}/fixture" "${T}/cases"

expect_case() {
  local desc=$1 want_rc=$2 body=$3
  local f="${T}/cases/planted-${RANDOM}.sh" rc=0
  printf '. "%s/tests/e2e/lib.sh"\n%s\nfinish\n' "$REPO" "$body" > "$f"
  : > "${T}/notes.md"
  REPO=$REPO GENOME_DIR="${T}/genome" SAMPLE=HG002 FIXTURE_DIR="${T}/fixture" E2E_WORK="${T}/work" \
    E2E_NOTES="${T}/notes.md" bash "$f" > "${T}/out" 2>&1 || rc=$?
  if [ "$rc" = "$want_rc" ]; then
    echo "PASS: ${desc} (exit ${rc})"
  else
    echo "FAIL: ${desc} (exit ${rc}, want ${want_rc}): $(cat "${T}/out")"
    failed=1
  fi
}

# 1. vcf_count: bcftools error must fail check_eq ... 0, not mask as 0.
# shellcheck disable=SC2016  # body runs in the child shell
expect_case "vcf_count fails check_eq 0 when bcf fails" 1 \
  'bcf() { echo "Failed to open" >&2; return 1; }
check_eq "no records" "$(vcf_count bad.vcf.gz)" 0'
# shellcheck disable=SC2016  # body runs in the child shell
expect_case "vcf_count passes check_eq 0 when bcf succeeds with 0 records" 0 \
  'bcf() { return 0; }
check_eq "no records" "$(vcf_count empty.vcf.gz)" 0'
# shellcheck disable=SC2016  # body runs in the child shell
expect_case "vcf_count counts records when bcf succeeds" 0 \
  'bcf() { printf "a\nb\nc\n"; }
check_eq "three records" "$(vcf_count three.vcf.gz)" 3'

# 2. awk_count: missing, empty, or invalid awk must fail check_eq ... 0.
printf 'chrom\tpos\tflag\nchr20\t100\tclear\nchr20\t200\tflagged\n' > "${T}/sample.tsv"
: > "${T}/empty.tsv"
expect_case "awk_count fails check_eq 0 on missing file" 1 \
  "check_eq \"no rows\" \"\$(awk_count \"${T}/missing.tsv\" -F'\t' 'NR > 1')\" 0"
expect_case "awk_count fails check_eq 0 on empty file" 1 \
  "check_eq \"no rows\" \"\$(awk_count \"${T}/empty.tsv\" -F'\t' 'NR > 1')\" 0"
mkdir -p "${T}/a-dir"
expect_case "awk_count fails check_eq 0 on a directory" 1 \
  "check_eq \"no rows\" \"\$(awk_count \"${T}/a-dir\" -F'\t' 'NR > 1')\" 0"
expect_case "awk_count fails check_eq 0 on bad awk program" 1 \
  "check_eq \"no rows\" \"\$(awk_count \"${T}/sample.tsv\" '{ syntax error(')\" 0"
expect_case "awk_count passes check_eq 0 when valid file has 0 matches" 0 \
  "check_eq \"no match\" \"\$(awk_count \"${T}/sample.tsv\" -F'\t' 'NR > 1 && \$3 == \"other\"')\" 0"
expect_case "awk_count counts matching rows on valid file" 0 \
  "check_eq \"one flagged\" \"\$(awk_count \"${T}/sample.tsv\" -F'\t' 'NR > 1 && \$3 == \"flagged\"')\" 1"

# 3. tests/smoke/locityper.sh: red_hg002.txt command must fail on missing/empty red.*.fa.
LOC_CMD=$(grep 'red_hg002\.txt' "${REPO}/tests/smoke/locityper.sh")
if [ -z "$LOC_CMD" ]; then
  echo "FAIL: could not locate red_hg002.txt command in tests/smoke/locityper.sh"
  failed=1
else
  mkdir -p "${T}/loc_missing" "${T}/loc_empty" "${T}/loc_clean" "${T}/loc_hit"
  rc=0
  (cd "${T}/loc_missing" && sh -eu -c "$LOC_CMD") >/dev/null 2>&1 || rc=$?
  if [ "$rc" -ne 0 ] && [ "$(cat "${T}/loc_missing/red_hg002.txt" 2>/dev/null || true)" != "0" ]; then
    echo "PASS: locityper red_hg002 fails when red.*.fa is missing (exit ${rc})"
  else
    echo "FAIL: locityper red_hg002 masked missing red.*.fa (exit ${rc}, out=$(cat "${T}/loc_missing/red_hg002.txt" 2>/dev/null || true))"
    failed=1
  fi

  : > "${T}/loc_empty/red.CYP2D6.fa"
  rc=0
  (cd "${T}/loc_empty" && sh -eu -c "$LOC_CMD") >/dev/null 2>&1 || rc=$?
  if [ "$rc" -ne 0 ] && [ "$(cat "${T}/loc_empty/red_hg002.txt" 2>/dev/null || true)" != "0" ]; then
    echo "PASS: locityper red_hg002 fails when red.*.fa is empty (exit ${rc})"
  else
    echo "FAIL: locityper red_hg002 masked empty red.*.fa (exit ${rc}, out=$(cat "${T}/loc_empty/red_hg002.txt" 2>/dev/null || true))"
    failed=1
  fi

  printf '>HG003.1\nACGT\n' > "${T}/loc_clean/red.CYP2D6.fa"
  rc=0
  (cd "${T}/loc_clean" && sh -eu -c "$LOC_CMD") >/dev/null 2>&1 || rc=$?
  if [ "$rc" -eq 0 ] && [ "$(cat "${T}/loc_clean/red_hg002.txt")" = "0" ]; then
    echo "PASS: locityper red_hg002 writes 0 for non-HG002 haplotypes"
  else
    echo "FAIL: locityper red_hg002 on clean FASTA (exit ${rc}, out=$(cat "${T}/loc_clean/red_hg002.txt" 2>/dev/null || true))"
    failed=1
  fi

  printf '>HG003.1\nACGT\n>HG002.1\nACGT\n' > "${T}/loc_hit/red.CYP2D6.fa"
  rc=0
  (cd "${T}/loc_hit" && sh -eu -c "$LOC_CMD") >/dev/null 2>&1 || rc=$?
  if [ "$rc" -eq 0 ] && [ "$(cat "${T}/loc_hit/red_hg002.txt")" = "1" ]; then
    echo "PASS: locityper red_hg002 writes 1 when an HG002 haplotype is present"
  else
    echo "FAIL: locityper red_hg002 on HG002 FASTA (exit ${rc}, out=$(cat "${T}/loc_hit/red_hg002.txt" 2>/dev/null || true))"
    failed=1
  fi
fi

# 4. CI workflow hygiene: personal-data builds debug og; demo-pictures has no per-branch rust-cache.
if grep -q -- '--release' "${REPO}/.github/workflows/personal-data.yml"; then
  echo "FAIL: personal-data.yml still builds --release"
  failed=1
else
  echo "PASS: personal-data.yml builds debug og"
fi
if grep -q 'Swatinem/rust-cache' "${REPO}/.github/workflows/demo-pictures.yml"; then
  echo "FAIL: demo-pictures.yml still runs Swatinem/rust-cache on PRs"
  failed=1
else
  echo "PASS: demo-pictures.yml has no per-branch rust-cache"
fi

exit "$failed"
