#!/usr/bin/env bash
# scripts/ci/guard-scope.sh lets a pull request that changes only docs pages
# skip five Guard jobs, and ci-ok trusts it. So a wrong answer would let a
# change merge with checks that never ran. This test plants each way it
# could go wrong:
#   - a Rust, script or workflow change, a Markdown file outside docs/ and
#     the top, or no change at all must run every job (code=true); only
#     files under docs/ and .md files at the top give code=false;
#   - a page a skipped job's test file names, and every page once such a
#     file names the docs directory itself, must run every job;
#   - jobs must list exactly the jobs whose if: reads the scope output, each
#     of which needs guard-scope, and ci-ok must need guard-scope;
#   - every script or test file a skipped job's steps name must be one of
#     the files guard-scope reads (or the pipeline code checked below);
#   - no pipeline script builds a path into docs/ (it would read a page).
# Then the same checks on the real guard.yml and checkout.
set -euo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/guard-scope.sh"
YML="${REPO}/.github/workflows/guard.yml"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# code REPO PATHS...: the scope's answer for these changed paths.
code() { local r=$1; shift; printf '%s\n' "$@" | GUARD_REPO=$r "$S" code 2> /dev/null; }
expect_code() {  # expect_code WANT WHAT REPO PATHS...
  local want=$1 what=$2 got
  shift 2
  got=$(code "$@") || got="exit $?"
  if [ "$got" = "$want" ]; then ok "${what}: code=${got}"; else bad "${what}: code=${got}, want ${want}"; fi
}

# A small checkout: two pages, a top README, a skipped job's test file that
# names one page, and the files guard-scope expects to find.
T="${WORK}/repo"
mkdir -p "$T"/{docs/results,tests/fake-docker,tests/schema,tests/parity/inputs,scripts/ci,rust/crates/og-browser/src,rust/crates/og-live/tests,rust/og/src}
for f in scripts/ci/run-fake-docker-suite.sh scripts/ci/check-container-helpers.sh scripts/ci/check-exec-bits.sh \
  scripts/ci/og-live-test-targets.sh scripts/ci/oracle-diff.sh tests/test_fixitfelix.sh tests/parity/cases.tsv \
  tests/parity/inputs/a.tsv tests/schema/s.json rust/crates/og-browser/src/lib.rs rust/og/src/main.rs; do
  echo x > "${T}/${f}"
done
echo '# a page' > "${T}/docs/a.md"
echo '# read' > "${T}/docs/read.md"
echo '# nested' > "${T}/docs/results/b.md"
echo '# top' > "${T}/README.md"
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'grep -q x "${REPO_ROOT}/docs/read.md"' > "${T}/tests/fake-docker/case.sh"
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'cmp "$REPO/docs/pic.png" out.png' > "${T}/tests/fake-docker/pic.sh"
echo x > "${T}/docs/pic.png"
git -C "$T" init -q && git -C "$T" add -A

expect_code false 'a docs page' "$T" docs/a.md
expect_code false 'a nested docs page and the top README' "$T" docs/results/b.md README.md
expect_code false 'a deleted docs page (only its path is left)' "$T" docs/gone.md
expect_code true  'control: a Rust change' "$T" rust/og/src/main.rs
expect_code true  'control: a docs page with a Rust change' "$T" docs/a.md rust/og/src/main.rs
expect_code true  'a script' "$T" scripts/ci/oracle-diff.sh
expect_code true  'a workflow' "$T" .github/workflows/guard.yml
expect_code false 'a file under docs/ that is not Markdown' "$T" docs/requirements-docs.txt
expect_code true  'Markdown outside docs/ and the top' "$T" tests/parity/README.md
expect_code true  'no changed path' "$T"
expect_code true  'a page a skipped job reads' "$T" docs/a.md docs/read.md
expect_code true  'a non-Markdown docs file a skipped job reads' "$T" docs/pic.png

# Every page counts as read once a test file names the docs directory.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'for f in "$REPO/docs"/*.md; do grep -q x "$f"; done' > "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code true 'any page, when a skipped job walks docs/' "$T" docs/a.md
rm "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code false 'the same page once the walker is gone' "$T" docs/a.md

# A page a skipped job reads still counts when the pull request deletes or
# renames it, so the checkout no longer lists it.
git -C "$T" rm -q -f docs/read.md
expect_code true  'a deleted page a skipped job reads' "$T" docs/read.md
expect_code true  'a renamed page a skipped job reads' "$T" docs/read.md docs/renamed.md
echo "# read" > "${T}/docs/read.md"; git -C "$T" add docs/read.md
# A path written with ../ in front still names the page.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'grep -q x ../docs/up.md' > "${T}/tests/fake-docker/up.sh"
echo '# up' > "${T}/docs/up.md"
git -C "$T" add -A
expect_code true  'a page a skipped job reads as ../docs/' "$T" docs/up.md
# With a walker of docs/, a deleted page counts as read too.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'for f in "$REPO/docs"/*.md; do grep -q x "$f"; done' > "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code true  'a deleted page, when a skipped job walks docs/' "$T" docs/gone.md
rm "${T}/tests/fake-docker/walk.sh" "${T}/tests/fake-docker/up.sh"
git -C "$T" add -A

# A test file guard-scope expects that is gone must fail, not pass.
git -C "$T" rm -q --cached scripts/ci/oracle-diff.sh && rm "${T}/scripts/ci/oracle-diff.sh"
if out=$(code "$T" docs/a.md); then bad "a missing test file of a skipped job gave code=${out}"; else ok "a missing test file of a skipped job fails"; fi

# jobs: a job whose if: reads the output is listed, one that does not is not.
cat > "${WORK}/guard.yml" <<'EOF'
on:
  push:
jobs:
  guard-scope:
    runs-on: ubuntu-latest
  heavy:
    needs: guard-scope
    if: ${{ !cancelled() && needs.guard-scope.outputs.code != 'false' }}
  light:
    runs-on: ubuntu-latest
EOF
got=$(GUARD_YML="${WORK}/guard.yml" "$S" jobs)
if [ "$got" = heavy ]; then ok "jobs lists the job whose if: reads the scope"; else bad "jobs printed '${got}', want heavy"; fi

# The real guard.yml: the five jobs, each needing guard-scope, and ci-ok.
want='chrome fake-docker helper-binaries og-musl parity'
got=$("$S" jobs | paste -sd' ' -)
if [ "$got" = "$want" ]; then ok "the jobs that skip on a docs-only change: ${got}"; else bad "jobs: '${got}', want '${want}'"; fi
# block JOB: the lines of JOB in guard.yml, comments left out.
block() { awk -v j="  $1:" '$0 == j { p = 1; next } p && /^  [A-Za-z0-9_-]+:[[:space:]]*$/ { p = 0 } p && !/^[[:space:]]*#/' "$YML"; }
for j in $("$S" jobs) ci-ok; do
  if block "$j" | grep -qE '^    needs: (guard-scope|\[([a-z-]+, )*guard-scope[],])'; then ok "${j} needs guard-scope"; else bad "${j} does not need guard-scope"; fi
done

# Every script or test file a skipped job's steps name is a file guard-scope
# reads, or pipeline code (scripts/ outside scripts/ci, checked below).
sources=$("$S" sources)
for j in $("$S" jobs); do
  while IFS= read -r p; do
    p=${p#../}
    case $p in
      *'*'*) continue ;;   # the og-leg glob: its files are the og-leg tests
      scripts/ci/*|tests/*) ;;
      scripts/*) continue ;;   # pipeline code
    esac
    git -C "$REPO" ls-files --error-unmatch -- "$p" > /dev/null 2>&1 || continue   # a planted probe
    if grep -qxF -- "$p" <<< "$sources"; then ok "${j}: ${p} is a file guard-scope reads"; else bad "${j} runs ${p}, which guard-scope.sh sources does not list"; fi
  done < <(block "$j" | grep -oE '(\.\./)?(scripts|tests)/[A-Za-z0-9._/*-]+' | sort -u)
done

# No pipeline script, helper or module builds a path into docs/: they only
# print doc paths in messages. A planted reader must be caught.
DOCS_PATH='[$}]/docs\b|[$][A-Za-z_]+/docs\b|["'"'"']docs/?["'"'"']|docs/\*|(find|ls-files|ls)[^|;]* docs/?( |$)'
readers() { grep -nIE "$DOCS_PATH" -- "$@" || [ $? -eq 1 ]; }
# shellcheck disable=SC2016  # planted text, never expanded here
printf '%s\n' 'grep -q x "${REPO}/docs/getting-started.md"' > "${WORK}/planted.sh"
if [ -n "$(readers "${WORK}/planted.sh")" ]; then ok "control: a planted pipeline reader is caught"; else bad "a planted pipeline reader was not caught"; fi
mapfile -t pipeline < <(cd "$REPO" && git ls-files scripts bin modules workflows conf main.nf nextflow.config | grep -v '^scripts/ci/')
found=$(cd "$REPO" && readers "${pipeline[@]}")
if [ -z "$found" ]; then ok "no pipeline file builds a path into docs/ (${#pipeline[@]} files)"; else bad "pipeline files that read docs pages, so a skipped job may read them:"; echo "$found"; fi

# The real checkout: a Rust change runs every job, a page no skipped job
# reads lets them skip, and a page one reads does not.
expect_code true  'real checkout, control: a Rust change' "$REPO" rust/og/src/main.rs
expect_code false 'real checkout: docs/index.md and CHANGELOG.md' "$REPO" docs/index.md CHANGELOG.md
expect_code true  'real checkout: docs/getting-started.md (a fake-docker case reads it)' "$REPO" docs/getting-started.md

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All guard-scope checks passed."
