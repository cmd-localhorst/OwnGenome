#!/usr/bin/env bash
# guard-scope.sh — does a pull request change anything the heavier Guard
# jobs read?
#
# Usage: scripts/ci/guard-scope.sh code < CHANGED
#        scripts/ci/guard-scope.sh jobs
#        scripts/ci/guard-scope.sh reads
#        scripts/ci/guard-scope.sh sources
#
#   code   reads the paths a pull request changed, one per line, and prints
#          true or false. It prints false only when every path is a page of
#          the docs: any file under docs/, or a .md file at the top,
#          and none of them is a page the jobs below read (`reads`). Any other
#          path, or no path at all, prints true. The reason goes to stderr.
#   jobs   prints the Guard jobs that skip when `code` says false: every job
#          whose `if:` in guard.yml reads needs.guard-scope.outputs.code.
#          ci-ok accepts a skip of these jobs, and of no other job.
#   reads  prints the docs pages those jobs read, sorted: every page that one
#          of their test files names, whether or not it is still tracked. When
#          one of those files names the docs directory itself, it prints "*"
#          (any page, including a deleted one) and then every tracked page.
#   sources  prints those test files: the files the skipped jobs run
#          besides og and the pipeline scripts.
#
# Why the other jobs stay: a docs page is an input of Guard's rust job (the
# cargo tests of og dev and og-live read docs/parameters.md, docs/alerts.md
# and the whole docs tree), of unit-tests (tests/test_*.sh check the pages
# against the code) and of images (no page may name an image). So they run
# on every pull request.
#
# The skipped jobs run og, the pipeline scripts and their own test files.
# og and the pipeline scripts print docs paths in their messages but do not
# open a page: the og verbs that read pages (og dev's docs, parameters and
# links checks) run in the rust job and in other workflows, and
# tests/test_guard_scope.sh checks that no pipeline script builds a path
# into docs/. The test files are the files below, and a page any of them
# names counts as read, even in a comment: that keeps the list safe without
# reading each line.
#
# Env: GUARD_REPO  the checkout (default: this script's repository)
#      GUARD_YML   the workflow (default .github/workflows/guard.yml)
set -euo pipefail
export LC_ALL=C

REPO=${GUARD_REPO:-$(cd "$(dirname "$0")/../.." && pwd)}
YML=${GUARD_YML:-${REPO}/.github/workflows/guard.yml}

die() { echo "ERROR: $*" >&2; exit 2; }

# A page of the docs: any file under docs/, or Markdown at the top of the
# repository.
is_doc() { [[ $1 == docs/* || ( $1 == *.md && $1 != */* ) ]]; }

tracked() { git -C "$REPO" ls-files "$@"; }

# having TEXT GLOB: the tracked files of GLOB that contain TEXT;
# having_line LINE GLOB: those with LINE as a whole line.
grep_tracked() {
  local files
  mapfile -t files < <(tracked "${@: -1}")
  [ "${#files[@]}" -gt 0 ] || return 0
  (cd "$REPO" && grep -l "${@:1:$#-1}" "${files[@]}") || [ $? -eq 1 ]
}
having() { grep_tracked -F -- "$1" "$2"; }
having_line() { grep_tracked -xF -- "$1" "$2"; }

# The test files of the jobs `jobs` prints, as the jobs' steps run them.
sources() {
  # fake-docker (og-musl runs two of its cases too)
  echo scripts/ci/run-fake-docker-suite.sh
  tracked tests/fake-docker
  # helper-binaries
  echo scripts/ci/check-container-helpers.sh
  echo scripts/ci/check-exec-bits.sh
  # chrome: the og-browser crate, og-live's targets that call chrome_or_skip
  echo scripts/ci/og-live-test-targets.sh
  tracked rust/crates/og-browser
  having chrome_or_skip 'rust/crates/og-live/tests/*.rs'
  # og-musl: the og-leg tests and the summary schema
  having_line '# og-leg: OG_REQUIRED' 'tests/test_*.sh'
  tracked tests/schema
  # parity: the harness, its case table and inputs, and the fixitfelix test
  echo scripts/ci/oracle-diff.sh
  echo tests/test_fixitfelix.sh
  echo tests/parity/cases.tsv
  tracked tests/parity/inputs
}

# A path to the docs directory itself, as code writes one: "$REPO/docs",
# ${ROOT}/docs/, join("docs"), 'docs', docs/*, find or ls-files docs.
DOCS_DIR='[$}/]docs/?([]"'"'"') ]|$)|["'"'"']docs/?["'"'"']|docs/\*|(find|ls-files|ls)[^|;]* docs/?( |$)'

# grep_files ARGS... -- FILES: grep in the checkout; no match is not an error.
grep_files() { (cd "$REPO" && grep "$@") || [ $? -eq 1 ]; }

reads() {
  local files pages f dir
  mapfile -t files < <(sources | sort -u)
  [ "${#files[@]}" -gt 0 ] || die "no test files found for the skipped jobs"
  for f in "${files[@]}"; do [ -f "${REPO}/${f}" ] || die "${f}, a test file of a skipped job, is missing: fix sources in $0"; done
  pages=$(tracked | while IFS= read -r f; do if is_doc "$f"; then echo "$f"; fi; done | sort -u)
  # A file that names the docs directory itself may read any page.
  dir=$(grep_files -lIE "$DOCS_DIR" -- "${files[@]}")
  if [ -n "$dir" ]; then
    echo "these test files name the docs directory, so every page counts as read:" >&2
    echo "$dir" >&2
    # "*" stands for every page, also one this pull request deletes or
    # renames, which the checkout no longer lists.
    { echo '*'; printf '%s\n' "$pages"; } | sed '/^$/d'
    return 0
  fi
  # Every page a test file names counts, tracked or not: a page the pull
  # request deletes or renames is gone from the checkout but still read.
  grep_files -ohIE '[A-Za-z0-9._/{}$-]*(docs/[A-Za-z0-9._/-]+|\.md)' -- "${files[@]}" \
    | sed -E 's#[.]$##; s#^.*[}]/##; s#^[$][A-Za-z_][A-Za-z0-9_]*/##; s#^(\.\.?/)+##' \
    | while IFS= read -r f; do if is_doc "$f"; then echo "$f"; fi; done | sort -u
}

jobs() {
  [ -f "$YML" ] || die "no workflow ${YML}"
  awk '
    /^jobs:/ { in_jobs = 1; next }
    /^[^ #]/ { in_jobs = 0 }
    in_jobs && /^  [A-Za-z0-9_-]+:[[:space:]]*$/ { job = $1; sub(/:$/, "", job); next }
    job != "" && /^    if:/ && /needs\.guard-scope\.outputs\.code/ { print job }
  ' "$YML" | sort -u
}

code() {
  local path n=0 pages
  pages=$(reads)
  while IFS= read -r path; do
    [ -n "$path" ] || continue
    n=$((n + 1))
    if ! is_doc "$path"; then
      echo "${path} is not a docs page: every Guard job runs" >&2
      echo true; return 0
    fi
    if grep -qxF -- '*' <<< "$pages" || grep -qxF -- "$path" <<< "$pages"; then
      echo "${path} is read by a test of a job that would skip: every Guard job runs" >&2
      echo true; return 0
    fi
  done
  if [ "$n" -eq 0 ]; then
    echo "no changed path: every Guard job runs" >&2
    echo true; return 0
  fi
  echo "only docs pages changed (${n}), and no skipped job reads them: $(jobs | paste -sd' ' -) skip" >&2
  echo false
}

case "${1:-}" in
  code) code ;;
  jobs) jobs ;;
  reads) reads ;;
  sources) sources | sort -u ;;
  *) die "usage: $0 code|jobs|reads|sources" ;;
esac
