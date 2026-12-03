#!/usr/bin/env bash
# changelog-fragments.sh: each pull request writes its changelog entry as its
# own file in changelog.d/, and the release joins them into CHANGELOG.md.
#
# Pull requests used to add their bullet at the top of "### Every change" in
# CHANGELOG.md. Every merge then put every other open pull request in
# conflict, and the merge of main that settled it gave each one a new head
# whose checks had to run again. A file per change never conflicts.
#
#   changelog-fragments.sh lint
#       Every fragment (changelog.d/*.md except README.md) is one or more
#       bullets as they will read under "### Every change": not empty, the
#       first line starts with "- ", and no line starts with "#" (a "## "
#       line would end the release entry). Nothing else may sit in
#       changelog.d/.
#
#   changelog-fragments.sh check [BASES]
#       The pull-request check (Lint's markdown-links job). Lints, then looks
#       at what HEAD changes since each base commit in BASES (full shas,
#       separated by spaces). A change to a user-facing file must add or
#       change a fragment. Not user-facing: CI and its scripts (.github/,
#       scripts/ci/), tests (tests/, rust/crates/*/tests/), the changelog
#       itself, and the agent and tool files listed in NOT_USER_FACING below.
#       Two ways out, both visible in the history: every commit is from a bot
#       (Renovate, Dependabot), or a commit carries the trailer
#       "Changelog: none". New bullets in CHANGELOG.md fail too, unless the
#       change also removes fragments (the release pull request that joins
#       them). With no BASES it only lints (a push to main); a manual run
#       (EVENT=workflow_dispatch) with no BASES fails, so a dispatched run
#       cannot pass without looking for the fragment.
#
#   changelog-fragments.sh join
#       At release, before the version bump: puts every fragment under
#       "### Every change" of the "## Unreleased" entry, newest first (the
#       commit that added it), and removes the fragments with git rm.
#       check-release.sh tag refuses a tag whose tree still holds fragments.
#
# --repo DIR runs against another git work tree (the tests plant one); the
# default is the checkout this script is in.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
if [ "${1:-}" = --repo ]; then ROOT=${2:?--repo needs a directory}; shift 2; fi
MODE=${1:-}
shift || true
DIR=changelog.d

# Paths whose change needs no fragment, as one extended regular expression.
NOT_USER_FACING='^(\.github/|scripts/ci/|tests/|rust/crates/[^/]+/tests/|changelog\.d/|\.beads/|\.agents/|\.claude/|\.codex/)|^(CHANGELOG\.md|AGENTS\.md|CLAUDE\.md|ROADMAP\.md|renovate\.json|\.coderabbit\.yaml|\.ghost-portfolio\.yml|\.gitattributes|\.gitignore|\.gitleaksignore|\.nf-core\.yml|\.shellcheckrc)$'

die() { echo "ERROR: $*" >&2; exit 1; }
g() { git -C "$ROOT" "$@"; }
indent() { local l; while IFS= read -r l; do printf '  %s\n' "$l"; done; }

# fragments: the fragment paths in the work tree, sorted, one per line.
fragments() {
  local f
  shopt -s nullglob
  for f in "${ROOT}/${DIR}"/*.md; do
    [ "${f##*/}" = README.md ] || printf '%s\n' "${DIR}/${f##*/}"
  done
}

lint() {
  local f bad=0 n=0 other
  [ -d "${ROOT}/${DIR}" ] || die "${DIR}/ is missing: it holds the changelog fragments and their README.md"
  other=$(find "${ROOT}/${DIR}" -mindepth 1 ! -name '*.md' -print | sed "s|^${ROOT}/||")
  if [ -n "$other" ]; then
    echo "NOT A FRAGMENT (only .md files belong in ${DIR}/):"
    indent <<< "$other"
    bad=1
  fi
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    n=$((n + 1))
    if [ -z "$(tr -d '[:space:]' < "${ROOT}/${f}")" ]; then
      echo "EMPTY: ${f}"; bad=1; continue
    fi
    if ! sed '/[^[:space:]]/,$!d' "${ROOT}/${f}" | head -n 1 | grep -q '^- '; then
      echo "NOT A BULLET: ${f} must start with '- ', as a line under '### Every change' does"; bad=1
    fi
    if grep -n '^#' "${ROOT}/${f}" > /dev/null; then
      echo "HEADING: ${f} has a line starting with '#'; a '## ' line would end the release entry"; bad=1
    fi
  done < <(fragments)
  [ "$bad" = 0 ] || die "fix the fragments above (${DIR}/README.md says what one holds)"
  echo "OK: ${n} fragment(s) in ${DIR}/ read as changelog bullets"
}

# check_base BASE: what HEAD changes since BASE needs a fragment, or a way out.
check_base() {
  local BASE=$1 changed user added emails bullets
  [[ "$BASE" =~ ^[0-9a-f]{40}$ ]] || die "the base must be a full commit sha (the value is not echoed)"
  g merge-base --is-ancestor "$BASE" HEAD || die "${BASE} is not an ancestor of HEAD"
  changed=$(g diff --name-only "$BASE" HEAD) || die "could not list the files changed since ${BASE}"
  # New bullets in CHANGELOG.md belong in a fragment. Only the release pull
  # request, which removes the fragments it joins, adds bullets there; a
  # correction of an existing bullet adds none.
  if grep -qxF CHANGELOG.md <<< "$changed" \
    && ! g diff --name-only --diff-filter=D "$BASE" HEAD -- "${DIR}/" | grep -vxF "${DIR}/README.md" | grep -q .; then
    bullets=$(g diff -U0 "$BASE" HEAD -- CHANGELOG.md | awk '/^\+- /{n++} /^-- /{n--} END{print n+0}')
    [ "$bullets" -le 0 ] \
      || die "this change adds ${bullets} bullet(s) to CHANGELOG.md: move them to a fragment, ${DIR}/<branch-name>.md, and leave CHANGELOG.md as main has it (${DIR}/README.md)"
  fi
  user=$(grep -vE "$NOT_USER_FACING" <<< "$changed" || true)
  if [ -z "$user" ]; then
    echo "OK: no user-facing file changed since ${BASE}, so no fragment is needed"
    return 0
  fi
  added=$(g diff --name-only --diff-filter=AM "$BASE" HEAD -- "${DIR}/" | grep -vxF "${DIR}/README.md" || true)
  if [ -n "$added" ]; then
    echo "OK: the user-facing change since ${BASE} comes with its fragment:"
    indent <<< "$added"
    return 0
  fi
  emails=$(g log --no-merges --format=%ae "${BASE}..HEAD")
  if [ -n "$emails" ] && ! grep -vqE '\[bot\]@users\.noreply\.github\.com$' <<< "$emails"; then
    echo "OK: every commit since ${BASE} is from a bot (dependency update), so no fragment is needed"
    return 0
  fi
  if g log --no-merges --format='%(trailers:key=Changelog,valueonly)' "${BASE}..HEAD" | grep -qix '[[:space:]]*none[[:space:]]*'; then
    echo "OK: a commit since ${BASE} says 'Changelog: none'"
    return 0
  fi
  echo "These user-facing files changed since ${BASE}:"
  indent <<< "$user"
  die "add a fragment: a new file ${DIR}/<branch-name>.md holding this change's bullet, as it will read under '### Every change' in CHANGELOG.md (see ${DIR}/README.md). Do not edit CHANGELOG.md for it. A change no user would notice may instead carry the commit trailer 'Changelog: none'."
}

case "$MODE" in
  lint)
    [ $# -eq 0 ] || die "lint takes no argument"
    lint
    ;;

  check)
    BASES=${1:-}
    [ $# -le 1 ] || die "check takes one argument: the base commit(s), separated by spaces"
    lint
    if [ -z "$BASES" ]; then
      # A pull request always has a base. A manual run must name one, or a
      # dispatched run would pass without looking for the fragment.
      [ "${EVENT:-}" != workflow_dispatch ] \
        || die "a manual run checks a branch against a base: dispatch with -f pr_base=<full sha of upstream main>"
      echo "OK: no base commit (a push to main), so only the fragments were checked"
      exit 0
    fi
    for BASE in $BASES; do check_base "$BASE"; done
    ;;

  join)
    [ $# -eq 0 ] || die "join takes no argument"
    lint
    log=${ROOT}/CHANGELOG.md
    [ -f "$log" ] || die "no CHANGELOG.md"
    grep -qx '## Unreleased' "$log" || die "CHANGELOG.md has no '## Unreleased' entry to join the fragments into"
    list=$(mktemp)
    block=$(mktemp)
    trap 'rm -f "$list" "$block"' EXIT
    while IFS= read -r f; do
      [ -n "$f" ] || continue
      t=$(g log --diff-filter=A --format=%ct -1 -- "$f")
      [ -n "$t" ] || die "${f} is not committed: commit it first, so its place in the list is the commit that added it"
      printf '%s\t%s\n' "$t" "$f"
    done < <(fragments) | sort -t $'\t' -k1,1nr -k2,2 > "$list"
    n=$(grep -c . "$list" || true)
    if [ "$n" = 0 ]; then
      echo "OK: no fragments to join"
      exit 0
    fi
    while IFS=$'\t' read -r _ f; do
      sed '/[^[:space:]]/,$!d' "${ROOT}/${f}" | awk '{ lines[NR] = $0 } /[^[:space:]]/ { last = NR } END { for (i = 1; i <= last; i++) print lines[i] }'
    done < "$list" > "$block"
    # Insert the block after "### Every change" inside the Unreleased entry,
    # or open that heading at the end of the entry.
    awk -v blockfile="$block" '
      function emit(   line) { while ((getline line < blockfile) > 0) print line; close(blockfile); done = 1 }
      # The Unreleased entry ends without "### Every change": open it there.
      inside && /^## / { if (!done) { print "### Every change"; print ""; emit(); print "" } inside = 0 }
      # Just after the heading: one blank line, then the block, then the
      # older bullets.
      after { after = 0; print ""; emit(); if ($0 != "") print; next }
      { print }
      $0 == "## Unreleased" { inside = 1; next }
      inside && $0 == "### Every change" && !done { after = 1 }
      END {
        if (after) { print ""; emit() }
        else if (inside && !done) { print ""; print "### Every change"; print ""; emit() }
      }
    ' "$log" > "${log}.new"
    mv "${log}.new" "$log"
    while IFS=$'\t' read -r _ f; do g rm -q -- "$f"; done < "$list"
    echo "OK: joined ${n} fragment(s) into CHANGELOG.md under '## Unreleased' / '### Every change', newest first, and removed them with git rm"
    ;;

  *)
    die "usage: $0 [--repo DIR] {lint | check [BASE] | join}"
    ;;
esac
