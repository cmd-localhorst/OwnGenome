#!/usr/bin/env bash
# scripts/ci/changelog-fragments.sh on planted trees.
#   lint:  an empty fragment, one that does not start with "- ", one with a
#          "#" line, and a file that is not .md fail; good fragments pass.
#   check: a user-facing change with no fragment fails, also when it edits
#          CHANGELOG.md instead; with a fragment it passes; a change only to
#          CI, tests or the changelog passes; a commit trailer
#          "Changelog: none" passes; bot-only commits pass, also under
#          GitHub's merge commit, but a human commit among them fails; no base
#          only lints, but a manual run with no base fails; every base counts;
#          a new CHANGELOG.md bullet fails even with a fragment, a correction
#          of an old one passes, and the release join may add bullets.
#   join:  fragments land under "### Every change" of "## Unreleased", newest
#          first, before the older bullets, and are removed; the heading is
#          opened when missing; an uncommitted fragment is refused.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
FRAG="${REPO}/scripts/ci/changelog-fragments.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }
# expect RC WHAT ARGS...: run the script on the planted tree, compare its exit
# code (0 or non-0); sets out.
expect() {
  local want=$1 what=$2 rc=0
  shift 2
  out=$(bash "$FRAG" --repo "$T" "$@" 2>&1) || rc=$?
  if { [ "$want" = 0 ] && [ "$rc" = 0 ]; } || { [ "$want" != 0 ] && [ "$rc" != 0 ]; }; then
    ok "$what"
  else
    bad "$what (exit ${rc}): ${out}"
  fi
}
# cause TEXT: the last output names its cause, so an unrelated failure cannot pass.
cause() { grep -qF -- "$1" <<< "$out" || bad "the output names its cause ('$1'): ${out}"; }
g() { git -C "$T" -c user.name=t -c user.email=t@example.invalid -c commit.gpgSign=false -c core.hooksPath=/dev/null "$@"; }
bot() { git -C "$T" -c user.name='renovate[bot]' -c user.email='29139614+renovate[bot]@users.noreply.github.com' -c commit.gpgSign=false -c core.hooksPath=/dev/null "$@"; }
# put PATH TEXT: write a file in the planted tree and stage it.
put() { mkdir -p "$(dirname "${T}/$1")"; printf '%s\n' "$2" > "${T}/$1"; g add -- "$1"; }

g init -q -b main
cat > "${T}/CHANGELOG.md" <<'CL'
# Changelog

## Unreleased

### Summary

The summary.

### Every change

- Older change one.
- Older change two.

## Releases

- 0.1.0: elsewhere
CL
g add CHANGELOG.md
put changelog.d/README.md '# Changelog fragments'
put scripts/step.sh 'echo step'
g commit -q -m base
BASE=$(g rev-parse HEAD)

# start: back to the base commit, on a fresh branch.
start() { g checkout -q -B "pr$1" "$BASE"; }

# --- lint ---------------------------------------------------------------
expect 0 "lint: only README.md passes" lint
cause "0 fragment(s)"
start lint
put changelog.d/good.md $'- A good change.\n  - With a detail.'
expect 0 "lint: a bullet with a sub-bullet passes" lint
put changelog.d/empty.md ''
expect 1 "lint: an empty fragment fails" lint
cause "EMPTY: changelog.d/empty.md"
g rm -q -f changelog.d/empty.md
put changelog.d/prose.md 'Not a bullet.'
expect 1 "lint: a fragment that does not start with '- ' fails" lint
cause "NOT A BULLET: changelog.d/prose.md"
g rm -q -f changelog.d/prose.md
put changelog.d/heading.md $'- A change.\n## 9.9.9'
expect 1 "lint: a fragment with a '## ' line fails" lint
cause "HEADING: changelog.d/heading.md"
g rm -q -f changelog.d/heading.md
put changelog.d/notes.txt '- wrong extension'
expect 1 "lint: a file that is not .md fails" lint
cause "changelog.d/notes.txt"
g rm -q -f changelog.d/notes.txt changelog.d/good.md

# --- check --------------------------------------------------------------
start a
put scripts/step.sh 'echo step 2'
g commit -q -m 'fix: a user-facing change'
expect 1 "check: a user-facing change with no fragment fails" check "$BASE"
cause "add a fragment"
cause "scripts/step.sh"
expect 0 "check: with no base it only lints" check
cause "no base commit"
EVENT=workflow_dispatch expect 1 "check: a manual run with no base fails" check
cause "dispatch with -f pr_base="
expect 1 "check: every base is checked, not only the first" check "$BASE $(g rev-parse HEAD)"

start b
put scripts/step.sh 'echo step 2'
put changelog.d/pr-b.md '- The step says 2.'
g commit -q -m 'fix: a user-facing change with its fragment'
expect 0 "check: a user-facing change with its fragment passes" check "$BASE"

start c
put scripts/step.sh 'echo step 2'
perl -0pi -e 's/^- Older change one\.$/- New change in the file.\n- Older change one./m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'fix: edits CHANGELOG.md instead'
expect 1 "check: editing CHANGELOG.md instead of adding a fragment fails" check "$BASE"
cause "adds 1 bullet(s) to CHANGELOG.md"

start c2
put scripts/step.sh 'echo step 2'
put changelog.d/pr-c2.md '- The step says 2.'
perl -0pi -e 's/^- Older change one\.$/- New change in the file.\n- Older change one./m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'fix: a fragment and a CHANGELOG.md bullet'
expect 1 "check: a new CHANGELOG.md bullet fails even with a fragment" check "$BASE"
cause "adds 1 bullet(s) to CHANGELOG.md"

start c3
put changelog.d/pr-c3.md '- A correction.'
perl -0pi -e 's/^- Older change one\.$/- Older change one, corrected./m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'docs: correct an existing bullet'
expect 0 "check: correcting an existing CHANGELOG.md bullet passes" check "$BASE"

start c4
put changelog.d/joined.md '- Joined at release.'
g commit -q -m 'a fragment on main'
JBASE=$(g rev-parse HEAD)
bash "$FRAG" --repo "$T" join > /dev/null 2>&1 || bad "could not plant the release join"
g commit -q -m 'chore: join the changelog fragments'
expect 0 "check: the release pull request that joins fragments may add bullets" check "$JBASE"

start d
put tests/test_x.sh 'true'
put .github/workflows/x.yml 'name: x'
put scripts/ci/x.sh 'true'
put rust/crates/og-x/tests/t.rs '// test'
g commit -q -m 'ci: tests and CI only'
expect 0 "check: a change only to tests and CI passes" check "$BASE"
cause "no user-facing file changed"

start e
put rust/crates/og-x/src/lib.rs '// code'
g commit -q -m 'feat: crate code'
expect 1 "check: crate source (not its tests/) is user-facing" check "$BASE"
cause "rust/crates/og-x/src/lib.rs"

start f
put docs/x.md 'typo fixed'
g commit -q -m $'docs: fix a typo\n\nChangelog: none'
expect 0 "check: the trailer 'Changelog: none' passes" check "$BASE"
cause "Changelog: none"

start h
put versions.env 'TOOL_IMAGE="tool:2"'
bot commit -q -m 'deps: update tool to v2'
expect 0 "check: bot-only commits pass" check "$BASE"
cause "is from a bot"
# GitHub checks out a merge commit of the branch into the base: the merge
# commit is not the PR's own work and does not count.
g checkout -q --detach "$BASE"
g merge -q --no-ff --no-edit prh || bad "could not plant the merge commit"
expect 0 "check: bot-only commits under GitHub's merge commit pass" check "$BASE"
put scripts/step.sh 'echo human'
g commit -q -m 'fix: a human commit on the bot branch'
expect 1 "check: a human commit among bot commits needs a fragment" check "$BASE"

# --- join ---------------------------------------------------------------
start j
put changelog.d/older.md $'- Fragment from the first pull request.\n  - Its detail.'
GIT_COMMITTER_DATE='2026-12-01T10:00:00Z' g commit -q -m first
put changelog.d/newer.md '- Fragment from the second pull request.'
GIT_COMMITTER_DATE='2026-12-01T11:00:00Z' g commit -q -m second
expect 0 "join: committed fragments join" join
cause "joined 2 fragment(s)"
want=$(cat <<'CL'
### Every change

- Fragment from the second pull request.
- Fragment from the first pull request.
  - Its detail.
- Older change one.
- Older change two.

## Releases
CL
)
if grep -qzF -- "$want" "${T}/CHANGELOG.md"; then ok "join: newest first, before the older bullets, entry intact"; else bad "join: unexpected CHANGELOG.md: $(cat "${T}/CHANGELOG.md")"; fi
if [ ! -e "${T}/changelog.d/older.md" ] && [ ! -e "${T}/changelog.d/newer.md" ] && [ -e "${T}/changelog.d/README.md" ]; then
  ok "join: the fragments are gone, README.md stays"
else
  bad "join: fragments left behind: $(ls "${T}/changelog.d")"
fi
if g diff --cached --name-status | grep -qx $'D\tchangelog.d/newer.md'; then ok "join: the removal is staged"; else bad "join: removal not staged: $(g diff --cached --name-status)"; fi
expect 0 "join: nothing left to join" join
cause "no fragments to join"
g checkout -q -f "$BASE" 2> /dev/null

start k
put changelog.d/loose.md '- Not committed yet.'
g rm -q --cached changelog.d/loose.md
expect 1 "join: an uncommitted fragment is refused" join
cause "changelog.d/loose.md is not committed"
rm -f "${T}/changelog.d/loose.md"

start m
printf '# Changelog\n\n## Unreleased\n\n### Summary\n\nOnly a summary.\n\n## Releases\n' > "${T}/CHANGELOG.md"
g add CHANGELOG.md
put changelog.d/one.md '- The only change.'
g commit -q -m 'no every-change heading yet'
expect 0 "join: opens '### Every change' when the entry has none" join
if grep -qzF $'Only a summary.\n\n### Every change\n\n- The only change.\n\n## Releases' "${T}/CHANGELOG.md"; then ok "join: the new heading ends the entry"; else bad "join: unexpected CHANGELOG.md: $(cat "${T}/CHANGELOG.md")"; fi

# --- the real tree ------------------------------------------------------
if out=$(bash "$FRAG" lint 2>&1); then ok "the real changelog.d/ lints"; else bad "the real changelog.d/ does not lint: ${out}"; fi

echo "${fails} failure(s)"
[ "$fails" = 0 ]
