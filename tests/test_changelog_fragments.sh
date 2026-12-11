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

start c5
put nextflow.config $'manifest {\n    version = "0.8.2"\n}'
put changelog.d/joined.md '- Joined at release.'
g commit -q -m 'main with a pending fragment'
JBASE=$(g rev-parse HEAD)
bash "$FRAG" --repo "$T" join > /dev/null 2>&1 || bad "could not plant the release join"
perl -0pi -e 's/^## Unreleased\n/## Unreleased\n\n## 1.0.0\n/m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
put nextflow.config $'manifest {\n    version = "1.0.0"\n}'
put UPGRADING.md 'Upgrade to 1.0.'
g commit -q -m 'chore: prepare the 1.0.0 release'
expect 0 "check: release notes and version files can join existing fragments" check "$JBASE"
put scripts/step.sh 'echo unrelated'
g commit -q -m 'fix: another user-facing change'
expect 1 "check: unrelated code still needs a fragment on a release branch" check "$JBASE"
cause "add a fragment"

start c6
put nextflow.config $'manifest {\n    version = "0.8.2"\n}'
put changelog.d/on-main.md '- An earlier change.'
g commit -q -m 'main with a pending fragment'
JBASE=$(g rev-parse HEAD)
put scripts/step.sh 'echo responsive report'
put changelog.d/responsive.md $'- Keep report tables readable on phones.\n  - Preserve the desktop layout.'
g commit -q -m 'fix: responsive report'
bash "$FRAG" --repo "$T" join > /dev/null 2>&1 || bad "could not plant feature notes in the release join"
perl -0pi -e 's/^## Unreleased\n/## Unreleased\n\n## 1.0.0\n/m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
put nextflow.config $'manifest {\n    version = "1.0.0"\n}'
g commit -q -m 'chore: prepare the 1.0.0 release'
expect 0 "check: a release may join a fragment introduced by the same branch" check "$JBASE"
JOIN=$(g rev-parse HEAD)
put UPGRADING.md 'Upgrade to 1.0 after the join.'
g commit -q -m 'chore: finish the release metadata'
expect 0 "check: metadata may follow a branch fragment join" check "$JBASE"
put scripts/step.sh 'echo a second user-facing change'
g commit -q -m 'fix: a later user-facing change without a fragment'
expect 1 "check: an earlier joined fragment does not cover a later user change" check "$JBASE"
cause "add a fragment"
g checkout -q --detach "$JBASE"
g merge -q --no-ff --no-edit prc6 || bad "could not plant GitHub's release merge"
expect 1 "check: GitHub's test merge does not cover the unnoted follow-up" check "$JBASE"
cause "add a fragment"
g checkout -q prc6
put changelog.d/follow-up.md '- The step explains the follow-up.'
g commit -q -m 'docs: note the follow-up'
perl -0pi -e 's/^- Keep report tables readable on phones\./- The step explains the follow-up.\n- Keep report tables readable on phones./m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g rm -q changelog.d/follow-up.md
g commit -q -m 'docs: join the follow-up into 1.0.0'
expect 0 "check: a correctly noted and joined follow-up passes" check "$JBASE"
g checkout -q -B partial "$JOIN"
perl -0pi -e 's/^  - Preserve the desktop layout\.\n//m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'test: omit part of a joined fragment'
expect 1 "check: a partial feature fragment in the release is refused" check "$JBASE"
cause "add a fragment"

start c7
put nextflow.config $'manifest {\n    version = "0.8.2"\n}'
put changelog.d/on-main.md '- An earlier change.'
g commit -q -m 'main with a pending fragment'
JBASE=$(g rev-parse HEAD)
g branch prc7side
put scripts/step.sh 'echo a change with an ordinary and a merge note'
put changelog.d/ordinary.md '- The step changed.'
g commit -q -m 'fix: change the step'
g checkout -q prc7side
put tests/c7.txt 'a side-branch change'
g commit -q -m 'test: add a fixture'
g checkout -q prc7
g merge -q --no-ff --no-commit prc7side || bad "could not plant the merge"
put changelog.d/merged.md $'- A note added during the merge.\n  - The merge-specific detail.'
g commit -q -m 'merge: include a fragment'
bash "$FRAG" --repo "$T" join > /dev/null 2>&1 || bad "could not join the merge-added fragment"
perl -0pi -e 's/^## Unreleased\n/## Unreleased\n\n## 1.0.0\n/m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
put nextflow.config $'manifest {\n    version = "1.0.0"\n}'
g commit -q -m 'chore: prepare the 1.0.0 release'
expect 0 "check: a complete merge-added fragment passes" check "$JBASE"
perl -0pi -e 's/^  - The merge-specific detail\.\n//m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'test: drop the merge-specific detail'
expect 1 "check: a partial merge-added fragment fails" check "$JBASE"
cause "add a fragment"

start c8
put nextflow.config $'manifest {\n    version = "0.8.2"\n}'
put changelog.d/on-main.md '- An earlier change.'
g commit -q -m 'main with a pending fragment'
JBASE=$(g rev-parse HEAD)
put changelog.d/release-note.md $'- A branch note for the release.\n  - Its required detail.'
g commit -q -m 'docs: add a release fragment'
bash "$FRAG" --repo "$T" join > /dev/null 2>&1 || bad "could not join the metadata release note"
perl -0pi -e 's/^## Unreleased\n/## Unreleased\n\n## 1.0.0\n/m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
put nextflow.config $'manifest {\n    version = "1.0.0"\n}'
g commit -q -m 'chore: prepare the 1.0.0 release'
expect 0 "check: metadata release with a complete branch note passes" check "$JBASE"
perl -0pi -e 's/^  - Its required detail\.\n//m' "${T}/CHANGELOG.md"
g add CHANGELOG.md
g commit -q -m 'test: drop part of the release note'
expect 1 "check: metadata release still needs the entire branch note" check "$JBASE"
cause "add a fragment"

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
start jside
put tests/join-side.txt 'change on the side branch'
GIT_COMMITTER_DATE='2026-12-01T09:00:00Z' g commit -q -m 'side branch'
start j
put changelog.d/older.md $'- Fragment from the first pull request.\n  - Its detail.'
GIT_COMMITTER_DATE='2026-12-01T10:00:00Z' g commit -q -m first
g merge -q --no-ff --no-commit prjside || bad "could not plant the merge that adds a fragment"
put changelog.d/merge-added.md '- Fragment added during a merge.'
GIT_COMMITTER_DATE='2026-12-01T10:30:00Z' g commit -q -m 'add a fragment while merging'
put changelog.d/newer.md '- Fragment from the second pull request.'
GIT_COMMITTER_DATE='2026-12-01T11:00:00Z' g commit -q -m second
start jrelease
GIT_COMMITTER_DATE='2026-12-01T12:00:00Z' g merge -q --no-ff --no-edit prj || bad "could not plant the release merge"
expect 0 "join: fragments added in ordinary and merge commits join" join
cause "joined 3 fragment(s)"
want=$(cat <<'CL'
### Every change

- Fragment from the second pull request.
- Fragment added during a merge.
- Fragment from the first pull request.
  - Its detail.
- Older change one.
- Older change two.

## Releases
CL
)
if grep -qzF -- "$want" "${T}/CHANGELOG.md"; then ok "join: newest first, before the older bullets, entry intact"; else bad "join: unexpected CHANGELOG.md: $(cat "${T}/CHANGELOG.md")"; fi
if [ ! -e "${T}/changelog.d/older.md" ] && [ ! -e "${T}/changelog.d/newer.md" ] && [ ! -e "${T}/changelog.d/merge-added.md" ] && [ -e "${T}/changelog.d/README.md" ]; then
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
