# Changelog fragments

Each pull request that changes something a user runs or reads adds its changelog entry here, as a new file. It does not edit `CHANGELOG.md`. Every pull request used to add its line at the top of the same list in `CHANGELOG.md`, so each merge put every other open pull request in conflict. A file per change never conflicts.

## What a fragment holds

- One file per change: `changelog.d/<branch-name>.md`. Any unique name works; the branch name keeps it unique.
- One or more bullets, written as they will read under `### Every change` in `CHANGELOG.md`: the first line starts with `- `, sub-bullets are indented by two spaces.
- No headings. A line that starts with `#` fails the check, because a `## ` line would end the release entry.

## The check

Lint's `markdown-links` job runs `scripts/ci/changelog-fragments.sh check` on every pull request. A change to a user-facing file must add or change a fragment. These need none: CI and its scripts (`.github/`, `scripts/ci/`), tests (`tests/`, `rust/crates/*/tests/`), the changelog itself, and the agent and tool files the script lists. A dependency update whose commits all come from a bot needs none. A change no user would notice can carry the commit trailer `Changelog: none` instead.

A new bullet in `CHANGELOG.md` fails the check, even next to a fragment: only the release pull request, which removes the fragments it joins, adds bullets there. Correcting an existing bullet is fine. A manual run of Lint on a branch needs `-f pr_base=<full sha of upstream main>`, or the check fails, because without a base it cannot see what the branch changed.

## At release

Before the version bump, `scripts/ci/changelog-fragments.sh join` puts every fragment under `### Every change` of the `## Unreleased` entry, newest first, and removes the files with `git rm`. Rename `## Unreleased` to the version in the same pull request. `scripts/ci/check-release.sh tag` refuses a tag whose tree still holds fragments, so no entry is left out of the release notes.
