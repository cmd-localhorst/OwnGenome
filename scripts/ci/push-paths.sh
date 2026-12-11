#!/usr/bin/env bash
# Decide if a push touches any of the given Bash globs (where * also matches /).
# Use the whole git diff, including deleted paths and both sides of renames.
set -euo pipefail

before=${1:?Usage: push-paths.sh BEFORE GLOB...}
shift
[ "$#" -gt 0 ] || { echo 'ERROR: no push path patterns' >&2; exit 1; }

if [[ ! $before =~ ^[0-9a-f]{40}$ ]] || ! git cat-file -e "$before^{commit}" 2>/dev/null; then
  echo 'The previous commit is unavailable. Run the checks for this push.' >&2
  echo true
  exit 0
fi

changed=$(mktemp)
trap 'rm -f "$changed"' EXIT
git diff --no-renames --name-only -z "$before" HEAD > "$changed"
while IFS= read -r -d '' path; do
  for pattern in "$@"; do
    # shellcheck disable=SC2053 # The right side is a glob.
    if [[ $path == $pattern ]]; then
      echo true
      exit 0
    fi
  done
done < "$changed"
echo false
