#!/usr/bin/env bash
# Setup entry points may dispatch to og. Source consumers read the source table.
set -euo pipefail
cd "$(dirname "$0")/.."

failed=0
for script in scripts/setup.sh scripts/validate-setup.sh; do
  if [ "$(grep -Evc '^[[:space:]]*(#|$)' "$script")" -gt 12 ]; then
    echo "FAIL: $script contains more than wrapper logic" >&2
    failed=1
  fi
done

# Keep the matching code here so a new source reader is visible in CI.
# Lines that invoke the wrapper or replace it in a test fixture are allowed.
reader='(^|[^[:alnum:]_-])(sed|awk|grep|rg|cat|source|head|tail|cut|perl|read_to_string)([^[:alnum:]_-]|$).*(/|")((validate-)?setup)\.sh(["\)]|[[:space:]]*($|[|;><]))|<[[:space:]]*"*[^[:space:]]*/(validate-)?setup\.sh(["\)]|[[:space:]]|$)'
matches=$(git grep -nIE "$reader" -- '*.sh' '*.rs' '*.yml' '*.yaml' ':!tests/test_setup_wrappers.sh' || [ "$?" -eq 1 ])
matches=$(printf '%s\n' "$matches" | grep -Ev ':[0-9]+:[[:space:]]*cat[[:space:]]+>' || true)
if [ -n "$matches" ]; then
  echo 'FAIL: read setup data from assets/data-sources.tsv or versions.env' >&2
  printf '%s\n' "$matches" >&2
  failed=1
fi
exit "$failed"
