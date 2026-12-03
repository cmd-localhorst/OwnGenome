#!/usr/bin/env bash
# Compatibility entry point for OwnGenome setup. Use bin/og setup install once installed.
set -euo pipefail

root=$(cd -- "$(dirname -- "$0")/.." && pwd)
if [ "${1:-}" = --og ]; then
  exec "${root}/rust/og.sh" install
fi

og=${OG:-${root}/bin/og}
if [ -n "${OG:-}" ]; then
  [ -x "$og" ] || { echo "ERROR: OG=${og} is not an executable og" >&2; exit 1; }
elif ! "${root}/rust/og.sh" check >/dev/null 2>&1 || ! "$og" version >/dev/null 2>&1; then
  "${root}/rust/og.sh" install
fi
PGP_ROOT=$root exec "$og" setup install "$@"
