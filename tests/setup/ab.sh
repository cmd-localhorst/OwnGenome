#!/usr/bin/env bash
# Install into a fresh folder and compare the result with a reference manifest.
# Usage: tests/setup/ab.sh REFERENCE_MANIFEST WORK_DIR [SETUP_FLAGS...]
# AB_EXCLUDE holds the reference manifest's exclusions, one path per line.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
if [ "$#" -lt 2 ] || [ ! -f "$1" ]; then
  echo "Usage: $0 REFERENCE_MANIFEST WORK_DIR [SETUP_FLAGS...]" >&2
  exit 2
fi
ref=$1
work=$2
shift 2
mkdir -p "$work"
work=$(cd "$work" && pwd)
genome="$work/install"
if ! mkdir "$genome"; then
  echo "ERROR: $genome already exists. Choose a fresh WORK_DIR." >&2
  exit 2
fi
og=${OG:-$root/bin/og}
export PGP_ROOT=$root
export OG_DOWNLOADS=${OG_DOWNLOADS:-$work/downloads}
export NXF_HOME=${NXF_HOME:-$work/nxf}
rc=0
"$og" setup install "$@" "$genome" > "$work/install.log" 2>&1 || rc=$?
printf '%s\n' "$rc" > "$work/install.exit"
exclusions=()
while IFS= read -r path; do
  [ -z "$path" ] || exclusions+=(--exclude "$path")
done <<< "${AB_EXCLUDE:-}"
"$og" dev install-manifest "$genome" ${exclusions[@]+"${exclusions[@]}"} > "$work/install.tsv"
diff_rc=0
"$og" dev install-manifest --compare "$ref" "$work/install.tsv" \
  --allow "${AB_ALLOW:-$root/tests/setup/install-manifest-allow.tsv}" \
  > "$work/compare.log" || diff_rc=$?
cat "$work/compare.log"
GENOME_DIR=$genome "$og" setup check > "$work/check.log" 2>&1 || {
  cat "$work/check.log" >&2
  exit 1
}
[ "$rc" -eq 0 ] && [ "$diff_rc" -eq 0 ]
