#!/usr/bin/env bash
# strchive.sh: the two STRchive files versions.env pins (STRCHIVE_VERSION),
# written into the current directory as eh.json and loci.json (fixed
# names, so a new release needs no case edit) and checked against their
# sha256, and assets/str_extra_loci.json beside them. scripts/ci/oracle-diff.sh runs
# it for the str-catalog cases on the real release.
#
# Prefers a pinned local copy (STRCHIVE_DIR or tests/parity/inputs/str-catalog/<name>.gz)
# so parity CI does not depend on live GitHub downloads. Falls back to a
# retried download when STRCHIVE_VERSION is bumped ahead of the fixture.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)
# shellcheck source=../../../versions.env
. "${ROOT}/versions.env"
sha() { if command -v sha256sum > /dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
FIXDIR="${ROOT}/tests/parity/inputs/str-catalog"
for row in "eh.json STRchive-disease-loci-${STRCHIVE_VERSION}.hg38.expansionhunter.json ${STRCHIVE_EH_SHA256}" \
           "loci.json STRchive-loci-${STRCHIVE_VERSION}.json ${STRCHIVE_LOCI_SHA256}"; do
  read -r out name want <<< "$row"
  if [ -n "${STRCHIVE_DIR:-}" ] && [ -f "${STRCHIVE_DIR}/${name}" ] && [ "$(sha "${STRCHIVE_DIR}/${name}")" = "$want" ]; then
    cp "${STRCHIVE_DIR}/${name}" "$out"
  elif [ -f "${FIXDIR}/${name}.gz" ]; then
    gzip -dc "${FIXDIR}/${name}.gz" > "$out"
  else
    url="https://github.com/dashnowlab/STRchive/releases/download/${STRCHIVE_VERSION}/${name}"
    if ! curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 --max-time 120 -o "$out" "$url"; then
      echo "strchive.sh: could not download ${url} after 5 retries (upstream outage or network error; check in tests/parity/inputs/str-catalog/${name}.gz for offline parity)" >&2
      exit 1
    fi
  fi
  [ "$(sha "$out")" = "$want" ] || { echo "strchive.sh: ${name} does not have the sha256 versions.env pins" >&2; exit 1; }
done
# Named apart from the planted extra.json of tests/parity/inputs/str-catalog.
cp "${ROOT}/assets/str_extra_loci.json" str_extra_loci.json
