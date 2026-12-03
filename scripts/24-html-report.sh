#!/usr/bin/env bash
# 24-html-report.sh — Generate a self-contained HTML report of all pipeline results
# Usage: ./scripts/24-html-report.sh <sample_name>
#
# og report render reads every step's output once into ${SAMPLE}/summary.json
# (og summary collect) and renders the HTML report from it. generate-report.sh
# renders the text report from the same summary when nothing has changed
# since, so the two reports show the same values. A result from an earlier
# run whose step was skipped or failed in the latest run-all.sh run is marked
# stale with its date. A section og cannot write says so in its place, and
# the rest of the report is still written. No internet connection is needed
# to view it. ${SAMPLE}_search_index.json lists every gene and rsID the
# results mention (og report index), for the report's closing list and the
# live search.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
require_complete_pipeline_outputs "$GENOME_DIR" "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT="${SAMPLE_DIR}/${SAMPLE}_report.html"
run_id=$(summary_run_id "$SAMPLE_DIR")
provenance=()
[ -z "$run_id" ] || provenance=(--run-id "$run_id")

if [ ! -d "$SAMPLE_DIR" ]; then
  echo "ERROR: Sample directory not found: ${SAMPLE_DIR}" >&2
  exit 1
fi

echo "============================================"
echo "  Step 24: HTML Report Generator"
echo "  Sample: ${SAMPLE}"
echo "  Output: ${OUTPUT}"
echo "============================================"
echo ""

# What produced these outputs: run-all.sh writes the manifest when a run
# starts; a sample without one gets it now.
if [ ! -f "${SAMPLE_DIR}/run_manifest.tsv" ]; then
  GENOME_DIR="$GENOME_DIR" bash "${PGP_ROOT}/bin/write_manifest.sh" "$SAMPLE" 24-html-report.sh
fi

echo "Reading pipeline outputs and writing the report..."
destination="/genome/$SAMPLE"
stage=
if [ -n "$run_id" ] && [ -f "$SAMPLE_DIR/logs/run_snapshot.json" ]; then
  stage=$(mktemp -d "$SAMPLE_DIR/logs/.report.XXXXXXXX")
  trap 'rm -rf "$stage"' EXIT
  destination="/genome/$SAMPLE/logs/${stage##*/}"
else
  rm -f "$OUTPUT" "$SAMPLE_DIR/${SAMPLE}_search_index.json" "$SAMPLE_DIR/${SAMPLE}_charts.json"
fi
# assets/: the ACMG SF rules (acmg_sf.tsv) and the carrier list (carrier_genes.tsv).
# og is the static binary, so OG_IMAGE (stock Ubuntu) runs it.
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" "${OG_IMAGE}" \
  /pgp-bin/og report render \
    "${provenance[@]}" \
    --assets /pgp-assets \
    --sample "$SAMPLE" \
    --sample-dir "/genome/${SAMPLE}" \
    --json "${destination}/summary.json" \
    -o "${destination}/${SAMPLE}_report.html" \
    --search-index "${destination}/${SAMPLE}_search_index.json" \
    --charts-json "${destination}/${SAMPLE}_charts.json"

if [ -n "${stage:-}" ]; then
  bash "$PGP_ROOT/scripts/publish-run.sh" report "$SAMPLE_DIR" "$run_id" "$stage"
fi

if [ ! -f "$OUTPUT" ]; then
  echo "ERROR: the report was not written: ${OUTPUT}" >&2
  exit 1
fi
REPORT_KB=$(( $(wc -c < "$OUTPUT") / 1024 ))

echo ""
echo "============================================"
echo "  HTML report generated: ${OUTPUT}"
echo "  Summary: ${SAMPLE_DIR}/summary.json"
echo "  Search index: ${SAMPLE_DIR}/${SAMPLE}_search_index.json"
echo "  Charts:  ${SAMPLE_DIR}/${SAMPLE}_charts.json"
echo "  Size: ${REPORT_KB} KB"
echo "============================================"
echo ""
echo "Open in your browser:"
echo "  open ${OUTPUT}          # macOS"
echo "  xdg-open ${OUTPUT}     # Linux"
echo "  start ${OUTPUT}         # Windows (WSL)"
