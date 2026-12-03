#!/usr/bin/env bash
# The host publisher works for both launchers. The container fallback
# supports hosts with only the pipeline's Linux binary.
set -euo pipefail
command=$1
sample_dir=$2
shift 2
if [ "$command" = id ] && [ ! -e "$sample_dir/logs/run_snapshot.json" ]; then exit 0; fi
GENOME_DIR=$(dirname "$sample_dir")
# The publisher reads no reference. A REF_FASTA from the caller's
# environment may lie outside this GENOME_DIR, and common.sh would stop on it.
unset REF_FASTA
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
og="$PGP_ROOT/bin/og"
if "$og" --version >/dev/null 2>&1; then
  exec "$og" report publish "$command" "$sample_dir" "$@"
fi

target="/publication/$(basename "$sample_dir")"
mounts=(-v "$PGP_ROOT/bin:/pgp-bin:ro" -v "$sample_dir:$target")
args=()
[ "$#" -eq 0 ] || args+=("$1")
if [ "$command" = finish ]; then
  args+=("$2")
elif [ "$#" -eq 2 ]; then
  mounts+=(-v "$2:/staging:ro")
  args+=(/staging)
fi
run_in "${mounts[@]}" "$OG_IMAGE" /pgp-bin/og report publish "$command" "$target" "${args[@]}"
