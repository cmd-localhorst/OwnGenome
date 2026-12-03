#!/usr/bin/env bash
# Runs with the Bash 3.2 shipped on macOS. No network, Rust build, or container engine.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/setup-wrapper.XXXXXX")
trap 'rm -rf "$scratch"' EXIT
scratch=$(cd "$scratch" && pwd)
repo="$scratch/a checkout"
mkdir -p "$repo/scripts" "$repo/rust" "$repo/bin"
cp "$root/scripts/setup.sh" "$root/scripts/validate-setup.sh" "$repo/scripts/"
unset OG PGP_ROOT
cat > "$repo/rust/og.sh" <<'BUILD'
#!/usr/bin/env bash
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
[ "$1" = install ] || exit 1
printf '%s\n' "$1" >> "$root/builds"
cat > "$root/bin/og" <<'OG'
#!/usr/bin/env bash
if [ "$1" = version ]; then exit 0; fi
printf '%s\n' "$PGP_ROOT" "$@"
exit 23
OG
chmod +x "$root/bin/og"
BUILD
chmod +x "$repo/rust/og.sh"

rc=0
"${BASH:-bash}" "$repo/scripts/validate-setup.sh" > "$scratch/missing" 2>&1 || rc=$?
[ "$rc" = 1 ]
grep -Fq 'bin/og is missing or not executable' "$scratch/missing"

"${BASH:-bash}" "$repo/scripts/setup.sh" --og
[ "$(cat "$repo/builds")" = install ]
rm -f "$repo/bin/og" "$repo/builds"
rc=0
"${BASH:-bash}" "$repo/scripts/setup.sh" --kir-data 'data set' > "$scratch/install" || rc=$?
[ "$rc" = 23 ]
[ "$(cat "$repo/builds")" = install ]
printf '%s\n' "$repo" setup install --kir-data 'data set' | diff -u - "$scratch/install"

rc=0
PGP_ROOT="$scratch/config" "${BASH:-bash}" "$repo/scripts/validate-setup.sh" 'a sample' --verbose > "$scratch/check" || rc=$?
[ "$rc" = 23 ]
printf '%s\n' "$scratch/config" setup check 'a sample' --verbose | diff -u - "$scratch/check"
