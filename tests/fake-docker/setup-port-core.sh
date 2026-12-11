#!/usr/bin/env bash
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# Fake Docker runs og on the host. Guard builds only that Linux binary, so
# use its architecture for the installer's required-build check.
case "$(uname -s) $(uname -m)" in
  'Linux x86_64'|'Linux amd64') export OG_ARCHES=x86_64 ;;
  'Linux aarch64'|'Linux arm64') export OG_ARCHES=aarch64 ;;
esac

# Record top-level `setup install` calls. Both modes can invoke its shared parts.
mkdir -p "${CASE_WORK}/og-bin"
cat > "${CASE_WORK}/og-bin/og" <<'SHIM'
#!/usr/bin/env bash
if [ "${1:-} ${2:-}" = "setup install" ] && [ "${3:-}" != "--part" ]; then
  printf '%s\n' "$*" >> "${CASE_WORK}/og.calls"
fi
exec "${REPO_ROOT}/bin/og" "$@"
SHIM
chmod +x "${CASE_WORK}/og-bin/og"
export OG="${CASE_WORK}/og-bin/og"
: > "${CASE_WORK}/og.calls"
G="${CASE_WORK}/genome"
mkdir -p "$G"

# --- who runs a flag --------------------------------------------------------------
"$OG" setup ported --kir-data > /dev/null || fail "og setup ported: --kir-data is ported"
rc=0; "$OG" setup ported --og > /dev/null || rc=$?
[ "$rc" -eq 1 ] || fail "og setup ported --og exited ${rc}, expected 1 (the wrapper runs it)"
rc=0; "$OG" setup ported --nope 2> /dev/null || rc=$?
[ "$rc" -eq 2 ] || fail "og setup ported --nope exited ${rc}, expected 2 (no such flag)"

run_expect 2 unknown "${SCRIPTS}/setup.sh" --nope "$G"
grep -q "^setup install --nope " "${CASE_WORK}/og.calls" || fail "wrapper did not forward the flag"
output_has unknown '^ERROR: unknown setup flag: --nope$'
run_expect 2 unknown-og "$OG" setup install --nope "$G"
output_has unknown-og '^ERROR: unknown setup flag: --nope$'
run_expect 2 two-flags "$OG" setup install --kir-data "$G" --viral-data
output_has two-flags 'one flag at a time: --viral-data comes after --kir-data'
run_expect 0 install-help "$OG" setup install --help
output_has install-help 'og setup install'

# SIDE_TREE DIR: compare installed files and links with their modes and
# checksums. Empty persistent Rust lock files are installer metadata.
side_tree() {
  (cd "$1" && find . \( -type f -o -type l \) -print | LC_ALL=C sort | while IFS= read -r f; do
    case "$f" in
      ./annotations/.setup-indexed.lock.flock|\
      ./annotations/.setup-scores.lock.flock|\
      ./reference/.pypgx-bundle.setup.lock.flock|\
      ./reference/cnvpytor/.setup.lock.flock|\
      ./somatic/.setup-indexed.lock.flock|\
      ./vep_cache/.setup.lock.flock|\
      ./pcgr_data/.setup.lock.flock)
        if [ -f "$f" ] && [ ! -L "$f" ] && [ ! -s "$f" ]; then continue; fi ;;
    esac
    if [ -L "$f" ]; then printf '%s -> %s\n' "$f" "$(readlink "$f")"
    else printf '%s %s %s\n' "$f" "$(stat -c %a "$f" 2>/dev/null || stat -f %Lp "$f")" "$(cksum < "$f")"; fi
  done)
}

# compare NAME ARGS...: setup.sh ARGS through the direct CLI and the wrapper, each
# in its own install folder (named G in what is compared).
compare() {
  local name=$1 side g start calls want_calls
  shift
  for side in direct og; do
    g="${CASE_WORK}/${name}-${side}/genome"
    mkdir -p "$g"
    start=$(wc -l < "$FAKE_DOCKER_LOG")
    calls=$(wc -l < "${CASE_WORK}/og.calls")
    if [ "$side" = direct ]; then
      run_rc "${name}-${side}" "${REPO_ROOT}/bin/og" setup install "${@//@G@/$g}"
    else
      run_rc "${name}-${side}" "${SCRIPTS}/setup.sh" "${@//@G@/$g}"
    fi
    echo "$RC" > "${CASE_WORK}/${name}-${side}.rc"
    sed "s|${g}|G|g" "${CASE_WORK}/${name}-${side}.out" > "${CASE_WORK}/${name}-${side}.said"
    # The installer identifies a container by process ID, timestamp and sequence.
    # Compare its operation and sequence across the two invocations.
    tail -n "+$((start + 1))" "$FAKE_DOCKER_LOG" |
      sed -E "s|${g}|G|g; s/\.bwa-index\.[A-Za-z0-9]{6}/.bwa-index.STAGE/g" |
      sed -E 's/og-setup-[0-9]+-[0-9]+-([0-9]+)([[:space:]]|$)/og-setup-PID-TIME-\1\2/g' > "${CASE_WORK}/${name}-${side}.calls"
    if [ -d "$g" ]; then side_tree "$g" > "${CASE_WORK}/${name}-${side}.tree"; else : > "${CASE_WORK}/${name}-${side}.tree"; fi
    want_calls=$calls
    [ "$side" = og ] && want_calls=$((calls + 1))
    [ "$(wc -l < "${CASE_WORK}/og.calls")" -eq "$want_calls" ] \
      || fail "${name}: ${side} setup.sh $* was$([ "$side" = og ] || echo ' not') to be handed to og; og.calls: $(cat "${CASE_WORK}/og.calls")"
  done
  for what in rc said calls tree; do
    diff -u "${CASE_WORK}/${name}-direct.${what}" "${CASE_WORK}/${name}-og.${what}" \
      || fail "${name}: wrapper and direct og differ in ${what} (the diff above, direct first)"
  done
  echo "[OK] ${name}: wrapper and direct og give exit $(cat "${CASE_WORK}/${name}-og.rc"), the same messages, $(wc -l < "${CASE_WORK}/${name}-og.calls" | tr -d ' ') calls and $(wc -l < "${CASE_WORK}/${name}-og.tree" | tr -d ' ') files"
}

# --pypgx-data clones a tag with the host's git. Its compare gets a fake git
# that clones the pinned commit with no network and notes each call in the
# fake docker's log, with mktemp's stage name masked, so the two sides' git
# calls are compared as well.
mkdir -p "${CASE_WORK}/git-bin"
cat > "${CASE_WORK}/git-bin/git" <<'GIT'
#!/usr/bin/env bash
printf 'git :: %s\n' "$*" | sed -E 's/\.pypgx\.[A-Za-z0-9]{6}/.pypgx.STAGE/g' >> "${FAKE_DOCKER_LOG:?}"
case "$1" in
  clone) mkdir -p "${@: -1}" && printf '%s\n' "${FAKE_GIT_COMMIT:?}" > "${@: -1}/commit" ;;
  -C) [ "$3 $4" = 'rev-parse HEAD' ] && cat "$2/commit" ;;
  -c) [ "$2" = "safe.directory=$4" ] && [ "$3 $5 $6" = '-C rev-parse HEAD' ] && cat "$4/commit" ;;
  *) exit 1 ;;
esac
GIT
chmod +x "${CASE_WORK}/git-bin/git"
pypgx_commit=$(sed -n 's/^PYPGX_BUNDLE_COMMIT="\(.*\)"$/\1/p' "${REPO_ROOT}/versions.env")
[ -n "$pypgx_commit" ] || fail 'versions.env has no PYPGX_BUNDLE_COMMIT'

ported=()
while IFS= read -r flag; do
  # The full setup modes and ClinVar refresh use their own seeded fixtures.
  case $flag in
    --everything|--no-clinical-data|--refresh) continue ;;
  esac
  if "$OG" setup ported "$flag" > /dev/null 2>&1; then ported+=("$flag"); fi
done < <("$OG" setup flags)
[ "${#ported[@]}" -ge 8 ] || fail "og runs ${#ported[@]} flags, expected at least the eight small installers: ${ported[*]}"

for flag in "${ported[@]}"; do
  case $flag in
    --pull-only)
      compare pull-only --pull-only
      FAKE_DOCKER_MISSING_IMAGES=deepvariant compare pull-missing --pull-only ;;
    --pypgx-data|--everything)
      FAKE_GIT_COMMIT=$pypgx_commit PATH="${CASE_WORK}/git-bin:${PATH}" compare "${flag#--}" "$flag" @G@
      FAKE_GIT_COMMIT=$pypgx_commit PATH="${CASE_WORK}/git-bin:${PATH}" compare "${flag#--}-no-keep" --no-keep-downloads "$flag" @G@
      grep -q '^git :: clone --depth 1 --branch ' "${CASE_WORK}/${flag#--}-og.calls" || fail "$flag: the fake git was not called" ;;
    *)
      compare "${flag#--}" "$flag" @G@
      compare "${flag#--}-no-keep" --no-keep-downloads "$flag" @G@ ;;
  esac
done
[ "$(grep -c '^setup install' "${CASE_WORK}/og.calls")" -ge $(( 2 * ${#ported[@]} )) ] \
  || fail "og ran fewer installs than compared: $(cat "${CASE_WORK}/og.calls")"
