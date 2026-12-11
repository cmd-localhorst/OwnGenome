#!/usr/bin/env bash
# rust/og.sh check on planted trees: the stale-binary guard of bin/.og.
# A copy of the checkout's scripts, bin/ and rust/ becomes its own git repo;
# fake binaries carry a tree hash the way the real build stamps it
# (og-tree-hash:<hash>;). Checked: no binary is a note (an error with
# --required); binaries of this rust/ pass; an edit to rust/, uncommitted,
# untracked or committed, makes them stale; a file git ignores does not; a
# binary stamped "unknown" is stale; the macOS pair (og-darwin-*) is
# optional, but a stale one is refused; a tree hash that cannot be computed is
# an error; built prints the hash for run_manifest.tsv; outside git the hash
# cannot be checked. Release downloads: checksum, attestation, a network
# error, a release without binaries or without the macOS pair, and a copy
# into bin/.og that fails. Then the callers:
# run-all.sh (with SKIP_VALIDATION=true) and validate-setup.sh refuse a stale
# binary with the setup command, and write_manifest.sh records the hash.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
# An og binary for the release server (og dev stub-http); OG below is og.sh.
OG_BIN=${OG:-${REPO}/bin/og}
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }
expect() {  # expect NAME RC WANT_RC OUTPUT PATTERN
  if [ "$2" -eq "$3" ] && [[ "$4" == $5 ]]; then ok "$1"; else bad "$1: exit $2 (want $3), output: $4"; fi
}

C="${T}/repo"
mkdir -p "$C"
cp -R "${REPO}/scripts" "${REPO}/bin" "${REPO}/rust" "${REPO}/assets" "${REPO}/versions.env" "${REPO}/nextflow.config" "${REPO}/.gitignore" "$C/"
rm -rf "${C}/bin/.og" "${C}/rust/target"
g() { git -C "$C" -c user.name=t -c user.email=t@example.invalid "$@"; }
g init -q && g add -A && g commit -qm base
OG="${C}/rust/og.sh"
plant() {  # plant HASH [ARCH...]: fake binaries stamped with HASH
  local h=$1 a; shift
  [ $# -gt 0 ] || set -- x86_64 aarch64
  mkdir -p "${C}/bin/.og"
  for a in "$@"; do
    printf '\177ELF junk og-tree-hash:%s;attempt more junk' "$h" > "${C}/bin/.og/og-linux-${a}"
    chmod 755 "${C}/bin/.og/og-linux-${a}"
  done
}
plant_mac() {  # plant_mac HASH: the macOS pair, stamped with HASH
  local a
  mkdir -p "${C}/bin/.og"
  for a in arm64 x86_64; do
    printf '\317\372\355\376 junk og-tree-hash:%s;attempt more junk' "$1" > "${C}/bin/.og/og-darwin-${a}"
    chmod 755 "${C}/bin/.og/og-darwin-${a}"
  done
}

committed_hash() {
  local assets
  assets=$(g rev-parse HEAD:assets/imprinted_regions.tsv HEAD:assets/acmg_sf.tsv \
    HEAD:assets/acmg_sf_extra_spans.tsv HEAD:assets/carrier_genes.tsv \
    HEAD:assets/cpsr_acmg_primary.txt HEAD:assets/ownhealth/sensitive_genes.tsv HEAD:bin/cn_loci.tsv) || return 1
  printf '%s\n' "$(g rev-parse HEAD:rust)" "$assets" | g hash-object --stdin
}
h0=$(bash "$OG" tree-hash)
[ "$h0" = "$(committed_hash)" ] && ok "source hash covers rust/ and the embedded table" || bad "source hash omits an input"

out=$(bash "$OG" check); rc=$?
expect "no binary: a note, exit 0" "$rc" 0 "$out" "NOTE: og is not built for x86_64 aarch64*setup.sh --og*"
out=$(bash "$OG" check --required); rc=$?
expect "no binary with --required: refused" "$rc" 1 "$out" "ERROR: og is not built for x86_64 aarch64: run scripts/setup.sh --og"
out=$(bash "$OG" built); [ "$out" = "not built" ] && ok "built without binaries: not built" || bad "built printed '${out}'"

plant "$h0"
cp "${C}/assets/imprinted_regions.tsv" "${T}/imprinted.saved"
printf '\n# edited source\n' >> "${C}/assets/imprinted_regions.tsv"
if ha=$(bash "$OG" tree-hash) && [ -n "$ha" ] && [ "$ha" != "$h0" ]; then
  ok "an embedded table edit changes the source hash"
else
  bad "embedded table edit did not change the hash"
fi
out=$(bash "$OG" check); rc=$?
expect "an embedded table edit makes the binary stale" "$rc" 1 "$out" "ERROR: og is stale:*"
cp "${T}/imprinted.saved" "${C}/assets/imprinted_regions.tsv"
[ "$(bash "$OG" tree-hash)" = "$h0" ] && ok "restoring the table restores the hash" || bad "restored table has a different hash"
out=$(bash "$OG" check); rc=$?
expect "binaries of this rust/: OK" "$rc" 0 "$out" "OK: og is built for x86_64, aarch64*${h0}*"
out=$(bash "$OG" built); [ "$out" = "$h0" ] && ok "built prints the one hash" || bad "built printed '${out}'"

for extra_asset in assets/acmg_sf.tsv assets/acmg_sf_extra_spans.tsv assets/carrier_genes.tsv \
  assets/cpsr_acmg_primary.txt assets/ownhealth/sensitive_genes.tsv bin/cn_loci.tsv; do
  cp "${C}/${extra_asset}" "${T}/extra.saved"
  printf '\n# edited source\n' >> "${C}/${extra_asset}"
  if he=$(bash "$OG" tree-hash) && [ -n "$he" ] && [ "$he" != "$h0" ]; then
    ok "editing ${extra_asset} changes the source hash"
  else
    bad "editing ${extra_asset} did not change the hash"
  fi
  cp "${T}/extra.saved" "${C}/${extra_asset}"
done

# OG_ARCHES selects the Linux check set without building anything. Empty keeps
# the default pair; an unsupported name stops before any check or build.
out=$(OG_ARCHES='x86_64 aarch64' OG_DARWIN_ARCHES='' bash "$OG" check --required); rc=$?
expect "OG_ARCHES names the dual-arch check set" "$rc" 0 "$out" "OK: og is built for x86_64, aarch64 from*${h0}*"
rm -f "${C}/bin/.og/og-linux-aarch64"
out=$(OG_ARCHES=x86_64 OG_DARWIN_ARCHES='' bash "$OG" check --required); rc=$?
expect "OG_ARCHES=x86_64 does not require aarch64" "$rc" 0 "$out" "OK: og is built for x86_64 from*${h0}*"
if out=$(OG_ARCHES=x86_64 OG_DARWIN_ARCHES='' bash "$OG" built) && [ "$out" = "$h0" ]; then
  ok "built reads only the selected x86_64 binary and exits 0"
else bad "built with one arch failed or printed '${out}'"; fi
plant "$h0"
out=$(OG_ARCHES='' OG_DARWIN_ARCHES='' bash "$OG" check --required); rc=$?
expect "an empty OG_ARCHES keeps the default pair" "$rc" 0 "$out" "OK: og is built for x86_64, aarch64 from*${h0}*"
out=$(OG_ARCHES=arm64 OG_DARWIN_ARCHES='' bash "$OG" check 2>&1); rc=$?
expect "an invalid OG_ARCHES entry is refused" "$rc" 2 "$out" "ERROR: OG_ARCHES may name x86_64 and aarch64, not 'arm64'"

# The macOS pair: fresh, it is named; stale, it is refused like a Linux one,
# even though no pipeline step runs it (the live site's map does).
plant_mac "$h0"
out=$(bash "$OG" check); rc=$?
expect "binaries of this rust/ with the macOS pair: OK" "$rc" 0 "$out" "OK: og is built for x86_64, aarch64 and macOS arm64, x86_64*${h0}*"
out=$(bash "$OG" built); [ "$out" = "$h0" ] && ok "built still prints the Linux hash" || bad "built printed '${out}'"
plant_mac "0000000000000000000000000000000000000000"
out=$(bash "$OG" check); rc=$?
expect "a stale macOS pair: refused" "$rc" 1 "$out" "ERROR: og is stale: bin/.og/og-darwin-arm64 (rust/ tree 0000000000000000000000000000000000000000) bin/.og/og-darwin-x86_64*run scripts/setup.sh --og"
rm -f "${C}/bin/.og/og-darwin-"*

plant "$h0" x86_64
rm -f "${C}/bin/.og/og-linux-aarch64"
out=$(bash "$OG" check --required); rc=$?
expect "one arch missing with --required: refused" "$rc" 1 "$out" "ERROR: og is not built for aarch64*"

plant "$h0"
mkdir -p "${C}/rust/target/debug" && echo junk > "${C}/rust/target/debug/x"
out=$(bash "$OG" check); rc=$?
expect "a file git ignores (rust/target) does not make it stale" "$rc" 0 "$out" "OK:*"

echo "// edited" >> "${C}/rust/og/src/main.rs"
if h1=$(bash "$OG" tree-hash) && [ -n "$h1" ] && [ "$h1" != "$h0" ]; then
  ok "an uncommitted edit changes the tree hash"
else
  bad "tree hash did not change after an edit"
fi
out=$(bash "$OG" check); rc=$?
expect "uncommitted edit to rust/: stale, refused" "$rc" 1 "$out" "ERROR: og is stale:*${h0}*${h1}*run scripts/setup.sh --og"
g add rust/og/src/main.rs && g commit -qm edit
[ "$(bash "$OG" tree-hash)" = "$h1" ] && [ "$h1" = "$(committed_hash)" ] \
  && ok "committing the edit keeps the hash the build would stamp" || bad "hash after commit differs"
out=$(bash "$OG" check); rc=$?
expect "committed edit to rust/: stale, refused" "$rc" 1 "$out" "ERROR: og is stale:*"
plant "$h1"
echo "new" > "${C}/rust/new-file.txt"
out=$(bash "$OG" check); rc=$?
expect "an untracked file in rust/: stale" "$rc" 1 "$out" "ERROR: og is stale:*"
rm -f "${C}/rust/new-file.txt"
out=$(bash "$OG" check); rc=$?
expect "rebuilt from the edited rust/: OK again" "$rc" 0 "$out" "OK:*${h1}*"

printf 'og-tree-hash:unknown;' > "${C}/bin/.og/og-linux-x86_64"
out=$(bash "$OG" check); rc=$?
expect "a binary stamped unknown (plain cargo build): stale" "$rc" 1 "$out" "ERROR: og is stale:*og-linux-x86_64 (rust/ tree unknown)*"
out=$(bash "$OG" built); [[ "$out" == "x86_64=unknown aarch64=${h1}" ]] && ok "built lists both hashes when they differ" || bad "built printed '${out}'"

# The tree hash of an edited rust/ cannot be computed (TMPDIR not writable):
# an error, never the note of a checkout without git.
echo "// edited" >> "${C}/rust/og/src/main.rs"
out=$(TMPDIR="${T}/no-such-dir" bash "$OG" check 2> /dev/null); rc=$?
expect "a tree hash that fails is an error" "$rc" 1 "$out" "ERROR: the git tree hash of*could not be computed*"
g checkout -q -- rust/og/src/main.rs

# The callers, on a stale binary.
plant "$h0"
mkdir -p "${T}/fake" "${T}/genome"
printf '#!/bin/sh\necho "openjdk version \\"17.0.1\\"" >&2\n' > "${T}/fake/java"
printf '#!/bin/sh\necho "fake nextflow: must not be reached" >&2\nexit 99\n' > "${T}/fake/nextflow"
chmod 755 "${T}/fake/java" "${T}/fake/nextflow"
# run-all.sh needs Bash 4.4. Find a supported interpreter even when the suite
# itself runs under the system Bash 3.2; without one, skip only these two checks.
launcher_bash=$(PATH="/opt/homebrew/bin:/usr/local/bin:${PATH}" command -v bash)
if [ -n "$launcher_bash" ] && "$launcher_bash" -c '((BASH_VERSINFO[0] * 100 + BASH_VERSINFO[1] >= 404))'; then
  out=$(PATH="${T}/fake:${PATH}" GENOME_DIR="${T}/genome" SKIP_VALIDATION=true "$launcher_bash" "${C}/scripts/run-all.sh" s1 male 2>&1); rc=$?
  expect "run-all.sh with SKIP_VALIDATION=true stops on a stale og" "$rc" 2 "$out" "*ERROR: og is stale:*run scripts/setup.sh --og*"
  [[ "$out" != *"must not be reached"* ]] && ok "run-all.sh stopped before nextflow" || bad "run-all.sh reached nextflow"
else
  echo "SKIP: launcher assertions need bash >= 4.4"
fi
out=$(OG="$OG_BIN" GENOME_DIR="${T}/genome" bash "${C}/scripts/validate-setup.sh" 2>&1); rc=$?
expect "validate-setup.sh fails a stale og" "$rc" 1 "$out" "*[[]FAIL[]]*og is stale:*run scripts/setup.sh --og*"
plant "$h1"
out=$(OG="$OG_BIN" GENOME_DIR="${T}/genome" bash "${C}/scripts/validate-setup.sh" 2>&1)
[[ "$out" == *"[OK]"*"og is built for x86_64, aarch64"* ]] && ok "validate-setup.sh passes a fresh og" || bad "validate-setup.sh: $(grep -i ' og ' <<< "$out")"
mkdir -p "${T}/genome/s1"
CONTAINER_ENGINE=true GENOME_DIR="${T}/genome" bash "${C}/bin/write_manifest.sh" s1 test > /dev/null 2>&1
row=$(awk -F'\t' '$1 == "run" && $2 == "og_tree_hash" {print $3}' "${T}/genome/s1/run_manifest.tsv" 2> /dev/null)
[ "$row" = "$h1" ] && ok "run_manifest.tsv records og_tree_hash" || bad "run_manifest.tsv og_tree_hash row: '${row}'"

# A release tag: the binaries come from the release, checked against
# SHA256SUMS and the attestation (a fake gh here), and are refused when
# either does not match; a gh that is not logged in skips the attestation. OG_RELEASE_BASE points at a local server.
if "$OG_BIN" version > /dev/null 2>&1 && command -v curl > /dev/null 2>&1; then
  rm -rf "${C}/bin/.og"
  g tag v9.9.9
  S="${T}/srv/v9.9.9"
  mkdir -p "$S"
  OGS="og-linux-x86_64 og-linux-aarch64 og-darwin-arm64 og-darwin-x86_64"
  for f in $OGS; do printf 'og-tree-hash:%s;' "$h1" > "${S}/${f}"; done
  (cd "$S" && { sha256sum og-* 2> /dev/null || shasum -a 256 og-*; } > SHA256SUMS)
  "$OG_BIN" dev stub-http "*=dir:${T}/srv" > "${T}/port" 2> /dev/null &
  srv=$!
  for _ in $(seq 50); do [ -s "${T}/port" ] && break; sleep 0.1; done
  port=$(cat "${T}/port")
  printf '#!/bin/sh
exit 0
' > "${T}/fake/gh"; chmod 755 "${T}/fake/gh"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  expect "a release tag installs the release's binaries" "$rc" 0 "$out" "*Installed og ${h1} from release v9.9.9*"
  [ "$(bash "$OG" built)" = "$h1" ] && ok "the installed binaries carry the tree" || bad "built after install: $(bash "$OG" built)"
  [ -x "${C}/bin/.og/og-darwin-arm64" ] && [ -x "${C}/bin/.og/og-darwin-x86_64" ] \
    && ok "a release installs the macOS pair too" || bad "after install: $(ls -A "${C}/bin/.og")"
  # A release whose SHA256SUMS lists no macOS pair is not this rust/'s.
  rm -rf "${C}/bin/.og"
  grep -v og-darwin-x86_64 "${S}/SHA256SUMS" > "${S}/SHA256SUMS.new" && mv "${S}/SHA256SUMS.new" "${S}/SHA256SUMS"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  expect "a release without the macOS pair is refused" "$rc" 1 "$out" "*release v9.9.9 lists no og-darwin-x86_64*"
  [ ! -e "${C}/bin/.og/og-linux-x86_64" ] && ok "a release without the macOS pair installs nothing" || bad "it left $(ls -A "${C}/bin/.og")"
  (cd "$S" && { sha256sum og-* 2> /dev/null || shasum -a 256 og-*; } > SHA256SUMS)
  rm -rf "${C}/bin/.og"
  printf '#!/bin/sh
[ "$1" = auth ] && exit 0
echo "no attestation" >&2
exit 1
' > "${T}/fake/gh"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  expect "a binary without a valid attestation is refused" "$rc" 1 "$out" "*has no valid build attestation*"
  # gh installed but not logged in: attestation verify cannot run, so only
  # SHA256SUMS is checked, with a note, never a refusal that reads as tampering.
  printf '#!/bin/sh
echo "To get started with GitHub CLI, please run: gh auth login" >&2
exit 4
' > "${T}/fake/gh"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  expect "gh not logged in: installed, attestation not checked" "$rc" 0 "$out" "*attestation was not checked*Installed og ${h1} from release v9.9.9*"
  rm -rf "${C}/bin/.og"
  printf '#!/bin/sh
exit 0
' > "${T}/fake/gh"
  printf 'tampered' >> "${S}/og-linux-aarch64"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  expect "a binary that does not match SHA256SUMS is refused" "$rc" 1 "$out" "*og-linux-aarch64 of release v9.9.9 does not match its SHA256SUMS*"
  [ ! -e "${C}/bin/.og/og-linux-x86_64" ] && ok "a refused release installs nothing" || bad "a refused release left a binary"
  # A copy that fails (bin/.og not writable) keeps the old pair and fails.
  (cd "$S" && for f in $OGS; do printf 'og-tree-hash:%s;' "$h1" > "$f"; done \
    && { sha256sum og-* 2> /dev/null || shasum -a 256 og-*; } > SHA256SUMS)
  plant "$h0"
  chmod 555 "${C}/bin/.og"
  out=$(PATH="${T}/fake:${PATH}" OG_RELEASE_BASE="http://127.0.0.1:${port}" bash "$OG" install 2>&1); rc=$?
  chmod 755 "${C}/bin/.og"
  expect "a copy into bin/.og that fails is an error" "$rc" 1 "$out" "*could not copy og-linux-x86_64*"
  [[ "$out" != *"Installed og"* ]] && [ "$(bash "$OG" built)" = "$h0" ] && [ -z "$(ls -A "${C}/bin/.og" | grep tmp)" ] \
    && ok "a failed copy keeps the old pair and leaves no temporary file" || bad "after a failed copy: $(ls -A "${C}/bin/.og"), built $(bash "$OG" built)"
  rm -rf "${C}/bin/.og"
  # A network error on SHA256SUMS is an error, never a fallback to a build.
  printf '#!/bin/sh\necho "fake engine: must not be reached" >&2\nexit 99\n' > "${T}/fake/engine"; chmod 755 "${T}/fake/engine"
  out=$(PATH="${T}/fake:${PATH}" CONTAINER_ENGINE=engine OG_RELEASE_BASE="http://127.0.0.1:1" bash "$OG" install 2>&1); rc=$?
  expect "a release download that fails is an error, not a build" "$rc" 1 "$out" "*could not download http://127.0.0.1:1/v9.9.9/SHA256SUMS*"
  [[ "$out" != *"must not be reached"* ]] && ok "no build after a failed download" || bad "a failed download started a build"
  # A release without SHA256SUMS (404) has no binaries: build instead.
  out=$(PATH="${T}/fake:${PATH}" CONTAINER_ENGINE=engine OG_RELEASE_BASE="http://127.0.0.1:${port}/none" bash "$OG" install 2>&1); rc=$?
  expect "a release without binaries falls back to a build" "$rc" 99 "$out" "*has no og binaries: building them*must not be reached*"
  kill "$srv" 2> /dev/null; wait "$srv" 2> /dev/null
  g tag -d v9.9.9 > /dev/null
else
  echo "SKIP release download cases: no og (OG or bin/og) or no curl"
fi

# The builder must mount the compile-time table beside /src. The fake
# engine refuses its absence and stops before any cargo invocation.
printf '#!/usr/bin/env bash\nfor arg in "$@"; do\n  case $arg in *"/assets/imprinted_regions.tsv:/assets/imprinted_regions.tsv:ro") echo EMBEDDED_TABLE_MOUNT_OK; exit 99 ;; esac\ndone\necho EMBEDDED_TABLE_MOUNT_MISSING\nexit 98\n' > "${T}/fake/embed-engine"
chmod 755 "${T}/fake/embed-engine"
out=$(PATH="${T}/fake:${PATH}" CONTAINER_ENGINE=embed-engine bash "$OG" build 2>&1); rc=$?
expect "the builder mounts its embedded table" "$rc" 99 "$out" "*EMBEDDED_TABLE_MOUNT_OK*"
cat > "${T}/fake/embed-sf-engine" <<'EOF'
#!/usr/bin/env bash
acmg=0; primary=0
for arg in "$@"; do
  case $arg in
    *"/assets/acmg_sf.tsv:/assets/acmg_sf.tsv:ro") acmg=1 ;;
    *"/assets/cpsr_acmg_primary.txt:/assets/cpsr_acmg_primary.txt:ro") primary=1 ;;
  esac
done
if [ "$acmg" -eq 1 ] && [ "$primary" -eq 1 ]; then
  echo EMBEDDED_SF_MOUNTS_OK; exit 99
fi
echo EMBEDDED_SF_MOUNTS_MISSING; exit 98
EOF
chmod 755 "${T}/fake/embed-sf-engine"
out=$(PATH="${T}/fake:${PATH}" CONTAINER_ENGINE=embed-sf-engine bash "$OG" build 2>&1); rc=$?
expect "the builder mounts the secondary-findings assets" "$rc" 99 "$out" "*EMBEDDED_SF_MOUNTS_OK*"
# The couple screen compiles in the CYP21A2 row of bin/cn_loci.tsv. Its path
# /src/crates/og-couple/../../../bin resolves to /bin in the builder.
cat > "${T}/fake/embed-cn-engine" <<'EOF'
#!/usr/bin/env bash
for arg in "$@"; do
  case $arg in *"/bin/cn_loci.tsv:/bin/cn_loci.tsv:ro") echo EMBEDDED_CN_MOUNT_OK; exit 99 ;; esac
done
echo EMBEDDED_CN_MOUNT_MISSING; exit 98
EOF
chmod 755 "${T}/fake/embed-cn-engine"
out=$(PATH="${T}/fake:${PATH}" CONTAINER_ENGINE=embed-cn-engine bash "$OG" build 2>&1); rc=$?
expect "the builder mounts the copy-number catalog" "$rc" 99 "$out" "*EMBEDDED_CN_MOUNT_OK*"

# Outside git the hash cannot be checked: a note, never a silent OK.
N="${T}/nogit"
plant "$h1"
cp -R "$C" "$N" && rm -rf "${N}/.git"
out=$(bash "${N}/rust/og.sh" check); rc=$?
expect "binaries outside a git checkout: a note" "$rc" 0 "$out" "NOTE: og is built, but this is not a git checkout*"

[ "$fails" -eq 0 ] && echo "All og check cases passed" || echo "${fails} og check case(s) failed"
exit "$fails"
