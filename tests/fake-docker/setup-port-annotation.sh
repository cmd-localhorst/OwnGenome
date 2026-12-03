#!/usr/bin/env bash
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
FIX="${REPO_ROOT}/tests/fixtures/setup-annotation"
v=$EXOMISER_DATA_VERSION

# A checkout whose versions.env pins the Exomiser zips made here.
COPY="${CASE_WORK}/checkout"
mkdir -p "${COPY}/scripts"
for f in "${REPO_ROOT}"/scripts/*; do ln -s "$f" "${COPY}/scripts/${f##*/}"; done
for f in assets bin; do ln -s "${REPO_ROOT}/${f}" "${COPY}/${f}"; done
# bin/og is the og under test: rust/og.sh, which would rebuild it, says it is current.
mkdir -p "${COPY}/rust"
printf '#!/usr/bin/env bash\nexit 0\n' > "${COPY}/rust/og.sh"
chmod +x "${COPY}/rust/og.sh"
cp "${REPO_ROOT}/versions.env" "${COPY}/versions.env"
SETUP="${COPY}/scripts/setup.sh"

export FAKE_DOWNLOAD_DIR="${CASE_WORK}/downloads"
export FETCH_TRIES=1 FETCH_WAIT=0
mkdir -p "$FAKE_DOWNLOAD_DIR"
sha() { sha256sum "$1" 2>/dev/null | awk '{print $1}' || shasum -a 256 "$1" | awk '{print $1}'; }

# AnnotSV's bundle: its gene folder and the benign files the merge adds to.
b="${CASE_WORK}/bundle/Annotations_Human"
mkdir -p "${b}/Genes/GRCh38" "${b}/SVincludedInFt/BenignSV/GRCh38"
printf 'genes\n' > "${b}/Genes/GRCh38/genes.tsv"
for t in Loss Gain Ins Inv; do
  printf 'chr1\t1\t2\tbundle_%s\n' "$t" > "${b}/SVincludedInFt/BenignSV/GRCh38/benign_${t}_SV_GRCh38.sorted.bed"
done
tar -czf "${FAKE_DOWNLOAD_DIR}/Annotations_Human_${ANNOTSV_ANNOTATIONS_VERSION}.tar.gz" -C "${CASE_WORK}/bundle" Annotations_Human
# gnomAD-SV's sites and the MANE summary, pinned through the environment as
# setup.sh allows.
gzip -nc < "${FIX}/gnomad.v4.1.sv.sites.40-records.vcf" > "${FAKE_DOWNLOAD_DIR}/gnomad.v${GNOMAD_SV_VERSION}.sv.sites.vcf.gz"
gzip -nc < "${FIX}/MANE.GRCh38.v1.5.summary.30-lines.txt" > "${FAKE_DOWNLOAD_DIR}/MANE.GRCh38.v${MANE_RELEASE}.summary.txt.gz"
GNOMAD_SV_SHA256=$(sha "${FAKE_DOWNLOAD_DIR}/gnomad.v${GNOMAD_SV_VERSION}.sv.sites.vcf.gz")
MANE_SUMMARY_SHA256=$(sha "${FAKE_DOWNLOAD_DIR}/MANE.GRCh38.v${MANE_RELEASE}.summary.txt.gz")
export GNOMAD_SV_SHA256 MANE_SUMMARY_SHA256
# Exomiser's two zips, each with its data folder.
for part in hg38 phenotype; do
  printf 'Exomiser %s data\n' "$part" > "${CASE_WORK}/exomiser-${part}.txt"
  stored_zip "${v}_${part}/${v}_${part}.mv.db" "${CASE_WORK}/exomiser-${part}.txt" "${FAKE_DOWNLOAD_DIR}/${v}_${part}.zip"
  printf 'EXOMISER_%s_SHA256="%s"\n' "$(printf '%s' "$part" | tr '[:lower:]' '[:upper:]')" \
    "$(sha "${FAKE_DOWNLOAD_DIR}/${v}_${part}.zip")" >> "${COPY}/versions.env"
done

# The fake container: AnnotSV merges each adapter in BenignSV/GRCh38 into its
# benign beds and deletes it; og setup unzip is og's, run on the host paths.
use_output_hook
cat > "${CASE_WORK}/tool" <<'TOOL'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
umask 022   # a container's, not the one setup.sh runs under
shift       # the image
case "$1" in
  AnnotSV)
    dir="" out=""
    while [ $# -gt 0 ]; do
      case "$1" in
        -annotationsDir) dir=$(host_path "$2") ;;
        -outputFile) out=$(host_path "$2") ;;
      esac
      shift
    done
    echo "AnnotSV 3.5 (fake): merging the benign SVs"
    if [ -n "${FAKE_ANNOTSV_FAIL:-}" ]; then echo "fake AnnotSV: $FAKE_ANNOTSV_FAIL" >&2; exit 3; fi
    benign="${dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38"
    for a in "${benign}"/gnomad.v4.0.sv.chr*.vcf.gz; do
      [ -e "$a" ] || continue
      gzip -dc "$a" | awk -F'\t' -v OFS='\t' -v d="$benign" '
        !/^#/ { t = $5; gsub(/[<>]/, "", t)
                f = (t == "DEL") ? "Loss" : (t == "DUP") ? "Gain" : (t == "INS") ? "Ins" : "Inv"
                print $1, $2, $2 + 1, $3 >> (d "/benign_" f "_SV_GRCh38.sorted.bed") }'
      rm -f "$a"
    done
    printf 'AnnotSV_ID\nsetup_probe\n' > "$out" ;;
  /pgp-bin/og)
    [ "$2/$3" = setup/unzip ]
    "${REPO_ROOT}/bin/og" setup unzip "$(host_path "$4")" "$(host_path "$5")" ;;
  *) echo "fake container: unexpected $*" >&2; exit 2 ;;
esac
TOOL
chmod +x "${CASE_WORK}/tool"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tool"

# side_tree DIR: every file and link under DIR with its mode and checksum.
side_tree() {
  (cd "$1" && find . \( -type f -o -type l \) -print | LC_ALL=C sort | while IFS= read -r f; do
    if [ -L "$f" ]; then printf '%s -> %s\n' "$f" "$(readlink "$f")"
    else printf '%s %s %s\n' "$f" "$(stat -c %a "$f" 2>/dev/null || stat -f %Lp "$f")" "$(cksum < "$f")"; fi
  done)
}

# Run one installer on a prepared tree and keep its output and Docker calls.
install_case() {
  local name=$1 rc=$2 g start
  shift 2
  g="${CASE_WORK}/${name}-og/genome"
  mkdir -p "$g"
  if declare -F "seed_${name//-/_}" > /dev/null; then "seed_${name//-/_}" "$g"; fi
  start=$(wc -l < "$FAKE_DOCKER_LOG")
  run_expect "$rc" "${name}-og" "$SETUP" "${@//@G@/$g}"
  tail -n "+$((start + 1))" "$FAKE_DOCKER_LOG" > "${CASE_WORK}/${name}-og.calls"
}

# --- AnnotSV's data ------------------------------------------------------------------
install_case annotsv 0 --annotsv-data @G@
A="${CASE_WORK}/annotsv-og/genome/annotsv_annotations"
benign="${A}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38"
[ "$(cat "${benign}/gnomad-sv.installed")" = "gnomAD-SV ${GNOMAD_SV_VERSION} sha256 ${GNOMAD_SV_SHA256}" ] \
  || fail "gnomad-sv.installed holds '$(cat "${benign}/gnomad-sv.installed")'"
[ "$(cat "${A}/mane_select_refseq.release")" = "MANE ${MANE_RELEASE} sha256 ${MANE_SUMMARY_SHA256}" ] \
  || fail "mane_select_refseq.release holds '$(cat "${A}/mane_select_refseq.release")'"
kept=$(grep -vc '^chr1	1	2	bundle_' "${benign}"/benign_*_SV_GRCh38.sorted.bed | awk -F: '{n += $2} END {print n}')
[ "$kept" -gt 0 ] || fail "the merge run added no gnomAD-SV record to the benign beds"
[ "$(wc -l < "${A}/mane_select_refseq.txt")" -gt 0 ] || fail "no MANE Select transcript was installed"
output_has annotsv-og "^\\[OK\\] gnomAD-SV ${GNOMAD_SV_VERSION//./[.]}: ${kept} common SVs merged into AnnotSV's benign set"
for f in "${A}"/.setup-merge*; do [ ! -e "$f" ] || fail "the merge run left ${f}"; done
[ -z "$(find "${A}" -name 'gnomad.v4.0.sv.chr*')" ] || fail "the adapter outlived the merge run"
install_case annotsv-no-keep 0 --no-keep-downloads --annotsv-data @G@
[ -z "$(find "${CASE_WORK}/annotsv-no-keep-og/genome/downloads" -type f ! -name '.*' 2>/dev/null)" ] \
  || fail "--no-keep-downloads kept: $(find "${CASE_WORK}/annotsv-no-keep-og/genome/downloads" -type f)"

# A second run finds everything installed.
seed_annotsv_again() { cp -a "${CASE_WORK}/annotsv-og/genome/." "$1/"; }
install_case annotsv-again 0 --annotsv-data @G@
output_has annotsv-again-og 'AnnotSV annotation data already present'
output_has annotsv-again-og "gnomAD-SV ${GNOMAD_SV_VERSION//./[.]} frequencies for AnnotSV already present"
output_has annotsv-again-og "MANE ${MANE_RELEASE//./[.]} Select transcripts for AnnotSV already present"
[ ! -s "${CASE_WORK}/annotsv-again-og.calls" ] || fail "a second --annotsv-data made calls: $(cat "${CASE_WORK}/annotsv-again-og.calls")"

# The merge run fails: setup says so with the tail of AnnotSV's log, keeps the
# sites download and records nothing.
FAKE_ANNOTSV_FAIL='planted failure' install_case annotsv-merge-fails 1 --annotsv-data @G@
output_has annotsv-merge-fails-og "AnnotSV's merge run: exit 3, gnomad[.]v4[.]0[.]sv[.]chrAll[.]from-v${GNOMAD_SV_VERSION//./[.]}-sites[.]vcf[.]gz still there"
output_has annotsv-merge-fails-og '^fake AnnotSV: planted failure$'
[ ! -e "${CASE_WORK}/annotsv-merge-fails-og/genome/annotsv_annotations/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed" ] \
  || fail "a failed merge run recorded gnomad-sv.installed"

# --- Exomiser's data -----------------------------------------------------------------
install_case exomiser 0 --exomiser-data @G@
for part in hg38 phenotype; do
  f="${CASE_WORK}/exomiser-og/genome/reference/exomiser-${v}/${v}_${part}/${v}_${part}.mv.db"
  cmp "$f" "${CASE_WORK}/exomiser-${part}.txt" || fail "og unpacked ${f} wrong"
  [ "$(stat -c %a "$f" 2>/dev/null || stat -f %Lp "$f")" = 600 ] || fail "og left ${f} readable by others"
done
install_case exomiser-no-keep 0 --no-keep-downloads --exomiser-data @G@
[ -z "$(find "${CASE_WORK}/exomiser-no-keep-og/genome/downloads" -type f ! -name '.*' 2>/dev/null)" ] \
  || fail "--no-keep-downloads kept an Exomiser zip"

# --- reuse an existing installation ---------------------------------------
for flag in --annotsv-data --exomiser-data; do
  g="${CASE_WORK}/${flag#--}-migrate"
  rm -rf "$g"
  case $flag in
    --annotsv-data) cp -a "${CASE_WORK}/annotsv-og/genome" "$g" ;;
    --exomiser-data) cp -a "${CASE_WORK}/exomiser-og/genome" "$g" ;;
  esac
  before=$(side_tree "$g")
  start=$(wc -l < "$FAKE_DOCKER_LOG")
  run_expect 0 "${flag#--}-migrate" "$SETUP" "$flag" "$g"
  if tail -n "+$((start + 1))" "$FAKE_DOCKER_LOG" | grep -E '^(curl|wget) |^run '; then
    fail "og downloaded or ran a container on the existing tree (${flag})"
  fi
  [ "$(side_tree "$g")" = "$before" ] || fail "og changed the existing tree (${flag})"
  echo "[OK] og on existing ${flag} tree: nothing downloaded, nothing run, nothing changed"
done
