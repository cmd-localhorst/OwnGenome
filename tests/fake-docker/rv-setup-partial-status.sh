#!/usr/bin/env bash
# setup.sh says "Setup complete!" and exits 0 only when it installed
# everything. When an install fails or is skipped, it prints "Setup finished:
# core ready, N items missing", lists each item with the command that retries
# it, and exits 3.
#
# The fake downloads fail their pinned checksums and og is not built for both
# Linux arches here, so a plain fake setup always misses something. To reach
# the complete case, setup.sh runs from a copy of the checkout (not a git
# checkout, so og.sh has no tree to compare) with two placeholder og binaries,
# and GENOME_DIR holds what the pinned downloads would have installed. A fake
# sha256sum gives the files setup.sh checks by digest their pinned values.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

use_output_hook
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
seed_clinical_downloads
export FETCH_TRIES=1 FETCH_WAIT=0
# The downloads go through the real og (og setup fetch); the placeholder og
# binaries below stand in for the og the installers run.
export OG="${REPO_ROOT}/bin/og"

COPY="${CASE_WORK}/checkout"
mkdir -p "${COPY}/rust" "${COPY}/bin/.og"
cp -R "${REPO_ROOT}/scripts" "${REPO_ROOT}/assets" "${REPO_ROOT}/versions.env" "$COPY/"
cp "${REPO_ROOT}/rust/og.sh" "${COPY}/rust/og-original.sh"
cat > "${COPY}/rust/og.sh" <<'OG_SH'
#!/usr/bin/env bash
[ "${FAKE_OG_BUILD_FAIL:-}" != yes ] || exit 1
exec "$(dirname "$0")/og-original.sh" "$@"
OG_SH
chmod +x "${COPY}/rust/og.sh"
for f in "${REPO_ROOT}"/bin/*; do
  [ -f "$f" ] && cp "$f" "${COPY}/bin/"
done
for a in x86_64 aarch64; do
  printf '#!/bin/sh\nexit 0\n' > "${COPY}/bin/.og/og-linux-${a}"
  chmod +x "${COPY}/bin/.og/og-linux-${a}"
done
SETUP="${COPY}/scripts/setup.sh"

# The Rust installer checks SHA-256 itself. Pin the fixture's real bytes in
# this checkout's settings.
fixture_sha=$(printf 'x\n' | sha256sum | awk '{print $1}')
for key in TANDEM_REPEATS_SHA256 GNOMAD_MITO_SHA256 ROH_AF_PANEL_SHA256 \
           SOMALIER_SITES_SHA256 VB2_PANEL_UD_SHA256 VB2_PANEL_MU_SHA256 VB2_PANEL_BED_SHA256; do
  printf '%s="%s"\n' "$key" "$fixture_sha" >> "${COPY}/versions.env"
done

# seed_installed G: what phases 4 and 5 install, as setup.sh finds it when
# it is already there. AnnotSV's bundle is left out with "no-annotsv".
seed_installed() {
  local g=$1 r="$1/reference" a="$1/annotsv_annotations" u
  mkdir -p "${r}/somalier" "${r}/verifybamid2" "${r}/strchive-${STRCHIVE_VERSION}" "${g}/gnomad_mito"
  printf 'x\n' > "${r}/GRCh38_no_alt_analysis_set.dict"
  # The pinned data files, by the paths common.sh's data_file gives them.
  # shellcheck disable=SC2016  # expanded by the inner bash
  while read -r u; do
    mkdir -p "${u%/*}"
    printf 'x\n' > "$u"
  done < <(GENOME_DIR=$g bash -c '. "$1"; for n in delly_exclude cytoband hla_dat gencode_genes gencode_exons; do data_file "$n" || true; done' _ "${COPY}/scripts/lib/common.sh")
  for u in somalier/sites.hg38.vcf.gz \
           verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.UD verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.mu \
           verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.bed "${TANDEM_REPEATS_URL##*/}" \
           "$(basename "${TANDEM_REPEATS_URL}" .gz)" "strchive-${STRCHIVE_VERSION}/catalog.json" \
           "strchive-${STRCHIVE_VERSION}/str_ranges.tsv"; do
    printf 'x\n' > "${r}/${u}"
  done
  printf 'x\n' > "${g}/gnomad_mito/${GNOMAD_MITO_URL##*/}"
  # Step 11's panel with its index and setup's record of that index, as
  # setup.sh leaves them.
  mkdir -p "${g}/roh_af"
  printf 'x\n' > "${g}/roh_af/${ROH_AF_PANEL_URL##*/}"
  printf 'x\n' > "${g}/roh_af/${ROH_AF_PANEL_URL##*/}.tbi"
  printf 'panel=%s tbi=%s\n' "$fixture_sha" "$fixture_sha" > "${g}/roh_af/${ROH_AF_PANEL_URL##*/}.tbi.checked"
  printf 'release=%s eh=%s loci=%s converter=og-str-catalog-3 extra=off\n' \
    "$STRCHIVE_VERSION" "$STRCHIVE_EH_SHA256" "$STRCHIVE_LOCI_SHA256" > "${r}/strchive-${STRCHIVE_VERSION}/catalog.stamp"
  [ "${2:-}" = no-annotsv ] && return 0
  mkdir -p "${a}/Annotations_Human/Genes/GRCh38" "${a}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38"
  printf 'gnomAD-SV %s sha256 %s\n' "$GNOMAD_SV_VERSION" "$GNOMAD_SV_SHA256" \
    > "${a}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed"
  printf 'NM_000001.1\n' > "${a}/mane_select_refseq.txt"
  printf 'MANE %s sha256 %s\n' "$MANE_RELEASE" "$MANE_SUMMARY_SHA256" > "${a}/mane_select_refseq.release"
}

# 1. Everything installs: the banner, no missing list, exit 0.
G="${CASE_WORK}/complete"
seed_installed "$G"
run_expect 0 complete "$SETUP" "$G"
output_has complete '^  Setup complete!$'
output_lacks complete 'Setup finished|Missing \(|exits with status 3'

# 2. The AnnotSV download fails: no banner, AnnotSV and its retry, exit 3.
G="${CASE_WORK}/annotsv"
seed_installed "$G" no-annotsv
FAKE_DOWNLOAD_FAIL='lbgi\.fr' run_expect 3 annotsv "$SETUP" "$G"
output_lacks annotsv 'Setup complete'
output_has annotsv '^  Setup finished: core ready, 1 item missing$'
output_has annotsv '^  - AnnotSV data: the bundle, gnomAD-SV .* \(step 05\)$'
output_has annotsv "^      retry: .*/scripts/setup\\.sh --annotsv-data \"${G}\"$"
output_has annotsv 'Setup exits with status 3: a partial setup'
[ "$(grep -c '^  - ' "${CASE_WORK}/annotsv.out")" -eq 1 ] || fail 'annotsv lists more than the AnnotSV data'

# 3. Too little disk for the two VEP caches: each skipped cache is listed
# with its own retry, the bundle still installs, exit 3.
mkdir -p "${CASE_WORK}/low-bin"
cat > "${CASE_WORK}/low-bin/df" <<'DF'
#!/usr/bin/env bash
echo 'Filesystem 1024-blocks Used Available Capacity Mounted on'
echo 'fakefs 41943040 0 41943040 0% /'
DF
chmod +x "${CASE_WORK}/low-bin/df"
G="${CASE_WORK}/low"
seed_installed "$G"
PATH="${CASE_WORK}/low-bin:${PATH}" run_expect 3 low "$SETUP" "$G"
output_lacks low 'Setup complete'
output_has low '^  Setup finished: core ready, 2 items missing$'
output_has low "^  - VEP ${VEP_CACHE_RELEASE} cache \\(steps 13, 30, 23 and 31\\)$"
output_has low "^      retry: .*/scripts/setup\\.sh --vep-cache \"${G}\"$"
output_has low "^  - VEP ${PCGR_VEP_CACHE_RELEASE} cache \\(step 17, CPSR\\)$"
output_has low "^      retry: .*/scripts/setup\\.sh --clinical-data \"${G}\"$"
output_lacks low '^  - PCGR'
[ -d "${G}/pcgr_data/${PCGR_DATA_BUNDLE}/data" ] || fail 'the bundle was not installed beside the skipped caches'

# 4. --no-clinical-data is a choice, not a gap: complete, exit 0.
G="${CASE_WORK}/opt-out"
seed_installed "$G"
run_expect 0 opt_out "$SETUP" --no-clinical-data "$G"
output_has opt_out '^  Setup complete!$'

# 5. A plain fake setup misses several items: each has a retry line.
G="${CASE_WORK}/plain"
mkdir -p "$G"
run_expect 3 plain "$SETUP" "$G"
output_lacks plain 'Setup complete'
items=$(grep -c '^  - ' "${CASE_WORK}/plain.out")
retries=$(grep -c '^      retry: ' "${CASE_WORK}/plain.out")
[ "$items" -ge 5 ] && [ "$items" -eq "$retries" ] || fail "plain lists ${items} items and ${retries} retry lines"
output_has plain "^  Setup finished: core ready, ${items} items missing$"
output_has plain "retry: .*/scripts/setup\\.sh --sample-qc-data \"${G}\"$"
output_has plain "retry: .*/scripts/setup\\.sh --strchive-data \"${G}\"$"

# Repeat each state from the same files and paths. Compare all phase headers,
# the complete summary blocks, missing items and retries, and the exit code.
seed_parity() {
  seed_installed "$1"
  seed_reference "$1"
  seed_clinvar "$1"
  local f rel
  for f in clinvar_conflicting_plp_chr.vcf.gz clinvar_conflicting_plp_chr.vcf.gz.tbi RELEASE; do
    printf 'x\n' > "$1/clinvar/$f"
  done
  mkdir -p "$1/tools/pgsc_calc-${PGSC_CALC_VERSION}" "$1/prs_scores"
  printf 'x\n' > "$1/tools/pgsc_calc-${PGSC_CALC_VERSION}/main.nf"
  awk -F'\t' '$1 ~ /^PGS[0-9]+$/ {print $1}' "${COPY}/assets/pgs_scores.tsv" |
    while read -r id; do printf 'x\n' > "$1/prs_scores/${id}.txt.gz"; done
  for rel in "$VEP_CACHE_RELEASE" "$PCGR_VEP_CACHE_RELEASE"; do
    mkdir -p "$1/vep_cache/homo_sapiens/${rel}_GRCh38"
    printf 'x\n' > "$1/vep_cache/homo_sapiens/${rel}_GRCh38/info.txt"
  done
  mkdir -p "$1/pcgr_data/${PCGR_DATA_BUNDLE}/data/grch38"
}

summary_lines() {
  awk '/^=== .* ===$/ { summary=0; print; next }
    /^  (Setup (complete!|finished:)|Base setup complete!)/ { summary=1; print prev }
    summary || /^Missing \(|^  - |^      retry: |^Everything setup/ {print}
    { prev=$0 }' "$1"
}

export NXF_HOME="${CASE_WORK}/nx-home"
mkdir -p "${NXF_HOME}/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}"
# Only these two rows run in this fixture, with the second forced to fail.
# setup-everything.sh exercises retries with the indexed-data installers.
printf 'setup\t--strchive-data\t-\t-\tSTRchive fixture\nsetup\t--kir-data\t-\t-\tforced download failure\n' \
  > "${COPY}/assets/everything.tsv"
G="${CASE_WORK}/parity data"
for state in all-present bad-checksum og-unbuildable no-clinical base-scope everything; do
  for side in direct og; do
    rm -rf "$G"
    seed_parity "$G"
    prep=() args=() expected=0
    case "$state" in
      bad-checksum)
        printf 'wrong\n' > "$G/gnomad_mito/${GNOMAD_MITO_URL##*/}"
        expected=3 ;;
      og-unbuildable)
        prep+=(FAKE_OG_BUILD_FAIL=yes)
        expected=3 ;;
      no-clinical)
        args+=(--no-clinical-data) ;;
      base-scope)
        prep+=(SETUP_EVERYTHING_SCOPE=base) ;;
      everything)
        args+=(--everything)
        # The row's setup scope forces yes. Give it the matching stamp.
        stamp="$G/reference/strchive-${STRCHIVE_VERSION}/catalog.stamp"
        sed "s/extra=off/extra=$(sha256sum "${COPY}/assets/str_extra_loci.json" | awk '{print $1}')/" "$stamp" > "${stamp}.new"
        mv "${stamp}.new" "$stamp"
        prep+=(FAKE_DOWNLOAD_FAIL=IPDKIR)
        expected=3 ;;
    esac
    name="${state}-${side}"
    if [ "$side" = direct ]; then
      run_expect "$expected" "$name" env PGP_ROOT="$COPY" "${prep[@]}" "$OG" setup install "${args[@]}" "$G"
    else
      run_expect "$expected" "$name" env "${prep[@]}" "$SETUP" "${args[@]}" "$G"
    fi
    summary_lines "${CASE_WORK}/${name}.out" > "${CASE_WORK}/${name}.summary"
  done
  diff -u "${CASE_WORK}/${state}-direct.summary" "${CASE_WORK}/${state}-og.summary" || fail "$state summary differs"
done

# A changed retry is caught even when the item, status and phases still match.
sed 's/retry: /retry: PLANTED /' "${CASE_WORK}/bad-checksum-og.summary" > "${CASE_WORK}/planted.summary"
if cmp -s "${CASE_WORK}/bad-checksum-direct.summary" "${CASE_WORK}/planted.summary"; then
  fail 'the comparison missed a changed retry command'
fi

# When REF_FASTA_MD5 is absent, fetch must look up the reference in the
# adjacent checksums file. An explicitly empty pin skips that lookup.
for side in direct og; do
  G="${CASE_WORK}/reference-unset-$side"
  : > "$FAKE_DOCKER_LOG"
  FAKE_DOWNLOAD_FAIL='md5checksums\.txt' run_expect 1 "fasta-unset-$side" \
    env -u REF_FASTA_MD5 "$SETUP" --no-clinical-data "$G"
  docker_log_has '/md5checksums\.txt ' 'an unset REF_FASTA_MD5 did not fetch the checksum list'
  [ ! -e "$G/reference/GRCh38_no_alt_analysis_set.fasta" ] || fail 'unverified reference was published'
  G="${CASE_WORK}/reference-empty-$side"
  seed_parity "$G"
  rm -f "$G/reference/GRCh38_no_alt_analysis_set.fasta"
  : > "$FAKE_DOCKER_LOG"
  FAKE_DOWNLOAD_FAIL='md5checksums\.txt' run_expect 0 "fasta-empty-$side" \
    env REF_FASTA_MD5= "$SETUP" --no-clinical-data "$G"
  [ -s "$G/reference/GRCh38_no_alt_analysis_set.fasta" ] || fail 'an explicitly unchecked reference was not downloaded'
  if grep -q '/md5checksums\.txt ' "$FAKE_DOCKER_LOG"; then
    fail 'an empty REF_FASTA_MD5 still fetched the checksum list'
  fi
done

# An empty data directory is not a PCGR install. Leave the incomplete
# destination in place and check that og reports the step 17 retry.
G="${CASE_WORK}/empty-pcgr"
seed_parity "$G"
rmdir "$G/pcgr_data/${PCGR_DATA_BUNDLE}/data/grch38"
run_expect 3 empty-pcgr "$SETUP" "$G"
output_has empty-pcgr '^  - PCGR/CPSR bundle .* \(step 17\)$'
output_has empty-pcgr '^      retry: .* --clinical-data '
output_lacks empty-pcgr 'PCGR/CPSR bundle already present'
[ ! -e "$G/pcgr_data/${PCGR_DATA_BUNDLE}/data/grch38" ] || fail 'og overlaid an incomplete PCGR bundle'

# A PCGR bundle can become ready after an unsuccessful disk check. The run
# still exits 3 even with no missing items, and has no cleanup to perform.
G="${CASE_WORK}/pcgr-disk-failure"
seed_parity "$G"
bundle="$G/pcgr_data/${PCGR_DATA_BUNDLE}"
rmdir "$bundle/data/grch38" "$bundle/data" "$bundle"
mkdir -p "${CASE_WORK}/pcgr-bin"
cat > "${CASE_WORK}/pcgr-bin/df" <<'DF'
#!/usr/bin/env bash
set -eu
if [ "$2" = "${PCGR_FIXTURE_BUNDLE%/*}" ]; then
  mkdir -p "$PCGR_FIXTURE_BUNDLE/data/grch38"
  exit 1
fi
exec "$REAL_DF" "$@"
DF
chmod +x "${CASE_WORK}/pcgr-bin/df"
run_expect 3 pcgr_disk_failure env PATH="${CASE_WORK}/pcgr-bin:$PATH" \
  PCGR_FIXTURE_BUNDLE="$bundle" REAL_DF="$(command -v df)" "$SETUP" "$G"
output_has pcgr_disk_failure 'Cannot read free space for PCGR/CPSR bundle'
output_has pcgr_disk_failure '^  Setup finished: core ready, clinical data setup incomplete$'
output_has pcgr_disk_failure 'Setup exits with status 3: a partial setup'
output_lacks pcgr_disk_failure 'cleanup pending|Fix the download cleanup problem|Setup complete|^Missing \('
[ -d "$bundle/data/grch38" ] || fail 'the failed disk check did not publish the synthetic PCGR bundle'

# Run a fresh VEP extraction through the default entry point. A Bash writer
# would trip the hook in common.sh, or pass a stage outside homo_sapiens.
G="${CASE_WORK}/rust-vep"
seed_parity "$G"
rm -rf "$G/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38"
export VEP_SETUP_TRACE="${CASE_WORK}/vep-writer"
export VEP_ROOT="$G/vep_cache" REAL_TAR
REAL_TAR=$(command -v tar)
awk '/^install_vep_cache\(\) \{/ { print; print "  echo bash >> \"$VEP_SETUP_TRACE\""; next } {print}' \
  "${COPY}/scripts/lib/common.sh" > "${COPY}/scripts/lib/common.new"
mv "${COPY}/scripts/lib/common.new" "${COPY}/scripts/lib/common.sh"
mkdir -p "${CASE_WORK}/vep-bin"
cat > "${CASE_WORK}/vep-bin/tar" <<'TAR'
#!/usr/bin/env bash
set -eu
case " $* " in
  *homo_sapiens_vep_*GRCh38.tar.gz*)
    stage=
    for a in "$@"; do
      case "$a" in "$VEP_ROOT"/homo_sapiens/.extract.*) stage=$a ;; esac
    done
    [ -d "$stage" ] || { echo "VEP stage was not under homo_sapiens" >&2; exit 1; }
    [ -f "$VEP_ROOT/.setup.lock.flock" ] || exit 1
    if flock -n "$VEP_ROOT/.setup.lock.flock" true; then
      echo "VEP extraction ran without a held kernel lock" >&2
      exit 1
    fi
    printf 'rust\n' >> "$VEP_SETUP_TRACE" ;;
esac
exec "$REAL_TAR" "$@"
TAR
chmod +x "${CASE_WORK}/vep-bin/tar"
PATH="${CASE_WORK}/vep-bin:$PATH" run_expect 0 rust-vep "$SETUP" "$G"
[ "$(cat "$VEP_SETUP_TRACE")" = rust ] || fail "the default run called the Bash VEP writer"
[ -s "$G/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt" ] || fail 'og did not publish the VEP cache'
