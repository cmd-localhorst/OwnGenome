#!/usr/bin/env bash
# write_manifest.sh: record what produced a sample's outputs.
#
# Usage: GENOME_DIR=... bin/write_manifest.sh <sample> <written_by> [declared_sex]
#
# Writes ${GENOME_DIR}/<sample>/run_manifest.tsv, three tab-separated columns
# (section, key, value):
#   run      written_utc, written_by, git_commit, og_tree_hash (the rust/ tree
#            the og binary in bin/.og was built from, or "not built"),
#            pipeline_version (the OwnGenome release: the version in
#            nextflow.config's manifest block), declared_sex,
#            model_type (WES for an exome), intervals (the regions the run
#            called, INTERVALS as run-all.sh passes it to --intervals; no
#            row for a whole-genome run, nor for step 29's
#            genome and chip)
#   version  every NAME=VALUE line of versions.env
#   image    each *_IMAGE reference and the digest Docker resolved it to
#            ("not pulled" when the image is not on this machine)
#   data     clinvar_file_date (##fileDate of the ClinVar file),
#            clinvar_conflicting (step 06's conflicting subset: its ##fileDate
#            and sha256, or "not installed"), gnomad_mito
#            (step 20's gnomAD chrM sites, installed or not), vep_cache,
#            pcgr_bundle, cpsr_clinvar_release (the ClinVar release in the PCGR
#            bundle CPSR uses), pypgx_bundle, ancestry_panel (pgsc_calc's panel,
#            installed or not), hla_database (the newest IPD-IMGT/HLA release
#            named in the hla.dat the run used), pgs:<ID> (the header lines of
#            each PGS scoring file)
#
# MODEL_TYPE: WES records the exome model; WGS clears it. If unset, preserve
# a WES row from the existing manifest when refreshing its other rows.
# HLA_DAT: the hla.dat the run used (run-all.sh passes it). Without it the
# script reads the one setup.sh installs (data_file hla_dat), then an older
# t1k_idx/hlaidx/hla.dat, then the release in the name of the T1K index folder
# step 08 builds (t1k_idx/t1k-<version>_imgt-<release>_gencode-<release>/).
# ANCESTRY_PANEL: the panel path, as run-all.sh reads it (default
# reference/pgsc_calc/<PGSC_PANEL>.tar.zst; none = not used).
#
# run-all.sh calls it when a run starts and again just before the reports, so
# an image a step pulled during the run gets its digest; the two report scripts
# call it when the sample has no manifest yet. The HTML report prints it in its footer.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample> <written_by> [declared_sex]}
WRITTEN_BY=${2:?Usage: $0 <sample> <written_by> [declared_sex]}
DECLARED_SEX=${3:-}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=../scripts/lib/common.sh
. "$(dirname "$0")/../scripts/lib/common.sh"
validate_sample "$SAMPLE"

OUT="${GENOME_DIR}/${SAMPLE}/run_manifest.tsv"
mkdir -p "${GENOME_DIR}/${SAMPLE}"
# Each writer builds its manifest in a temporary file of its own beside the
# manifest, then renames it over run_manifest.tsv. A run and a report script
# can write one sample's manifest at the same time: with one shared temporary
# name they truncated and appended to each other's file, and the rename left
# a manifest with rows missing or repeated. A rename within one folder is
# atomic, so a reader sees one writer's whole manifest, the last one's.
TMP=$(mktemp "${OUT}.XXXXXX")
trap 'rm -f "$TMP"' EXIT
row() { printf '%s\t%s\t%s\n' "$1" "$2" "$3" >> "$TMP"; }

row run written_utc "$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
row run written_by "$WRITTEN_BY"
commit="unknown (not a git checkout)"
if git -C "$PGP_ROOT" rev-parse --verify -q HEAD >/dev/null 2>&1; then
  commit=$(git -C "$PGP_ROOT" rev-parse HEAD)
  if [ -n "$(git -C "$PGP_ROOT" status --porcelain --untracked-files=no 2>/dev/null)" ]; then
    commit="${commit} (with uncommitted changes)"
  fi
fi
row run git_commit "$commit"
row run og_tree_hash "$(bash "${PGP_ROOT}/rust/og.sh" built 2> /dev/null || echo unknown)"
# The OwnGenome release: the version = '...' line inside the manifest { } block
# of nextflow.config (the release tag is v<version>). No row when there is none.
release=$(awk '
  /^[[:space:]]*manifest[[:space:]]*\{/ {inside = 1; next}
  inside && /^[[:space:]]*\}/ {inside = 0}
  inside && /^[[:space:]]*version[[:space:]]*=/ {
    s = $0; sub(/^[^=]*=[[:space:]]*/, "", s); sub(/[[:space:]]*(\/\/.*)?$/, "", s)
    gsub(/^["\047]|["\047]$/, "", s); print s; exit
  }' "${PGP_ROOT}/nextflow.config" 2>/dev/null || true)
if [ ! -r "${PGP_ROOT}/nextflow.config" ]; then
  echo "WARNING: cannot read ${PGP_ROOT}/nextflow.config: run_manifest.tsv gets no pipeline_version row" >&2
fi
[ -z "$release" ] || row run pipeline_version "$release"
[ -z "$DECLARED_SEX" ] || row run declared_sex "$DECLARED_SEX"

# The regions the run was limited to (INTERVALS, run-all.sh's --intervals), on
# one line with single spaces, so a tab or newline in the value cannot break
# the row. og summary collect reads it and marks the genome-wide sections
# partial. No row when the run called the whole genome, nor for genome or
# chip: step 29 reads the same INTERVALS, and those two are its whole genome
# and its CHIP genes, not regions the run was limited to.
read -r -d '' -a regions <<< "${INTERVALS:-}" || true
case "${regions[*]:-}" in
  ''|genome|chip) ;;
  *) row run intervals "${regions[*]}" ;;
esac

# versions.env as written (comments and blank lines dropped)
while IFS= read -r line || [ -n "$line" ]; do
  [[ "$line" =~ ^([A-Za-z0-9_]+)=(.*)$ ]] || continue
  value=${BASH_REMATCH[2]}
  value=${value%%#*}
  value=${value%"${value##*[![:space:]]}"}
  value=${value#\"}
  value=${value%\"}
  row version "${BASH_REMATCH[1]}" "$value"
done < "${PGP_ROOT}/versions.env"

# Every image, with the digest this machine holds for it
while IFS= read -r line || [ -n "$line" ]; do
  [[ "$line" =~ ^([A-Z0-9_]+_IMAGE)= ]] || continue
  name=${BASH_REMATCH[1]}
  ref=${!name:-}
  [ -n "$ref" ] || continue
  digest=$("$CONTAINER_ENGINE" image inspect --format '{{join .RepoDigests " "}}' "$ref" 2>/dev/null || true)
  if [ -z "$digest" ]; then
    id=$("$CONTAINER_ENGINE" image inspect --format '{{.Id}}' "$ref" 2>/dev/null || true)
    digest=${id:+local image ${id}}
  fi
  row image "$ref" "${digest:-not pulled}"
done < "${PGP_ROOT}/versions.env"

# header_lines FILE [MAX]: the leading '#' lines of a (gzipped) text file.
# Its consumer must read to the end (no early exit), or the pipe fails under pipefail.
header_lines() {
  { gzip -dcf "$1" 2>/dev/null || true; } | awk -v max="${2:-200}" '/^#/ {print; if (++n >= max) exit; next} {exit}'
}

clinvar_date="not found"
for f in clinvar/clinvar_pathogenic_chr.vcf.gz clinvar/clinvar_chr.vcf.gz clinvar/clinvar.vcf.gz; do
  [ -f "${GENOME_DIR}/${f}" ] || continue
  # The reader goes to the end of the header: an awk that exits at the first
  # match would end the pipe early and stop this script with SIGPIPE (141).
  d=$(header_lines "${GENOME_DIR}/${f}" | awk -F= '/^##fileDate=/ && d == "" {d = $2} END {print d}')
  if [ -n "$d" ]; then clinvar_date="${d} (${f})"; break; fi
done
row data clinvar_file_date "$clinvar_date"

# Step 06's conflicting subset (setup.sh builds it from the same release):
# its ##fileDate and sha256, as og recheck reads the installed one, so a subset
# that appears or is rebuilt for an unchanged release makes step 06 rerun-ready.
# "not installed" without the file or its .tbi (step 06 then does not check it).
conflicting="${GENOME_DIR}/clinvar/clinvar_conflicting_plp_chr.vcf.gz"
if [ -f "$conflicting" ] && [ -f "${conflicting}.tbi" ]; then
  d=$(header_lines "$conflicting" | awk -F= '/^##fileDate=/ && d == "" {d = $2} END {print d}')
  row data clinvar_conflicting "${d:-no fileDate} (sha256 $(_digest sha256 "$conflicting"))"
else
  row data clinvar_conflicting "not installed"
fi

# Step 20's gnomAD chrM sites: the pinned file (setup.sh) or not installed.
gnomad_mito="${GENOME_DIR}/gnomad_mito/${GNOMAD_MITO_URL##*/}"
if [ -s "$gnomad_mito" ]; then
  sha=$(_digest sha256 "$gnomad_mito")
  if [ "$sha" = "$GNOMAD_MITO_SHA256" ]; then
    row data gnomad_mito "gnomAD v3.1 ${GNOMAD_MITO_URL##*/} (sha256 ${sha}, the pinned file)"
  else
    row data gnomad_mito "${GNOMAD_MITO_URL##*/} (sha256 ${sha}, not the pinned GNOMAD_MITO_SHA256)"
  fi
else
  row data gnomad_mito "not installed (setup.sh installs it)"
fi

caches=""
for d in "${GENOME_DIR}"/vep_cache/homo_sapiens/*_GRCh38; do
  [ -f "${d}/info.txt" ] && caches="${caches:+${caches}, }$(basename "$d")"
done
row data vep_cache "${caches:-none installed}"
if [ -d "${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}/data" ]; then
  row data pcgr_bundle "${PCGR_DATA_BUNDLE} (installed)"
else
  row data pcgr_bundle "${PCGR_DATA_BUNDLE} (not installed)"
fi
# The ClinVar release inside the PCGR bundle, which CPSR (step 17) classifies
# with: the source_version of the clinvar row in the bundle's metadata tables
# (data/grch38/.METADATA/tsv/*_metadata.tsv, as PCGR reads them). It is older
# than the ClinVar file step 6 uses, so the reports print both.
cpsr_clinvar="PCGR bundle not installed"
meta_dir="${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}/data/grch38/.METADATA/tsv"
if [ -d "$meta_dir" ]; then
  cpsr_clinvar=$(awk -F'\t' 'FNR == 1 {a = v = 0; for (i = 1; i <= NF; i++) {if ($i == "source_abbreviation") a = i; if ($i == "source_version") v = i}; next}
    a && v && tolower($a) == "clinvar" && r == "" {r = $v} END {print r}' "$meta_dir"/*_metadata.tsv 2>/dev/null || true)
  cpsr_clinvar="${cpsr_clinvar:-not found in the PCGR bundle metadata}"
elif [ -d "${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}/data" ]; then
  cpsr_clinvar="not found (the PCGR bundle has no data/grch38/.METADATA/tsv)"
fi
row data cpsr_clinvar_release "$cpsr_clinvar"
bundle="${GENOME_DIR}/reference/pypgx-bundle"
if [ -d "$bundle" ]; then
  ref=$(git -C "$bundle" describe --tags --always 2>/dev/null || echo "present, not a git checkout")
  row data pypgx_bundle "$ref"
else
  row data pypgx_bundle "not installed"
fi
# pgsc_calc's ancestry panel: listed in versions.env either way, so say
# whether it is installed (step 26 needs the panel and its sites list).
panel=${ANCESTRY_PANEL:-${GENOME_DIR}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst}
if [ "$panel" = none ]; then
  row data ancestry_panel "not used (ANCESTRY_PANEL=none)"
elif [ -f "$panel" ] && [ -f "${panel%.tar.zst}_GRCh38_sites.tsv" ]; then
  row data ancestry_panel "$(basename "$panel" .tar.zst) (installed)"
else
  row data ancestry_panel "not installed (setup.sh --ancestry-panel)"
fi
# hla_release FILE: the newest "Rel. X.Y.Z" on the DT lines of an hla.dat.
hla_release() {
  awk '/^DT/ && match($0, /Rel\. [0-9]+\.[0-9]+\.[0-9]+/) {print substr($0, RSTART + 5, RLENGTH - 5)}' "$1" \
    | sort -t. -k1,1n -k2,2n -k3,3n | tail -1
}
hla=""
for f in "${HLA_DAT:-}" "$(data_file hla_dat || true)" "${GENOME_DIR}/t1k_idx/hlaidx/hla.dat"; do
  if [ -n "$f" ] && [ -f "$f" ]; then hla=$f; break; fi
done
idx=$(find "${GENOME_DIR}/t1k_idx" -mindepth 1 -maxdepth 1 -type d -name 't1k-*_imgt-*_gencode-*' 2>/dev/null | sort -V | tail -n 1 || true)
if [ -n "$hla" ]; then
  rel=$(hla_release "$hla")
  # IPD-IMGT-HLA_<release>/hla.dat (setup.sh) names its release in its folder.
  [ -n "$rel" ] || [[ ! "$(basename "$(dirname "$hla")")" =~ ^IPD-IMGT-HLA_([0-9.]+)$ ]] || rel=${BASH_REMATCH[1]}
  row data hla_database "IPD-IMGT/HLA ${rel:-release not found in ${hla#"${GENOME_DIR}"/}}"
elif [[ "$(basename "${idx:-none}")" =~ _imgt-([0-9.]+)_gencode- ]]; then
  row data hla_database "IPD-IMGT/HLA ${BASH_REMATCH[1]} (from the T1K index folder name; hla.dat not found)"
elif compgen -G "${GENOME_DIR}/${SAMPLE}/hla*/*_hla_genotype.tsv" >/dev/null; then
  row data hla_database "unknown (HLA calls exist, but no hla.dat or T1K index was found)"
else
  row data hla_database "not installed (setup.sh installs it)"
fi
for f in "${GENOME_DIR}"/prs_scores/*.txt.gz; do
  [ -f "$f" ] || continue
  id=$(basename "$f" .txt.gz)
  head=$(header_lines "$f" 60 | grep -E '^#(pgs_id|pgs_name|trait_reported|format_version|HmPOS_build|HmPOS_date|variants_number)=' \
    | sed 's/^#//' | paste -sd ';' - || true)
  row data "pgs:${id}" "${head:-no header lines}"
done

# Serialize the short publication step. During image and data lookups,
# another writer can publish an explicit model. Read it only under the
# lock so a refresh that finishes later inherits the latest model.
perl -MFcntl=LOCK_EX,O_RDONLY -e '
  use strict;
  use warnings;
  my ($dir, $out, $tmp, $model) = @ARGV;
  sysopen my $lock, $dir, O_RDONLY or die "open $dir: $!\n";
  flock $lock, LOCK_EX or die "lock $dir: $!\n";
  if ($model eq "" && -e $out) {
    open my $previous, "<", $out or die "read $out: $!\n";
    while (<$previous>) {
      if ($_ eq "run\tmodel_type\tWES\n") {
        $model = "WES";
        last;
      }
    }
  }
  if ($model eq "WES") {
    open my $manifest, ">>", $tmp or die "open $tmp: $!\n";
    print {$manifest} "run\tmodel_type\tWES\n" or die "write $tmp: $!\n";
    close $manifest or die "close $tmp: $!\n";
  }
  rename $tmp, $out or die "publish $out: $!\n";
' "${GENOME_DIR}/${SAMPLE}" "$OUT" "$TMP" "${MODEL_TYPE:-}"
echo "Run manifest: ${OUT} ($(grep -c '^image' "$OUT" || true) images)"
