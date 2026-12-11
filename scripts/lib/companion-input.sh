# shellcheck shell=bash
# common.sh supplies the image, reference and repo path. Callers read CHECKED_VCF.
# shellcheck disable=SC2034,SC2154
# Bash adapters for input-validation.sh. Source after lib/common.sh.

input_validation_dirs=()
cleanup_input_validation() {
  local dir
  for dir in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do
    rm -rf -- "$dir"
  done
}

variant_input_index() {
  local file=$1 kind
  for kind in tbi csi; do
    if [ -f "$file.$kind" ]; then
      printf '%s\n' "$file.$kind"
      return
    fi
  done
  return 1
}

stage_variant_input() {
  local source=$1 destination=$2
  if [ -e "$destination" ] || [ -L "$destination" ]; then
    printf 'ERROR: staging destination already exists: %s\n' "$destination" >&2
    return 1
  fi
  ln -L "$source" "$destination" 2>/dev/null || cp -p -n "$source" "$destination"
}

# Prepare the supplied VCF and, when recorded, its indexed companion.
# The fourth argument is a writable workspace parent. The fifth can name
# a reference index outside GENOME_DIR for a read-only lookup.
# The caller retains the checked paths until its EXIT trap cleans them.
prepare_variant_inputs() {
  local vcf=$1 gvcf=${2:-} mode=${3:-optional} ref_index=${5:-}
  local proof work work_abs validator=/pgp-input-validation.sh vcf_c gvcf_c dir_c
  local vcf_index gvcf_index vcf_raw gvcf_raw vcf_index_kind=tbi ref_index_c="${REF_FASTA_C}.fai"
  local -a scratch_mount ref_mount=()
  CHECKED_VCF=$vcf
  CHECKED_GVCF=
  CHECKED_INPUT_DIR=
  CHECKED_INPUT_CONTAINER=
  if vcf_index=$(variant_input_index "$vcf"); then vcf_index_kind=${vcf_index##*.}; fi
  # Lookup can stream a variants-only VCF. A companion still requires
  # provenance for both indexed inputs.
  if [ "$mode" = lookup ] && [ -z "$vcf_index" ]; then return 0; fi
  work=$(mktemp -d "${4:-${vcf%/*}}/.input-check.XXXXXX") || return
  input_validation_dirs+=("$work")
  CHECKED_INPUT_DIR=$work
  if dir_c=$(cpath "$work" 2>/dev/null); then
    scratch_mount=(--rw "$work")
  else
    work_abs=$(cd "$work" && pwd) || return
    dir_c=/pgp-input-check
    scratch_mount=(-v "${work_abs}:${dir_c}")
  fi
  CHECKED_INPUT_CONTAINER=$dir_c
  if [ -n "$ref_index" ]; then
    if [ ! -f "$ref_index" ]; then
      if [ "$mode" != lookup ]; then
        printf 'ERROR: reference index not found: %s\n' "$ref_index" >&2
        return 1
      fi
      ref_index_c=
    elif ! ref_index_c=$(cpath "$ref_index" 2>/dev/null); then
      ref_index_c=/pgp-reference.fai
      ref_mount=(-v "$ref_index:$ref_index_c:ro")
    fi
  fi
  vcf_c=$(cpath "$vcf") || return
  mkdir -p "$work/normalized/vcf" "$work/normalized/gvcf" || return
  local -a checker=(run_in "${scratch_mount[@]}" "${ref_mount[@]+"${ref_mount[@]}"}"
                    -v "${PGP_ROOT}/scripts/lib/input-validation.sh:$validator:ro"
                    "$BCFTOOLS_IMAGE" bash "$validator")
  if [ "${COMPANION_GVCF:-}" != none ] && [ -n "$gvcf" ] && [ -f "$gvcf" ]; then
    proof="${gvcf}.pair.tsv"
    if ! gvcf_index=$(variant_input_index "$gvcf"); then
      printf 'WARNING: ignoring companion %s because its index is missing. Step 03 writes the gVCF and its index.\n' "$gvcf" >&2
    elif [ ! -s "$proof" ]; then
      printf 'WARNING: ignoring companion %s because it has no pair provenance. Rerun step 03 or record a verified pair (docs/nextflow.md).\n' "$gvcf" >&2
    else
      if [ -z "$vcf_index" ]; then
        printf 'ERROR: companion validation requires the index for %s.\n' "$vcf" >&2
        return 1
      fi
      if [ -z "$ref_index_c" ]; then
        printf 'ERROR: reference index not found: %s\n' "$ref_index" >&2
        return 1
      fi
      # Stage each pair in a private directory, even when the input names
      # match. Pin the source files until this step has finished reading.
      vcf_raw="$work/raw/vcf"
      gvcf_raw="$work/raw/gvcf"
      mkdir -p "$vcf_raw" "$gvcf_raw" || return
      stage_variant_input "$vcf" "$vcf_raw/${vcf##*/}" || return
      stage_variant_input "$vcf_index" "$vcf_raw/${vcf_index##*/}" || return
      stage_variant_input "$gvcf" "$gvcf_raw/${gvcf##*/}" || return
      stage_variant_input "$gvcf_index" "$gvcf_raw/${gvcf_index##*/}" || return
      CHECKED_VCF="$vcf_raw/${vcf##*/}"
      CHECKED_GVCF="$gvcf_raw/${gvcf##*/}"
      vcf_c="$dir_c/raw/vcf/${vcf##*/}"
      gvcf_c="$dir_c/raw/gvcf/${gvcf##*/}"
      "${checker[@]}" check-pair "$ref_index_c" "$(cpath "$proof")" \
        "$vcf_c" "$dir_c/raw/vcf/${vcf_index##*/}" "$gvcf_c" "$dir_c/raw/gvcf/${gvcf_index##*/}" || return
      "${checker[@]}" normalize "$gvcf_c" "$ref_index_c" gVCF "$dir_c/normalized/gvcf/${gvcf##*/}" "${gvcf_index##*.}" || return
      if [ -f "$work/normalized/gvcf/${gvcf##*/}" ]; then CHECKED_GVCF="$work/normalized/gvcf/${gvcf##*/}"; fi
    fi
  fi
  if [ "$mode" = required ] && [ -z "$CHECKED_GVCF" ]; then
    printf 'ERROR: a validated companion gVCF and index are required for %s. Step 03 writes the gVCF and its index, or record a verified pair (docs/nextflow.md).\n' "$vcf" >&2
    return 1
  fi
  if [ -z "$ref_index_c" ]; then
    # A standalone lookup needs chromosome names and lengths for intake.
    # Only an actual reference index can be used to check a companion.
    awk -F '\t' -v OFS='\t' '$1 ~ /^chr/ {print $1, $3}' \
      "${PGP_ROOT}/assets/ownhealth/grch38_refget.tsv" > "$work/grch38.fai" || return
    ref_index_c="$dir_c/grch38.fai"
  fi
  "${checker[@]}" normalize "$vcf_c" "$ref_index_c" VCF "$dir_c/normalized/vcf/${vcf##*/}" "$vcf_index_kind" || return
  if [ -f "$work/normalized/vcf/${vcf##*/}" ]; then CHECKED_VCF="$work/normalized/vcf/${vcf##*/}"; fi
}
