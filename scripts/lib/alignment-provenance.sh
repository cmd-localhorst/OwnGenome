#!/usr/bin/env bash
# Bind the exact output bytes to input file identities without rereading
# the alignment. Both Shell and Nextflow use this format.

alignment_input_stamp() {
  local stamp time
  stamp=$(LC_ALL=C stat -Lc '%d:%i:%s:%Y' -- "$1") || return
  time=$(LC_ALL=C stat -Lc '%y' -- "$1") || return
  time=${time#*.}
  printf '%s:%s\n' "$stamp" "${time%% *}"
}

matching_alignment_provenance() {
  local mode=$1 output=$2 bam_stamp=$3 ref_stamp=$4 digest recorded
  [[ -n "$bam_stamp" && -n "$ref_stamp" && -s "${output}.provenance.tsv" ]] || return 1
  digest=$(sha256sum < "$output") || return
  recorded=$(cat -- "${output}.provenance.tsv") || return
  [[ "$recorded" == "$(printf 'own-genome-alignment-v1\t%s\t%s\t%s\t%s' \
    "$mode" "$bam_stamp" "$ref_stamp" "${digest%% *}")" ]]
}

write_alignment_provenance() {
  local mode=$1 bam=$2 reference=$3 regions=$4 before_bam=$5 before_ref=$6
  local manifest="${regions}.provenance.tsv" digest
  if [[ -z "$before_bam" || -z "$before_ref" || "$before_bam" != "$(alignment_input_stamp "$bam")" ||
        "$before_ref" != "$(alignment_input_stamp "$reference")" || ! -s "$regions" ]]; then
    printf '%s\n' 'WARNING: cannot bind analysis output to stable input files.' >&2
    return 0
  fi
  digest=$(sha256sum < "$regions") || return
  printf 'own-genome-alignment-v1\t%s\t%s\t%s\t%s\n' \
    "$mode" "$before_bam" "$before_ref" "${digest%% *}" > "${manifest}.part"
  mv -f -- "${manifest}.part" "$manifest"
}
