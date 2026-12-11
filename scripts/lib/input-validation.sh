#!/usr/bin/env bash
# Shared input checks for Nextflow tasks and the standalone Bash steps.
set -euo pipefail

fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# Alias only primary chromosomes. Leave non-primary names as supplied.
canonical_contig_awk='
function canonical(id) {
  if (id ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/) return "chr" id
  if (id ~ /^(M|MT|chrMT)$/) return "chrM"
  return id
}'

# Use both the header and the actual indexed contigs, even when the index
# cannot report per-contig counts. Never merge two names into one.
contig_map() {
  local input=$1 fai=$2 kind=$3 output=$4 schema=${5:-}
  bcftools view --no-version -h "$input" > "$work/header"
  local index_error="$work/index-error" missing_counts
  missing_counts="index of $input does not contain any count metadata. Please re-index with a newer version of bcftools or tabix."
  if bcftools index -s "$input" > "$work/index" 2> "$index_error"; then
    cat "$index_error" >&2
  else
    if [ "$(cat "$index_error")" != "$missing_counts" ]; then
      cat "$index_error" >&2
      return 1
    fi
    # With --all, bcftools also prints indexed names whose counts are unknown.
    if ! bcftools index -a -s "$input" > "$work/index" 2> "$index_error"; then
      if [ "$(cat "$index_error")" != "$missing_counts" ] || [ ! -s "$work/index" ]; then
        cat "$index_error" >&2
        return 1
      fi
    fi
  fi
  awk -F '\t' -v file="$input" -v kind="$kind" -v schema="$schema" "$canonical_contig_awk"'
    function error(message) {
      print "ERROR: " file ": " message > "/dev/stderr"
      bad = 1
    }
    function register(id, key) {
      key = canonical(id)
      if ((key in name) && name[key] != id)
        error("contig alias collision: " name[key] " and " id " both name " key)
      name[key] = id
      return key
    }
    FILENAME == ARGV[1] { reference[$1] = $2; next }
    FILENAME == ARGV[2] {
      if (kind == "gVCF" &&
          (/^##(reference|assembly)=/ || /^##contig=</) &&
          tolower($0) ~ /(grch37|hg19)([^0-9]|$)/)
        error("gVCF declares GRCh37/hg19; a GRCh38 companion is required")
      if ($0 !~ /^##contig=</ || !match($0, /[<,]ID=[^,>]+/)) next
      id = substr($0, RSTART + 4, RLENGTH - 4)
      key = register(id)
      declared[id] = 1
      if (match($0, /[<,]length=[0-9]+[,>]/)) {
        length_bp = substr($0, RSTART + 8, RLENGTH - 9)
        if ((key in reference) && length_bp + 0 != reference[key] + 0)
          error(id " length " length_bp " differs from reference " key " length " reference[key] " (wrong build or reference)")
        lengths[id] = length_bp
      } else if (schema != "") {
        error(id " lacks the declared contig length needed to validate the companion pair")
      }
      next
    }
    $3 == "0" { next }
    {
      id = $1
      key = register(id)
      if (key != id && !(id in declared))
        error("indexed alias " id " has no ##contig declaration")
      if (kind == "gVCF" && (!(key in reference) || !(id in lengths)))
        error("indexed contig " id " lacks a matching reference contig and declared length")
      if (key in reference) matched++
      seen++
    }
    END {
      if (seen && !matched) error("no indexed contig matches the reference")
      if (kind == "gVCF" && !seen) error("gVCF index has no contigs with records")
      if (schema != "") {
        for (id in declared) print canonical(id), lengths[id] > schema
      }
      if (bad) exit 1
      for (key in name)
        if (key != name[key]) printf "%s\t%s\n", name[key], key
    }' "$fai" "$work/header" "$work/index" > "$output"
}

normalize_variant() {
  local input=$1 fai=$2 kind=$3 output=$4 index_type=$5
  contig_map "$input" "$fai" "$kind" "$work/rename"
  if [ -s "$work/rename" ]; then
    # bcftools renames CHROM and its declaration, but leaves breakend mates alone.
    bcftools annotate --no-version --rename-chrs "$work/rename" -Ov "$input" |
      awk -F '\t' -v OFS='\t' "$canonical_contig_awk"'
        /^#/ || $5 !~ /[][]/ { print; next }
        {
          n = split($5, alt, ",")
          for (i = 1; i <= n; i++) {
            if (!match(alt[i], /[][][^][]+:[0-9]+[][]/)) continue
            opening = RSTART
            closing = RSTART + RLENGTH - 1
            if (substr(alt[i], opening, 1) != substr(alt[i], closing, 1)) continue
            chrom = substr(alt[i], opening + 1, closing - opening - 1)
            sub(/:[0-9]+$/, "", chrom)
            alt[i] = substr(alt[i], 1, opening) canonical(chrom) substr(alt[i], opening + 1 + length(chrom))
          }
          $5 = alt[1]
          for (i = 2; i <= n; i++) $5 = $5 "," alt[i]
          print
        }' |
      bcftools view --no-version -Oz -o "$output"
    bcftools index "--$index_type" "$output"
    printf 'Normalized chromosome aliases in %s\n' "$input" >&2
  fi
}

one_sample() {
  local input=$1 sample
  sample=$(bcftools query -l "$input") || return
  if [[ -z "$sample" || "$sample" == *$'\n'* ]]; then
    fail "$input must hold exactly one sample to use a companion gVCF"
  fi
  printf '%s\n' "$sample"
}

caller_from_header() {
  bcftools view --no-version -h "$1" | awk '
    { line = tolower($0) }
    line ~ /^##deepvariant_version=/ || line ~ /^##source="?deepvariant([^a-z]|$)/ { print "DeepVariant" }
    line ~ /^##clair3_version=/ || line ~ /^##source="?clair3([^a-z]|$)/ { print "Clair3" }
    line ~ /^##gatkcommandline=<id=haplotypecaller,/ || line ~ /^##source="?haplotypecaller([^a-z]|$)/ {
      print "HaplotypeCaller"
    }' | LC_ALL=C sort -u
}

compatible_pair() {
  local vcf=$1 gvcf=$2 fai=$3 vcf_sample gvcf_sample vcf_caller gvcf_caller
  vcf_sample=$(one_sample "$vcf")
  gvcf_sample=$(one_sample "$gvcf")
  [ "$vcf_sample" = "$gvcf_sample" ] || fail "VCF and companion gVCF sample names differ: '$vcf_sample' and '$gvcf_sample'"
  vcf_caller=$(caller_from_header "$vcf")
  gvcf_caller=$(caller_from_header "$gvcf")
  if [ -n "$vcf_caller" ] && [ -n "$gvcf_caller" ] && [ "$vcf_caller" != "$gvcf_caller" ]; then
    fail "VCF and companion gVCF identify different callers: '$vcf_caller' and '$gvcf_caller'"
  fi
  contig_map "$vcf" "$fai" VCF "$work/vcf-rename" "$work/vcf-contigs"
  contig_map "$gvcf" "$fai" gVCF "$work/gvcf-rename" "$work/gvcf-contigs"
  [ -s "$work/vcf-contigs" ] && [ -s "$work/gvcf-contigs" ] ||
    fail "both companion files must declare a reference contig dictionary"
  LC_ALL=C sort -o "$work/vcf-contigs" "$work/vcf-contigs"
  LC_ALL=C sort -o "$work/gvcf-contigs" "$work/gvcf-contigs"
  cmp -s "$work/vcf-contigs" "$work/gvcf-contigs" ||
    fail "VCF and companion gVCF declare different contig names or lengths"
}

digest() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum < "$1" | cut -d ' ' -f1
  else
    shasum -a 256 < "$1" | cut -d ' ' -f1
  fi
}

# The record binds both inputs and their indexes to a single caller run.
# Deliberately exclude timestamps, paths and sample names as proof of lineage.
pair_record() {
  local caller=$1 run=$2 evidence=$3 file hash
  shift 3
  for file in "$caller" "$run" "$evidence"; do
    if [[ "$file" != *[![:space:]]* || "$file" == *$'\n'* || "$file" == *$'\r'* || "$file" == *$'\t'* ]]; then
      fail "pair provenance needs a caller, a run identifier and a one-line evidence description"
    fi
  done
  printf 'OwnGenome-call-pair-v1\n%s\n%s\n%s\n' "$caller" "$run" "$evidence"
  for file in "$@"; do
    hash=$(digest "$file") || return
    printf '%s\n' "$hash"
  done
}

verify_pair_record() {
  local record=$1 caller run evidence
  shift
  [ -s "$record" ] || fail "missing companion provenance: $record (see docs/nextflow.md)"
  caller=$(sed -n '2p' "$record")
  run=$(sed -n '3p' "$record")
  evidence=$(sed -n '4p' "$record")
  pair_record "$caller" "$run" "$evidence" "$@" > "$work/expected"
  if ! cmp -s "$record" "$work/expected"; then
    fail "companion provenance does not bind these exact VCF, gVCF and index files: $record"
  fi
}

check_alignment() {
  local input=$1 reference=$2 fai=$3 dict=$4
  samtools view -H --no-PG "$input" > "$work/alignment"
  if grep -Eq $'^@SQ(\t[^\t]*)*\tM5:' "$work/alignment"; then
    if [ -n "$dict" ]; then
      cat "$dict" > "$work/dict"
    else
      samtools dict "$reference" > "$work/dict"
    fi
  else
    : > "$work/dict"
  fi
  awk -F '\t' -v file="$input" '
    function error(message) {
      print "ERROR: " file ": " message > "/dev/stderr"
      bad = 1
    }
    FILENAME == ARGV[1] { length_bp[$1] = $2; order[$1] = FNR; next }
    $1 != "@SQ" { next }
    {
      name = len = md5 = ""
      for (i = 2; i <= NF; i++) {
        if ($i ~ /^SN:/) name = substr($i, 4)
        if ($i ~ /^LN:/) len = substr($i, 4)
        if ($i ~ /^M5:/) md5 = tolower(substr($i, 4))
      }
      if (FILENAME == ARGV[2]) {
        reference_md5[name] = md5
        next
      }
      n++
      if (!(name in length_bp) || len !~ /^[0-9]+$/ || len + 0 != length_bp[name] + 0)
        error("sequence " name " length " len " is incompatible with the reference (expected " length_bp[name] ")")
      else if (order[name] <= last)
        error("sequence " name " is duplicated or out of reference order")
      else
        last = order[name]
      if (md5 != "" && md5 != reference_md5[name])
        error("sequence " name " has M5 " md5 " but the reference has " reference_md5[name])
    }
    END { if (!n) error("no @SQ sequences in the alignment header"); exit bad }' \
    "$fai" "$work/dict" "$work/alignment"
}

# record-pair is for a producer that received both outputs from one execution.
# bind-pair is for a verified external run whose evidence the operator records.
command=${1:?Expected normalize, alignment, check-pair, bind-pair or record-pair}
shift
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
case "$command" in
  normalize) normalize_variant "$@" ;;
  alignment) check_alignment "$@" ;;
  check-pair)
    # FASTA index, proof, variant VCF, variant index, gVCF, gVCF index
    compatible_pair "$3" "$5" "$1"
    verify_pair_record "$2" "$3" "$4" "$5" "$6"
    ;;
  bind-pair)
    # FASTA index, caller, run ID, evidence, variant VCF/index, gVCF/index
    compatible_pair "$5" "$7" "$1"
    shift
    pair_record "$@"
    ;;
  record-pair) pair_record "$@" ;;
  *) fail "unknown input check: $command" ;;
esac
