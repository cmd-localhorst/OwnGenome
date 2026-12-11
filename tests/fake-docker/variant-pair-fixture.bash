# Helpers for synthetic input-pair fixtures. Source after the fake-Docker library
# in cases that need its host_path helper. No real variant data is used.

# record_fixture_pair VCF GVCF: bind the four fixture files by content.
record_fixture_pair() {
  local vcf=$1 gvcf=$2
  bash "${REPO_ROOT}/scripts/lib/input-validation.sh" record-pair DeepVariant fake-docker-fixture \
    'Synthetic variant inputs' "$vcf" "${vcf}.tbi" "$gvcf" "${gvcf}.tbi" > "${gvcf}.pair.tsv"
}

# seed_fixture_pair GENOME_DIR SAMPLE: write a matching one-sample VCF and gVCF.
# Fake Docker treats the fixture indexes as stand-ins for real tabix indexes.
seed_fixture_pair() {
  local sample=$2 base="$1/$2/vcf/$2" vcf gvcf
  vcf="${base}.vcf.gz" gvcf="${base}.g.vcf.gz"
  mkdir -p "${base%/*}"
  {
    fixture_vcf_header "$sample"
    printf 'chr1\t2\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n'
  } | gzip -nc > "$vcf"
  {
    fixture_vcf_header "$sample"
    printf 'chr1\t1\t.\tA\t<NON_REF>\t.\tPASS\tEND=1\tGT\t0/0\n'
    printf 'chr1\t2\t.\tA\tG,<NON_REF>\t.\tPASS\t.\tGT\t0/1\n'
  } | gzip -nc > "$gvcf"
  printf 'fake VCF index for %s\n' "$sample" > "${vcf}.tbi"
  printf 'fake gVCF index for %s\n' "$sample" > "${gvcf}.tbi"
  record_fixture_pair "$vcf" "$gvcf"
}

fixture_vcf_header() {
  printf '##fileformat=VCFv4.2\n##source=DeepVariant\n##contig=<ID=chr1,length=248956422>\n'
  printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$1"
}

# fake_input_check COMMAND ARGS...: answer the validator invocation behind
# the fake Docker boundary. The fixture has no aliases, so normalize creates
# no output. Recompute provenance from the actual mounted files rather than
# letting the fake treat a modified fixture as a trusted pair.
fake_input_check() {
  local command=$1 proof path input
  local -a files=()
  shift
  case "$command" in
    normalize|alignment)
      input=$(host_path "$1") || return
      [ -f "$input" ] ;;
    check-pair)
      proof=$(host_path "$2") || return
      [ -s "$proof" ] || return 1
      for path in "$3" "$4" "$5" "$6"; do
        input=$(host_path "$path") || return
        [ -f "$input" ] || return 1
        files+=("$input")
      done
      cmp -s "$proof" <(
        bash "${REPO_ROOT}/scripts/lib/input-validation.sh" record-pair \
          "$(sed -n '2p' "$proof")" "$(sed -n '3p' "$proof")" "$(sed -n '4p' "$proof")" "${files[@]}"
      ) || { printf 'ERROR: fixture companion provenance does not bind these files\n' >&2; return 1; } ;;
    *) printf 'ERROR: unsupported fixture input-validation command: %s\n' "$command" >&2; return 1 ;;
  esac
}
