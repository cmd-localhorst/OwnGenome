#!/usr/bin/env bash
# Read one sample's indexed gVCF at the requested positions as plain VCF.
set -euo pipefail
reference=$1 sites=$2 gvcf=$3

# DeepVariant r1.10 puts the minimum raw GQ and the minimum read depth
# (FORMAT/MIN_DP) across the block on its 0/0 call, even at zero coverage.
# bcftools 1.24 changes POS and REF during expansion and keeps FORMAT.
# Use the PGx reference-call GQ floor (20) and the ClinVar depth floor (10).
# Check before trimming symbolic ALT so this floor only gates reference blocks.
bcftools convert --gvcf2vcf -f "$reference" -R "$sites" -Ou "$gvcf" \
  | bcftools view -f PASS,. -T "$sites" -Ov \
  | awk -F '\t' '
    /^#CHROM/ && NF != 10 {
      print "ERROR: gVCF site extraction requires exactly one sample" > "/dev/stderr"
      exit 1
    }
    /^#/ { print; next }
    {
      n = split($9, tags, ":")
      split($10, values, ":")
      gt = gq = min_dp = ""
      for (i = 1; i <= n; i++) {
        if (tags[i] == "GT") gt = values[i]
        if (tags[i] == "GQ") gq = values[i]
        if (tags[i] == "MIN_DP") min_dp = values[i]
      }
      if (gt !~ /^[0-9]+([\/|][0-9]+)*$/) next
      if ($5 == "." || $5 == "<*>" || $5 == "<NON_REF>" || $5 == "<X>") {
        if (gt !~ /^0([\/|]0)*$/) next
        if (gq !~ /^[0-9]+$/ || gq < 20) next
        if (min_dp !~ /^[0-9]+$/ || min_dp < 10) next
      }
      print
    }' \
  | bcftools view --trim-alt-alleles -Ov
