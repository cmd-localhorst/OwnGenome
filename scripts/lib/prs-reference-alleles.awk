# Input: single-sample VCF with gated gVCF blocks and their placeholders trimmed.
# pairs: CHROM, POS, two alleles, and source (0 = oriented panel REF/ALT).
# reference_windows: optional REGION and forward reference sequence per row.
# The pairs file puts panel rows first. Only a whole pair can seed an ALT.
BEGIN {
    FS = OFS = "\t"
    complement["A"] = "T"; complement["T"] = "A"
    complement["C"] = "G"; complement["G"] = "C"
    if (reference_windows != "") {
        while ((status = (getline line < reference_windows)) > 0) {
            split(line, row, "\t")
            reference[row[1]] = toupper(row[2])
        }
        if (status < 0) {
            print "ERROR: cannot read PRS reference windows: " reference_windows > "/dev/stderr"
            exit 1
        }
        close(reference_windows)
    }
    while ((status = (getline line < pairs)) > 0) {
        split(line, row, "\t")
        if (row[3] !~ /^[ACGT]+$/) continue
        if (row[4] != "" && (row[4] !~ /^[ACGT]+$/ || row[3] == row[4])) continue
        if (row[5] == 0 && row[4] == "") continue
        key = row[1] SUBSEP row[2]
        candidates[key] = candidates[key] row[3] "," row[4] "," row[5] " "
    }
    if (status < 0) {
        print "ERROR: cannot read PRS alleles: " pairs > "/dev/stderr"
        exit 1
    }
    close(pairs)
}

/^#/ || $5 != "." { print; next }

{
    split($10, sample, ":")
    if ($9 !~ /^GT(:|$)/ || sample[1] !~ /^0([\/|]0)*$/) next
    ref = toupper($4)
    key = $1 SUBSEP $2
    n = split(candidates[key], rows, " ")
    count = exact_ref_only = unresolved_other = 0
    # Each synthetic record is biallelic. pgsc_calc v2.3.0's default
    # PLINK2_VCF command drops multi-ALT records with --max-alleles 2.
    for (i = 1; i <= n; i++) {
        split(rows[i], pair, ",")
        ea = pair[1]
        oa = pair[2]
        if (oa == "") {
            if (ea == ref) exact_ref_only = 1
            else unresolved_other = 1
            continue
        }
        panel = pair[3] == "0"
        can_flip = !panel && (ea in complement) && (oa in complement)
        alt = ""
        if (ea == ref) alt = oa
        else if (!panel && oa == ref) alt = ea
        else if (can_flip && complement[ea] == ref) alt = complement[oa]
        else if (can_flip && complement[oa] == ref) alt = complement[ea]
        if (alt == "" || alt == ref || seen[alt] == NR) continue
        if (length(alt) > 1 || length(ref) > 1) {
            # A block supplies a single reference anchor. For unoriented
            # pairs, the longer allele could instead be the reference span.
            if (length(ref) != 1 || substr(alt, 1, 1) != ref) continue
            if (!panel) {
                region = $1 ":" $2 "-" ($2 + length(alt) - 1)
                context = reference[region]
                if (length(context) != length(alt) || context !~ /^[ACGT]+$/ ||
                    substr(context, 1, 1) != ref || context == alt) continue
            }
        }
        seen[alt] = NR
        count++
        # The block has no allele-specific INFO or FORMAT values for this ALT.
        print $1, $2, ".", ref, alt, ".", $7, ".", "GT", sample[1]
    }
    # A sole forward REF effect can use a monomorphic target in a raw run.
    # There is no evidence for an ALT or for flipping a one-allele row.
    if (!count && !with_panel && exact_ref_only && !unresolved_other) print
}
