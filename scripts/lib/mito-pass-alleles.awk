# Carry Mutect2's raw per-ALT decisions through bcftools norm. GATK writes
# AS_FilterStatus with a pipe delimiter even though the header declares Number=A.
BEGIN { FS = OFS = "\t" }
/^#CHROM/ {
    print "##INFO=<ID=OG_MITO_PASS,Number=A,Type=Integer,Description=\"ALT passed mitochondrial filters\">"
}
/^#/ { print; next }

$7 == "PASS" {
    nalt = split($5, alt, ",")
    ninfo = split($8, info, ";")
    kept = raw = ""
    has_as = 0
    for (i = 1; i <= ninfo; i++) {
        if (index(info[i], "AS_FilterStatus=") == 1) {
            raw = substr(info[i], length("AS_FilterStatus=") + 1)
            has_as = 1
        } else if (info[i] != ".") {
            kept = kept info[i] ";"
        }
    }
    nstatus = split(raw, status, "[|]")
    mask = ""
    for (i = 1; i <= nalt; i++) {
        pass = !has_as || (nstatus == nalt && (status[i] == "SITE" || status[i] == "PASS"))
        mask = mask (i == 1 ? "" : ",") (pass ? "1" : "0")
    }
    # Raw AS_FilterStatus remains intact in the source VCF. It has already
    # been applied here, so bcftools must not split it a second time.
    $8 = kept "OG_MITO_PASS=" mask
    print
}
