/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ClinVar Pathogenic Screen — intersect sample VCF with ClinVar pathogenic/LP variants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Finds known disease-causing variants the person carries by intersecting
    PASS variants against the ClinVar pathogenic subset. Writes
    <id>_clinvar_hits.vcf: the sample's matching records the person carries
    (genotype with an ALT allele) with ClinVar's ID, GENEINFO, CLNSIG and
    CLNREVSTAT copied on, and ClinVar's condition (CLNDN, CLNDISDB) when the
    ClinVar file defines it; <id>_clinvar_hits.tsv: the same hits, one row each;
    and prints the hits per ClinVar review-status star tier.

    Both files are read only on the contigs they share with each other and
    with the reference: bcftools norm stops at the first record whose contig
    the reference lacks (a vendor scaffold, ClinVar's NT_ contigs), and a
    record on a contig the other file lacks cannot match anyway.

    Two neighbouring records that can be one allele are also matched as their
    combined allele (og clinvar join-adjacent): a matched combined
    record is a hit of its own (INFO/PGP_JOINED_FROM) and its parts are
    marked PGP_PART_OF.

    A hit whose call has a genotype quality below ext.min_gq (default 30) or
    a depth below ext.min_dp (default 10) is a low-confidence call; a floor
    other than the default goes into the hits VCF as
    ##PGP_CALL_FLOOR=GQ=..,DP=.., which og clinvar hits and the report
    read (without the line they use the default). Set it in a config with
    withName: 'CLINVAR_SCREEN' { ext.min_gq = 20; ext.min_dp = 8 }
    (scripts/06 reads CLINVAR_MIN_GQ and CLINVAR_MIN_DP).

    A multiallelic record is split with the other alt allele written as
    missing (bcftools norm --multi-overlaps .): a 1/2 call gives 1/. and ./1,
    never a het, since the other copy holds the other alt (one length of a
    poly-T tract), not the reference.

    <id>_clinvar_deep_intronic.tsv gives the sample's call at every site of
    assets/deep_intronic_sites.tsv (known pathogenic deep intronic alleles),
    carrier or not: a genotype, "ref" with the GQ of the record or of the
    gVCF block over the site ("ref (low confidence)" for a filtered call or
    one below ext.min_gq or without a GQ, "ref (shallow)" below ext.min_dp),
    or why there is no call. gvcf and gvcf_index are [] for a sample without
    a gVCF.

    <id>_clinvar_conflicting.tsv lists, apart from the hits, the sample's
    records that match a record of the conflicting subset (--clinvar_conflicting,
    clinvar/clinvar_conflicting_plp_chr.vcf.gz from scripts/setup.sh: ClinVar
    records labelled conflicting that at least one lab submitted as Pathogenic
    or Likely_pathogenic), with the submitter split, the stars and the
    condition, written by og clinvar conflicting-hits. They are never hits.
    conflicting and conflicting_index are [] without --clinvar_conflicting:
    the table then starts "# not checked:" and has no row.

    The log counts the sample records whose REF differs from the reference
    (bcftools norm -c w warns REF_MISMATCH and keeps them as written).

    CLINVAR_CDNA_CHECK, below, runs scripts/06's cDNA read check
    (og cdna check) on these hits: <id>_clinvar_cdna_check.tsv says for
    each hit whether its alt reads look like spliced cDNA, and names a hit at
    a site of assets/construct_variants.tsv. It needs the sample's BAM and
    --gencode_exons; without either it writes every hit as not_checked, with
    the reason, as scripts/06 does. It also runs og cdna scan over every
    exon: <id>_clinvar_cdna_scan.tsv.

    Equivalent to: scripts/06-clinvar-screen.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CLINVAR_SCREEN {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/clinvar" }, mode: params.publish_dir_mode

    input:
    // Fixed names for the gVCF: [] stages nothing for a sample without one.
    tuple val(meta), path(vcf), path(vcf_index), path(gvcf, stageAs: 'sample.g.vcf.gz'), path(gvcf_index, stageAs: 'sample.g.vcf.gz.tbi')
    path(clinvar)
    path(clinvar_index)
    // [] and [] without --clinvar_conflicting: the table then says "not checked".
    tuple path(conflicting, stageAs: 'clinvar_conflicting_plp.vcf.gz'), path(conflicting_index, stageAs: 'clinvar_conflicting_plp.vcf.gz.tbi')
    path(reference)
    path(reference_fai)
    path(sites, stageAs: 'deep_intronic_sites.tsv')

    output:
    // The emit keeps its old name (isec_dir) so workflows/pgx.nf needs no change;
    // it now carries the annotated hits VCF, not the isec directory.
    tuple val(meta), path("${meta.id}_clinvar_hits.vcf"), emit: isec_dir
    tuple val(meta), path("${meta.id}_clinvar_hits.tsv"), emit: hits_tsv
    tuple val(meta), path("*_pass.vcf.gz"),      emit: pass_vcf
    tuple val(meta), path("*_pass.vcf.gz.tbi"),  emit: pass_vcf_index
    tuple val(meta), path("${meta.id}_clinvar_deep_intronic.tsv"), emit: deep_intronic
    tuple val(meta), path("${meta.id}_clinvar_conflicting.tsv"), emit: conflicting
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def min_gq = task.ext.min_gq != null ? task.ext.min_gq : 30
    def min_dp = task.ext.min_dp != null ? task.ext.min_dp : 10
    if (!(min_gq.toString() ==~ /[0-9]+/) || !(min_dp.toString() ==~ /[0-9]+/)) {
        error "CLINVAR_SCREEN: ext.min_gq and ext.min_dp must be whole numbers, got '${min_gq}' and '${min_dp}'"
    }
    def floor_line = (min_gq.toString() == '30' && min_dp.toString() == '10') ? '' : "##PGP_CALL_FLOOR=GQ=${min_gq},DP=${min_dp}"
    def has_gvcf = gvcf ? 'yes' : 'no'
    def has_conflicting = conflicting ? 'yes' : 'no'
    """
    set -euo pipefail

    # Step 0: the contigs both files hold records on, that the reference has too.
    # No contig in common would give zero hits that look clean, so stop and say
    # which file is named the other way.
    cut -f1 ${reference_fai} | sort -u > ref_contigs.txt
    bcftools index -s ${vcf} | awk '\$3 > 0 { print \$1 }' | sort -u > sample_contigs.txt
    bcftools index -s ${clinvar} | awk '\$3 > 0 { print \$1 }' | sort -u > clinvar_contigs.txt
    comm -12 clinvar_contigs.txt ref_contigs.txt > clinvar_keep.txt
    comm -12 sample_contigs.txt clinvar_keep.txt > sample_keep.txt
    if [ ! -s sample_keep.txt ]; then
        echo "ERROR: ${vcf} and ${clinvar} have no contig name in common." >&2
        echo "  Sample contigs:  \$(awk 'NR <= 3' sample_contigs.txt | paste -sd' ' -) ..." >&2
        echo "  ClinVar contigs: \$(awk 'NR <= 3' clinvar_contigs.txt | paste -sd' ' -) ..." >&2
        if ! grep -q '^chr' sample_contigs.txt; then
            echo "  The sample VCF is not chr-named: rename its contigs (docs/vcf-first.md)." >&2
        elif ! grep -q '^chr' clinvar_contigs.txt; then
            echo "  The ClinVar file is not chr-named: use clinvar_pathogenic_chr.vcf.gz from scripts/setup.sh." >&2
        fi
        exit 1
    fi
    # Targets with a constant end: a header without contig lengths cannot shorten them
    awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' clinvar_keep.txt > clinvar_targets.tsv
    awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' sample_keep.txt > sample_targets.tsv
    comm -23 sample_contigs.txt sample_keep.txt > sample_dropped.txt

    # Step 1: ClinVar split and left-aligned. Reuse the copy step 06 (bash) keeps beside
    # the source file when it is newer than the source; otherwise normalise here.
    SRC=\$(readlink -f ${clinvar})
    NORM_BESIDE="\${SRC%.vcf.gz}.norm.vcf.gz"
    if [ -f "\${NORM_BESIDE}" ] && [ -f "\${NORM_BESIDE}.tbi" ] && [ "\${NORM_BESIDE}" -nt "\${SRC}" ]; then
        CLINVAR_NORM="\${NORM_BESIDE}"
    else
        bcftools view -T clinvar_targets.tsv -Ou ${clinvar} \\
            | bcftools norm -m -any -c w -f ${reference} -Oz -o clinvar_norm.vcf.gz -
        bcftools index -t clinvar_norm.vcf.gz
        CLINVAR_NORM=clinvar_norm.vcf.gz
    fi

    # Step 2: PASS records, or '.,PASS' when the caller never writes PASS
    HAS_PASS=\$( (bcftools view -H -f PASS ${vcf} || true) | head -n 1 | wc -l)
    if [ "\${HAS_PASS}" -gt 0 ]; then
        FILTER=PASS
    else
        FILTER=.,PASS
        echo "NOTICE: ${vcf} has no PASS record; using records with FILTER '.' or PASS"
    fi
    if [ -s sample_dropped.txt ]; then
        awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' sample_dropped.txt > sample_dropped.tsv
        LEFT_OUT=\$(bcftools view -H -f "\${FILTER}" -R sample_dropped.tsv ${vcf} | wc -l | tr -d ' ')
        echo "NOTICE: \${LEFT_OUT} '\${FILTER}' records left out: they lie on \$(grep -c . sample_dropped.txt) contigs that ClinVar or the reference lacks (first ones: \$(awk 'NR <= 5' sample_dropped.txt | paste -sd, -))"
    fi
    # --multi-overlaps .: a 1/2 record splits into 1/. and ./1, not 1/0 and 0/1.
    # -c w warns REF_MISMATCH for a record whose REF is not the reference's and
    # keeps it as written; such a record matches no ClinVar allele, so the log counts them.
    if ! bcftools view -f "\${FILTER}" -T sample_targets.tsv -Ou ${vcf} | \\
        bcftools norm -m -any --multi-overlaps . -c w -f ${reference} -Oz -o ${meta.id}_pass.vcf.gz - 2> norm.log; then
        cat norm.log >&2
        exit 1
    fi
    cat norm.log >&2
    REF_MISMATCH=\$(grep -c '^REF_MISMATCH' norm.log || true)
    bcftools index -t ${meta.id}_pass.vcf.gz
    if [ "\$(bcftools index -n ${meta.id}_pass.vcf.gz)" -eq 0 ]; then
        echo "ERROR: no records left after the '\${FILTER}' filter on the shared contigs" >&2
        exit 1
    fi

    # Step 2b: the combined alleles. A caller can write one complex allele (a
    # delins) as two records a few bases apart on the same haplotype; matched
    # one by one, the parts can hit single-submitter ClinVar records and miss
    # the better reviewed record for the whole allele. bcftools norm -m +any
    # joins only records at the same position, so og clinvar join-adjacent
    # (bin/og, on the task PATH) builds the allele of each pair of neighbours
    # that can be one allele, with the reference bases between the parts read
    # from the reference, left-aligned the way ClinVar is. The candidates
    # matched below are the split calls plus these.
    bcftools view ${meta.id}_pass.vcf.gz \\
        | og clinvar join-adjacent --mode build --fasta ${reference} \\
        | bcftools norm --no-version -c w -d exact -f ${reference} -Oz -o joined.vcf.gz -
    bcftools index -t joined.vcf.gz
    bcftools concat --no-version -a -Oz -o candidates.vcf.gz ${meta.id}_pass.vcf.gz joined.vcf.gz
    bcftools index -t candidates.vcf.gz
    echo "Combined alleles of neighbouring records: \$(bcftools index -n joined.vcf.gz)"

    # Step 3: sample records matching a ClinVar allele, with ClinVar's ID, gene,
    # significance and review status copied on, kept only where the genotype
    # carries an ALT allele. The match is by allele, so after the split above a
    # 0/0 or ./. record, the 0/0 half of a multiallelic record and a
    # reference-only ALT '.' row would otherwise be listed as hits. The test is a
    # non-zero allele index anywhere in GT, not GT="alt", which drops a half
    # call such as ./1 that does carry the ALT allele.
    # (annotate -a needs an indexed target, so the shared records go to a file first.)
    # --no-version: no command line, with ClinVar's absolute path, in the header.
    # Last, the tag pass marks each part of a matched combined allele
    # (PGP_PART_OF), and two hits in one gene that can be one allele but
    # matched no combined record (PGP_ONE_ALLELE).
    # The condition goes on too, as scripts/06 copies it: CLNDN (ClinVar's
    # disease name) and CLNDISDB (its disease database ids), so a later step
    # can tell which of a gene's diseases ClinVar asserted. bcftools annotate
    # stops on a tag the ClinVar file does not define, so each is copied only
    # when the file's header defines it (every ClinVar release does).
    clinvar_cols="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNREVSTAT\$(bcftools view -h "\${CLINVAR_NORM}" | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
    case "\${clinvar_cols}" in
        *CLNDN*CLNDISDB) ;;
        *) echo "NOTICE: \${CLINVAR_NORM} does not define CLNDN and CLNDISDB; the hits carry no ClinVar condition" ;;
    esac
    bcftools isec --no-version -n=2 -w1 -Oz -o shared.vcf.gz candidates.vcf.gz "\${CLINVAR_NORM}"
    bcftools index -t shared.vcf.gz
    bcftools annotate --no-version -a "\${CLINVAR_NORM}" --pair-logic exact \\
        -c "\${clinvar_cols}" -Ou shared.vcf.gz \\
        | bcftools view --no-version -i 'GT~"[1-9]"' -Ov -o hits_untagged.vcf
    # Keep the record count with the VCF so step 39 can detect a truncated copy.
    og clinvar join-adjacent --mode tag hits_untagged.vcf > hits_tagged.vcf
    awk -v l="${floor_line}" '
        NR == FNR { if (\$0 !~ /^#/) n++; next }
        /^#CHROM/ { print "##PGP_CLINVAR_HIT_COUNT=" n+0; if (l != "") print l }
        { print }
    ' hits_tagged.vcf hits_tagged.vcf > ${meta.id}_clinvar_hits.vcf

    # The same hits as a table, one row per hit
    printf 'chrom\\tpos\\tref\\talt\\tgenotype\\tclinvar_id\\tgeneinfo\\tclnsig\\tclnrevstat\\n' > ${meta.id}_clinvar_hits.tsv
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\t%ID\\t%INFO/GENEINFO\\t%INFO/CLNSIG\\t%INFO/CLNREVSTAT\\n' \\
        ${meta.id}_clinvar_hits.vcf >> ${meta.id}_clinvar_hits.tsv

    # Step 3c: the conflicting records some labs call pathogenic, matched as
    # scripts/06 matches them (the same candidates, the subset split and
    # left-aligned on the same contigs), in their own table. Nothing above
    # reads them, so the hits stay exactly what they were.
    if [ "${has_conflicting}" = yes ]; then
        conf_cols="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNSIGCONF,INFO/CLNREVSTAT\$(bcftools view -h clinvar_conflicting_plp.vcf.gz | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
        bcftools view -T clinvar_targets.tsv -Ou clinvar_conflicting_plp.vcf.gz \\
            | bcftools norm --no-version -m -any -c w -f ${reference} -Oz -o conflicting_norm.vcf.gz -
        bcftools index -t conflicting_norm.vcf.gz
        bcftools isec --no-version -n=2 -w1 -Oz -o conflicting_shared.vcf.gz candidates.vcf.gz conflicting_norm.vcf.gz
        bcftools index -t conflicting_shared.vcf.gz
        bcftools annotate --no-version -a conflicting_norm.vcf.gz --pair-logic exact -c "\${conf_cols}" -Ou conflicting_shared.vcf.gz \\
            | bcftools view --no-version -i 'GT~"[1-9]"' -Ov \\
            | og clinvar conflicting-hits --min-gq ${min_gq} --min-dp ${min_dp} > ${meta.id}_clinvar_conflicting.tsv
    else
        og clinvar conflicting-hits --skip 'no --clinvar_conflicting; run setup.sh --refresh clinvar and pass clinvar/clinvar_conflicting_plp_chr.vcf.gz' \\
            > ${meta.id}_clinvar_conflicting.tsv
    fi
    if grep -q '^# not checked: ' ${meta.id}_clinvar_conflicting.tsv; then
        echo "Conflicting records some labs call pathogenic: \$(sed -n '1s/^# //p' ${meta.id}_clinvar_conflicting.tsv)"
    else
        echo "Conflicting records some labs call pathogenic (review with a clinician; not hits): \$(awk 'NR > 1' ${meta.id}_clinvar_conflicting.tsv | grep -c . || true) in ${meta.id}_clinvar_conflicting.tsv"
    fi

    # Step 3b: the always-report list, as scripts/06 builds it: each site's
    # record among the split PASS records, else the gVCF record over it (a
    # reference block gives "ref" with its GQ), else no call, with why; the
    # FILTER, GQ and DP of a reference call are read against the floors.
    # query_format FILE: '.' for a GQ or DP its header does not define.
    query_format() {
        gq=.; dp=.
        bcftools view -h "\$1" > query_header.txt
        if grep -q '^##FORMAT=<ID=GQ,' query_header.txt; then gq='[%GQ]'; fi
        if grep -q '^##FORMAT=<ID=DP,' query_header.txt; then dp='[%DP]'; fi
        printf '%%CHROM\\\\t%%POS\\\\t%%END\\\\t%%REF\\\\t%%ALT\\\\t[%%GT]\\\\t%s\\\\t%s\\\\t%%FILTER\\\\n' "\$gq" "\$dp"
    }
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$1 != "chrom" && NF >= 7 { print \$1, \$2 }' ${sites} | sort -k1,1 -k2,2n -u > sites_pos.tsv
    bcftools query -T sites_pos.tsv -f "\$(query_format ${meta.id}_pass.vcf.gz)" -o sites_vcf.txt ${meta.id}_pass.vcf.gz
    : > sites_gvcf.txt
    if [ "${has_gvcf}" = yes ]; then
        bcftools query -R sites_pos.tsv -f "\$(query_format sample.g.vcf.gz)" -o sites_gvcf.txt sample.g.vcf.gz
    fi
    og clinvar deep-intronic ${has_gvcf == 'yes' ? '' : '--no-gvcf '}--min-gq ${min_gq} --min-dp ${min_dp} ${sites} sites_vcf.txt sites_gvcf.txt \\
        > ${meta.id}_clinvar_deep_intronic.tsv
    echo "Known deep intronic sites, always reported:"
    awk -F'\\t' 'NR > 1 { printf "  %s %s %s:%s %s>%s: %s%s\\n", \$5, \$6, \$1, \$2, \$3, \$4, \$8, (\$9 != "" ? ", " \$9 : "") }' \\
        ${meta.id}_clinvar_deep_intronic.tsv

    HITS=\$(grep -c -v '^#' ${meta.id}_clinvar_hits.vcf || true)
    echo "ClinVar pathogenic hits: \${HITS}"
    # Grouped by ClinVar review stars, as scripts/06 prints them
    # (og clinvar hits, bin/og on the task PATH).
    if [ "\${HITS}" -gt 0 ]; then
        og clinvar hits --with-call-evidence ${meta.id}_clinvar_hits.vcf > hit_rows.tsv
        echo "By review status (ClinVar stars):"
        cut -f1 hit_rows.tsv | sort -nr | uniq -c \\
            | awk '{printf "  %d star%s: %d\\n", \$2, (\$2 == 1 ? "" : "s"), \$1}'
        read -r BELOW HELD < <(awk -F'\\t' '\$13 == "yes" { if (\$14 == ".") below++; else held++ } END { print below+0, held+0 }' hit_rows.tsv)
        if [ "\${HELD}" -gt 0 ]; then
            echo "Calls needing clinical confirmation among them: \${HELD}"
        fi
        if [ "\${BELOW}" -gt 0 ] || [ "\${HELD}" -eq 0 ]; then
            echo "Low-confidence calls among them (GQ below ${min_gq} or DP below ${min_dp}): \${BELOW}"
        fi
    fi
    echo "Records whose REF differs from the reference (REF_MISMATCH): \${REF_MISMATCH}"
    if [ "\${REF_MISMATCH}" -gt 0 ]; then
        echo "NOTICE: \${REF_MISMATCH} sample records have a REF that is not the reference's (bcftools norm REF_MISMATCH above): they stay as written and cannot match a ClinVar allele there. Check that the VCF was called on this reference."
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_clinvar_hits.vcf ${meta.id}_clinvar_hits.tsv ${meta.id}_clinvar_deep_intronic.tsv ${meta.id}_clinvar_conflicting.tsv
    touch ${meta.id}_pass.vcf.gz
    touch ${meta.id}_pass.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
    CLINVAR_CDNA_CHECK — step 06's cDNA read check of each ClinVar hit
    Spliced cDNA or expression-vector DNA (a lab contaminant) gives alt reads
    clipped exactly at an exon edge, with the rest of the read on the next
    exon; og cdna check counts them for each hit and flags the hit when
    most alt reads are clipped that way and few ref reads are. It reads only
    the reads at the hits; og reads the BAM itself (no pysam). The task keeps
    PYPGX_IMAGE (conf/containers.config), as the bash step does.
    bam and bai are [] for a sample without a BAM, exons [] without
    --gencode_exons: the table then says "not checked" and why. construct is
    assets/construct_variants.tsv: a hit at one of its sites is named in the
    construct_site column and printed with its counts, whatever the verdict.
    Then og cdna scan reads the reads over every exon and writes
    <id>_clinvar_cdna_scan.tsv, the loci with reads across two or more exon
    junctions; ext.cdna_scan = false skips it (the table then says so).

    source 'cpsr' runs the same check on CPSR's P/LP rows instead (the
    CLINICAL workflow): hits_tsv is CPSR's classification table, read with
    og cdna check --cpsr, and the task writes cpsr/<id>_cpsr_cdna_check.tsv
    and no scan, as scripts/17 does. construct is [] there, as scripts/17
    passes no construct catalog.

    Equivalent to: scripts/06-clinvar-screen.sh, step 4, and
    scripts/17-cpsr.sh, the cDNA read check
*/
process CLINVAR_CDNA_CHECK {
    tag "$meta.id"
    label 'process_single'

    // The tables only: CLINVAR_SCREEN's (CPSR's) versions.yml is the one in clinvar/ (cpsr/).
    publishDir { "${params.outdir}/${meta.id}/clinvar" }, mode: params.publish_dir_mode, pattern: '*_clinvar_cdna_*.tsv'
    publishDir { "${params.outdir}/${meta.id}/cpsr" }, mode: params.publish_dir_mode, pattern: '*_cpsr_cdna_check.tsv'

    input:
    // Fixed names: a samplesheet path may hold any character, and these go on a command line.
    tuple val(meta), path(hits_tsv), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai')
    path(exons, stageAs: 'exons.bed')
    path(construct, stageAs: 'construct_variants.tsv')
    val(source)   // 'clinvar' (step 06's hits) or 'cpsr' (step 17's classification table)

    output:
    // One source per task: the clinvar tables, or the cpsr one.
    tuple val(meta), path("${meta.id}_clinvar_cdna_check.tsv"), emit: cdna_check,      optional: true
    tuple val(meta), path("${meta.id}_clinvar_cdna_scan.tsv"),  emit: cdna_scan,       optional: true
    tuple val(meta), path("${meta.id}_cpsr_cdna_check.tsv"),    emit: cpsr_cdna_check, optional: true
    path "versions.yml",                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!(source in ['clinvar', 'cpsr'])) {
        error "CLINVAR_CDNA_CHECK: source must be 'clinvar' or 'cpsr', not '${source}'"
    }
    def reads = !bam ? "--skip 'no BAM for this sample in the samplesheet'" :
                !exons ? "--skip 'no GENCODE exons (--gencode_exons)'" :
                "--bam ${bam} --exons ${exons}"
    def scan = task.ext.cdna_scan == false ? "--skip 'ext.cdna_scan = false'" : reads
    def rows = source == 'cpsr' ? "--cpsr ${hits_tsv}" : "--hits ${hits_tsv}"
    def cons = construct ? "--construct ${construct}" : ''
    // The scan reads every exon, whatever the rows: once per sample, with step 06.
    def scan_cmd = source == 'clinvar' ? "og cdna scan --out ${meta.id}_clinvar_cdna_scan.tsv ${scan}" : ''
    """
    og cdna check ${rows} --out ${meta.id}_${source}_cdna_check.tsv ${cons} ${reads}
    ${scan_cmd}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_${source}_cdna_check.tsv
    ${source == 'clinvar' ? "touch ${meta.id}_clinvar_cdna_scan.tsv" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
