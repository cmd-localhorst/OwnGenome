/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    BLOODTYPE — Blood group antigens (red cell, platelet, neutrophil) predicted from the genome
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Opt-in ('bloodtype' in --tools). Three processes, as in scripts/41-bloodtype.sh:
      BLOODTYPE_REGIONS og cn bed --locus RHD, once: RHD, its
                       exons and flanks (the RHD row of bin/cn_loci.tsv)
      BLOODTYPE_DEPTH  samtools bedcov -Q 20 -j over the sites of
                       assets/bloodtype_markers.tsv and those regions, for each
                       sample with a BAM: the read depth at every marker site
                       and over RHD and its flanks
      BLOODTYPE        the VCF's records within 100 bp of a marker site,
                       left-aligned against the reference (bcftools norm -c w,
                       multi-allelic records kept whole), so an indel a caller
                       wrote further right in a repeat meets its marker; then
                       og bloodtype report on that file and the depth, reading
                       the marker sites through its index; without a BAM
                       ([] in its place) RhD is not determined. Sites with
                       no VCF genotype remain unknown even with BAM coverage.

    Equivalent to: scripts/41-bloodtype.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process BLOODTYPE_REGIONS {
    label 'process_single'

    output:
    path "rhd_regions.bed", emit: bed
    path "versions.yml",    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    og cn bed --locus RHD > rhd_regions.bed

    og_tree=\$(og --tree-hash)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: \$og_tree
    END_VERSIONS
    """

    stub:
    """
    touch rhd_regions.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

process BLOODTYPE_DEPTH {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/bloodtype" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)
    path(markers)   // assets/bloodtype_markers.tsv
    path(rhd_bed)   // BLOODTYPE_REGIONS' BED

    output:
    tuple val(meta), path("${meta.id}_bloodtype_depth.tsv"), emit: depth
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The marker table is a BED with extra columns; bedcov reads it once the
    // comment and header lines are gone; the RHD regions follow it. bedcov stops on a contig the BAM has
    // no @SQ line for, so those rows are left out (their sites are then not
    // determined). The same commands as scripts/41-bloodtype.sh.
    """
    samtools view -H ${bam} | awk -F '\\t' '\$1 == "@SQ" {for (i = 2; i <= NF; i++) if (\$i ~ /^SN:/) print substr(\$i, 4)}' > contigs.txt
    { grep -v '^#' ${markers} | tail -n +2; cat ${rhd_bed}; } | awk -F '\\t' 'NR == FNR {c[\$1] = 1; next} \$1 in c' contigs.txt - > targets.bed
    if [ -s targets.bed ]; then samtools bedcov -Q 20 -j targets.bed ${bam} > ${meta.id}_bloodtype_depth.tsv; else : > ${meta.id}_bloodtype_depth.tsv; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_bloodtype_depth.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process BLOODTYPE {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/bloodtype" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(vcf_index), path(gvcf, stageAs: 'companion/*'),
          path(gvcf_index, stageAs: 'companion/*'), path(depth) // absent input paths use []
    path(markers)
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_bloodtype.tsv"),          emit: table
    tuple val(meta), path("${meta.id}_bloodtype_evidence.tsv"), emit: evidence
    path "versions.yml",                                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def depth_arg = depth ? "--depth ${depth}" : ''
    def companion = gvcf ?: ''
    // og bloodtype report matches a marker by position, REF and ALT, so an
    // indel must sit where the table writes it: left-aligned. The records
    // within 100 bp of a marker site (more than the 38 bp the longest marker
    // indel can shift along its repeat) are left-aligned first. A
    // multi-allelic record stays whole; -c w keeps a record whose REF differs
    // from the reference as it is. Records on a contig the reference lacks go
    // through unchanged. The VCF is read through its index when the one
    // htslib loads (.csi before .tbi) is current, else once from the start;
    // read that way, it first gets a ##contig line for each window contig its
    // header lacks, because bcftools writes no record on an undeclared contig
    // (the new header, then the records as text, so plain gzip works too).
    // bcftools writes no BCF record that uses a FILTER, INFO or FORMAT tag the
    // header does not declare (a hand-made VCF may lack even the GT line), so
    // the picked records go out as text and get a line for each such tag first.
    // The same commands as scripts/41-bloodtype.sh; og runs from bin/, on the
    // task's PATH.
    """
    grep -v '^#' ${markers} | tail -n +2 \\
        | awk -F '\\t' -v OFS='\\t' '{s = \$2 - 100; if (s < 0) s = 0; print \$1, s, \$3 + 100; c = \$1; if (sub(/^chr/, "", c)) print c, s, \$3 + 100}' \\
        | sort -k1,1 -k2,2n \\
        | awk -F '\\t' -v OFS='\\t' '\$1 == c && \$2 <= e {if (\$3 > e) e = \$3; next} {if (c != "") print c, s, e; c = \$1; s = \$2; e = \$3} END {if (c != "") print c, s, e}' > bt_windows.bed
    cut -f1 ${reference_fai} > bt_ref_contigs.txt
    awk -F '\\t' 'NR == FNR {c[\$1] = 1; next} \$1 in c' bt_ref_contigs.txt bt_windows.bed > bt_on_ref.bed
    awk -F '\\t' 'NR == FNR {c[\$1] = 1; next} !(\$1 in c)' bt_ref_contigs.txt bt_windows.bed > bt_off_ref.bed
    input="${vcf}"
    companion="${companion}"
    if [ -n "\$companion" ]; then
        region_flag=-T
        for x in csi tbi; do
            if [ -f "\$input.\$x" ]; then
                if [ ! "\$input" -nt "\$input.\$x" ]; then region_flag=-R; fi
                break
            fi
        done
        bcftools query -u "\$region_flag" bt_windows.bed -f '[%GT\\n]' "\$input" > bt_primary_gt.txt
        if awk -F '[|]' -v phased=0 '/^[0-9]+[|][0-9]+\$/ && \$1 != \$2 {phased = 1} END {exit !phased}' bt_primary_gt.txt; then
            echo "Using the primary VCF to preserve phased blood-group genotypes."
        else
            echo "Using the companion gVCF for blood-group genotype evidence."
            input="\$companion"
        fi
    fi
    SEL=-T OVERLAP=--targets-overlap HDR="\$input"
    for x in csi tbi; do
        if [ -f "\$input.\$x" ]; then
            if [ ! "\$input" -nt "\$input.\$x" ]; then SEL=-R OVERLAP=--regions-overlap; fi
            break
        fi
    done
    if [ "\$SEL" = -R ]; then echo "The VCF is read through its index."
    else echo "The VCF is read once from the start (no index, or one older than the VCF)."; fi
    if [ "\$SEL" = -T ]; then
        bcftools head "\$input" > bt_header.vcf
        cut -f1 bt_windows.bed \\
            | awk 'NR == FNR {if (sub(/^##contig=<ID=/, "")) {sub(/[,>].*/, ""); d[\$0] = 1}; next} !(\$1 in d) && !s[\$1]++ {print "##contig=<ID=" \$1 ">"}' bt_header.vcf - > bt_contigs.txt
        if [ -s bt_contigs.txt ]; then
            { grep -v '^#CHROM' bt_header.vcf; cat bt_contigs.txt; grep '^#CHROM' bt_header.vcf; } > bt_header2.vcf
            HDR=bt_header2.vcf
        fi
    fi
    DECLARE='function need(k, t) {if (!(k in d)) {d[k] = 1; a[++na] = "##" k t ",Description=" q "Not declared in the input VCF" q ">"}}
        BEGIN {q = sprintf("%c", 34)}
        /^##/ {h[++nh] = \$0; if (match(\$0, /^##(FILTER|INFO|FORMAT)=<ID=[^,>]*/)) d[substr(\$0, 3, RLENGTH - 2)] = 1; next}
        /^#/ {c = \$0; next}
        {r[++nr] = \$0
         n = split(\$7, f, ";"); for (i = 1; i <= n; i++) if (f[i] != "." && f[i] != "PASS") need("FILTER=<ID=" f[i], "")
         n = split(\$8, f, ";"); for (i = 1; i <= n; i++) if (f[i] != ".") {k = f[i]; v = sub(/=.*/, "", k); need("INFO=<ID=" k, v ? ",Number=.,Type=String" : ",Number=0,Type=Flag")}
         n = split(\$9, f, ":"); for (i = 1; i <= n; i++) need("FORMAT=<ID=" f[i], f[i] == "GT" ? ",Number=1,Type=String" : ",Number=.,Type=String")}
        END {for (i = 1; i <= nh; i++) print h[i]; for (i = 1; i <= na; i++) print a[i]; if (c != "") print c; for (i = 1; i <= nr; i++) print r[i]}'
    pick() {
        if [ ! -s "\$1" ]; then bcftools view -h -Ov "\$HDR"
        elif [ "\$HDR" != "\$input" ]; then { cat "\$HDR"; gzip -cdf "\$input" | awk '!/^#/'; } | bcftools view -T "\$1" --targets-overlap record -Ov -
        else bcftools view "\$SEL" "\$1" "\$OVERLAP" record -Ov "\$input"; fi | awk -F '\\t' "\$DECLARE"
    }
    pick bt_on_ref.bed | bcftools norm -c w -f ${reference} -Ob -o bt_on_ref.bcf
    pick bt_off_ref.bed | bcftools view -Ob -o bt_off_ref.bcf
    bcftools concat -Ou bt_on_ref.bcf bt_off_ref.bcf | bcftools sort -T ./bt_sort -Oz -o bt_norm.vcf.gz
    bcftools index -f -t bt_norm.vcf.gz

    og bloodtype report --sample ${meta.id} --vcf bt_norm.vcf.gz --markers ${markers} ${depth_arg} \\
        --out ${meta.id}_bloodtype.tsv --evidence ${meta.id}_bloodtype_evidence.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'system\\tphenotype\\tgenotype\\tconfidence\\tnote\\nABO\\tnot determined\\t.\\tnot determined\\tstub\\n' > ${meta.id}_bloodtype.tsv
    touch ${meta.id}_bloodtype_evidence.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
