/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Mitochondrial Haplogroup — Determine maternal lineage from mtDNA variants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The chrM calls haplogrep3 reads are MITO_VARIANTS' Mutect2 calls when
    mito_variants ran for the sample (passing alleles, one per record),
    else the chrM records of the sample's
    VCF; MITO_EXTRACT_CHRM writes either, and <id>_chrM.fasta, the
    sample's mtDNA sequence (the file YFull's mtDNA analysis reads; nothing
    is uploaded). MITO_HAPLOGROUP classifies them with haplogrep3;
    HAPLOCHECK looks for a second haplogroup in the Mutect2 allele fractions
    (contamination).

    Equivalent to: scripts/12-mito-haplogroup.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { jvmXmx } from '../jvm_heap'

process MITO_EXTRACT_CHRM {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode, pattern: "*_chrM.fasta"

    input:
    // source: 'mutect2' (MITO_VARIANTS' chrM calls, index not needed) or
    // 'vcf' (the sample's VCF with its index)
    tuple val(meta), path(vcf), path(vcf_index), val(source)
    path(reference)
    path(reference_fai)
    path(allele_filter)

    output:
    tuple val(meta), path("*_chrM.vcf.gz"), path("*_chrM.vcf.gz.tbi"), emit: chrm_vcf
    tuple val(meta), path("${meta.id}_chrM.fasta"),                    emit: fasta
    path "versions.yml",                                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def extract = source == 'mutect2'
        ? "gzip -dc ${vcf} | awk -f ${allele_filter} | bcftools norm -m-any -Ou | bcftools view -i 'INFO/OG_MITO_PASS=1' -Ou | bcftools annotate -x INFO/OG_MITO_PASS -Oz -o ${meta.id}_chrM.vcf.gz"
        : "bcftools view -r chrM ${vcf} -Oz -o ${meta.id}_chrM.vcf.gz"
    // The FASTA, as in scripts/12-mito-haplogroup.sh: the reference chrM with
    // the majority alleles (Mutect2 AF >= 0.5, or a haploid or homozygous ALT call of the VCF); -H A
    // writes the ALT of a kept call, never an IUPAC code.
    def keep = source == 'mutect2' ? 'FMT/AF>=0.5' : 'GT="A" || GT="AA"'
    """
    set -o pipefail
    ${extract}
    bcftools index -t ${meta.id}_chrM.vcf.gz

    read -r LEN OFF LB LW < <(awk -F'\\t' '\$1 == "chrM" { print \$2, \$3, \$4, \$5 }' ${reference_fai}) || true
    [ -n "\${LEN:-}" ] || { echo "ERROR: no chrM in ${reference_fai}" >&2; exit 1; }
    { echo ">chrM"; dd if="\$(readlink -f ${reference})" bs=1 skip="\$OFF" count="\$((LEN + (LEN + LB - 1) / LB * (LW - LB)))" status=none; } > chrM_ref.fa
    bcftools consensus -f chrM_ref.fa -H A -i '${keep}' ${meta.id}_chrM.vcf.gz \
        | awk -v n="${meta.id}_chrM" 'NR == 1 { print ">" n; next } 1' > ${meta.id}_chrM.fasta
    rm -f chrM_ref.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_chrM.vcf.gz
    touch ${meta.id}_chrM.vcf.gz.tbi
    printf '>${meta.id}_chrM\\nN\\n' > ${meta.id}_chrM.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process MITO_HAPLOGROUP {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(chrm_vcf), path(chrm_vcf_index)

    output:
    tuple val(meta), path("*_haplogroup.txt"), emit: haplogroup
    path "versions.yml",                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The wrapper starts Java with -Xmx10G whatever the task's memory; only
    // _JAVA_OPTIONS, which the JVM reads after the command line, overrides it.
    def xmx = jvmXmx(task.memory)
    """
    export _JAVA_OPTIONS="${xmx}"
    # The pinned Bioconda build uses the config and trees beside its jar
    # when the task directory has no haplogrep3.yaml. Stay in the task
    # directory, with no network, as the image smoke test does.
    haplogrep3 classify \\
        --tree phylotree-fu-rcrs@1.2 \\
        --hetLevel 0.9 \\
        --input "${chrm_vcf}" \\
        --output "${meta.id}_haplogroup.txt" \\
        --extend-report
    REPORTED=\$( { haplogrep3 --version 2>&1 || true; } | awk '!v && match(\$0, /[0-9]+\\.[0-9]+(\\.[0-9]+)*/) { v = substr(\$0, RSTART, RLENGTH) } END { print (v != "" ? v : "unknown") }')

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        haplogrep3_reported: \${REPORTED}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_haplogroup.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}


process HAPLOCHECK {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(chrm_vcf), path(chrm_vcf_index)

    output:
    tuple val(meta), path("${meta.id}_haplocheck.txt"), emit: report
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The wrapper sets no heap: JAVA_TOOL_OPTIONS gives it one.
    def xmx = jvmXmx(task.memory)
    """
    JAVA_TOOL_OPTIONS="${xmx}" haplocheck --out ${meta.id}_haplocheck.txt ${chrm_vcf}
    [ -s ${meta.id}_haplocheck.txt ] || { echo "ERROR: haplocheck wrote no report" >&2; exit 1; }
    awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) { h = \$i; gsub(/"/, "", h); c[h] = i }; next }
        NR == 2 { s = \$c["Contamination Status"]; gsub(/"/, "", s)
                  if (s == "YES") print "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved." }' ${meta.id}_haplocheck.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplocheck: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_haplocheck.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplocheck: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
