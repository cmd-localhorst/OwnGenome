/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PharmCAT — Clinical pharmacogenomics (star alleles + drug recommendations)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Two-step process:
    1. Preprocess VCF (normalize, filter to PGx positions)
    2. Run PharmCAT (star allele calling + drug recommendation reports)

    PharmCAT reads a PGx position missing from its input as "not covered",
    and a variants-only VCF lists only where the sample differs from the
    reference. When the sample has a gVCF (DEEPVARIANT wrote one), step 1
    first expands its reference blocks over PharmCAT's gene regions into a
    plain VCF, as scripts/07-pharmacogenomics.sh does: a covered position
    becomes a 0/0 call, an uncovered one (./.) stays missing. The expansion
    writes one-base records, which do not count at a PharmCAT position whose
    REF or ALT is longer than one base (an indel such as UGT1A1 *28), so
    og pgx refblock-fill writes a 0/0 record with PharmCAT's own
    alleles there when reference blocks with GQ >= 20 cover the whole REF
    span and no other record overlaps it. Both VCF routes remove calls
    that fail FILTER or fall below GQ 20 before the preprocessor. A
    rejected alternate stays missing, including where a reference block
    overlaps it. A regular VCF can supply genotypes without GQ; gVCF
    reference calls still need GQ. The preprocessor receives a plain VCF.

    PharmCAT types neither HLA nor CYP2D6 from a VCF. When PGX_CONSENSUS
    wrote outside calls for the sample (HLA-A and HLA-B from T1K, a CYP2D6
    call pypgx and Cyrius agree on), step 2 reads them with -po; an empty
    file is not passed.

    PharmCAT 3.4.0 reads MT-RNR1 only as an outside call: its matcher has
    no MT-RNR1 definition, so the gene is No Result from any VCF. When
    MITO_VARIANTS called the sample's chrM, og pgx mito-merge adds
    an MT-RNR1 line to a copy of the outside calls: a PASS allele PharmCAT
    names at AF 0.05 or more, heteroplasmic included (CPIC sets no safe
    heteroplasmy level; the log gives the AF), or Reference when there is
    none and the BAM has 20 reads or more (samtools depth, MAPQ and base
    quality 20) at every position PharmCAT names an allele at; no line, with
    the reason in the task log, for a named allele below AF 0.05 (when no
    other is called) or filtered, or a position without that depth.

    The jar's built-in logback.xml writes pharmcat.log into the working
    directory. A task runs in its own writable work directory, so the log
    lands there and logback prints nothing; scripts/07-pharmacogenomics.sh
    runs the jar in /tmp for the same reason.

    Equivalent to: scripts/07-pharmacogenomics.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { jvmXmx } from '../jvm_heap'

process PHARMCAT_PREPROCESS {
    tag "$meta.id"
    label 'process_low'

    input:
    // Keep each input pair together and separate from task-generated files.
    tuple val(meta), path(vcf, stageAs: 'input-vcf/*'), path(vcf_index, stageAs: 'input-vcf/*'),
        path(gvcf, stageAs: 'input-gvcf/*'), path(gvcf_index, stageAs: 'input-gvcf/*')  // gVCF pair or []
    path(reference, stageAs: 'input-reference/*')
    path(reference_fai, stageAs: 'input-reference/*')

    output:
    tuple val(meta), path("*.preprocessed.vcf.bgz"), emit: preprocessed_vcf
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def pgx_input = "${meta.id}.pgx_regions.vcf.gz"
    def input_name = (gvcf ?: vcf).toString().tokenize('/').last()
    def expand = gvcf ? """
    echo "Input: ${input_name} (reference blocks expanded over PharmCAT's gene regions)"
    bcftools view -R /pharmcat/pharmcat_regions.bed -Ov -o gvcf_records.vcf ${gvcf}
    bcftools convert --gvcf2vcf -f ${reference} -R /pharmcat/pharmcat_regions.bed -Ou ${gvcf} \\
        | bcftools view --trim-alt-alleles -i 'GT!="mis"' -Ov \\
        | og pgx refblock-fill /pharmcat/pharmcat_positions.vcf.bgz gvcf_records.vcf \\
        | bcftools view -Oz -o ${pgx_input} --write-index=tbi
    rm -f gvcf_records.vcf
    """ : """
    echo "Input: ${input_name} (no gVCF: only explicit genotypes are available)"
    bcftools view -Ov ${vcf} \\
        | og pgx refblock-fill --input-kind vcf /pharmcat/pharmcat_positions.vcf.bgz ${vcf} \\
        | bcftools view -Oz -o ${pgx_input} --write-index=tbi
    """
    """
    ${expand}
    python3 /pharmcat/pharmcat_vcf_preprocessor -vcf ${pgx_input} -refFna ${reference} -o ./ -bf ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.preprocessed.vcf.bgz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process PHARMCAT {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/pharmcat" }, mode: params.publish_dir_mode

    input:
    // outside_calls is [] when PGX_CONSENSUS did not run for the sample,
    // mito_vcf is [] when MITO_VARIANTS did not, bam and bai are [] [] for a
    // sample without a BAM
    tuple val(meta), path(preprocessed_vcf), path(outside_calls), path(mito_vcf), path(bam), path(bai)

    output:
    tuple val(meta), path("*.report.html"),  emit: html_report
    tuple val(meta), path("*.report.json"),  emit: json_report
    tuple val(meta), path("*.match.json"),   emit: match_json, optional: true
    tuple val(meta), path("*.phenotype.json"), emit: phenotype_json, optional: true
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // PharmCAT's heap: what jvm_heap.nf allows in the task's memory.
    def xmx = jvmXmx(task.memory)
    // PharmCAT up to 3.4.0 bundles vcf-parser 0.3.1, which stops with "Error
    // parsing metadata: character to be escaped is missing" on a backslash in
    // a ## header line. Such lines are valid VCF: bcftools writes one for a
    // soft filter with a quoted string (-s LowDP -e 'GT!="0/0"'). The awk
    // below rewrites PharmCAT's own copy only, on ## lines: \" becomes ' and
    // any other \ becomes /. Remove it once a PharmCAT release bundles
    // vcf-parser newer than 0.3.1 (scripts/07-pharmacogenomics.sh does the same).
    def outside = outside_calls ? "${outside_calls}" : ''
    def mito = mito_vcf ? "${mito_vcf}" : ''
    def bam_file = bam ? "${bam}" : ''
    """
    gzip -dc ${preprocessed_vcf} \\
        | awk '/^##/ { gsub(/\\\\"/, "\\047"); gsub(/\\\\/, "/") } { print }' \\
        > ${meta.id}.pharmcat_input.vcf

    OUTSIDE="${outside}" FROM=PGX_CONSENSUS
    if [ -n "${mito}" ] && [ -s "${mito}" ]; then
        echo "chrM calls (MITO_VARIANTS): ${mito}"
        MERGE=(--mito "${mito}")
        if [ -n "\${OUTSIDE}" ] && [ -s "\${OUTSIDE}" ]; then MERGE+=(--outside "\${OUTSIDE}"); fi
        if [ -n "${bam_file}" ]; then
            samtools depth -a -Q 20 -q 20 -r chrM:648-1601 ${bam_file} > mtrnr1.depth
            MERGE+=(--depth mtrnr1.depth)
        else
            echo "No BAM: MT-RNR1 can be a named allele, not Reference."
        fi
        og pgx mito-merge --jar /pharmcat/pharmcat.jar "\${MERGE[@]}" --out ${meta.id}.pharmcat_outside_calls.tsv
        OUTSIDE=${meta.id}.pharmcat_outside_calls.tsv FROM="PGX_CONSENSUS, and MT-RNR1 from MITO_VARIANTS"
    else
        echo "No chrM calls (MITO_VARIANTS did not run): MT-RNR1 stays No Result."
    fi
    PO=()
    if [ -n "\${OUTSIDE}" ] && [ -s "\${OUTSIDE}" ]; then
        echo "Outside calls (\${FROM}):"
        cat "\${OUTSIDE}"
        PO=(-po "\${OUTSIDE}")
    else
        echo "No outside calls: HLA and CYP2D6 stay uncalled."
    fi
    java ${xmx} -jar /pharmcat/pharmcat.jar \\
        -vcf ${meta.id}.pharmcat_input.vcf \\
        \${PO[@]+"\${PO[@]}"} \\
        -o ./ \\
        -bf ${meta.id} \\
        -reporterJson \\
        -reporterHtml

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.report.html ${meta.id}.report.json
    touch ${meta.id}.match.json ${meta.id}.phenotype.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
