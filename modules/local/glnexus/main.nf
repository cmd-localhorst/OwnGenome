/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FAMILY_PREPARE, GLNEXUS, GLNEXUS_VCF — The family's joint VCF
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FAMILY_PREPARE reads the pedigree (--pedigree) with og family prepare
    (the Rust binary, bin/og), the rule scripts/38-family.sh runs too: it stops the run on a
    pedigree problem, or on a gVCF whose sample column is not the
    samplesheet's id, before the joint call starts. It writes members.tsv,
    somalier's pedigree (family.ped), WhatsHap's trios (trios.ped), the
    family's own rows (pedigree.tsv: one family of a families file, picked
    by --family_name) and family_plan.tsv (which family analyses run, and
    why: the table run-all.sh writes with og family plan).

    GLNEXUS joint-calls the members' DeepVariant gVCFs with the selected
    GLnexus preset into one BCF, and GLNEXUS_VCF writes it out as
    family.vcf.gz with its index. Each gVCF is linked as <id>.g.vcf.gz, so
    the sample order of the joint VCF is the ids' order.

    Equivalent to: scripts/38-family.sh (its first three stages)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process FAMILY_PREPARE {
    label 'process_single'

    publishDir { "${params.outdir}/${params.family_name ?: 'family'}" }, mode: params.publish_dir_mode

    input:
    path(families, stageAs: 'families.tsv')
    val(ids)             // the members' samplesheet ids, sorted
    val(sexes)           // each id's samplesheet sex ('' when the row gives none), in the same order
    path(gvcfs, stageAs: 'g?/*')
    val(clinvar_ids)     // the partners with ClinVar hits this run (for family_plan.tsv)

    output:
    path "members.tsv",     emit: members
    path "family.ped",      emit: ped
    path "trios.ped",       emit: trios
    path "pedigree.tsv",    emit: pedigree
    path "family_plan.tsv", emit: plan
    path "versions.yml",    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def gl = gvcfs instanceof List ? gvcfs : [gvcfs]
    def args = [ids, gl].transpose().collect { p -> "--gvcf ${p[0]}=${p[1]}" }.join(' ') + ' ' +
        [ids, sexes].transpose().findAll { p -> p[1] }.collect { p -> "--declared-sex ${p[0]}=${p[1]}" }.join(' ')
    def fam = params.family_name ? "--family ${params.family_name}" : ''
    def cv  = clinvar_ids ? "--have-clinvar ${clinvar_ids.join(' ')}" : ''
    def ibd = params.ancestry_fine_panel ? 'yes' : 'no'
    """
    og family prepare --pedigree families.tsv ${fam} ${args} ${cv} --ibd-panel ${ibd} \\
        --pedigree-out pedigree.tsv --out-dir .

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    printf 'sample\\tsex\\tfather\\tmother\\tpartner\\tin_pedigree\\tsequenced\\n' > members.tsv
    printf 'sample\\tsex\\tfather\\tmother\\tpartner\\n' > pedigree.tsv
    printf 'family\\tanalysis\\tmembers\\tdecision\\treason\\n' > family_plan.tsv
    touch family.ped trios.ped
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "stub" > versions.yml
    """
}

def glnexus_config(preset) {
    return "--config ${preset}"
}

process GLNEXUS {
    label 'process_medium'

    input:
    val(ids)
    path(gvcfs, stageAs: 'g?/*')
    path(members)        // FAMILY_PREPARE's: the joint call waits for the pedigree check
    val(preset)

    output:
    path "family.bcf",   emit: bcf
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def gl = gvcfs instanceof List ? gvcfs : [gvcfs]
    def links = [ids, gl].transpose().collect { p -> "ln -s \"\$(readlink -f ${p[1]})\" gvcf/${p[0]}.g.vcf.gz" }.join('\n    ')
    // --mem-gbytes sizes only GLnexus's RocksDB (block cache and bulk-load
    // write buffers); the alleles it discovers and the unifier's sites are
    // held outside it. Give RocksDB one quarter of the task's effective
    // memory, as scripts/38-family.sh does (tests/test_glnexus_budget.sh).
    def mem = Math.max(1, (task.memory.toGiga() as int).intdiv(4))
    """
    mkdir gvcf
    ${links}
    # GLnexus refuses a database folder that exists: a fresh one each task
    glnexus_cli ${glnexus_config(preset)} --dir glnexus_db --threads ${task.cpus} --mem-gbytes ${mem} \\
        gvcf/*.g.vcf.gz > family.bcf
    rm -rf glnexus_db

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        glnexus: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    echo "glnexus_cli ${glnexus_config(preset)}"
    touch family.bcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        glnexus: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process GLNEXUS_VCF {
    label 'process_low'

    publishDir { "${params.outdir}/${params.family_name ?: 'family'}" }, mode: params.publish_dir_mode

    input:
    path(bcf)

    output:
    tuple path("family.vcf.gz"), path("family.vcf.gz.tbi"), emit: vcf
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    bcftools view --threads ${task.cpus} -Oz -o family.vcf.gz ${bcf}
    bcftools index -t family.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > family.vcf.gz
    touch family.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
