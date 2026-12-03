/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ARCHAIC — Neanderthal and Denisovan segments with IBDmix (step 43)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Opt-in ('archaic' in --tools, with --archaic_data). Three processes, as in
    scripts/43-archaic.sh:
      ARCHAIC_GENOTYPES  og archaic genotypes: IBDmix's genotype file of
                         each chromosome (the archaic genomes, the sample's VCF and
                         the 1000 Genomes stand-ins of --archaic_pop), and each
                         archaic genome's mask; a site with no call is the
                         reference only inside a reference block of the gVCF,
                         and unknown to IBDmix otherwise
      ARCHAIC_IBDMIX     IBDmix against each archaic genome, LOD 4, the options of
                         Chen et al. 2020, with that genome's mask
      ARCHAIC_REPORT     og archaic report: the segments of 50 kb or
                         more, the share, the ten longest with their genes

    Equivalent to: scripts/43-archaic.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ARCHAIC_GENOTYPES {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(gvcf)
    path(archaic_data)   // the folder setup.sh --archaic writes

    output:
    tuple val(meta), path("gt"), emit: genotypes
    path "versions.yml",         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    og archaic genotypes --table-dir ${archaic_data} --vcf ${vcf} --gvcf ${gvcf} --pop ${params.archaic_pop} --out-dir gt

    og_tree=\$(og --tree-hash)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: \$og_tree
    END_VERSIONS
    """

    stub:
    """
    mkdir gt
    printf 'chrom\\tfirst\\tlast\\tsites\\tsites_with_your_alt\\tsites_other_allele\\nchr22\\t1\\t2\\t1\\t0\\t0\\n' > gt/spans.tsv
    printf 'SAMPLE\\n' > gt/samples.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

process ARCHAIC_IBDMIX {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(gt)

    output:
    tuple val(meta), path("ibdmix"), emit: segments
    path "versions.yml",             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Up to task.cpus chromosomes at a time, the three archaic genomes of each;
    // the same options and per-genome mask (-r) as scripts/43-archaic.sh.
    """
    mkdir ibdmix
    cp ${gt}/spans.tsv ibdmix/spans.tsv
    cleanup() {
        local pids p
        pids=\$(jobs -p)
        if [ -n "\$pids" ]; then
            while IFS= read -r p; do
                [ -n "\$p" ] && kill "\$p" 2>/dev/null || true
            done <<< "\$pids"
            wait 2>/dev/null || true
        fi
    }
    trap cleanup EXIT
    one() {
        local f="\$1" c="" a pid=""
        trap 'if [ -n "\${pid:-}" ]; then kill "\$pid" 2>/dev/null || true; wait "\$pid" 2>/dev/null || true; fi; if [ -n "\${c:-}" ]; then rm -f "\$c.gt" "ibdmix/\$c."*.txt.part; fi; exit 143' TERM
        c=\$(basename "\$f" .gt.gz)
        gzip -dc "\$f" > "\$c.gt" &
        pid=\$!
        wait "\$pid"
        pid=""
        for a in Altai Vindija Denisova; do
            ibdmix -g "\$c.gt" -s ${gt}/samples.txt -n "\$a" -r "${gt}/\$c.\$a.mask.bed" -o "ibdmix/\$c.\$a.txt.part" \\
                -d 4 -m 1 -a 0.01 -e 0.002 -c 2 &
            pid=\$!
            wait "\$pid"
            pid=""
            mv "ibdmix/\$c.\$a.txt.part" "ibdmix/\$c.\$a.txt"
        done
        rm -f "\$c.gt"
    }
    n=0
    for f in ${gt}/chr*.gt.gz; do
        one "\$f" &
        n=\$((n + 1))
        if [ "\$n" -ge ${task.cpus} ]; then wait -n; n=\$((n - 1)); fi
    done
    while [ "\$n" -gt 0 ]; do wait -n; n=\$((n - 1)); done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ibdmix: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir ibdmix
    cp ${gt}/spans.tsv ibdmix/spans.tsv
    for a in Altai Vindija Denisova; do printf 'ID\\tchrom\\tstart\\tend\\tslod\\n' > "ibdmix/chr22.\$a.txt"; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ibdmix: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process ARCHAIC_REPORT {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/archaic" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(ibdmix)
    path(genes)   // GENCODE's gene lines (--hla_genes), or [] for none

    output:
    tuple val(meta), path("${meta.id}_archaic.tsv"),          emit: summary
    tuple val(meta), path("${meta.id}_archaic_segments.tsv"), emit: segments
    tuple val(meta), path("${meta.id}_archaic.txt"),          emit: text
    path "versions.yml",                                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def genes_arg = genes ? "--genes ${genes}" : ''
    """
    og archaic report --sample ${meta.id} --ibdmix-dir ${ibdmix} --spans ${ibdmix}/spans.tsv \\
        --pop ${params.archaic_pop} ${genes_arg} --out-dir .

    og_tree=\$(og --tree-hash)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: \$og_tree
    END_VERSIONS
    """

    stub:
    """
    printf 'key\\tvalue\\nsample\\t${meta.id}\\n' > ${meta.id}_archaic.tsv
    printf 'chrom\\tstart\\tend\\tlength_bp\\tancestry\\tmatched\\tlod\\tgenes\\n' > ${meta.id}_archaic_segments.tsv
    echo stub > ${meta.id}_archaic.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}
