/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ANNOTSV — Annotate structural variants with ACMG pathogenicity classification
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Classifies each SV into ACMG class 1-5 and adds gene/disease annotations.

    The biocontainer holds AnnotSV's code but none of its annotation data, so
    the annotation directory (setup.sh's annotsv_annotations/, which holds
    Annotations_Human/) comes in through --annotsv_annotations. setup.sh adds
    gnomAD-SV's common SVs to its benign set and mane_select_refseq.txt, the
    MANE Select transcripts passed as -txFile; the task stops without them.

    Before AnnotSV, og sv svlen-fix records the net change in SVLEN and
    preserves the full reference span in END. An adapter projects exact
    sequence deletions onto the changed bases for overlap and frame.
    og sv add-callers adds the Delly (PASS) and
    CNVpytor (e-val < 0.01, q0 < 0.5) deletions and duplications no Manta
    call covers, each record with its caller in INFO SVCALLER; either input
    may be [] when that caller did not run. A Delly call longer than 1,000 bp
    also needs its read-depth copy number (FORMAT RDCN) to show the change,
    judged against 1 copy on a male's chrX and chrY outside the PARs
    (assets/par_grch38.bed, meta.sex) and 2 elsewhere. -bracketedAltMode DEL,DUP,INS
    keeps a breakend pair MANTA left on purpose (a lone inversion junction of
    1 Mb or more) from being read as a whole-span inversion. The class 4 and
    5 rows are written to their own table, found by column name, and
    og sv postfilter writes each of them with its caller, whether a
    deletion sits on the exon edges of one transcript of AnnotSV's genes
    file, its benign-set frequency ("no frequency data" when AnnotSV gives
    none), whether that benign record is about the call's size or much
    larger (Benign_match), its clinical common status from the benign BEDs,
    its read-depth support (a Delly RDCN
    against the same sex- and PAR-aware normal copies) and the class
    after the rule table assets/sv_rule_regions.tsv, which moves to class 3
    a call inside a coding tandem repeat, the IG and TR loci or the MHC,
    one the depth contradicts, and one whose gene symbol is a pseudogene's
    alias (<id>_sv_class4_5_checked.tsv).

    Equivalent to: scripts/05-annotsv.sh, which reads the same duphold-filtered
    calls when step 15 wrote them, and Manta's calls (with a note) otherwise.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ANNOTSV {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/annotsv" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(sv_vcf), path(delly_vcf), path(cnvpytor_vcf), path(cnvpytor_calls),
                    path(depth_bam), path(depth_regions), path(depth_provenance)
    // Depth files are optional and matched to the same sample and alignment.
    path(annotations_dir)
    path(par_bed)        // assets/par_grch38.bed
    path(sv_rules)       // assets/sv_rule_regions.tsv
    path(annotsv_adapter) // bin/annotsv-deletions.tcl
    path(reference)
    path(reference_fai)
    path(depth_mask)

    output:
    tuple val(meta), path("${meta.id}_sv_annotated.tsv"), emit: annotated_tsv
    tuple val(meta), path("${meta.id}_sv_class4_5.tsv"),  emit: class4_5_tsv
    tuple val(meta), path("${meta.id}_sv_class4_5_checked.tsv"), emit: class4_5_checked
    tuple val(meta), path("${meta.id}_annotsv_input.vcf"), emit: input_vcf
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def delly_arg    = delly_vcf    ? "--delly ${delly_vcf}" : ''
    def cnvpytor_arg = cnvpytor_vcf && cnvpytor_calls ? "--cnvpytor ${cnvpytor_vcf}" : ''
    def depth_args = depth_regions && depth_provenance && depth_bam ?
        "--depth-alignment '${depth_bam}' --depth-regions '${depth_regions}' --depth-manifest '${depth_provenance}'" : ''
    def mask_arg = depth_mask ? "--depth-mask '${depth_mask}'" : ''
    def depth_min = params.sv_depth_min_bp as Integer
    if (depth_min < 1) error '--sv_depth_min_bp must be a positive integer'
    """
    for f in ${annotations_dir}/mane_select_refseq.txt \\
             ${annotations_dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed; do
        if [ ! -s "\$f" ]; then
            echo "ERROR: \$f not found: AnnotSV's data lacks the MANE Select list or gnomAD-SV's common SVs." >&2
            echo "  Run ./scripts/setup.sh --annotsv-data <genome_dir> to add them, or see docs/05-annotsv.md." >&2
            exit 1
        fi
    done

    og sv svlen-fix ${sv_vcf} \\
        | og sv add-callers --base - --base-name manta --sex '${meta.sex ?: ''}' --par-bed ${par_bed} ${delly_arg} ${cnvpytor_arg} \\
        > ${meta.id}_annotsv_input.vcf

    tclsh ${annotsv_adapter} \\
        -SVinputFile ${meta.id}_annotsv_input.vcf \\
        -outputFile ${meta.id}_sv_annotated.tsv \\
        -outputDir . \\
        -genomeBuild GRCh38 \\
        -annotationsDir ${annotations_dir} \\
        -annotationMode both \\
        -txFile ${annotations_dir}/mane_select_refseq.txt \\
        -bracketedAltMode DEL,DUP,INS

    # AnnotSV writes no table when it had no SV to annotate.
    [ -s ${meta.id}_sv_annotated.tsv ] || : > ${meta.id}_sv_annotated.tsv
    annotsv-class45 ${meta.id}_sv_annotated.tsv > ${meta.id}_sv_class4_5.tsv

    # Each class 4 or 5 SV with its caller, an exon-edge flag for a deletion,
    # its benign-set frequency or "no frequency data", its benign match, its
    # clinical common status, its depth support and the class after the rule
    # table. The reports join the step 22 support count.
    genes=${annotations_dir}/Annotations_Human/Genes/GRCh38/genes.RefSeq.sorted.bed
    genes_arg=()
    if [ -s "\$genes" ]; then genes_arg=(--genes "\$genes"); fi
    og sv postfilter --class45 ${meta.id}_sv_class4_5.tsv \${genes_arg[@]+"\${genes_arg[@]}"} \\
        --benign-dir "${annotations_dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38" \\
        --rules ${sv_rules} --sex '${meta.sex ?: ''}' --par-bed ${par_bed} \\
        --depth-vcf ${meta.id}_annotsv_input.vcf --depth-min-bp ${depth_min} \\
        --depth-reference "${reference}" --depth-fai "${reference_fai}" ${depth_args} ${mask_arg} \\
        --out ${meta.id}_sv_class4_5_checked.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    echo "Independent depth input: ${depth_regions ?: 'absent'}"
    touch ${meta.id}_sv_annotated.tsv ${meta.id}_sv_class4_5.tsv ${meta.id}_sv_class4_5_checked.tsv ${meta.id}_annotsv_input.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
