/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HTML_REPORT — The sample's HTML report, rendered by og report render
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The same code scripts/24-html-report.sh runs: og report render
    (rust/crates/og-render) collects the step outputs into summary.json
    (og summary collect, the bash step's name for it) and writes the report
    from it, so a number on the Nextflow report is the number the bash
    report shows for the same file.

    The inputs are the outputs of the steps that ran for this sample, as one
    list (main.nf joins them, so the report waits for each). They are linked
    into the folder layout og summary collect reads (clinvar/, pharmcat/,
    cpic/, vep/, clinical/, slivar/, cpsr/, qc/, roh/, mito/, telomere/,
    hla_t1k/, hla_optitype/, kir/, pypgx/, annotsv/, traits/, chip/, couple/,
    ...); a step that did
    not run, or whose task failed and was ignored, has no file, and its card
    says "Not run". The called or given VCF comes separately, because its
    name is the user's. indexcov's folder becomes indexcov/ itself (the
    sex check reads indexcov/indexcov-indexcov.ped), and CPIC_LOOKUP's
    PharmCAT comparison goes beside the pypgx summary, where
    og summary collect looks for it. assets/acmg_sf.tsv (the ACMG SF rules)
    and assets/carrier_genes.tsv (the carrier list) and
    assets/callability_genes.tsv (the hard-to-read genes) come in the same list
    and go to assets/, which --assets names, as do assets/mito_confirmed.tsv
    (the confirmed mtDNA variants step 20's section names), the paralog
    catalogs assets/paralog_loci.tsv and assets/paraphase_genes.tsv,
    assets/steps.tsv (the step catalogue) and assets/pgs_scores.tsv (the PGS
    score list, which names the academic-only scores a run left out), and
    assets/str_penetrance_ranges.tsv (the reduced-penetrance ranges). Every
    <id>_<table>_copy_number.tsv of step 35 goes to paralogs/, and so
    do step 35's <id>_cn_intervals.tsv, <id>_cn_dosage.tsv,
    <id>_cyp21a2_psv.tsv and <id>_smn1_marker.tsv; step 46's <id>_lpa_kiv2.tsv
    and <id>_lpa_kiv2_4925.tsv go to lpa/. The sample's gVCF and its index, named in
    meta.gvcf because a samplesheet gVCF keeps the user's name, become
    vcf/<id>.g.vcf.gz and its .tbi (or .csi), where the bash report finds
    step 03's gVCF. A run_manifest.tsv in the sample folder records the
    OwnGenome release (nextflow.config's manifest.version), so the report
    names it as the bash report does, and the regions of --intervals when
    the run was limited to them, so summary.json marks the run partial as
    the bash report does, and the run's tool list (meta.tools, main.nf's
    --tools list), so og summary collect marks each section of a selected
    step that wrote nothing "selected, no result" instead of not run (it
    maps each tool to its sections through assets/steps.tsv, which comes in
    the list with the other assets), and an exome (meta.model_type WES), so
    og summary collect takes mosdepth's on-target mean depth (total_region)
    instead of the genome-wide one; it is not published, because
    run-all.sh writes the full manifest there. Every gene and rsID the
    results mention also goes to ${id}_search_index.json beside it
    (og report index), for the live site's search, and the report's
    charts to ${id}_charts.json, for the live page (docs/24-html-report.md).

    Equivalent to: scripts/24-html-report.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The task's first half, which the stub runs too: link each input into the
// folder layout og summary collect reads. An input with no place stops the
// task, so a stub run fails on an input the real task would reject.
def report_layout(meta) {
    def id = meta.id
    // single-quoted on the command line below, so a ' in a name is closed, escaped and reopened
    def gvcf = meta.gvcf ? meta.gvcf[0].toString().replace("'", "'\\''") : ''
    def gvcf_index = meta.gvcf ? meta.gvcf[1].toString().replace("'", "'\\''") : ''
    def gvcf_suffix = gvcf_index.endsWith('.csi') ? 'csi' : 'tbi'
    def sf_setting = meta.secondary_findings == false ? 'false' : ''
    """
    # Where og summary collect looks for each output (rust/crates/og-summary)
    S=layout/${id}
    mkdir -p "\$S"
    if [ -n "${sf_setting}" ]; then printf 'false\\n' > "\$S/.owngenome-secondary-findings"; fi
    place() { mkdir -p "\$S/\$1" && ln -s "\$(readlink -f "\$2")" "\$S/\$1/\$(basename "\$2")"; }
    place vcf input/sample.vcf.gz && mv "\$S/vcf/sample.vcf.gz" "\$S/vcf/${id}.vcf.gz"
    gvcf='${gvcf}'; gvcf_index='${gvcf_index}'
    if [ -n "\$gvcf" ]; then
        ln -s "\$(readlink -f "input/\$gvcf")" "\$S/vcf/${id}.g.vcf.gz"
        ln -s "\$(readlink -f "input/\$gvcf_index")" "\$S/vcf/${id}.g.vcf.gz.${gvcf_suffix}"
    fi
    for f in input/*; do
        n=\$(basename "\$f")
        if [ -n "\$gvcf" ] && { [ "\$n" = "\$gvcf" ] || [ "\$n" = "\$gvcf_index" ]; }; then continue; fi
        case "\$n" in
            sample.vcf.gz) ;;
            ${id}_pass.vcf.gz|${id}_pass.vcf.gz.tbi|${id}_clinvar_hits.vcf|${id}_clinvar_cdna_check.tsv|${id}_clinvar_cdna_scan.tsv|${id}_clinvar_deep_intronic.tsv|${id}_clinvar_conflicting.tsv) place clinvar "\$f" ;;
            ${id}.report.json|${id}.report.html)          place pharmcat "\$f" ;;
            ${id}_phenotypes.tsv|${id}_cpic_recommendations.txt) place cpic "\$f" ;;
            ${id}_vep.vcf.gz|${id}_vep.vcf.gz.tbi)        place vep "\$f" ;;
            ${id}_clinical.vcf.gz|${id}_clinical_summary.tsv) place clinical "\$f" ;;
            ${id}.cpsr.grch38.html|${id}.cpsr.grch38.classification.tsv.gz|${id}_cpsr_cdna_check.tsv) place cpsr "\$f" ;;
            ${id}_prioritized.vcf.gz|${id}_compound_het_pairs.tsv|${id}_slivar_summary.tsv) place slivar "\$f" ;;
            ${id}_roh.txt)                                place roh "\$f" ;;
            ${id}_haplogroup.txt|${id}_haplocheck.txt)    place mito "\$f" ;;
            ${id}_y_haplogroup.txt|${id}_y_tree.txt|${id}_y_tree_path.tsv) place y_haplogroup "\$f" ;;
            ${id}_y_str.tsv)                              place y_str "\$f" ;;
            ${id}_paraphase_copy_number.tsv|${id}_paraphase_variants.tsv|${id}_*_copy_number.tsv) place paralogs "\$f" ;;
            ${id}.mosdepth.summary.txt|${id}_callability.bed.gz|${id}_callability_exons.bed.gz) place coverage "\$f" ;;
            ${id}_sample_qc.tsv|${id}_read_count.tsv)     place qc "\$f" ;;
            ${id}_cn_intervals.tsv)                       place paralogs "\$f" ;;
            ${id}_cn_dosage.tsv|${id}_cyp21a2_psv.tsv)    place paralogs "\$f" ;;
            ${id}_smn1_marker.tsv)                        place paralogs "\$f" ;;
            ${id}_prs_summary.tsv)                        place prs "\$f" ;;
            ${id}_ancestry.tsv)                           place ancestry "\$f" ;;
            ${id}_ancestry_fine.tsv|${id}_painting.png)   place ancestry_fine "\$f" ;;
            ${id})                                        place telomere "\$f" ;;
            ${id}_chrM_filtered.vcf.gz|${id}_chrM_annotated.tsv|${id}_chrM_deletions.tsv|${id}_mtdna_copies.tsv) place mito "\$f" ;;
            ${id}_hla_genotype.tsv)                       place hla_t1k "\$f" ;;
            ${id}_optitype_result.tsv|${id}_hla_concordance.tsv) place hla_optitype "\$f" ;;
            ${id}_kir_genotype.tsv)                       place kir "\$f" ;;
            ${id}_eh.vcf|${id}_eh_stranger.vcf|${id}_rfc1_motif.tsv|${id}_str_motifs.tsv|${id}_eh_catalog.json) place expansion_hunter "\$f" ;;
            diploidSV.vcf.gz)                             place manta "\$f" ;;
            ${id}_sv.vcf.gz)                              place delly "\$f" ;;
            ${id}_cnvs.txt|${id}_cnvs.vcf.gz)             place cnvpytor "\$f" ;;
            ${id}_sv_consensus.vcf.gz)                    place sv_merged "\$f" ;;
            ${id}_sv_filtered.vcf.gz)                     place sv_filtered "\$f" ;;
            ${id}_sv_class4_5_checked.tsv|${id}_annotsv_input.vcf) place annotsv "\$f" ;;
            ${id}_pypgx_summary.tsv|${id}_pharmcat_comparison.tsv|${id}_cyp2d6_depth_check.tsv) place pypgx "\$f" ;;
            indexcov)                                     ln -s "\$(readlink -f "\$f")" "\$S/indexcov" ;;
            ${id}_cyp2d6.tsv)                             place cyrius "\$f" ;;
            ${id}_pgx_consensus.tsv)                      place pgx_consensus "\$f" ;;
            ${id}_consumer_export.tsv)                    place consumer_export "\$f" ;;
            ${id}_traits.tsv|${id}_genotype_rules.tsv)    place traits "\$f" ;;
            ${id}_bloodtype.tsv)                          place bloodtype "\$f" ;;
            ${id}_archaic.tsv)                            place archaic "\$f" ;;
            ${id}_ancient.tsv|${id}_ancient_info.tsv|${id}_ancient_pca.svg) place ancient "\$f" ;;
            ${id}_lpa_kiv2.tsv)                           place lpa "\$f" ;;
            ${id}_lpa_kiv2_4925.tsv)                      place lpa "\$f" ;;
            ${id}_vntyper.tsv)                            place vntyper "\$f" ;;
            ${id}_locityper.tsv)                          place locityper "\$f" ;;
            ${id}_viral.tsv)                              place viral "\$f" ;;
            ${id}_exomiser_top.tsv|${id}_exomiser_terms.tsv) place exomiser "\$f" ;;
            ${id}_chip.tsv|${id}_chip_depth.tsv)          place chip "\$f" ;;
            ${id}_mei.tsv|${id}_mei_sites.tsv|${id}_megane.vcf)            place mei "\$f" ;;
            ${id}_mocha.tsv|${id}_mocha_summary.tsv)      place mosaic "\$f" ;;
            ${id}_couple_carrier.tsv)                     place couple "\$f" ;;
            acmg_sf.tsv|carrier_genes.tsv|callability_genes.tsv|mito_confirmed.tsv|paralog_loci.tsv|paraphase_genes.tsv|steps.tsv|pgs_scores.tsv|par_grch38.bed|str_penetrance_ranges.tsv) mkdir -p assets && ln -s "\$(readlink -f "\$f")" assets/ ;;
            *) echo "ERROR: HTML_REPORT got an input it has no place for: \$(basename "\$f")" >&2; exit 1 ;;
        esac
    done
    """
}

process HTML_REPORT {
    tag "$meta.id"
    label 'process_low'

    // main.nf gives meta.run_id and publishes the report through
    // scripts/publish-run.sh. Run alone (without a run id) or under -stub
    // (where main.nf skips host publication), the module publishes its report
    // files here.
    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_dir_mode, overwrite: true, saveAs: { name -> name == "versions.yml" || !meta.run_id || workflow.stubRun ? name : null }

    input:
    tuple val(meta), path(vcf, stageAs: 'input/sample.vcf.gz'), path(outputs, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}_report.html"), path("summary.json"),
        path("${meta.id}_search_index.json"), path("${meta.id}_charts.json"), emit: bundle
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def id = meta.id
    def release = workflow.manifest.version ?: ''
    // --intervals as given, single-quoted below like report_layout's gvcf; the task script puts it on one line
    def intervals = params.intervals ? params.intervals.toString().replace("'", "'\\''") : ''
    // The run's --tools names (main.nf checks each against its known list),
    // single-quoted below like report_layout's gvcf
    def tools = (meta.tools ?: []).join(' ').replace("'", "'\\''")
    def run_id = meta.run_id ? "--run-id '${meta.run_id.toString().replace("'", "'\\''")}'" : ''
    def model_type = meta.model_type == 'WES' ? 'WES' : ''
    """
    ${report_layout(meta)}
    # The release this run is (bash: bin/write_manifest.sh's run pipeline_version row)
    release='${release}'
    [ -z "\$release" ] || printf 'run\\tpipeline_version\\t%s\\n' "\$release" >> "\$S/run_manifest.tsv"
    # The regions this run was limited to (bash: the run intervals row), so
    # og summary collect marks the genome-wide sections partial; one line with
    # single spaces, as bin/write_manifest.sh writes INTERVALS
    intervals='${intervals}'
    read -r -d '' -a regions <<< "\$intervals" || true
    [ "\${#regions[@]}" -eq 0 ] || printf 'run\\tintervals\\t%s\\n' "\${regions[*]}" >> "\$S/run_manifest.tsv"
    # The steps this run selected (the bash runner records none), so og
    # summary collect lists a selected step that wrote nothing as
    # "selected, no result"
    tools='${tools}'
    [ -z "\$tools" ] || printf 'run\\ttools\\t%s\\n' "\$tools" >> "\$S/run_manifest.tsv"
    # An exome (--model_type WES), so og summary collect reads mosdepth's
    # on-target mean depth; no row for a whole genome, as the bash runner
    # writes none
    model_type='${model_type}'
    [ -z "\$model_type" ] || printf 'run\\tmodel_type\\t%s\\n' "\$model_type" >> "\$S/run_manifest.tsv"
    find layout | sort

    og report render \\
        --assets assets \\
        --sample ${id} \\
        --sample-dir "\$S" \\
        --json summary.json \\
        ${run_id} \\
        --declared-sex "${meta.sex ?: ''}" \\
        -o ${id}_report.html \\
        --search-index ${id}_search_index.json \\
        --charts-json ${id}_charts.json

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    og: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$(og --version)" "\$og_tree" > versions.yml
    """

    stub:
    def sf_setting = meta.secondary_findings == false ? 'false' : 'true'
    """
    ${report_layout(meta)}
    printf 'secondary_findings=%s\\n' '${sf_setting}' > ${meta.id}_report.html
    printf '{"run_id":"%s","sections":{}}\\n' '${meta.run_id}' > summary.json
    printf '{}\\n' > ${meta.id}_search_index.json
    printf '{}\\n' > ${meta.id}_charts.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}
