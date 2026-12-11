/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PRS — Polygenic scores with pgsc_calc, and the ancestry of step 26
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PRS_PREPARE      writes every file of --pgs_scoring as the custom GRCh38
                     scoring file pgsc_calc reads (og prs format, bin/og on
                     the task PATH; one score at a time, so it needs well
                     under 1 GB), labelled from assets/pgs_scores.tsv: once
                     with the chrX rows (set with_x, for samples whose sex the
                     samplesheet gives) and once without (set autosomes), as
                     the samples of the run need. With
                     --prs_keep_ambiguous it checks each score's alleles
                     against the reference and keeps the strand-ambiguous
                     rows of the scores that pass. A score the list marks
                     academic-research is written only with
                     --pgs_academic true (og prs format --academic)
    PRS_SCORE_SITES  genotypes the score positions (and, with a panel, the
                     panel's) from the gVCF, so a site where the sample
                     matches the reference is a real 0/0; without a gVCF it
                     cuts the variant-only VCF to those positions
    PRS              runs pgsc_calc (PGSC_CALC_VERSION) on the host: it is a
                     Nextflow pipeline of its own and starts its own
                     containers, with the images versions.env pins, no
                     network and the run's other docker flags; with --ancestry_ref it projects the sample onto
                     the panel and adjusts each score for ancestry. With the
                     samplesheet's sex its plink2 gets the sex (--update-sex),
                     which it needs to read chrX
    PRS_SUMMARY      <id>_prs_summary.tsv (og prs table),
                     a score of the other sex marked not applicable, a
                     percentile withheld when PRS_SCORE_SITES' genotypes
                     list variants only (under one 0/0 in five), also
                     published as <id>_prs_summary.<YYYYMMDD-HHMM>.tsv so a
                     rerun keeps it, and with the panel the ancestry table
                     of step 26

    Equivalent to: scripts/25-prs.sh (and scripts/26-ancestry.sh)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process PRS_PREPARE {
    tag "$score_set"
    label 'process_single'

    input:
    val(score_set)       // with_x: keep the chrX rows; autosomes: drop them
    path(scoring_dir)
    path(labels)
    path(reference)      // read only with --prs_keep_ambiguous (the strand check)
    path(reference_fai)  // staged beside the FASTA

    output:
    tuple val(score_set), path("pgs"), path("score_alleles.tsv"), emit: scores
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def keep_x = score_set == 'with_x' ? '--keep-x' : ''
    def keep_amb = params.prs_keep_ambiguous.toString() == 'true' ? "--keep-ambiguous --reference ${reference}" : ''
    def academic = params.pgs_academic.toString() == 'true' ? '--academic' : ''
    """
    og prs format --scores ${scoring_dir} --labels ${labels} --out pgs --alleles score_alleles.tsv --allele-pairs ${keep_x} ${keep_amb} ${academic}

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    def academic = params.pgs_academic.toString() == 'true' ? '--academic' : ''
    """
    echo "og prs format options: ${academic}"
    mkdir -p pgs
    touch pgs/PGS000000.txt.gz score_alleles.tsv
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "stub" > versions.yml
    """
}

// Use the same reference-call floor and biallelic pairs as step 25.
process PRS_SCORE_SITES {
    tag "$meta.id"
    label 'process_low'

    input:
    // kind gvcf: the sample's gVCF, its reference blocks expanded at the
    // positions; kind vcf: its variant-only VCF, cut to the positions.
    // score_alleles: PRS_PREPARE's, of the sample's set.
    tuple val(meta), path(gvcf), path(gvcf_index), val(input_kind), path(score_alleles)
    path(panel_sites)    // [] without an ancestry panel
    path(reference)
    path(reference_fai)  // staged beside the FASTA

    output:
    tuple val(meta), path("${meta.id}_score_sites.vcf.gz"), val(input_kind), emit: vcf
    path "versions.yml",                                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def panel = panel_sites ? "awk -F'\\t' -v OFS='\\t' '{print \$1, \$2, \$3, \$4, 0}' ${panel_sites};" : ''
    def with_panel = panel_sites ? 1 : 0
    def helpers = "${moduleDir}/../../../scripts/lib"
    def panel_extract = file("${helpers}/gvcf-panel-sites.sh", checkIfExists: true).text
    def reference_alleles = file("${helpers}/prs-reference-alleles.awk", checkIfExists: true).text
    """
    {
        ${panel}
        awk -F'\\t' -v OFS='\\t' '{print \$1, \$2, \$3, \$4, 1}' ${score_alleles}
    } | LC_ALL=C sort -u -k1,1 -k2,2n -k5,5 -k3,3 -k4,4 > alleles.tsv
    cut -f1,2 alleles.tsv | uniq > sites.tsv
    if [ ! -s sites.tsv ]; then
        echo "ERROR: no score position to genotype" >&2
        exit 1
    fi

    if [ "${input_kind}" = vcf ]; then
        bcftools view -f PASS,. -T sites.tsv -Ov ${gvcf} | gzip -c > ${meta.id}_score_sites.vcf.gz
    else
        cat > gvcf-panel-sites.sh <<'OG_GVCF_PANEL_SITES'
${panel_extract}
OG_GVCF_PANEL_SITES
        cat > prs-reference-alleles.awk <<'OG_PRS_REFERENCE_ALLELES'
${reference_alleles}
OG_PRS_REFERENCE_ALLELES
        # Read the reference span for each score insertion candidate. Keep the
        # probe coordinates fixed and let bcftools supply the FASTA bases.
        awk -F'\\t' -v OFS='\\t' '
          BEGIN { print "##fileformat=VCFv4.2" }
          NR == FNR {
            lengths[\$1] = \$2
            printf "##contig=<ID=%s,length=%s>\\n", \$1, \$2
            next
          }
          FNR == 1 { print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO" }
          \$5 == 1 && \$2 ~ /^[1-9][0-9]*\$/ && \$3 ~ /^[ACGT]+\$/ && \$4 ~ /^[ACGT]+\$/ {
            if (length(\$3) == 1 && length(\$4) > 1 && substr(\$4, 1, 1) == \$3) n = length(\$4)
            else if (length(\$4) == 1 && length(\$3) > 1 && substr(\$3, 1, 1) == \$4) n = length(\$3)
            else next
            if (!(\$1 in lengths) || \$2 + n - 1 > lengths[\$1]) next
            unknown = sprintf("%*s", n, "")
            gsub(/ /, "N", unknown)
            print \$1, \$2, ".", unknown, ".", ".", ".", "."
          }' ${reference_fai} alleles.tsv > reference-probes.vcf
        bcftools norm --do-not-normalize --check-ref s -f ${reference} -Ou reference-probes.vcf \\
            | bcftools query -f '%CHROM:%POS-%END\\t%REF\\n' > reference-windows.tsv
        bash gvcf-panel-sites.sh ${reference} sites.tsv ${gvcf} \\
            | awk -v pairs=alleles.tsv -v reference_windows=reference-windows.tsv \\
                -v with_panel=${with_panel} -f prs-reference-alleles.awk \\
            | gzip -c > ${meta.id}_score_sites.vcf.gz
    fi
    rm -f alleles.tsv sites.tsv reference-probes.vcf reference-windows.tsv

    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" > versions.yml
    """

    stub:
    """
    touch ${meta.id}_score_sites.vcf.gz
    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" > versions.yml
    """
}

// Runs on the host (scripts/ci/gen-containers-config.sh gives it no
// container): pgsc_calc is a Nextflow pipeline and starts its own containers,
// each with --network none. ext.pipeline_version and ext.pipeline_images
// come from versions.env through conf/containers.config. With --pgsc_calc
// (the copy setup.sh makes) it runs offline; without, the task fetches the
// release's archive (checked against ext.pipeline_sha256) and Nextflow its
// nf-schema plugin first.
process PRS {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/prs" }, mode: params.publish_dir_mode,
        saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    // input_kind: gvcf when vcf is PRS_SCORE_SITES' output, vcf for the
    // sample's variants-only VCF. scores: PRS_PREPARE's, of the sample's set.
    tuple val(meta), path(vcf, stageAs: 'target/*'), val(input_kind), path(scores, stageAs: 'pgs')
    path(panel, stageAs: 'ancestry-panel.tar.zst')  // [] without an ancestry panel

    output:
    tuple val(meta), path("pgsc_calc"), val(input_kind), emit: results
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def release  = task.ext.pipeline_version
    // Absolute: the task runs in its own work folder, where a relative
    // --pgsc_calc would name nothing.
    def pipeline = params.pgsc_calc ? "${file(params.pgsc_calc).toAbsolutePath()}/main.nf" : 'pgsc_calc-src/main.nf'
    def ancestry = panel ? '--run_ancestry "$(readlink -f -- ancestry-panel.tar.zst)"' : ''
    // PRS_PREPARE kept the strand-ambiguous rows of the scores that passed
    // its strand check; pgsc_calc keeps them too. WGS only, as step 25: the
    // genotypes must come from the sample's gVCF.
    def keep_amb = params.prs_keep_ambiguous.toString() == 'true' ? '--keep_ambiguous' : ''
    def amb_refused = keep_amb && input_kind != 'gvcf'
    def labels = task.ext.pipeline_images.tokenize(';').collect { kv ->
        def i = kv.indexOf('=')
        def image = kv.substring(i + 1)
        // pgsc_calc sets docker.registry to quay.io: name Docker Hub images in full.
        def first = image.tokenize('/')[0]
        if (!(first.contains('.') || first.contains(':') || first == 'localhost')) { image = "docker.io/${image}" }
        "\"    withLabel: '${kv.substring(0, i)}' { ext.docker = '${image}'; ext.docker_version = '' }\""
    }.join(' ')
    def engine  = workflow.containerEngine ?: 'docker'
    // The outer run's docker flags, for pgsc_calc's containers too: its
    // docker.runOptions (a process reads the run's config only through
    // nextflow.Global) and this process's containerOptions (the
    // process.containerOptions of docs/hardware-requirements.md's shared-host
    // config). The task rejects network settings before passing these to pgsc_calc.
    def outer_docker = [(nextflow.Global.session?.config?.docker as Map)?.runOptions, task.containerOptions]
        .findAll { o -> o }.join(' ').replace("'", "'\\''")
    // An entry workflow outside this checkout can import PRS without its bin on PATH.
    def docker_options_check = "${moduleDir}/../../../bin/docker_run_options".replace("'", "'\\''")
    // The sex for pgsc_calc's plink2 (--update-sex: the VCF's sample name, 1
    // male or 2 female), added to the ext.args its conf/modules.config gives
    // PLINK2_VCF at this release; the folder is mounted into its containers.
    def sex_code = meta.sex == 'male' ? '1' : (meta.sex == 'female' ? '2' : '')
    // With the copy setup.sh makes (it installs the nf-schema plugin pgsc_calc
    // needs too) nothing is fetched. Without, the task fetches GitHub's
    // archive of the release (checked against PGSC_CALC_SHA256, as setup.sh
    // and step 25 do; not `nextflow run owner/repo`, whose GitHub API calls
    // shared runners exhaust) and Nextflow fetches the plugin.
    def offline = params.pgsc_calc ? 'export NXF_OFFLINE=true' :
        "curl -fsSL --retry 3 -o pgsc_calc.tar.gz https://github.com/PGScatalog/pgsc_calc/archive/refs/tags/${release}.tar.gz\n" +
        "    if command -v sha256sum >/dev/null; then SUM=sha256sum; else SUM='shasum -a 256'; fi\n" +
        "    echo '${task.ext.pipeline_sha256}  pgsc_calc.tar.gz' | \$SUM -c -\n" +
        "    mkdir pgsc_calc-src && tar -xzf pgsc_calc.tar.gz -C pgsc_calc-src --strip-components 1 && rm -f pgsc_calc.tar.gz"
    """
    if ${amb_refused}; then
        echo "ERROR: ${meta.id}: --prs_keep_ambiguous needs the sample's gVCF (WGS); this row has only a VCF." >&2
        exit 1
    fi
    VCF=\$(readlink -f target/*)
    case "\$VCF" in
        *.vcf.gz) PREFIX=\${VCF%.vcf.gz} ;;
        *) echo "ERROR: PRS needs a .vcf.gz, got \$VCF" >&2; exit 1 ;;
    esac
    printf 'sampleset,path_prefix,chrom,format\\nsample,%s,,vcf\\n' "\$PREFIX" > samplesheet.csv
    SEX_LINE=''
    MOUNT=''
    if [ -n "${sex_code}" ]; then
        mkdir -p sex
        VCF_ID=\$(gzip -dc "\$VCF" | awk -F'\\t' '/^#CHROM/ {id = \$10} END {print id}')
        printf '#IID\\tSEX\\n%s\\t%s\\n' "\$VCF_ID" ${sex_code} > sex/sex.tsv
        SEX_LINE="    withName: 'PLINK2_VCF' { ext.args = '--new-id-max-allele-len 100 missing --update-sex \\"\$PWD/sex/sex.tsv\\"' }"
        MOUNT=" -v \\"\$PWD/sex:\$PWD/sex:ro\\""
    fi
    # The images of versions.env for pgsc_calc's process labels.
    # FORMAT_SCOREFILES runs pgscatalog-format with one thread per CPU, and
    # its memory grows with the threads (docs/25-prs.md, Memory). pgsc_calc
    # gives it 2 CPUs, and 4 on its own retry under the same --max_memory.
    # Here it gets one thread and all of this task's memory, and no retry
    # inside pgsc_calc, which would repeat the same limit: a memory kill
    # ends pgsc_calc, and this task's retry doubles the memory. Not
    # maxRetries = 0: Nextflow reads 0 as its default, one retry.
    # 'terminate', never 'finish', for every task of pgsc_calc (its own
    # default is 'finish' for an exit it does not retry): with 'finish'
    # Nextflow waits for the pending tasks, and in pgsc_calc's ancestry
    # branch one that ends minutes later leaves a dataflow operator that
    # never ends, so pgsc_calc never exits and this task never ends.
    # 'terminate' kills the pending tasks and exits at once
    # (tests/e2e/t3-run-fixes-2-1-prs-kill-ends.sh). The generic line covers
    # the tasks that take pgsc_calc's default. A process that sets
    # errorStrategy itself (MATCH_VARIANTS and PLINK2_SCORE set 'finish' at
    # v2.3.0) outranks it, so OWN_LINE names those in a withName line,
    # found in the pgsc_calc copy this task runs.
    ${offline}
    # >>> own errorStrategy (tests/test_pgsc_error_strategy.sh runs this block)
    OWN_LINE=\$(bash '${moduleDir}/pgsc_error_override.sh' "\$(dirname '${pipeline}')")
    # <<< own errorStrategy
    ERROR_LINE="    errorStrategy = { task.exitStatus in ((130..145) + 104) ? 'retry' : 'terminate' }"
    FORMAT_LINE="    withName: 'FORMAT_SCOREFILES' { cpus = 1; memory = '${task.memory.toGiga()}.GB'; errorStrategy = 'terminate' }"
    printf '%s\\n' 'process {' "\$ERROR_LINE" ${labels} "\$SEX_LINE" "\$FORMAT_LINE" "\$OWN_LINE" '}' > images.config
    OUTER_DOCKER='${outer_docker}'
    DOCKER_OPTIONS_CHECK='${docker_options_check}'
    # >>> outer docker flags (tests/test_prs_runopts.sh runs this block)
    "\$DOCKER_OPTIONS_CHECK" prs "\$OUTER_DOCKER"
    # Preserve the option source in the nested config's single-quoted string.
    EXTRA=\$OUTER_DOCKER
    EXTRA=\${EXTRA//\\\\/\\\\\\\\}
    EXTRA=\${EXTRA//\\'/\\\\\\'}
    EXTRA=\${EXTRA//\$'\\n'/\\\\n}
    printf "docker.runOptions = '%s'\\n" "--network none\$MOUNT\${EXTRA:+ \$EXTRA} --user \$(id -u):\$(id -g)" >> images.config
    # <<< outer docker flags
    cat images.config
    rc=0
    mkdir -p pgsc_calc
    if [ "\$(gzip -dc "\$VCF" | grep -vc '^#' || true)" -eq 0 ]; then
        # Not one score position is in the input: nothing for pgsc_calc to match.
        echo "None of the score positions is in this input; no score." | tee pgsc_calc/ZERO_MATCHES
        echo "pgsc_calc not run: no score position in the input" > pgsc_calc.log
        touch pgsc_calc.nextflow.log
    else
    nextflow -log pgsc_calc.nextflow.log run "${pipeline}" \\
        -profile ${engine} -c images.config -work-dir work -ansi-log false \\
        --input samplesheet.csv --target_build GRCh38 \\
        --scorefile "\$(readlink -f pgs)/*.txt.gz" \\
        ${ancestry} ${keep_amb} \\
        --outdir pgsc_calc \\
        --max_cpus ${task.cpus} --max_memory '${task.memory.toGiga()}.GB' > pgsc_calc.log 2>&1 || rc=\$?
    fi
    cat pgsc_calc.log
    mv pgsc_calc.log pgsc_calc.nextflow.log pgsc_calc/
    if [ "\$rc" -ne 0 ]; then
        # As step 25: every score under the minimum overlap, or no score variant at all.
        if grep -q 'All scores fail to meet match threshold' pgsc_calc/pgsc_calc*.log; then
            echo "Every score matched under pgsc_calc's minimum overlap; no score." > pgsc_calc/BELOW_THRESHOLD
        elif grep -qE 'ZeroMatchesError|No match candidates found for any scoring files' pgsc_calc/pgsc_calc*.log; then
            echo "None of the score variants is in this input; no score." > pgsc_calc/ZERO_MATCHES
        elif awk '/Execution is retried/ { next } /terminated with an error exit status \\(137\\)|BrokenProcessPool/ { f = 1 } END { exit !f }' pgsc_calc/pgsc_calc.log; then
            # One of pgsc_calc's tasks was killed for memory: its container
            # is limited to --max_memory, and a killed worker of
            # pgscatalog-format shows as Python's BrokenProcessPool. pgsc_calc
            # then exits 1, which is not retried. Exit 137 is, with twice the
            # memory (conf/base.config), so pgsc_calc gets twice the cap. A
            # kill pgsc_calc retried itself is not the cause.
            echo "ERROR: a pgsc_calc task was killed for memory under --max_memory ${task.memory.toGiga()}.GB; see pgsc_calc/pgsc_calc.log" >&2
            exit 137
        else
            echo "ERROR: pgsc_calc failed (exit \$rc); see pgsc_calc/pgsc_calc.log" >&2
            exit 1
        fi
    fi
    # pgsc_calc's own trace, report and timeline: the only record of its
    # tasks' memory (FORMAT_SCOREFILES, MATCH_VARIANTS, MATCH_COMBINE); this
    # task's own peak_rss is only the launcher's. Published without the time
    # of the run in their names, so a run replaces the last one's; the rest
    # of pipeline_info (the DAG) is dropped. The same as step 25.
    INFO=pgsc_calc/pipeline_info
    for f in trace.txt report.html timeline.html; do
        m=( "\$INFO"/execution_\${f%.*}_*.\${f#*.} )
        if [ -f "\${m[0]}" ]; then mv "\${m[0]}" "\$INFO/execution_\$f"; fi
    done
    if [ -d "\$INFO" ]; then
        find "\$INFO" -type f ! -name execution_trace.txt ! -name execution_report.html ! -name execution_timeline.html -delete
    fi
    rm -rf work .nextflow pgsc_calc-src

    printf '"%s":\\n    pgsc_calc: %s\\n' "${task.process}" "${release}" > versions.yml
    """

    stub:
    """
    mkdir -p pgsc_calc
    printf '"%s":\\n    pgsc_calc: %s\\n' "${task.process}" "${task.ext.pipeline_version}" > versions.yml
    """
}

process PRS_SUMMARY {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/prs" }, mode: params.publish_dir_mode, pattern: '*_prs_summary*.tsv'
    publishDir { "${params.outdir}/${meta.id}/ancestry" }, mode: params.publish_dir_mode, pattern: '*_ancestry.tsv'

    input:
    // target: PRS_SCORE_SITES' genotypes, which pgsc_calc scored; og prs
    // table withholds the percentiles when they hold no reference calls.
    tuple val(meta), path(results), val(input_kind), path(scores, stageAs: 'pgs'), path(target, stageAs: 'target/*')
    val(panel_name)      // '' without an ancestry panel

    output:
    tuple val(meta), path("${meta.id}_prs_summary.tsv"),             emit: summary
    // The same table under the time this task wrote it: a rerun publishes
    // its own beside it and the earlier one stays, as step 25 keeps it.
    path "${meta.id}_prs_summary.*.tsv",                              emit: dated
    tuple val(meta), path("${meta.id}_ancestry.tsv"), optional: true, emit: ancestry
    path "versions.yml",                                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def anc = panel_name ? "--panel '${panel_name}' --ancestry-out ${meta.id}_ancestry.tsv" : ''
    def sex = meta.sex in ['male', 'female'] ? meta.sex : ''
    """
    FLAGS=()
    if [ -f ${results}/ZERO_MATCHES ]; then FLAGS=(--zero-matches); fi
    if [ -f ${results}/BELOW_THRESHOLD ]; then FLAGS=(--below-threshold ${results}/pgsc_calc.log); fi
    og prs table --sample ${meta.id} --results ${results} --sampleset sample \\
        --scores pgs --input-kind ${input_kind} --sex '${sex}' --target ${target} \${FLAGS[@]+"\${FLAGS[@]}"} ${anc} --out ${meta.id}_prs_summary.tsv
    cp -p ${meta.id}_prs_summary.tsv ${meta.id}_prs_summary.\$(date -r ${meta.id}_prs_summary.tsv +%Y%m%d-%H%M).tsv

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    printf 'Condition\\tPGS_ID\\tScore_SUM\\tVariants_Matched\\tVariants_Total\\tMatched_Pct\\tPercentile\\tAncestry_Group\\tChrX\\tAmbiguous\\tApplies_To\\tSex_Check\\tPercentile_Note\\tInput\\n' > ${meta.id}_prs_summary.tsv
    cp ${meta.id}_prs_summary.tsv ${meta.id}_prs_summary.20260101-0000.tsv
    if [ -n "${panel_name}" ]; then printf 'key\\tvalue\\nsample\\t%s\\n' ${meta.id} > ${meta.id}_ancestry.tsv; fi
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "stub" > versions.yml
    """
}
