/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CLINICAL — Clinical Screening & Population Genetics Workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Runs cancer predisposition (CPSR, with step 17's cDNA read check of its
    P/LP rows), runs of homozygosity, polygenic scores
    (pgsc_calc; with an ancestry panel also the sample's projection onto it,
    step 26), fine-grained ancestry against the panel of setup.sh
    --ancestry-fine-panel (step 26b), and the mitochondrial haplogroup (from MITO_VARIANTS' Mutect2
    calls when they exist, with the haplocheck contamination check) in
    parallel from a single input VCF; and, opt-in, the consumer raw-data
    export from the gVCF (step 40).

    Each module is gated on params.tools containing the tool name.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CPSR               } from '../modules/local/cpsr/main'
// Step 17's call of step 06's read check, under its own name, so the run's
// process table and run_state.py count it under step 17 (assets/steps.tsv)
include { CLINVAR_CDNA_CHECK as CPSR_CDNA_CHECK } from '../modules/local/clinvar_screen/main'
include { ROH                } from '../modules/local/roh/main'
include { PRS_PREPARE        } from '../modules/local/prs/main'
include { PRS_SCORE_SITES    } from '../modules/local/prs/main'
include { PRS                } from '../modules/local/prs/main'
include { PRS_SUMMARY        } from '../modules/local/prs/main'
include { MITO_EXTRACT_CHRM  } from '../modules/local/mito_haplogroup/main'
include { MITO_HAPLOGROUP    } from '../modules/local/mito_haplogroup/main'
include { HAPLOCHECK         } from '../modules/local/mito_haplogroup/main'
include { ANCESTRY_FINE_GENOTYPE  } from '../modules/local/ancestry_fine/main'
include { ANCESTRY_FINE_FRACTIONS } from '../modules/local/ancestry_fine/main'
include { ANCESTRY_FINE_PHASE     } from '../modules/local/ancestry_fine/main'
include { ANCESTRY_FINE_PAINT     } from '../modules/local/ancestry_fine/main'
include { ANCESTRY_FINE_REPORT    } from '../modules/local/ancestry_fine/main'
include { CONSUMER_EXPORT    } from '../modules/local/export_consumer/main'
include { selected_tools } from './exome'

workflow CLINICAL {

    take:
    ch_vcf              // channel: [meta, vcf, vcf_index]
    ch_pcgr_data        // channel: path — PCGR 2.x reference data bundle
    ch_vep_cache_cpsr   // channel: path — VEP cache for CPSR (PCGR_VEP_CACHE_RELEASE, 115)
    ch_pgs_scoring      // channel: path — PGS Catalog scoring files directory
    ch_ancestry_ref     // channel: path — pgsc_calc's ancestry panel (.tar.zst), or []
    ch_ancestry_sites   // channel: path — the panel's GRCh38 SNVs setup.sh writes beside it, or []
    ch_pgs_labels       // channel: path — assets/pgs_scores.tsv (the catalog's trait of each id)
    ch_gvcf             // channel: [meta, gvcf, gvcf_index] — DEEPVARIANT's, for the samples it called
    ch_reference        // channel: val(path) — reference FASTA (gVCF expansion)
    ch_reference_fai    // channel: val(path) — reference .fai
    ch_mito_vcf         // channel: [meta, chrM VCF] — MITO_VARIANTS' Mutect2 calls, for the samples it ran for
    ch_ancestry_fine_panel // channel: path — the folder setup.sh --ancestry-fine-panel writes, or []
    ch_bam              // channel: [meta, bam, bai] — every sample with a BAM (CPSR's cDNA read check)
    ch_gencode_exons    // channel: path — GENCODE's exons (--gencode_exons), or []
    ch_prs_score_sets   // channel: val — the PRS score sets the samplesheet needs (with_x, autosomes), known at launch
    ch_roh_af_panel     // channel: val([panel, its .tbi]) — step 11's allele-frequency panel (--roh_af_panel), or [[], []]
    sf_by_sample        // value: whether each sample shows secondary findings

    main:
    ch_versions = Channel.empty()

    // Initialise output channels with empty defaults
    ch_cpsr_html          = Channel.empty()
    ch_cpsr_tsv           = Channel.empty()
    ch_cpsr_cdna          = Channel.empty()
    ch_roh_regions        = Channel.empty()
    ch_prs_scores         = Channel.empty()
    ch_ancestry_results   = Channel.empty()
    ch_haplogroup         = Channel.empty()
    ch_haplocheck         = Channel.empty()
    ch_ancestry_fine      = Channel.empty()
    ch_ancestry_fine_png  = Channel.empty()
    ch_consumer_export    = Channel.empty()

    //
    // MODULE 1: CPSR — Cancer predisposition screening
    //
    if (params.tools && params.tools.split(',').collect{it.trim()}.contains('cpsr')) {
        ch_cpsr_input = ch_vcf.map { meta, vcf, index ->
            [meta, vcf, index, sf_by_sample[meta.id]]
        }
        CPSR(ch_cpsr_input, ch_pcgr_data, ch_vep_cache_cpsr)
        ch_cpsr_html = CPSR.out.html_report
        ch_cpsr_tsv  = CPSR.out.tsv_report
        ch_versions  = ch_versions.mix(CPSR.out.versions)
        // Step 17's cDNA read check of CPSR's P/LP rows, with the BAM and
        // exons of step 06's check, or [] for a sample without a BAM, so its
        // table says "not checked" and why. No construct catalog, as step 17.
        CPSR_CDNA_CHECK(
            CPSR.out.tsv_report
                .map { meta, tsv -> [meta.id, meta, tsv] }
                .join(ch_bam.map { meta, bam, bai -> [meta.id, [bam, bai]] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { row -> tuple(row[1], row[2], row[3] ? row[3][0] : [], row[3] ? row[3][1] : []) },
            ch_gencode_exons,
            [],
            'cpsr'
        )
        ch_cpsr_cdna = CPSR_CDNA_CHECK.out.cpsr_cdna_check
        ch_versions  = ch_versions.mix(CPSR_CDNA_CHECK.out.versions)
    }

    //
    // MODULE 3: PRS — Polygenic scores (pgsc_calc), and with --ancestry_ref
    // the sample's projection onto the panel (step 26's ancestry table)
    //
    // Runs only with --pgs_scoring: without scoring files there is nothing
    // to score.
    def tools_here = params.tools ? params.tools.split(',').collect{it.trim()} : []
    if (tools_here.contains('ancestry') && !params.ancestry_ref) {
        log.warn "ancestry skipped: --ancestry_ref (pgsc_calc's panel, setup.sh --ancestry-panel) is not set."
    } else if (tools_here.contains('ancestry') && !(tools_here.contains('prs') && params.pgs_scoring)) {
        log.warn "ancestry skipped: it is computed by pgsc_calc in prs; add prs to --tools and set --pgs_scoring."
    }
    if (tools_here.contains('prs')) {
        if (!params.pgs_scoring) {
            log.warn "prs skipped: --pgs_scoring is not set."
        } else {
            def panel_name = params.ancestry_ref ? file(params.ancestry_ref).name.replaceFirst(/\.tar\.zst$/, '') : ''
            // With a gVCF the score (and panel) positions are genotyped from
            // it, so a site where the sample matches the reference counts as 0/0.
            ch_prs_input = ch_vcf
                .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
                .join(ch_gvcf.map { meta, gvcf, gidx -> [meta.id, gvcf, gidx] }, remainder: true)
                .filter { row -> row[1] != null }
                .branch { row ->
                    gvcf: row[4] != null
                    vcf:  true
                }
            // A sample whose samplesheet gives the sex is scored on chrX too
            // (pgsc_calc's plink2 needs the sex to read chrX); one without
            // keeps the scores' autosomal rows only. PRS_PREPARE formats the
            // scores once per set the run needs. The sets come from the
            // samplesheet (main.nf), so it starts at launch instead of after
            // the first VCF; a set whose samples all stop upstream is still
            // formatted, and nothing reads it.
            ch_prs_rows = ch_prs_input.gvcf.map { row -> [row[1], row[4], row[5], 'gvcf'] }
                .mix(ch_prs_input.vcf.map { row -> [row[1], row[2], row[3], 'vcf'] })
                .map { meta, f, idx, kind -> [meta.sex ? 'with_x' : 'autosomes', meta, f, idx, kind] }
            PRS_PREPARE(ch_prs_score_sets, ch_pgs_scoring, ch_pgs_labels, ch_reference, ch_reference_fai)
            ch_prs_sets = ch_prs_rows.combine(PRS_PREPARE.out.scores, by: 0)
            ch_sample_pgs = ch_prs_sets.map { _set, meta, _f, _idx, _kind, pgs, _alleles -> [meta.id, pgs] }
            // Both are cut to the score (and panel) positions: a small file
            // for pgsc_calc to convert.
            PRS_SCORE_SITES(
                ch_prs_sets.map { _set, meta, f, idx, kind, _pgs, alleles -> [meta, f, idx, kind, alleles] },
                ch_ancestry_sites,
                ch_reference,
                ch_reference_fai
            )
            PRS(
                PRS_SCORE_SITES.out.vcf
                    .map { meta, vcf, kind -> [meta.id, meta, vcf, kind] }
                    .join(ch_sample_pgs)
                    .map { _id, meta, vcf, kind, pgs -> [meta, vcf, kind, pgs] },
                ch_ancestry_ref
            )
            // With the genotypes pgsc_calc scored: og prs table withholds
            // the percentiles when they hold no reference calls.
            PRS_SUMMARY(
                PRS.out.results
                    .map { meta, res, kind -> [meta.id, meta, res, kind] }
                    .join(ch_sample_pgs)
                    .join(PRS_SCORE_SITES.out.vcf.map { meta, target, _kind -> [meta.id, target] })
                    .map { _id, meta, res, kind, pgs, target -> [meta, res, kind, pgs, target] },
                panel_name
            )
            ch_prs_scores       = PRS_SUMMARY.out.summary
            ch_ancestry_results = PRS_SUMMARY.out.ancestry
            ch_versions = ch_versions.mix(PRS_PREPARE.out.versions, PRS_SCORE_SITES.out.versions,
                                          PRS.out.versions, PRS_SUMMARY.out.versions)
        }
    }

    //
    // MODULE 2: ROH — Runs of homozygosity, on a whole genome: an exome's
    // variants leave gaps of megabases between the captured exons
    // (workflows/exome.nf). With the allele-frequency panel
    // (--roh_af_panel) and step 26's ancestry table on the way (prs with
    // --pgs_scoring and --ancestry_ref), each sample waits for its table, so
    // ROH can take one continental group's frequencies (scripts/11-roh-analysis.sh
    // reads the same table); otherwise it starts at once.
    //
    if (selected_tools().contains('roh')) {
        def roh_waits = params.roh_af_panel && tools_here.contains('prs') && params.pgs_scoring && params.ancestry_ref
        ch_roh_input = roh_waits
            ? ch_vcf.map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
                .join(ch_ancestry_results.map { meta, tsv -> [meta.id, tsv] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { _id, meta, vcf, idx, anc -> [meta, vcf, idx, anc ?: []] }
            : ch_vcf.map { meta, vcf, idx -> [meta, vcf, idx, []] }
        ROH(ch_roh_input, ch_roh_af_panel)
        ch_roh_regions = ROH.out.roh_regions
        ch_versions    = ch_versions.mix(ROH.out.versions)
    }

    //
    // ANCESTRY_FINE — step 26b: og ancestry fractions and an og painting
    // against the fine-grained panel. With a gVCF the panel's SNVs are
    // genotyped from it, as in PRS; without one the VCF must hold reference
    // calls, or ANCESTRY_FINE_GENOTYPE stops (the bash step's rule).
    //
    if (tools_here.contains('ancestry_fine')) {
        ch_af_input = ch_vcf
            .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
            .join(ch_gvcf.map { meta, gvcf, gidx -> [meta.id, gvcf, gidx] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { row -> row[4] != null ? [row[1], row[4], row[5], 'gvcf'] : [row[1], row[2], row[3], 'vcf'] }
        ANCESTRY_FINE_GENOTYPE(ch_af_input, ch_ancestry_fine_panel, ch_reference, ch_reference_fai)
        ANCESTRY_FINE_FRACTIONS(ANCESTRY_FINE_GENOTYPE.out.genotypes, ch_ancestry_fine_panel)
        ANCESTRY_FINE_PHASE(
            ANCESTRY_FINE_GENOTYPE.out.genotypes
                .map { meta, g, gi, _counts -> [meta.id, meta, g, gi] }
                .join(ANCESTRY_FINE_FRACTIONS.out.chroms.map { meta, c -> [meta.id, c] })
                .map { _id, meta, g, gi, c -> [meta, g, gi, c] },
            ch_ancestry_fine_panel
        )
        // The painting's proportions start at the continental fractions.
        ANCESTRY_FINE_PAINT(
            ANCESTRY_FINE_PHASE.out.phased
                .map { meta, d -> [meta.id, meta, d] }
                .join(ANCESTRY_FINE_FRACTIONS.out.fractions.map { meta, f -> [meta.id, f] })
                .map { _id, meta, d, f -> [meta, d, f] },
            ch_ancestry_fine_panel
        )
        ANCESTRY_FINE_REPORT(
            ANCESTRY_FINE_FRACTIONS.out.fractions
                .map { meta, d -> [meta.id, meta, d] }
                .join(ANCESTRY_FINE_PAINT.out.painting.map { meta, d -> [meta.id, d] })
                .map { _id, meta, frc, paint -> [meta, frc, paint] },
            ch_ancestry_fine_panel,
            params.ancestry_fine_panel ? file(params.ancestry_fine_panel).name : ''
        )
        ch_ancestry_fine     = ANCESTRY_FINE_REPORT.out.fractions
        ch_ancestry_fine_png = ANCESTRY_FINE_REPORT.out.painting_png
        ch_versions = ch_versions.mix(ANCESTRY_FINE_GENOTYPE.out.versions, ANCESTRY_FINE_FRACTIONS.out.versions,
                                      ANCESTRY_FINE_PHASE.out.versions,
                                      ANCESTRY_FINE_PAINT.out.versions, ANCESTRY_FINE_REPORT.out.versions)
    }

    //
    // MITO: haplogroup from the Mutect2 chrM calls when MITO_VARIANTS ran for
    // the sample (then also the haplocheck contamination check), else from
    // the chrM records of its VCF
    //
    if (params.tools && params.tools.split(',').collect{it.trim()}.contains('mito_haplogroup')) {
        ch_mito_in = ch_vcf
            .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
            .join(ch_mito_vcf.map { meta, m -> [meta.id, m] }, remainder: true)
            .filter { row -> row[1] != null }
            .branch { row ->
                mutect2: row[4] != null
                vcf:     true
            }
        MITO_EXTRACT_CHRM(
            ch_mito_in.mutect2.map { row -> [row[1], row[4], [], 'mutect2'] }
                .mix(ch_mito_in.vcf.map { row -> [row[1], row[2], row[3], 'vcf'] }),
            ch_reference,
            ch_reference_fai,
            Channel.value(file("${projectDir}/scripts/lib/mito-pass-alleles.awk", checkIfExists: true))
        )
        MITO_HAPLOGROUP(MITO_EXTRACT_CHRM.out.chrm_vcf)
        // haplocheck needs Mutect2's allele fractions: the samples it called only
        HAPLOCHECK(
            MITO_EXTRACT_CHRM.out.chrm_vcf
                .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
                .join(ch_mito_vcf.map { meta, m -> [meta.id, true] })
                .map { _id, meta, vcf, idx, _m -> [meta, vcf, idx] }
        )
        ch_haplogroup = MITO_HAPLOGROUP.out.haplogroup
        ch_haplocheck = HAPLOCHECK.out.report
        ch_versions   = ch_versions.mix(
            MITO_EXTRACT_CHRM.out.versions,
            MITO_HAPLOGROUP.out.versions,
            HAPLOCHECK.out.versions
        )
    }

    //
    // CONSUMER_EXPORT: a 23andMe-layout raw-data file from the gVCF (opt-in:
    // 'consumer_export' in --tools, with --consumer_sites). Samples without a
    // gVCF (a row that gives a VCF alone) are skipped with a warning: a VCF
    // has no reference calls, so most sites would be '--'.
    //
    if (tools_here.contains('consumer_export')) {
        ch_export_in = ch_vcf
            .map { meta, vcf, idx -> [meta.id, meta] }
            .join(ch_gvcf.map { meta, gvcf, gidx -> [meta.id, gvcf, gidx] }, remainder: true)
            .filter { row -> row[1] != null }
            .filter { row ->
                if (row[2] == null) {
                    log.warn "Sample '${row[0]}': consumer_export skipped: it has no gVCF. Give the gVCF of its calls " +
                             "in the samplesheet (gvcf, gvcf_index), or start from the BAM or the reads."
                }
                row[2] != null
            }
            .map { row -> [row[1], row[2], row[3]] }
        CONSUMER_EXPORT(
            ch_export_in,
            Channel.value(file(params.consumer_sites, checkIfExists: true)),
            Channel.value(file("${projectDir}/assets/par_grch38.bed", checkIfExists: true))
        )
        ch_consumer_export = CONSUMER_EXPORT.out.summary
        ch_versions        = ch_versions.mix(CONSUMER_EXPORT.out.versions)
    }

    emit:
    cpsr_html         = ch_cpsr_html
    cpsr_tsv          = ch_cpsr_tsv       // [meta, <id>.cpsr.grch38.classification.tsv.gz]
    cpsr_cdna         = ch_cpsr_cdna      // [meta, <id>_cpsr_cdna_check.tsv]
    roh_regions       = ch_roh_regions
    prs_scores        = ch_prs_scores
    ancestry_results  = ch_ancestry_results
    haplogroup        = ch_haplogroup
    haplocheck        = ch_haplocheck     // [meta, <id>_haplocheck.txt]
    ancestry_fine     = ch_ancestry_fine      // [meta, <id>_ancestry_fine.tsv]
    ancestry_fine_png = ch_ancestry_fine_png  // [meta, <id>_painting.png]
    consumer_export   = ch_consumer_export // [meta, <id>_consumer_export.tsv]
    versions          = ch_versions
}
