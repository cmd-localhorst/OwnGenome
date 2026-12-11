# Step 42: Traits Panel

## What This Does

Reads your genotype at a small set of well-replicated variants and prints what each genotype means in plain words: lactase persistence (digesting milk as an adult), caffeine metabolism and coffee intake, alcohol flush, bitter taste, earwax type, the photic sneeze reflex, smelling asparagus in urine, muscle fibre type, eye, hair and skin pigmentation, red hair, hair thickness, an enzyme note on MTHFR C677T (not health advice), secretor status, vitamin D level, bilirubin (a Gilbert syndrome marker), nicotine breakdown, two variants linked to a high Lp(a) level, CFTR R117H (read with the CFTR poly-T tract of [step 9](09-str-expansions.md)), and the APOE ε2/ε3/ε4 alleles (and the rare ε1, whose pairs are not read). A rule table reads several sites together: the APOE pair, the TAS2R38 bitter-taste haplotypes (PAV, AVI), phased from the reads when that is needed, the APOL1 G1 kidney risk variant, the alpha-1 antitrypsin Pi type (SERPINA1 M, S, Z), the HFE haemochromatosis genotype (C282Y, H63D), the vitamin D-binding protein type (GC), the chromosome 9p21 heart disease haplotype and the 17q21.31 H1/H2 lineage. Each row names the primary paper it comes from. On by default.

## Why

These are the results most people find easiest to read, and the pipeline had no such section. SNPedia, the usual source, is CC BY-NC-SA, which a GPL-3.0-or-later project cannot copy, so the table here is written from the primary papers instead: each row's reading follows the cited abstract or its open full text, and the alleles follow dbSNP's GRCh38 record. No text comes from SNPedia or any other database.

## Tool

- **bcftools** (`bcftools convert --gvcf2vcf`, `view`, `query`) reads the genotypes at the table's positions from the gVCF.
- **WhatsHap** (`whatshap phase`) phases from the BAM's reads the heterozygous sites of a rule that needs phase, and those of a rule read without phase whose genotypes assume which alleles share a copy.
- **`og traits table`** (Rust) reads each genotype against the table, and each rule against the rule table.

## Docker Image

- `BCFTOOLS_IMAGE`, `OG_IMAGE` and `WHATSHAP_IMAGE`, pinned in `versions.env`; [Image versions](versions.md) lists the tags.

## Input

- `${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz` with its `.tbi`: the gVCF of [step 3](03-variant-calling.md). A gVCF holds reference blocks, so a position where you match the reference reads as ref/ref, and a position with no reads has no record and reads as "not covered". A variant-only VCF cannot tell those two apart, so the step does not read one. The gVCF must hold one sample: a gVCF with several sample columns stops the step with the count.
- `assets/traits.tsv`: the table, and `assets/genotype_rules.tsv`: the rules.
- `${SAMPLE}/aligned/${SAMPLE}_sorted.bam` with its `.bai` (`ALIGN_DIR` as for the other steps), optional: WhatsHap reads it when a rule needs phase. Without it, or when WhatsHap fails (step 42 prints a warning and goes on, as `TRAITS_PHASE` does in Nextflow), such a rule is read only when at most one of its sites is heterozygous. WhatsHap also phases the double heterozygote of a rule read without phase; without the BAM such a reading keeps its "Phase unknown" note.

In the Nextflow pipeline (`traits` in `--tools`, part of the default list) the processes `TRAITS_SITES` and `TRAITS` run for every sample with a gVCF, and `TRAITS_PHASE` (WhatsHap) for every such sample with a BAM: one DeepVariant wrote (FASTQ, BAM or CRAM rows) or one the samplesheet gives in its `gvcf` and `gvcf_index` columns. A sample without one is skipped with a warning. From an existing VCF, `run-all.sh` passes a gVCF on only for a sample with a BAM and a VCF whose gVCF lies beside the VCF; any other sample that starts from a VCF gets step 42 listed as skipped, with the reason. A failed traits task is skipped and the run goes on, as for the other report-only tools.

## Command

```bash
./scripts/42-traits.sh your_name
```

## Output

| File | Contents |
|---|---|
| `traits/${SAMPLE}_traits.tsv` | one row per table row, then the APOE line: `rsid`, `gene`, `chrom`, `pos`, `trait`, `genotype` (reference allele first), `status`, `reading`, `ancestry`, `note`, `pmids` |
| `traits/${SAMPLE}_genotype_rules.tsv` | one line per rule: `rule`, `gene`, `trait`, `rsids`, `chrom`, `pos`, `genotypes` (one per site, reference allele first), `gq` (the GQ of each site's record, a reference block's own GQ for a homozygous reference site, `.` when the gVCF header has no FORMAT/GQ), `phase`, `result`, `status`, `reading`, `ancestry`, `note`, `pmids` |
| `traits/${SAMPLE}_traits_genotypes.tsv` | what bcftools read at the table's positions and the rule sites: chromosome, position, REF, ALT, the genotype as bases, its GQ and the record's FILTER |

`status` is `called`, `not_covered` (no genotype at the position, from no reads or a no-call: not read), `low_gq` (a low-quality call: not read) or `other_allele` (an allele the table does not describe, or an indel starting at the position: not read). A call is low quality when its GQ is below 20, or when the caller filtered it (a FILTER other than `PASS`, `.` or DeepVariant's `RefCall`, such as `LowQual`). The row keeps its genotype, and the reading names the GQ or the filter. GQ 20 is read, and so is a call without a GQ (`.`, a gVCF with no FORMAT/GQ). A reference block counts the same way: a homozygous reference site in a block with GQ 5 reads `low_gq`, not reference. A rule with one such site reads `low_gq` with no result, unless another site has no genotype (`not_covered`). The floor of 20 is the one `og pgx refblock-fill` and the Y private SNPs use; a call of one or two reads gets a GQ near 0, so an APOE e4/e4 or an HFE C282Y/C282Y is never read from it. A record with a missing allele (a no-call or a half call such as `./T`) is dropped by the genotype filter, so its position reads as `not_covered`. A gVCF whose reference base differs from the table's GRCh38 base stops the step: the gVCF is on another build.

Both reports have a Traits section: every row with its genotype, reading, note and PubMed id, and a mark on the rows whose reading depends on ancestry. The APOE lines come last, after a warning, and in the HTML report they are folded away until you open them. Both reports also show the genotype rules (`traits/${SAMPLE}_genotype_rules.tsv`) under the traits rows: each rule's sites, genotypes, result or status, how it was phased, and its reading. The APOE rule is left out there, because its line is already in the traits table and stays folded away. The three TAS2R38 rows of the traits table are each read alone, and their note points at the rule line.

## The Table

`assets/traits.tsv` has one row per variant: GRCh38 chromosome and position, rsID, gene, the reference base (the GRCh38 base) and the allele the readings are about, the trait, one reading per genotype (ref/ref, ref/alt, alt/alt), whether ancestry changes the reading, a note, and the PubMed ids of the papers. Lines starting with `#` are comments.

| Trait | Variants | Papers (PubMed) |
|---|---|---|
| Lactase persistence | rs4988235 (-13910), rs182549 (-22018), rs145946881 (-14010), rs41380347 (-13915), rs41525747 (-13907), rs869051967 (-14009) | 11788828, 17159977, 23993196 |
| Alcohol flush, alcohol metabolism | rs671 (ALDH2*2), rs1229984 (ADH1B*2) | 2562960, 2014795 |
| Caffeine and coffee | rs762551 (CYP1A2), rs2472297 (CYP1A1-CYP1A2), rs4410790 (AHR) | 10233211, 21357676, 21490707 |
| Bitter taste (PTC, PROP) | rs713598, rs1726866, rs10246939 (TAS2R38) | 12595690, 15723792 |
| Earwax type | rs17822931 (ABCC11) | 16444273 |
| Photic sneeze reflex, asparagus smell | rs10427255, rs4481887 | 20585627, 27965198 |
| Muscle fibre type | rs1815739 (ACTN3 R577X) | 10192379, 12879365 |
| Eye colour | rs12913832 (HERC2), rs1800407 (OCA2) | 18252222, 20457092 |
| Pigmentation, freckles, red hair | rs16891982 (SLC45A2), rs1426654 (SLC24A5), rs12203592 (IRF4), rs1805007, rs1805008, rs1805009 (MC1R) | 15714523, 16357253, 18483556, 24267888, 9302268, 7581459, 11030758 |
| Hair thickness | rs3827760 (EDAR) | 18065779 |
| MTHFR enzyme note, not health advice ([why](not-reported.md#not-reported-on-purpose)) | rs1801133 (MTHFR C677T) | 7647779, 23288205 |
| Secretor status | rs601338 (FUT2) | 7876235, 12692541 |
| Vitamin D level | rs2282679 in GC, the vitamin D binding protein gene | 20541252 |
| Bilirubin, a Gilbert syndrome marker | rs887829 (UGT1A1) | 19414484, 37456363 |
| Nicotine breakdown | rs1801272 (CYP2A6*2) | 2322567, 9827545 |
| Lp(a) level | rs10455872, rs3798220 (LPA); [step 46](46-lpa.md) adds the KIV-2 repeat count, and the report gives the rs3798220 genotype with its population-specific association caveat | 20032323, 27831500, 36036785 |
| CFTR R117H, read with the poly-T tract of [step 9](09-str-expansions.md) | rs78655421 (CFTR) | 32404922 |
| APOE ε2/ε3/ε4 (and the rare ε1) | rs429358, rs7412 | 8346443, 9343467 |

Variants whose effect allele the papers we could read did not state were left out, among them SLC24A4 rs12896399 and TYR rs1393350 of the eye-colour panels.

### Adding a row

Read the primary paper first and write the reading from it, in your own words. Take the GRCh38 position, the reference base and the allele from dbSNP's record of the rsID, and the direction of the effect from the paper, checking the strand: an allele named on the gene's strand of a gene on the minus strand is the complement on GRCh38. Then run `bin/og traits check --table assets/traits.tsv`, which checks the schema, and `bin/og dev traits-sources --online`, which looks up every PubMed id and checks each rsID's GRCh38 position and alleles against dbSNP (add `--fasta` with the reference to check each reference base too).

## Genotype Rules

Some results need several sites read together: APOE's ε alleles come from two sites, and the TAS2R38 taster and non-taster forms are haplotypes of three. Each such result is a rule in `assets/genotype_rules.tsv`, written as data, not code. A rule has four kinds of line:

| Line | Columns | What it says |
|---|---|---|
| `rule` | rule, gene, trait, needs_phase, ancestry, note, pmids | the rule and its sources |
| `site` | rule, rsid, chrom, pos, ref, alt | one site: GRCh38 position and plus-strand bases, as in dbSNP |
| `haplotype` | rule, name, alleles | a named haplotype: one base per site, in the order of the site lines |
| `combination` | rule, diplotypes, label, reading | what one pair of haplotypes reads as |

The two haplotypes a person's genotypes make are looked up by their alleles, and the pair gives the combination line. A heterozygous site does not say which of its alleles shares a copy with the alleles at the other sites, so:

- **`needs_phase no`** (APOE, APOL1, SERPINA1, HFE, GC, CAD9p21, MAPT): the combination line is the one listing every pair the genotypes allow. Heterozygous at both APOE sites allows ε2/ε4 and ε1/ε3; that line reads ε2/ε4 and says it could also be the rare ε1/ε3. When the genotypes allow one pair only but two or more sites are heterozygous, that pair is an assumption about which alleles share a copy: heterozygous at both HFE sites reads C282Y/H63D only if C282Y and H63D sit on different copies. Such a reading ends with what it assumes, for example "Phase unknown: this reading assumes rs1800562 A and rs1799945 G sit on different copies (the copies C282Y and H63D); no phasing ran (no BAM, or phasing failed), so that is not checked." Those sites also go to WhatsHap (`og traits phase-sites`); APOE's do not, because its line already names both pairs. When one phase block holds them all, the phase decides (`phase` read_backed): the pair it confirms reads without the caveat, and a pair with a copy the rule does not describe is `other_haplotype`, not read. Its reading says where the reads put the alleles, and, when only one copy carries any change, "one copy is changed and the other is not". Phased C282Y and H63D on one copy read that way, with the other copy wt.
- **`needs_phase yes`** (TAS2R38): with one heterozygous site or none, the two haplotypes follow from the genotypes. With two or more, WhatsHap phases them from the reads: a read, or the two reads of a pair, that covers two of the sites shows which alleles sit on one copy. When every heterozygous site of the rule lands in one phase block the rule is read (`phase` read_backed); otherwise it is `unphased`, not read. The three TAS2R38 sites lie within 741 bases, so a read pair can span them, but not always.

`status` of a rule line is `called`, `not_covered` (a site has no genotype), `low_gq` (a site's call has a GQ below 20 or a caller filter: not read, no result), `other_allele` (an allele the rule does not describe), `other_haplotype` (a copy that is none of the rule's haplotypes; it names the alleles) or `unphased`. `phase` is `not_used` (needs_phase no, and no phase block held the heterozygous sites), `not_needed`, `read_backed` or `unphased`.

The rules today:

| Rule | Sites | Haplotypes | Papers (PubMed) |
|---|---|---|---|
| APOE | rs429358, rs7412 | ε1, ε2, ε3, ε4 | 8346443, 9343467 |
| TAS2R38 | rs713598 (codon 49), rs1726866 (262), rs10246939 (296) | PAV (taster), AVI (non-taster) | 12595690, 15723792 |
| APOL1 | rs73885319 (S342G), rs60910145 (I384M) | G0, G1 | 20647424 |
| SERPINA1 | rs17580 (S, Glu264Val), rs28929474 (Z, Glu342Lys) | M, S, Z (PiMM to PiZZ) | 14522813 |
| HFE | rs1800562 (C282Y), rs1799945 (H63D) | wt, C282Y, H63D | 8696333, 18199861, 19554541, 11812557 |
| GC | rs7041 (Asp432Glu), rs4588 (Thr436Lys) | Gc1F, Gc1S, Gc2 | 24256378, 27250744 |
| CAD9p21 | rs10757278, rs1333049 | nonrisk, risk | 17478679, 17554300, 17478681 |
| MAPT | rs1052553, rs8070723 | H1, H2 | 15654335, 19912324, 21685912 |

The six rules after TAS2R38 are read without phase. A double heterozygote of each rests on an assumption, and the reading says it (see `needs_phase no` above). SERPINA1 PiSZ, HFE C282Y/H63D and GC Gc1S/Gc2 assume the two changes sit on different copies. APOL1 G0/G1, CAD9p21 "one risk copy" and MAPT H1/H2 assume both sites sit on one copy: the two APOL1 G1 changes were in perfect linkage disequilibrium in Genovese et al. (2010), and the 9p21 and 17q21.31 tags each mark one haplotype. A copy the rule does not describe, such as a 9p21 copy with only one of the two risk alleles, is `other_haplotype`, not read. What each rule leaves out, said in its note:

- APOL1 G2 (rs71785313) is a 6-base deletion. The rule table reads single-base sites only, so the rule itself reads G1, and a G2 copy reads as G0 there. The HTML and text reports read G2 beside the rule (`og summary collect`, the `apol1` module of `rust/crates/og-summary/src/collect/group_c/traits.rs`) from the sample's gVCF, or its VCF when there is no gVCF, and show the G1 plus G2 result under "With G2": G1/G2, G2/G2 and G1/G1 are the high-risk genotype. Two G2 copies read G2/G2 even when the G1 sites were not read. When G2 is unresolved, the reports show the available G1 count and withhold the combined genotype. This includes a variant-only VCF with no record over the deletion span. Full reference-block coverage can establish zero G2 copies. In a study in Ghana and Nigeria, people with one APOL1 risk allele had modestly higher odds of chronic kidney disease than those with zero risk alleles (adjusted odds ratio 1.18). The G2 reading uses the same floor as the trait sites: a call over the deletion span with a GQ below 20, a G2 call whose FILTER is not `PASS` or `.`, or a reference call whose FILTER is not `PASS`, `.` or `RefCall`, leaves G2 not read, so two G2 copies at GQ 5 never read G2/G2. The Nextflow report gets the sample's gVCF too (DeepVariant's, or the samplesheet's `gvcf` column), so both runs read the gVCF when there is one. The `result` column of `traits/${SAMPLE}_genotype_rules.tsv` is the rule's own result and never shows G2, so a script that needs the APOL1 result with G2 reads `summary.json`: in `sections.traits.data.rules`, the line whose `rule` is `APOL1` has the field `g2`, whose `result` and `reading` are the G1 plus G2 answer the reports show. [Gbadegesin et al., PMID 39465900](https://www.nejm.org/doi/full/10.1056/NEJMoa2404211)
- SERPINA1: M is any copy with neither S nor Z; rarer deficiency and null alleles are not read. A serum level confirms a deficiency.
- HFE: the C282Y homozygote is also a secondary finding (`assets/acmg_sf.tsv`, [step 23](23-clinical-filter.md)); the rule gives the reading of every genotype. Feder et al. (1996) found the two changes in patients. How many people with a risk genotype become ill comes from later cohorts, and the note gives their numbers: iron-overload disease in 28% of male and 1% of female C282Y homozygotes followed for 12 years in Melbourne (Allen et al. 2008), rare in C282Y/H63D compound heterozygotes of the same cohort (Gurrin et al. 2009), and frank haemochromatosis in under 1% of homozygotes in a US screening (Beutler et al. 2002).
- GC: the readings name the protein type and give no protein level. Powe et al. (2013) reported levels that differed widely by type, but its monoclonal assay reads the types differently: Denburg et al. (2016, PMID 27250744) found that genotype explained 85% of the variation in the protein level with that assay and at most 9% with mass spectrometry or a polyclonal assay. A protein type, not a vitamin D deficiency.

Two more markers of the planned list are not rules here, because each sits in sequence the genome holds more than once and a gVCF genotype at one position cannot read it. They are read from the BAM by the step that counts the copies, as a fraction of copies rather than a genotype (`MARKERS` in `rust/crates/og-cn/src/markers.rs`, which pins each one's dbSNP b157 record and the GRCh38 sequence around every copy):

- **LPA KIV-2 4925G>A** (Coassin et al. 2017, PMID 28444229), a splice variant that lowers the Lp(a) made from the chromosome that carries it. GRCh38 holds the site in each of its six KIV-2 units and in KIV-1. [Step 46](46-lpa.md) reads it beside the KIV-2 count, and the reports print it under the count.
- **SMN1 g.27134T>G** (rs143838139; Luo et al. 2014, PMID 23788250), a marker of SMN1 duplication alleles that SMN2 holds too. [Step 35](35-paralogs.md) reads it beside the SMN1 copy number, and the reports print it under the SMN1 copies. It refines the chance of a silent 2+0 carrier for a two-copy result, and its line always says that it does not prove 2+0.

Kim et al. (2003) found five TAS2R38 haplotypes worldwide. The rule reads the two common ones. A copy with AAV, AAI, PVI or a rarer one is `other_haplotype`, so the GRCh38 reference itself, which carries AAI (Ala49, Ala262, Ile296), is not read when every site matches it. The readings follow Bufe et al. (2005): PAV/PAV rated PTC and PROP the most bitter, PAV/AVI recognised them as bitter at nearly the same concentrations with a lower and more variable intensity, and AVI/AVI recognised PTC only at far higher concentrations.

### Checks on the rule table

- `bin/og traits check --table assets/traits.tsv --rules assets/genotype_rules.tsv` (also run by every step-42 run and by `rust/crates/og-steps/tests/genome_traits.rs`): every haplotype allele is its site's ref or alt, the combination lines are exactly the pairs the genotypes can give (none missing, none that can never be read), and a site that is also a traits table row has the row's position and bases.
- `scripts/ci/check-rule-alleles.sh` checks every site against dbSNP: the rsID at that GRCh38 position, ref as dbSNP's REF and alt among its ALT alleles. A pair written the wrong way round, or as the minus-strand bases (TAS2R38 lies on the minus strand, where the papers name the codon bases), fails with the reason. The dbSNP records it compares with sit in the script, taken from dbSNP's GRCh38 VCF of the build `CONSUMER_DBSNP_BUILD` pins in `versions.env` (b157); `--online` reads them again over HTTPS and fails when they differ, and the e2e case `genotype-rules-1-phase` runs it. A C/G or A/T site is its own complement, so there a strand mistake keeps valid alleles: the check prints a note for each such site (rs713598 is one), and its haplotype alleles rest on the codon: Pro49 has C at the first base of codon 49 on the coding strand (NM_176817.5 c.145C, where Ala49 has G), so the PAV base on GRCh38 is its complement, G. The other such sites: rs17580 (SERPINA1 S, minus strand: Glu264 GAA, Val264 GTA, so the S base on GRCh38 is the complement of T, A), rs1799945 (HFE H63D, plus strand: His63 CAT, Asp63 GAT, so D is G) and rs1333049 (no gene; the risk allele C is the plus-strand base of the WTCCC 2007 record).

### Adding a rule

Write the rule, site, haplotype and combination lines from the primary papers. Take each site's position and bases from dbSNP's GRCh38 record (plus strand), and turn each haplotype's codon bases into plus-strand bases for a gene on the minus strand. A new site needs its dbSNP record in `scripts/ci/check-rule-alleles.sh`: run it with `--print-table` and add each printed line at the end of the script after `#: `. Then run `cargo test -p og-steps --test genome_traits` in `rust/`.

## APOE

Many people choose not to learn their APOE result. Decide before you open the Traits section; the reports keep the APOE lines last, and the HTML report folds them away.

The APOE line is the APOE rule of `assets/genotype_rules.tsv`, written into the traits table after the two APOE rows; `rust/crates/og-steps/tests/genome_traits.rs` pins its sha256 for eleven genotype pairs, so any change to it shows. It combines rs429358 (Cys112Arg) and rs7412 (Arg158Cys) into the ε2, ε3 and ε4 alleles: Arg112 with Arg158 is ε4, Cys112 with Cys158 is ε2, Cys112 with Arg158 is ε3, and Arg112 with Cys158 is the rare ε1. The odds ratios it quotes for Alzheimer's disease, against ε3/ε3, are those of a meta-analysis of people of European descent from clinic and autopsy studies (Farrer et al., JAMA 1997), adjusted for age: ε2/ε3 0.6, ε3/ε4 3.2, ε2/ε4 2.6, ε4/ε4 14.9. They are odds ratios of those case-control studies, not a lifetime risk. The ε4 effect was seen at every age from 40 to 90 but was smaller after 70, and the risk of a genotype differed between men and women. The ε4 effect was weaker in African American and Hispanic people and stronger in Japanese people. ε4 is a risk factor, not a diagnosis. Without phase a heterozygote at both sites reads as ε2/ε4, which could also be the rare ε1/ε3; a pair with the rare ε1 allele is not read.

[Step 25](25-prs.md) computes a polygenic score for late-onset Alzheimer's disease (PGS000334) whose two largest weights are the same two sites ([Before you look](interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you)). [Step 6](06-clinvar-screen.md) does not list APOE: it screens the ClinVar records classified as pathogenic or likely pathogenic, and on 2026-10-15 ClinVar classified rs429358 (variation 17864) as "conflicting classifications of pathogenicity; other; risk factor".

## Runtime

Seconds: bcftools reads the gVCF at the table's positions through its index (37 rows and 17 rule sites), and WhatsHap, when a rule has two or more heterozygous sites to phase, reads the BAM over them (each rule's sites lie within about 7 kb).

## Notes

- A reading is what the cited studies found on average in the people they studied. It is not a diagnosis, and for most traits it says little about one person.
- Rows marked `ancestry` read differently in other populations; their note says how. Lactase persistence is the clearest case: -13910T explains it in Europeans, and the three African alleles and the Ethiopian -14009G have their own rows. These are the main known persistence alleles, not every one, so a genotype with none of them does not prove lactose intolerance; the -22018 marker travels with -13910T, is not counted as a persistence allele, and is worth reading only when the -13910 row has no genotype.
- Each traits table row is read alone. The genotype rules read several sites together: APOE, the TAS2R38 taster haplotype with read-backed phase, and the six rules of the table above, which use read-backed phase when it covers their heterozygous sites. Two different MC1R red-hair variants on the same or on different copies are still read one by one; their note says so.
- SNVs only; the table has no indel and no chrX, chrY or chrM row.
- Positions with no genotype (no reads, or a no-call) are listed as not read. On the e2e fixture, a small slice of the HG002 genome, only the table positions inside its slices are read, and the e2e case checks their genotypes against the GIAB truth.
- The licence: the readings, notes and table are this project's own text, GPL-3.0-or-later like the rest of the repository.
