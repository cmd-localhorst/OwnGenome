# Step 39: Couple Carrier Screen

## What This Does

Step 39 compares the findings of two partners named in a pedigree.

- **Findings in both partners.** The screen models inheritance when each partner has a supported allele for the same listed recessive condition. If both partners have one confirmed copy, a child has a 1 in 4 chance of inheriting both changes. The probability describes transmission. Symptoms depend on the allele combination and penetrance.
- **X-linked findings.** The explanation describes transmission when the finding supports the listed condition. For PCDH19-related epilepsy, heterozygous females and mosaic males can be affected. Nonmosaic hemizygous males are usually spared and can pass the change to daughters. For FMR1, the report shows each CGG repeat estimate and its interval. The chance of a maternal premutation expanding to a full mutation depends on repeat length and AGG interruptions.
- **Condition-specific review.** The screen keeps unmatched, ambiguous, or low-confidence findings visible and withholds the numeric estimate. A gene's presence on the ACMG secondary findings list does not establish dominant inheritance for a particular allele.

Each finding comes with its ClinVar review stars, the condition ClinVar names for the allele, and a one-line explanation. A residual-risk list names what the screen does not see. Opt-in: it runs only when the pedigree marks two samples as partners.

This is a screen, not a diagnosis, and not medical advice. A result that matters for a pregnancy needs a clinical carrier test and a genetic counsellor, who can also say what a negative screen leaves out for your ancestry.

## Why

Before this step a couple had to compare two ClinVar tables by hand ([Multi-Sample Comparison](multi-sample.md#carrier-screening-for-partners)). That missed the pairs where one partner carries a small variant and the other a deletion, an SMN1 copy loss or a repeat expansion in the same gene, and it said nothing about X-linked genes.

## Tool

`og couple screen` (OwnGenome's `og` binary, `rust/crates/og-couple`). It reads, for each partner:

| Finding | From | Counted when |
|---|---|---|
| ClinVar pathogenic or likely pathogenic hit | step 06, `clinvar/<sample>_clinvar_hits.vcf` (required) | the genotype carries the alternate allele and ClinVar's `GENEINFO` names a gene of the carrier list. A call below step 06's floor (GQ 30 and DP 10, or the file's `##PGP_CALL_FLOOR` line) still counts, marked "low-confidence call (GQ .., DP ..): check the reads", and its row says to confirm it first |
| Deletion | step 19 (Delly), `delly/<sample>_sv.vcf.gz` | `SVTYPE=DEL`, `FILTER` PASS and a per-sample `FT` that is not a failed filter, the genotype carries it, it is 50 bp or longer, it overlaps an exon of a named gene in a basic protein-coding transcript (GENCODE BED column four). The deletion is a candidate pending classification, when it is longer than 1,000 bp read depth shows the loss, and it does not match a common deletion (see below) |
| SMN1 copy number | step 35 (Parascopy), `paralogs/<sample>_smn_copy_number.tsv` | SMN1 exon 7 at 1 copy (a carrier) or 0, with filter PASS and quality 20 or more, by step 35's rule |
| CYP21A2 deletion or conversion | step 35 (depth and six PSV sites), `paralogs/<sample>_cyp21a2_psv.tsv` | the table's `finding` is `deletion` or `conversion` (on both copies when a site has no CYP21A2 copy left). Short reads need confirmation. An isolated Q318X signal with extra RCCX modules needs copy assignment. A ClinVar call at the Q318X PSV also needs copy assignment. Both are shown in the screen's assessment limits. A table whose `status` is `not assessed` gives no finding, and the list of what was not assessed prints its `message` (why, such as a BAM without multi-mapping reads), or its `reason` for a table without that row. Step 39 and the Nextflow couple screen (`COUPLE_CARRIER`) both pass it |
| FMR1 and FXN repeats | step 09 (ExpansionHunter), `expansion_hunter/<sample>_eh.vcf` | an FMR1 repeat estimate or interval upper bound of at least 55 CGG. The premutation range is 55–200 CGG and the full mutation range is above 200. FXN findings start at 66 GAA |

Short-read Delly can mark PASS a long deletion, even one of many megabases, that read depth contradicts, and such a call removes an exon of hundreds of listed genes at once. So a deletion longer than 1,000 bp counts only when Delly's own read-depth copy number (`FORMAT/RDCN`, the depth inside the deletion against its flanks) is below a normal region's copies: 1 on a male's chrX or chrY outside the pseudoautosomal regions, 2 everywhere else. When the pedigree gives no sex, every region is judged against 2. Delly infers the sex itself and scales RDCN to it, so a long artefact on an unsexed male's chrX or chrY reads 1 and still counts: give the sex in the pedigree and in the samplesheet. A heterozygous loss reads 1, a homozygous or hemizygous loss 0. A long deletion with RDCN at the normal count or more, or with no estimate (`.` or a negative value, no reads in the flanks), is set aside, and the table of what was assessed gives the count. 1,000 bp is Delly's own line between small and large SVs in its read counts (`indelsize` in Delly's source); a deletion that size or smaller rests on its split reads and read pairs alone. A deletion VCF without the RDCN field (not written by Delly 2.x) is read as before, without the depth check.

Two more rules keep common and small events out of the deletion findings:

- **Length.** A structural variant is 50 bp or longer. Delly also calls shorter deletions. Those are left to the small-variant caller and count here only through ClinVar, so a Delly deletion under 50 bp is set aside, and one the small-variant caller misses is missed.
- **Common deletions.** Some deletions are common in the population, and both partners can carry one at the same place, often on both copies (the H1/H2 haplotypes of 17q21.31, with their copy-number differences, are an example). A shared row from such an allele would report a risk for children that is not there. So a deletion is set aside when it matches a deletion of 1% or more frequency in AnnotSV's benign loss set: `annotsv_annotations/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed`, into which `setup.sh --annotsv-data` merges gnomAD-SV's common deletions ([step 05](05-annotsv.md#gnomad-sv-frequencies-and-mane-select-transcripts)). 1% is AnnotSV's own `-benignAF` default. A match is a 50% reciprocal overlap: each of the two covers at least half of the other, so breakpoints that differ by some hundred bases still match, while a short deletion inside a long common one, or a long one around a short common one, does not. A record without a frequency is not taken as common. The cost: a rare pathogenic deletion at the same place as a common one is set aside too.

The table of what was assessed counts, for each partner, the deletions over a listed exon set aside by each rule, and says whether the common-deletion filter ran. Without the benign set (no AnnotSV annotations installed) the length and depth rules still apply, common deletions are not filtered, and the report says so for each partner whose Delly calls were read.

Only the ClinVar screen is required. The pedigree ID must appear in the ClinVar and Delly VCF headers. ExpansionHunter uses the BAM filename stem as its sample name. Step 39 accepts a single-sample ExpansionHunter VCF associated with the pedigree ID by the input filename or the explicit `--eh` mapping. Step 39 stops with an unassessed-input error on a missing header, malformed record, or mismatch with the step 06 record count. For a sample-name mismatch, check that the VCF belongs to that person before changing its header with `bcftools reheader`. A complete, correctly named header with no records is a valid step 06 result. Older VCFs lack the producer's record count, so a cut at a complete record boundary cannot be detected from the VCF alone.

Step 39 reports the limits of deletion assessment when the exon BED has missing gene names. Upgrade the standard GENCODE BED from the checkout before rerunning step 39.

```bash
GENOME_DIR=/path/to/data bin/og setup install --part data-file gencode_exons
```

`og couple screen` also takes step 35's interval table (`--cn-intervals ID=paralogs/<sample>_cn_intervals.tsv`, [the interval rows](cn-loci.md#the-interval-rows)). The report then lists, for each partner, del(GJB6-D13S1830), CFTRdele2,3, the HBB exon 3 deletion, the HBB 619 bp deletion and the Sicilian (delta-beta)0 deletion as present, absent or not assessable from read depth, and a male partner's AZFa, AZFb and AZFc deletions (Y chromosome microdeletions, a cause of male infertility) the same way, where present means the deletion is there; a female partner's AZF line says not applicable. The three beta-globin rows overlap (the Sicilian deletion covers both HBB rows, and the 619 bp and exon 3 rows share 487 bp), so one deletion can read as present on two or three of them; the report says so, and only a clinical test names the allele. With `--cnvpytor ID=cnvpytor/<sample>_cnvs.vcf.gz` (step 18), a CNVpytor call that disagrees with the depth call (a deletion over half the allele's span or more where depth sees none, or none where depth sees one) is printed beside it. A missing call is not printed for an allele shorter than 2 kb (the two HBB rows): step 18 counts in 1 kb bins and cannot see a deletion that short. These lines are a list, not carrier findings: they do not enter the gene table. When both partners carry something in one gene once these alleles count (CFTRdele2,3 present in both, or an HBB deletion in one and an HBB finding in the other; del(GJB6-D13S1830) counts with GJB2 and GJB6), the shared-risk heading says read depth adds a possible shared risk and names the gene and what each partner carries, so the heading never reads as nothing shared. A gene the carrier list (`--genes`) leaves out gives no such line. The couple table and each partner's copy stay as they were, so the sample reports count the gene table only and say the read-depth alleles are in the couple report. Step 39 passes both when a partner's folder holds them (`paralogs/<sample>_cn_intervals.tsv` of step 35, `cnvpytor/<sample>_cnvs.vcf.gz` of step 18), and the Nextflow couple screen passes them when `--tools` has `parascopy` and `cnvpytor`.

### The carrier list

`assets/carrier_genes.tsv` holds 3,292 genes, each with its GRCh38 span, its inheritance and a condition name:

- the 113 genes of the ACMG tier 3 carrier screening recommendation (Gregg et al., Genet Med 2021;23(10):1793-1806): 97 autosomal recessive genes and 16 X-linked ones, with the condition names of its tables;
- marked as ACOG too, the genes of the conditions in ACOG Committee Opinions 690 and 691 (2017): cystic fibrosis, spinal muscular atrophy, the hemoglobinopathies, fragile X and the Ashkenazi Jewish panel. All 20 are also in the ACMG list;
- every other gene of an Orphanet disorder with autosomal recessive or X-linked inheritance and a disease-causing germline association Orphanet assessed (Orphadata of 2026-06-23, CC BY 4.0). These rows cover the recessive genes of a ClinVar hit outside the ACMG list. A gene on chrX outside the pseudoautosomal regions is X-linked, every other gene autosomal recessive.

An X-linked gene is `XLD` (X-linked dominant) only when its main disorder is dominant: every X-linked disorder Orphanet gives the gene is dominant (PCDH19, for example), or the gene has dominant and recessive disorders and the main one is dominant, which the list names: CDKL5, IKBKG, MECP2 and OFD1. That makes 28 `XLD` genes in all, these four among them. Every other X-linked gene is `XL`. The hand-written ACMG rows keep `XL`.

The `dominant` column marks a dominant condition of the gene besides the one it is listed for. `AD` or `SD`: the ACMG secondary findings list gives the gene as autosomal dominant or semidominant (43 genes, written by hand and checked against `assets/acmg_sf.tsv` by a test). `XLD` on an `XL` gene: one of its Orphanet disorders is X-linked dominant, so females who carry a change can show signs (28 genes, GLA, PLP1, FMR1 and GJB1 among them). `.` for none.

The `severity` column identifies hypomorph and pseudodeficiency alleles. A hypomorph enters the gene table for condition-specific review when the other partner has a non-hypomorphic finding in the same gene. When both partners have only hypomorphs, the report retains the assessment notes. The probability depends on confirming the condition, haplotype, and effect of both alleles.

A ClinVar hit in a gene outside the list (a gene with only a dominant condition, for example) is not part of this screen; each partner's own ClinVar section lists it. An emptied or damaged list stops the step instead of reporting no shared gene.

## Docker Image

- `OG_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags.

## Command

The partners each have a pedigree row ([`assets/pedigree.example.tsv`](https://github.com/GeiserX/OwnGenome/blob/main/assets/pedigree.example.tsv), the format of [step 38](multi-sample.md#the-pedigree)). One partner can name the other in the `partner` column, or both can name each other as shown below. Each sample can appear in only one distinct pair. An ambiguous pedigree stops the screen before it changes previous couple reports.

```text
sample	sex	father	mother	partner
partner_a	female	.	.	partner_b
partner_b	male	.	.	partner_a
```

Run step 06 for both (and steps 09, 19 and 35 for what they add), then:

```bash
GENOME_DIR=/path/to/data ./scripts/39-couple.sh my_family pedigree.tsv
```

Step 38 does not have to run first. The results go to `$GENOME_DIR/my_family/`, the family's folder; without the second argument the step reads `$GENOME_DIR/my_family/pedigree.tsv`, and the second argument may be a families file (a leading `family` column, [`assets/families.example.tsv`](https://github.com/GeiserX/OwnGenome/blob/main/assets/families.example.tsv)), of which the step reads family `my_family`'s rows only. `CARRIER_GENES` gives another carrier list, `CARRIER_EXONS` another exon BED (default the GENCODE exons `setup.sh` installs, `reference/gencode.v<release>.basic.exons.bed`; without one, deletions are not used and the report says so), `CARRIER_BENIGN_SV` another benign loss BED (default AnnotSV's, above, under `$GENOME_DIR/annotsv_annotations/`; without one, common deletions are not filtered and the report says so). `run-all.sh` runs this step when given `FAMILIES=<families file>` and the sample is in a family with a partner: once both partners have step 06's ClinVar hits, else it records why it waited or skipped ([Running it](multi-sample.md#running-it)).

In the Nextflow pipeline the screen runs inside the family workflow, as the process `COUPLE_CARRIER`, when `--pedigree` marks two samples of the samplesheet as partners and `clinvar` is in `--tools` (without it the run warns and leaves the screen out). It reads `CLINVAR_SCREEN`, and `DELLY`, `EXPANSION_HUNTER` and `PARASCOPY` when they run. Deletions need `--gencode_exons <reference/gencode.v<release>.basic.exons.bed>`. The common-deletion filter reads the benign loss set under `--annotsv_annotations` when that directory holds it, whether or not `annotsv` is in `--tools`.

## Output

| File | Contents |
|---|---|
| `<family>/couple_<a>_<b>.tsv` (Nextflow: `<outdir>/family/`, or `<outdir>/<name>/` with `--family_name`) | one row per gene where either partner has a finding: `gene`, `inheritance` (`AR`, `XL`, `XLD`, `X-repeat`, or `.` for unresolved inheritance), `lists` (ACMG, ACOG, Orphanet), `condition`, `result` (`shared`, `x_linked` or `one_partner`), `offspring_risk`, `partner_a`, `findings_a`, `partner_b`, `findings_b`, `explanation`, and `genotype_model`. The live chart requires the explicit two-heterozygote model. A and B are sorted by name |
| `<family>/couple_<a>_<b>.md` | the same in words, a table of what was assessed for each partner, and the residual-risk list |
| `<sample>/couple/<sample>_couple_carrier.tsv` | the same table, for each partner's own reports: the HTML report (step 24) and the text report get a Couple Carrier Screen section with the shared and X-linked genes |

A finding reads, for example, `chr22:42070000 A>G het, Pathogenic, 2 stars, ClinVar 12345, Schindler disease` (the last part is ClinVar's condition for the allele, `CLNDN`, without its "not provided") or `deletion chr12:47855001-47858000 (3.0 kb) het, 3 exons of the gene (Delly)`.

A heterozygous call is on one copy, a homozygous one on two. On a male's chrX or chrY outside the pseudoautosomal regions a call is hemizygous. The regions are `assets/par_grch38.bed`, which both callers pass; without `--par-bed`, `og couple screen` uses the same GRCh38 regions, so a male's call in PAR1 (CSF2RA, SHOX) is never read as hemizygous. A haploid call on an autosome or in a pseudoautosomal region (genotype `1`, from a hand-made VCF) reads "one copy, a haploid call (1)" and counts as one copy, never as homozygous or hemizygous.

The file names join the two sample ids with `_`, so ids that contain `_` can give two couples the same name (A with B_C, A_B with C). The screen then stops before it writes anything and asks to rename a sample.

## What the screen does not see

The report ends with this list, plus the inputs that were missing for each partner:

- changes ClinVar does not list as pathogenic or likely pathogenic: a new loss-of-function change, or a variant of uncertain significance;
- genes outside the carrier list;
- SMN1 silent carriers: two copies on one chromosome and none on the other read as two copies;
- changes in genes with a near-identical copy (HBA1 and HBA2, CYP21A2, GBA1, SMN1), which short reads place poorly, and gene conversions; a deletion there counts only when Delly calls it;
- repeat expansions other than FMR1 and FXN, and the exact size of a long FMR1 or FXN allele;
- deletions Delly does not call, long deletions read depth does not confirm, duplications, inversions and insertions;
- Delly deletions shorter than 50 bp, which count only when ClinVar lists them;
- with AnnotSV's benign set, a rare pathogenic deletion that matches a common one;
- low-level mosaicism, and whether two changes of one person in one gene sit on the same copy.

A result without shared findings leaves residual risk for the screened conditions.

## Runtime

Not measured on whole genomes. The step reads only the partners' result files, never a BAM or the reference.

## Rebuilding the carrier list

The ACMG and ACOG rows, the `severity` column and the `AD` and `SD` marks of the `dominant` column are written by hand and kept; the Orphanet rows, every span, the `XLD` inheritance and the `XLD` marks are made again from the sources:

```bash
bin/og couple genes --table assets/carrier_genes.tsv \
  --orphanet-genes en_product6.xml --orphanet-inheritance en_product9_ages.xml \
  --gtf gencode.v50.basic.annotation.gtf.gz --par-bed assets/par_grch38.bed --out new_carrier_genes.tsv
```

with `en_product6.xml` and `en_product9_ages.xml` from https://www.orphadata.com/data/xml/ and the GENCODE GTF of the release in `GENCODE_RELEASE` in `versions.env`. It stops when a hand-written gene has no GENCODE gene line (give the current HGNC symbol), and when an Orphadata file has no root element or ends before its root closes (a cut-off download). The header of the new file names the releases.

## Testing

`cargo test -p og-couple` checks the rules on synthetic step outputs at real coordinates, including a red control with the list emptied; `tests/inheritance_and_confidence.rs` there checks the dominant genes (one copy, both copies, two changes), the `XLD` genes, the daughters' risk when both partners carry an X-linked change, the built-in PARs, the haploid call, the low-confidence mark, ClinVar's condition and two couples with one file name; and the parity cases `couple-screen` and `couple-genes` (`tests/parity/cases.tsv`) compare `og couple screen` and `og couple genes` with the Python they replaced. The e2e case `tests/e2e/couple-carrier-1.sh` runs steps 06 and 39 on HG002 and a synthetic partner, with planted ClinVar records and a planted deletion, and compares the Nextflow pipeline's couple table and report with step 39's. `tests/e2e/couple-common-sv-1.sh` runs step 39 with a small benign loss set: a 30 bp deletion and a common one are set aside, a rare one counts, and without the set the common one counts and the report says the filter was off; a stub run of the pipeline stages the set into `COUPLE_CARRIER` when `--annotsv_annotations` holds it, and none when it does not.
