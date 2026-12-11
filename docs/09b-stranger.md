# Step 9b: STR Clinical Annotation (Stranger)

## What This Does

Annotates the ExpansionHunter VCF (step 9) with clinical pathogenicity status for each repeat locus. Raw repeat counts become labelled calls: **normal**, **pre_mutation**, or **full_mutation**, with disease name, OMIM number, inheritance mode, and the specific repeat-size thresholds used for classification.

These are research screening results. A clinical laboratory can confirm the repeat, its sequence or its methylation where those details affect the interpretation. See the [ACMG guidance on repeat expansion screening](https://pmc.ncbi.nlm.nih.gov/articles/PMC13271160/).

## Why

ExpansionHunter reports the number of repeats at each locus but applies no pathogenicity judgement. Stranger adds that judgement using the ClinGen/OMIM short tandem repeat database, so you can immediately see whether a repeat count falls in the normal, pre-mutation, or full-mutation range without manually cross-referencing disease thresholds.

## Tool

- **Stranger** v0.10.2 (Clinical Genomics Stockholm): annotates STR VCFs with pathogenicity labels from a repeat catalog

## Docker Image

- `STRANGER_IMAGE`
- `PYPGX_IMAGE` for the RFC1 motif count, `og str motif` (the image the Python count it replaced needed for pysam; `og` reads the BAM itself)

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

- Binary: `stranger` (on PATH)
- Bundled repeat catalog: Stranger's GRCh38 catalog (`variant_catalog_grch38.json`, installed inside the container). Stranger's own default is its GRCh37 catalog; the script and the Nextflow module pass the GRCh38 one explicitly, because ExpansionHunter (step 9) calls the GRCh38 loci

## Which Catalog Grades

By default, the catalog step 9 ran on (`expansion_hunter/<sample>_eh_catalog.json`) when it carries Stranger's thresholds: that is the STRchive catalog `setup.sh` builds ([step 9](09-str-expansions.md#which-catalog-runs)). Its thresholds are STRchive's, so steps 9 and 9b read one list of loci, and every graded record carries `SourceDisplay=STRchive-<version>`. The log names it. Without it (step 9 ran on the bundled 31 loci, or on a catalog without thresholds) Stranger's bundled GRCh38 catalog grades, as before. `STRANGER_REPEATS=file` picks another catalog (TSV or JSON), `STRANGER_REPEATS=bundled` the bundled GRCh38 one. The Nextflow `STRANGER` module takes `--expansion_catalog` and makes the same choice.

The thresholds differ from the bundled catalog's at some loci. HTT, for example: STRchive's benign maximum is 26 and its pathogenic minimum 36, so 27 to 35 CAG is `pre_mutation`, where the bundled catalog calls up to 34 normal. From 36 Stranger says `full_mutation`, but 36 to 39 is the reduced-penetrance range: step 24 and Nextflow both mark a sized count in this range in `summary.json` ([how to read it](results/structural-and-repeats.md#how-to-read-expansionhunter-output)). Twelve STRchive loci are ungraded ([catalog exceptions](09-str-expansions.md#which-catalog-runs)).

## Command

```bash
./scripts/09b-stranger.sh your_name
```

Step 09 must run first:

```bash
./scripts/09-expansion-hunter.sh your_name male   # or female
./scripts/09b-stranger.sh your_name
```

`STRANGER_REPEATS` picks the catalog (above). `ALIGN_DIR` (default `aligned`) names the BAM folder for the RFC1 motif count. The output is written to a temporary name and renamed when Stranger succeeds, so a failed run leaves no empty or partial VCF that a rerun would take as done.

## Output

| File | Description |
|---|---|
| `expansion_hunter/<sample>_eh_stranger.vcf` | Annotated VCF with `STR_STATUS` and disease metadata in INFO fields |
| `expansion_hunter/<sample>_rfc1_motif.tsv` | Only when Stranger flags RFC1: the repeat motif of the reads at the locus and a verdict (see the RFC1 note below) |
| `expansion_hunter/<sample>_str_motifs.tsv` | One row per flagged motif locus when the selected catalog supplies `PathogenicMotifs`. The columns match the RFC1 motif table. |

Key INFO fields added by Stranger:

| Field | Values | Meaning |
|---|---|---|
| `STR_STATUS` | `normal`, `pre_mutation`, `full_mutation` | Most severe size-band label for the VCF record |
| `Disease` | e.g. `HD` | Disease associated with this locus |
| `InheritanceMode` | `AD`, `AR`, `XD`, `XR` | Inheritance mode |
| `STR_NORMAL_MAX` | integer | Upper bound of normal repeat range |
| `STR_PATHOLOGIC_MIN` | integer | Lower cutoff used by the selected catalog |
| `HGNCId`, `Source`, `SourceId`, `SourceDisplay` | | Gene and the source of the locus definition (`STRchive`, its locus id and release with the STRchive catalog) |

## Runtime

About a second, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)). Stranger is a pure-Python VCF annotator — it reads the VCF once and writes to stdout. The RFC1 motif count, when RFC1 is flagged, reads only the reads at that one locus; it has not been timed on a whole genome.

## Notes

- Requires step 09 (ExpansionHunter) to have run first. The script exits cleanly with an informational message if the EH VCF is absent.
- The STRchive catalog assigns raw size bands to 70 of its 82 loci. Stranger's bundled GRCh38 catalog has thresholds for 29 of ExpansionHunter's 31 bundled loci (none for NIPA1 and NOTCH2NL).
- `STR_STATUS` records Stranger’s most severe size band for the VCF record. Look at the separate allele repeat counts in `REPCN`.
- Stranger can emit `normal` for an uncalled record with `ALT=.`. The report lists a no-call when the genotype or repeat counts are missing. The raw VCF still carries Stranger’s original annotation. When reading it directly, check `GT` and `REPCN` alongside `STR_STATUS` and treat missing or partial calls as unassessed. [ExpansionHunter VCF writer](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/io/VcfWriter.cpp#L141-L169), [Stranger annotation code](https://github.com/Clinical-Genomics/stranger/blob/v0.10.2/stranger/utils.py#L141-L153).
- The reports show the raw Stranger label and apply the locus-specific size rules across both catalogs. They withhold grades for STRchive associations that are refuted, disputed, or classified as risk signals. FMR1 counts of 45–54, 55–200 and over 200 fall in the intermediate, premutation and full-mutation size ranges. A laboratory can assess methylation and mosaicism. ATXN1 counts of 39–44 require the CAT interruption pattern. PHOX2B counts of 24–25 and PABPN1 counts of 11 warrant follow-up with the clinical context. A supported lower bound can put an expansion in a higher size range even when short reads do not give an exact count. A bound within the FMR1 full-mutation size range warrants clinical confirmation. [FMR1 ACMG technical standard](https://doi.org/10.1038/s41436-021-01115-y), [ATXN1 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1184/), [CCHS guidelines](https://doi.org/10.1186/s13023-020-01460-2), [PABPN1 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1126/).
- Re-run catalog setup and steps 09 and 9b to replace a raw annotation from an earlier installation. Follow the printed re-run instructions when the step sees a completed VCF.
- Short reads have limited ability to size large expansions. The size limit depends on the locus and assay. Clinical testing can confirm significant expansions, with a method suited to the locus.
- **LRP12 CGG expansions.** A supported estimate of at least 50 repeats reaches a range reported in people with LRP12-related neuromuscular disease, even if Stranger labels it `pre_mutation`. The reports require a passing call and a well-supported interval or in-repeat lower bound. Estimates of 46–49 repeats and estimates that cannot resolve the clinical range remain uncertain. Confirm suspected expansions in a clinical laboratory. Size alone cannot establish which condition a person has or whether symptoms will develop. Refresh older summaries from the original repeat calls to apply this interpretation. [Hobara et al., inherited neuropathy](https://pubmed.ncbi.nlm.nih.gov/39013564/), [Naruse et al., motor neuron disease](https://pubmed.ncbi.nlm.nih.gov/42788121/).
- **PRNP octapeptides.** The reference tract contains four octapeptides, and ExpansionHunter counts the adjacent nonapeptide separately. One to four additional octapeptides have uncertain clinical significance. A supported lower bound of nine units in the four-unit tract corresponds to at least five additional octapeptides and warrants targeted clinical PRNP testing. The repeat estimate alone cannot establish prion disease. [Genetic Prion Disease GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1229/), [Goldman and Vallabh, Table S1](https://www.vallabhminikel.org/publications/goldman-vallabh-2022-genetic-counseling-for-prion-disease.pdf#page=12).
- **TAF1 and X-linked dystonia-parkinsonism.** Step 9 sizes a reference repeat outside the disease-associated SVA insertion. The generated catalog omits thresholds for that repeat. Step 50 can screen for an SVA near the insertion site. A nearby call needs targeted clinical confirmation of insertion identity. XDP remains unassessed if the insertion site was not screened. [Bragg et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/), [STRchive coordinate discussion](https://github.com/dashnowlab/STRchive/issues/281).
- **ZFHX3 GGC expansions.** Short-read estimates of 42 or more repeats have been reported in people with SCA4. The reports distinguish that evidence from Stranger’s intermediate size band. When the estimated interval crosses this range, the reports flag the uncertainty. Clinical testing can confirm the repeat length and check for interruptions. The estimate alone cannot predict whether symptoms will develop. [Wallenius et al.](https://pubmed.ncbi.nlm.nih.gov/38035881/), [SCA4 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK610215/).
- **RFC1 (CANVAS): the flag is resolved by the motif of the reads.** CANVAS requires the **AAGGG** motif (or ACAGG), **biallelic**, at **~400–2000+** repeats. The two catalogs size RFC1 differently. The bundled one sizes only the degenerate `AARRG` unit, and Stranger's bundled thresholds flag any allele above the reference's 11 units as `full_mutation`, so a modest expansion of the common benign AAAAG motif is flagged `full_mutation`. The STRchive catalog sizes two repeats, AAAAG then AAGGG, and Stranger grades only the AAGGG one: 12 to 399 units is `pre_mutation`, 400 or more `full_mutation`, and an expansion of AAAAG alone is not flagged. When Stranger flags RFC1, the script runs `og str motif` (in `PYPGX_IMAGE`) on the sample's BAM (`aligned/<sample>_sorted.bam`). It takes the bases of each read over the repeat and 50 bases either side with the soft-clipped bases next to them, and the whole sequence of unmapped reads placed at their mate's position within 1,000 bases of the repeat and of mates mapped elsewhere, finds the longest tandem run of one pentamer in each read (any rotation, either strand) and counts the read when the run is longer than the reference allele's 11 units, so reads of an unexpanded allele do not outvote those of an expanded one, and writes `<sample>_rfc1_motif.tsv` with the share of each motif and a verdict:

  | Verdict | When | The report says |
  |---|---|---|
  | `pathogenic_motif` | 3 or more reads, and at least 20% of them, carry AAGGG or ACAGG | confirm with repeat-primed PCR |
  | `benign_motif` | all counted reads carry known benign motifs, and AAAAG or AAAGG carries at least half | the flag is not supported by these reads |
  | `uncertain_motif` | otherwise, with 3 or more reads in total, including a benign majority with any pathogenic or unknown motif reads | a pathogenic expansion remains possible, or the dominant motif is not known benign: confirm if symptoms fit |
  | `not_resolved` | fewer than 3 reads carry a run | the motif is not resolved |
  | `not_checked` | no BAM | confirm the flag with repeat-primed PCR |

  A rerun of the script keeps an existing table unless it is `not_checked`, so a BAM added later gets counted.

  A benign majority cannot rule out a pathogenic expansion while pathogenic or unknown motif reads remain. For example, 17 AAAAG reads and 3 AAGGG reads give `uncertain_motif`. The note names AAGGG and its 15% share. One or two pathogenic reads among at least three total reads also keep the result uncertain. The 3-read and 20% floors still apply to `pathogenic_motif`. Neither verdict resolves the two alleles or establishes CANVAS. Even at 25% pathogenic reads, confirm the possible expansion with repeat-primed PCR. Benign and pathogenic motifs can come from one interrupted allele, so their shares do not establish a carrier state. An existing completed table is kept on rerun: remove it to recount with this rule.

  In the Nextflow pipeline, `STRANGER_RFC1` runs the same count after `STRANGER`, in the same image, on the BAM of the samplesheet row (or the one the pipeline aligned), and writes `<sample>/expansion_hunter/<sample>_rfc1_motif.tsv` only when Stranger flags RFC1. `HTML_REPORT` gets the table, so the Nextflow report shows the same verdict as step 24's.

  The count reads the motif; it does not size a long expansion, and a heterozygous AAGGG allele is a carrier state, not CANVAS. CI checks it on made-up reads ([minority regressions](https://github.com/GeiserX/OwnGenome/blob/main/rust/crates/og-bam/tests/i411_rfc1_motif_minority.rs), the meaning checks of `rust/crates/og-bam/tests/motif_meaning.rs`, the parity cases of `rust/crates/og-bam/tests/parity.rs`, `tests/e2e/expansions-and-rfc1-1-motif.sh`); how it does on real carriers, whose reads the aligner may clip or misplace differently, has not been measured. Confirm any `pathogenic_motif` or `uncertain_motif` with motif-aware, flanking-PCR or repeat-primed-PCR testing, and only if cerebellar-ataxia/neuropathy/vestibular symptoms are present.

  With the STRchive catalog, the count takes RFC1's motifs and its two repeats (AAAAG and AAGGG, chr4:39348424-39348483) from the catalog: benign AAAAG and AAAGG, pathogenic AAGGG, ACAGG and CAGGG. STRchive lists AAAGG as pathogenic, and its own notes say why: expansions of 600 or more AAAGG units are seen in CANVAS, while 100 to 380 units are seen in unaffected people ([PMID 37450567](https://pubmed.ncbi.nlm.nih.gov/37450567/)). Short reads cannot size an allele that long, so the count keeps AAAGG benign, as [Cortese et al. 2019](https://pubmed.ncbi.nlm.nih.gov/30926972/) classed it. On the CI's made-up reads the verdicts are the same as with the built-in motifs.
- **The other loci where the motif decides.** At the FAME loci (familial adult myoclonic epilepsy: SAMD12, STARD7, MARCHF6, YEATS2, TNRC6A, RAPGEF2, RAI1), SCA31 (BEAN1) and SCA37 (DAB1), interpretation depends on the presence of a disease-associated motif. Step 9b counts motifs at flagged loci only when the selected catalog supplies `PathogenicMotifs`. It runs `og str motif --flagged` and writes one row per flagged motif locus to `<sample>_str_motifs.tsv`. GOLGA8A retains its catalog motif definitions for research. Its reported association is a risk signal and the catalog gives it no clinical threshold, so this step does not trigger a motif count there. [FAME sequencing study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12607150/), [GOLGA8A association study](https://doi.org/10.1038/s41588-026-02537-7). A recessive locus's note asks for a pathogenic expansion on both copies. At a dominant locus, one pathogenic allele can be sufficient. A pathogenic minority below the 3-read or 20% floor gives `uncertain_motif`, with its counts in the note, even when the reference motif dominates. A rerun redoes a `not_checked` table, as for RFC1. `STRANGER_RFC1` in Nextflow writes the same file. Both reports show the verdict of each flagged locus in this table, under Repeat Expansions. CI checks it on made-up SAMD12 reads (`tests/e2e/str-catalog-1-strchive.sh`) and on a made-up catalog locus (the parity cases of `rust/crates/og-bam/tests/parity.rs`); how it does on real carriers has not been measured.
