# Step 9: Short Tandem Repeat (STR) Expansion Screening

## What This Does
Screens for pathogenic repeat expansions — a class of mutations invisible to both DeepVariant and Manta. In these diseases, a short DNA sequence (3-6 bases) gets repeated too many times.

## Why
STR expansions cause ~40 known neurological/neuromuscular diseases including Huntington's, Fragile X, Friedreich's ataxia, ALS/FTD, myotonic dystrophy, and multiple spinocerebellar ataxias.

## Tool
- **ExpansionHunter** v5.0.0 (Illumina): multithreaded, with a bundled GRCh38 variant catalog of 31 pathogenic loci
- **The catalog: STRchive's 82 disease loci.** STRchive ([Hiatt et al. 2025](https://pubmed.ncbi.nlm.nih.gov/40140942/)) publishes every known disease repeat as an ExpansionHunter catalog, with the benign, intermediate and pathogenic sizes and the motifs of each locus in a second file. `setup.sh` downloads both files of `STRCHIVE_VERSION` (`versions.env`, checked against their sha256) and joins them with `og str catalog` (the `og` binary, `docs/rust.md`) into `reference/strchive-<version>/catalog.json`. A full setup installs it; `./scripts/setup.sh --strchive-data <genome_dir>` installs only it (about 0.5 MB). Without that file the step runs on the 31 bundled loci and says so in its log.

## Docker Image
- `EXPANSIONHUNTER_IMAGE`
- `OG_IMAGE` (setup only) runs the converter, `og str catalog`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

- Binary: `ExpansionHunter` (on PATH)
- Bundled GRCh38 catalog: `/usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json` (31 pathogenic loci)

## Which Catalog Runs

| `EH_CATALOG` | Catalog |
|---|---|
| unset | `reference/strchive-<version>/catalog.json` when `setup.sh` built it, else the 31 bundled loci |
| `bundled` | the 31 bundled loci |
| a file under `GENOME_DIR` | that file |

The step copies the catalog that ran to `expansion_hunter/<sample>_eh_catalog.json`; with the bundled catalog it writes none and removes an older copy. Step 9b grades with that copy when it carries Stranger's thresholds, as STRchive's does, so both steps read the same loci and thresholds; otherwise step 9b uses Stranger's bundled GRCh38 catalog ([step 9b](09b-stranger.md)). `run-all.sh` passes the same file to the pipeline as `--expansion_catalog`, and the pipeline's `EXPANSION_HUNTER` publishes it under the same name. With the bundled catalog, `run-all.sh` first copies it out of the ExpansionHunter image to `reference/expansionhunter_variant_catalog-<image tag>.json`, once per tag, so a new image brings its own catalog and never reuses the copy an older image left.

What the converter writes for each locus:

- **The name** is the gene in capitals (`HTT`, `FMR1`, `C9ORF72`, `RFC1`), the names the bundled catalog uses. Where one gene has two loci the name is STRchive's id (`EIEE1_ARX`, `PRTS_ARX`, `HFG_HOXA13-I` to `-III`). At a locus of several repeats (HTT's CAG and CCG, RFC1's AAAAG and AAGGG) the pathogenic repeat carries the locus name and the others `<name>_<motif>`.
- **Stranger's thresholds** (`NormalMax`, `PathologicMin`) come from STRchive's `benign_max` and `pathogenic_min`. For graded loci where STRchive gives no benign maximum, such as the FAME loci and SCA31, `NormalMax` is the reference allele's unit count.
- **Twelve loci get no thresholds.** Step 9b leaves MUC1, CEL, TYMS and PLIN4 ungraded because their reference repeats are longer than 300 bases. STRchive gives no pathogenic size for VWA1 and POLG, and the disease association at MIR7-2 involves a contraction. DMD, DIP2B, NIPA1 and GOLGA8A are ungraded because STRchive classifies their repeat association as refuted, disputed or a risk association. The TAF1 reference repeat is outside the disease-associated SVA insertion. ExpansionHunter still writes these records. [STRchive evidence curation](https://strchive.org/loci/), [TAF1 SVA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/).
- **Motif definitions** for RFC1, the FAME loci (SAMD12, STARD7, YEATS2, MARCHF6, RAPGEF2, TNRC6A, RAI1), SCA31 (BEAN1) and SCA37 (DAB1) help interpret a repeat-size flag. Step 9b counts their motifs in the reads when Stranger flags the locus. The catalog retains the GOLGA8A motif definition for research, with no threshold to trigger this count ([step 9b](09b-stranger.md)).

## Repeats STRchive Leaves Out (opt-in)

Two short repeats that change how other findings read are not disease expansions, so STRchive does not list them. `assets/str_extra_loci.json` holds them in ExpansionHunter's form, and `STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>` appends them to the STRchive catalog (`og str catalog --extra`). Without the opt-in the catalog stays STRchive's 82 loci; the stamp names the file's sha256, so turning it on or off converts again. Both the bash step and the pipeline then size them, since both read that catalog.

| Locus | Repeats (GRCh38) | What the counts mean | Source |
|---|---|---|---|
| `CFTR` | `CFTR_TG` and `CFTR_T`: the intron 9 (legacy IVS8) TG and poly-T tract, chr7:117548606-117548635, GRCh38 TG11 T7 | a splicing modifier: 5T with TG12 or TG13 is a variable-penetrance allele, read beside R117H and CBAVD findings | [Deignan et al. 2020](https://pubmed.ncbi.nlm.nih.gov/32404922/) |
| `UGT1A1` | the promoter TA repeat, chr2:233760234-233760248, GRCh38 A(TA)6TAA | ExpansionHunter counts TA units from the first T, so 7 units is TA6 (`*1`), 6 is TA5 (`*36`), 8 is TA7 (`*28`) and 9 is TA8 (`*37`); `*28` and `*37` are decreased function | [Gammal et al. 2016](https://pubmed.ncbi.nlm.nih.gov/26417955/) |

Each entry has a `NoThresholds` reason and no Stranger thresholds: step 9b gives them no status, and the step 09 log prints them as "Not graded" with that reason. The counts are in the VCF (`REPCN`) and the JSON, one record per repeat: the report names the two CFTR records by their `VARID`, `CFTR_TG` and `CFTR_T`.

The reports read the counts (`og summary collect`, under the repeat expansions section, `readings` in `summary.json`):

- **CFTR**: the TG and poly-T counts of both copies, such as `TG11-7T/TG11-7T`. ExpansionHunter writes the two tracts as two records, so when both the TG and the poly-T counts differ between the copies, which TG sits with which poly-T is not known: the line says `TG11/TG12 5T/7T` and names both pairings. A 5T copy gets the 5T line: 5T is a variable-penetrance allele, more often disease-causing with TG12 or TG13 on the same copy, and it matters when the other copy carries a CF-causing variant. The line then reads R117H (rs78655421), a row of step 42's traits table: no R117H copy; R117H and 5T in cis when one of them is on both copies; otherwise phase unknown, because R117H lies 17.6 kb from the tract, farther than a read pair spans. No 5T copy gives no 5T line, but the poly-T still matters beside R117H (milder on a 7T or 9T copy, CF-causing with 5T in cis), so the line still reads R117H and says which poly-T copy it sits on. A traits table from an earlier run is read and said to be so; one of a failed or unreadable step 42 is not read.
- **UGT1A1**: the TA count of each copy as its allele (`*36`, `*1`, `*28`, `*37`), and the number of decreased-function copies (`*28`, `*37`) compared with PharmCAT's UGT1A1 call of step 27, which reads `*28` from the small-variant calls with the reference-block fill of `og pgx refblock-fill`. The line says whether the two agree; when they differ, read the reads before using either. A TA length outside TA5 to TA8 has no named allele, so the line makes no function claim and does not compare it. A step 27 table from an earlier run is compared and said to be so; one of a failed or unreadable step is not compared. PharmCAT's call is still the one step 27's drug guidance uses.
- Without the opt-in, both lines say the repeat was not sized and give the command that adds it: `STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>`.

`rust/crates/og-setup/tests/strchive_catalog.rs` checks each region against the GRCh38 sequence, `rust/crates/og-summary/tests/port_tests_summary.rs` checks the readings on made-up counts (a TG11-7T/TG11-7T sample is the red control of the 5T line), the e2e case `genotype-rule-rows-1-str-extra` sizes both tracts on made-up reads with ExpansionHunter 5.0.0, and the e2e case `str-extra-repeats-1-readings` runs step 09 and both reports on made-up reads and checks the lines.

The opt-in stays off by default: turning it on changes the catalog every run sizes, and the CFTR and UGT1A1 lines are readings of a modifier and of a PGx allele PharmCAT already calls, not expansions.

SLC6A4 5-HTTLPR, the serotonin transporter promoter length polymorphism, is not tested by any step, and both reports print a line that says so. CPIC's 2023 SSRI guideline ([Bousman et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37032427/)) found that the data on SLC6A4 do not support its clinical use in antidepressant prescribing, so a result would carry no recommendation.

## Key Disease Thresholds

The thresholds step 9b grades with on the STRchive v2.28.0 catalog, in repeat units: Stranger calls a count up to the normal maximum `normal`, one in the pre-mutation band `pre_mutation`, and one from the full-mutation minimum `full_mutation`. `rust/crates/og-setup/tests/genome_str_ranges.rs` checks every row against the catalog. With `EH_CATALOG=bundled`, step 9b uses Stranger's bundled catalog, whose thresholds differ at some loci.

| Disease | Gene | Repeat Unit | Normal | Pre-mutation | Full mutation |
|---|---|---|---|---|---|
| Huntington's | HTT | CAG | ≤26 | 27-35 | ≥36 |
| Fragile X | FMR1 | CGG | ≤44 | 45-200 | ≥201 |
| Friedreich's Ataxia | FXN | GAA | ≤33 | 34-55 | ≥56 |
| ALS/FTD | C9ORF72 | GGCCCC | ≤23 | 24-30 | ≥31 |
| Myotonic Dystrophy 1 | DMPK | CTG | ≤34 | 35-49 | ≥50 |
| SCA1 | ATXN1 | CAG | ≤35 | 36-38 | ≥39 |
| SCA2 | ATXN2 | CAG | ≤28 | 29-34 | ≥35 |

Stranger's pre-mutation band is everything between the two thresholds; it is wider than a clinical intermediate range at some loci. At FMR1 it covers both the gray zone and the premutation below. At HTT, Stranger's full mutation starts at 36, but 36 to 39 is the reduced-penetrance range of GeneReviews: such a count can cause Huntington disease, but not in everyone who carries it. `og summary collect` marks a sized HTT count of 36 to 39 as reduced penetrance in `summary.json`, from `assets/str_penetrance_ranges.tsv`. Both step 24 and the Nextflow report read the same table ([how to read it](results/structural-and-repeats.md#how-to-read-expansionhunter-output)). `setup.sh` also writes `reference/strchive-<version>/str_ranges.tsv`, one row per locus with these two thresholds and STRchive's own intermediate range.

## FMR1 Clinical Zones

FMR1 (Fragile X) has four distinct clinical zones — the intermediate zone (45-54 repeats) is often omitted but clinically relevant:

| Zone | Repeats | Clinical Significance |
|---|---|---|
| Normal | <45 | In the normal CGG repeat size range. |
| Intermediate (gray zone) | 45-54 | Not affected, but repeats may expand in offspring. Genetic counseling recommended for carriers. |
| Premutation | 55-200 | Risk of FXTAS (tremor/ataxia, males >50), FXPOI (premature ovarian insufficiency). Offspring at risk of full expansion. |
| Full-mutation size range | >200 | Clinical testing can confirm the size and assess methylation, interruption patterns and mosaicism. |

## Command

```bash
./scripts/09-expansion-hunter.sh your_name male
# or: ./scripts/09-expansion-hunter.sh your_name female
```

The second argument (`male`/`female`) is **required** — it affects X-linked loci (FMR1, AR): males have one allele, females have two.

## Notes
- Uses ExpansionHunter **v5.0.0** (`EXPANSIONHUNTER_IMAGE`)
- v5 CLI: `--reads`, `--reference`, `--variant-catalog` (JSON file), `--output-prefix` (auto-generates .vcf, .json)
- **Why STRchive, not a larger catalog.** STRchive lists the loci with a published disease link, each with the sources of its thresholds. Larger catalogs (tens of thousands of loci) are for research, have no thresholds, and would make step 9b's grades meaningless. Illumina has published no newer catalog than the bundled one (2021).
- **What the STRchive catalog cannot do.** Twelve loci above remain ungraded. For a repeat longer than a read, the report may use a lower bound to identify a size range that warrants clinical confirmation. The motif count of step 9b reads the motif, never the size.
- Short-read WGS can reliably detect expansions up to ~150 repeats; very large expansions (>1000) are less accurate
- **How well each allele was sized.** The VCF's `SO` field says which reads support each allele: `SPANNING` (reads cross the whole repeat, so it is sized), `FLANKING` (reads reach into the repeat from one side only, so the size is not determined) or `INREPEAT` (reads made only of repeat, so the allele is longer than a read). `ADSP`, `ADFL` and `ADIR` count the spanning, flanking and in-repeat reads, and `REPCI` gives the interval. An allele with no spanning and no flanking read but at least one in-repeat read rests on in-repeat reads only, so it is longer than a read and is read as `INREPEAT`, whatever its `SO` says. The report uses them: a `FLANKING` or `INREPEAT` allele, one with fewer than 2 spanning reads, or one whose interval reaches the pathogenic minimum is listed as not sized and never as normal ([how the report reads them](interpreting-results.md#str-expansions-step-9))
