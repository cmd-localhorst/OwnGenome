# Step 5: Structural Variant Annotation (AnnotSV)

## What This Does
Classifies every structural variant from Manta that passes duphold's depth filter (step 15; when that file is missing or older than Manta's calls, the script annotates Manta's calls and says so), plus the Delly and CNVpytor deletions and duplications that no Manta call covers (a Manta record that is filtered or genotyped 0/0 covers nothing), using ACMG guidelines (class 1-5), adding gene overlap, population frequency, and clinical significance.

## Why
Raw Manta output contains thousands of SVs with no clinical interpretation. AnnotSV tells you which ones matter by cross-referencing known pathogenic SVs, gene databases, and population data.

## Tool
- **AnnotSV** — ACMG-compliant structural variant annotation and classification (GPL-3.0)

## Docker Image
- `ANNOTSV_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Annotation Data

AnnotSV's annotation bundle includes third-party data with their own terms. The [AnnotSV manual](https://www.lbgi.fr/AnnotSV/Documentation/README.AnnotSV_latest.pdf) lists the sources and versions, including OMIM-derived annotations. GeneHancer and COSMIC require separate licences and come separately. The pipeline does not redistribute the bundle: `setup.sh` downloads it from AnnotSV's server.

The image holds AnnotSV's code only. Its annotation data (genes, known pathogenic SVs, population frequencies) is a separate 5.3 GB download that unpacks to about 20 GB, and AnnotSV exits with an error without it. The server is slow (about 0.8 MB/s measured from a GitHub runner), so the download can take 1-2 hours; `curl -C -` resumes it. `./scripts/setup.sh` downloads and unpacks it into `${GENOME_DIR}/annotsv_annotations/`. To do it by hand:

```bash
curl -fL -C - -o ${GENOME_DIR}/Annotations_Human_3.5.tar.gz \
  https://www.lbgi.fr/~geoffroy/Annotations/Annotations_Human_3.5.tar.gz
mkdir -p ${GENOME_DIR}/annotsv_annotations
tar -xzf ${GENOME_DIR}/Annotations_Human_3.5.tar.gz -C ${GENOME_DIR}/annotsv_annotations
```

The script checks for `${GENOME_DIR}/annotsv_annotations/Annotations_Human/Genes/GRCh38` and stops with a pointer to `setup.sh` when it is missing. `run-all.sh` reports step 5 as skipped in that case.

### gnomAD-SV frequencies and MANE Select transcripts

`setup.sh` adds two files to the bundle. Both are pinned in `versions.env` with a sha256, and the run manifest records the pins through its copy of `versions.env`. `./scripts/setup.sh --annotsv-data ${GENOME_DIR}` adds them to an existing install without running the rest of setup.

- **gnomAD-SV common SVs** (`GNOMAD_SV_VERSION`, `GNOMAD_SV_SHA256`). Without population frequencies, a deletion that many people carry is scored as if nobody did, and can reach class 4. `setup.sh` downloads gnomAD-SV's sites file (about 1.7 GB) and keeps the records AnnotSV uses for its benign set: FILTER PASS, type DEL, DUP, INS or INV, AN at least 1,000, AF at least 0.1% and at least 5 homozygous carriers. It writes them as `Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad.v4.0.sv.chrAll.from-v4.1-sites.vcf.gz`, the file name and layout AnnotSV 3.5's gnomAD-SV v4 reader expects, and keeps the download in the downloads folder. The v4.1 sites file has no controls-and-biobanks subset, so the frequencies of all genomes are written under the `controls_and_biobanks_*` keys that reader takes. `setup.sh` then runs AnnotSV once, as you, on a one-deletion VCF: AnnotSV merges these records into its `benign_*_SV_GRCh38.sorted.bed` files and deletes the file. Only after that merge does `gnomad-sv.installed` beside it record the release. Sample runs find nothing left to merge, so parallel Nextflow `ANNOTSV` tasks never rewrite those shared files at once, and tasks that run as root never take them over.
- **MANE Select transcripts** (`MANE_RELEASE`, `MANE_SUMMARY_SHA256`). For each gene AnnotSV reports one transcript in `Tx`, `Frameshift`, `Location`, `Location2` and `Exon_count`, by default the one with the longest overlapped coding sequence, which is often a predicted `XM_` transcript. The ranking reads `Frameshift` and `Location`, so the transcript can change the class. `setup.sh` takes the MANE Select RefSeq ids (`NM_`) from NCBI's MANE summary into `annotsv_annotations/mane_select_refseq.txt`, and the step passes that file as `-txFile`, so AnnotSV reports the MANE Select transcript of a gene whenever the SV overlaps it. The exon numbers then match ClinVar and the literature.

What the frequencies change in the ranking, by AnnotSV's rules:

- A loss gets criterion 2F/4O (score -1.00) when it lies entirely inside a gnomAD-SV deletion of at least 1% frequency (`-benignAF`, default 0.01); `B_loss_source`, `B_loss_coord` and `B_loss_AFmax` name that record. A call that reaches a few bases past the gnomAD record does not get it.
- 2F counts only when no stronger criterion of section 2 applies. A deletion that breaks the reading frame of a haploinsufficient gene (2E-1, +0.90) keeps its class even when it is common. With MANE Select as the transcript, an intronic deletion is no longer read as a frameshift of an `XM_` exon, so the benign criterion can apply.

Step 05 and the Nextflow `ANNOTSV` stop with a pointer to `--annotsv-data` when `mane_select_refseq.txt` or `gnomad-sv.installed` is missing, and `validate-setup.sh` fails on either.

### What AnnotSV reads

AnnotSV classifies only the records of the one VCF it is given. The step builds that VCF, `annotsv/<sample>_annotsv_input.vcf`, in two passes inside the AnnotSV image:

- **Deletion coordinates and length** (`og sv svlen-fix`). For two explicit sequence alleles, `SVLEN` records the net length change, `len(ALT) - len(REF)`. A precise deletion retains its 1-based reference endpoint, `END = POS + len(REF) - 1`. The filter corrects mismatched values and keeps their previous values in `ORIG_SVLEN` and `ORIG_END`. Symbolic records and imprecise endpoints keep their caller coordinates. The AnnotSV adapter excludes the bases shared by the two alleles from its overlap calculation. When a deletion also inserts bases, the reading frame uses the net change only if all replaced bases are in the transcript's CDS. Otherwise a partial-CDS replacement has an unknown reading frame. The VCF preserves the original alleles.
- **The other callers' calls** (`og sv add-callers`). A large deletion that CNVpytor (step 18) or Delly (step 19) calls, but Manta calls as something else or misses, got no class before. The step adds Delly's PASS deletions and duplications with a called alternate allele, no failing sample filter (`FT`), and the read-depth checks described below. CNVpytor calls need e-val (`pytorP1`) below 0.01, a fraction of mapping-quality-0 reads (`pytorQ0`) below 0.5, and fewer than half their bases in reference gaps (`pN` from the step 18 table). Step 05 excludes CNVpytor calls with missing gap data, calls that touch a masked reference band, and chrY calls in a sample declared female. The original step 18 files retain those calls for review. The step adds each eligible call only when no supported record already in the file has the same type on the same chromosome with a reciprocal overlap of at least half the longer call. A deletion both of them call is added once, as Delly's. CNVpytor's copy-neutral LOH calls are left out. The step uses Delly's VCF when available and needs both CNVpytor files for that caller.
- **Read depth for long Delly calls.** Short-read Delly can mark PASS a long deletion or duplication, even one of many megabases, whose read depth shows no change, and AnnotSV then classes it as the loss or gain of every gene it spans. So a Delly call longer than 1,000 bp joins the input only when Delly's own read-depth copy number (`FORMAT/RDCN`) agrees: below a normal region's copies for a deletion, above them for a duplication. The normal is 2 on autosomes and on chrX in a sample declared female. For a sample declared male, chrX or chrY has a baseline of 2 if either breakpoint lies in a pseudoautosomal region (`assets/par_grch38.bed`), otherwise 1. The rule excludes long chrY calls with read-depth copy numbers when the sample is declared female. With no sex given and both breakpoints outside the PARs, chrX and chrY count 1 and 2 as normal, so there a deletion needs RDCN 0 or 1 and a duplication 2 or more: give the sex (the second argument, or the samplesheet's `sex` column) for the strict check. A long call with no estimate (`.` or a negative RDCN, no reads in the flanks) is set aside too. A call of 1,000 bp or less rests on its split reads and read pairs alone, and a Delly VCF without the RDCN field is read as before. The couple screen of [step 39](39-couple.md) uses the same rule, from the same code. The step's log line `Callers beside manta: ...`, repeated in the input VCF's `##svcallers_added` header line, counts the Delly calls set aside.

The full annotation table retains Manta records with failing site or sample filters. Its class 4–5 candidate table requires a usable source call and a called alternate allele when the VCF provides a sample genotype. CNVpytor can also supply read-depth evidence when GT is unresolved. Those calls keep their AnnotSV class for review. Structural secondary findings still require a called alternate genotype.

Every record names its caller in `INFO/SVCALLER` (`manta`, `delly` or `cnvpytor`), which AnnotSV copies into its `INFO` column. With `SV_VCF` set, that file alone is annotated, after the length pass, with `SVCALLER=sv_vcf`.

The step passes `-bracketedAltMode DEL,DUP,INS`. By default AnnotSV reads a breakend pair on one chromosome up to 10 Mb apart as a whole-span inversion. Step 4 keeps a lone inversion junction of 1 Mb or more as its two breakends on purpose (see [step 4](04-structural-variants.md#inversions-with-one-junction)), so AnnotSV annotates those as breakends.

The step 22 consensus is not AnnotSV's input: it keeps only the calls two callers agree on, and would drop every call only Manta makes.

MEGAnE's mobile element insertions ([step 50](50-mei.md)) are not in this input either. Step 50 runs its own AnnotSV call on them, with the same data, and puts each insertion's genes, location in each gene and benign insertion frequency in its own calls table, `mei/<sample>_mei.tsv`. AnnotSV gives no insertion a class: its ranking scores deletions and duplications only, so `ACMG_class` is `NA` for every insertion.

## Command
```bash
./scripts/05-annotsv.sh your_sample female   # or male; leave it out if the sex is not known
```

What the script runs:

```bash
source versions.env   # from the repository root
SEX=female   # or male; empty when the sex is not known
# The input is step 15's filtered calls; without them, Manta's
# /genome/${SAMPLE}/manta/results/variants/diploidSV.vcf.gz
docker run --rm --user "$(id -u):$(id -g)" \
  -v ${GENOME_DIR}:/genome -v "$PWD/bin:/pgp-bin:ro" \
  -v "$PWD/assets/par_grch38.bed:/pgp/par_grch38.bed:ro" \
  "${ANNOTSV_IMAGE}" \
  bash -c '/pgp-bin/og sv svlen-fix "$1" | /pgp-bin/og sv add-callers --base - --base-name manta "${@:2}"' \
  _ /genome/${SAMPLE}/duphold/${SAMPLE}_sv_filtered.vcf.gz \
    --delly /genome/${SAMPLE}/delly/${SAMPLE}_sv.vcf.gz --sex "${SEX}" --par-bed /pgp/par_grch38.bed \
    --cnvpytor /genome/${SAMPLE}/cnvpytor/${SAMPLE}_cnvs.vcf.gz \
  > ${GENOME_DIR}/${SAMPLE}/annotsv/${SAMPLE}_annotsv_input.vcf
docker run --rm --user "$(id -u):$(id -g)" \
  --cpus 4 --memory 8g \
  -v ${GENOME_DIR}:/genome \
  -v "$PWD/bin/annotsv-deletions.tcl:/pgp/annotsv-deletions.tcl:ro" \
  "${ANNOTSV_IMAGE}" \
  tclsh /pgp/annotsv-deletions.tcl \
    -SVinputFile /genome/${SAMPLE}/annotsv/${SAMPLE}_annotsv_input.vcf \
    -outputFile /genome/${SAMPLE}/annotsv/${SAMPLE}_sv_annotated.tsv \
    -genomeBuild GRCh38 \
    -annotationMode both \
    -annotationsDir /genome/annotsv_annotations \
    -txFile /genome/annotsv_annotations/mane_select_refseq.txt \
    -bracketedAltMode DEL,DUP,INS
```

To annotate another SV VCF (for example Sniffles2 output), set `SV_VCF` to its host path; the file must be inside `${GENOME_DIR}` and hold one sample. The reports read the genotype and phase of the first sample column, so a VCF with more sample columns stops the step (`og sv svlen-fix`) instead of letting another person's genotype decide; pick the sample first with `bcftools view -s <sample>`.

## Output
- `${GENOME_DIR}/${SAMPLE}/annotsv/${SAMPLE}_sv_annotated.tsv` — main annotated output (one row per SV, with ACMG class)
- Columns include: SV type, coordinates, overlapping genes and the MANE Select transcript (`Tx`), the benign-set frequency (`B_loss_AFmax`, `B_gain_AFmax`), ACMG classification, ClinVar hits, and the input record's `INFO` with its `SVCALLER`
- `${GENOME_DIR}/${SAMPLE}/annotsv/${SAMPLE}_sv_class4_5.tsv` — the class 4 and 5 SVs: AnnotSV's header and each one's `full` row. The step finds `ACMG_class` and `Annotation_mode` by name. The command it used to print read columns 120 and 16, but AnnotSV leaves out the columns of annotation files a bundle lacks, so those numbers point at other columns on another bundle
- `${GENOME_DIR}/${SAMPLE}/annotsv/${SAMPLE}_sv_class4_5_checked.tsv` — each class 4 and 5 SV with the checks below (`og sv postfilter`); its `ACMG_class` is the class after them
- `${GENOME_DIR}/${SAMPLE}/annotsv/${SAMPLE}_annotsv_input.vcf` — the VCF AnnotSV read (see What AnnotSV reads)

## Class 4 and 5 checks

AnnotSV gives class 4 or 5 to some calls that are not a rare deletion: a call only one caller made, a "deletion" whose two breakpoints sit on exon edges (the reads of a processed transcript, a retrocopy or cDNA, aligned across an intron), an SV many people carry, and the calls of [Calls the table moves to class 3](#calls-the-table-moves-to-class-3). After AnnotSV, the step and the Nextflow `ANNOTSV` write `<sample>_sv_class4_5_checked.tsv`, one row per class 4 or 5 SV with its coordinates, genes, class and score, and:

| Column | What it says |
|---|---|
| `Caller` | the caller of the input record (`INFO/SVCALLER`: `manta`, `delly`, `cnvpytor` or `sv_vcf`) |
| `Exon_edge`, `Exon_edge_detail` | for a deletion, `yes` when its start lies within 5 bp of the end of one exon and its end within 5 bp of the start of a later exon of the same transcript, with the transcript and the two exons; `no` otherwise; `.` for other types. The transcripts are those of AnnotSV's own genes file (`Annotations_Human/Genes/GRCh38/genes.RefSeq.sorted.bed`), so the check needs no other download; without that file the column says `not checked` |
| `Population_AF`, `Population_source`, `Common` | AnnotSV’s aggregate benign-set frequency and sources for the call’s type. It reports the highest AF among benign records that enclose the call and meet its `-benignAF` threshold (default 1%). `Common` is `yes` at 1% or more and `no` otherwise. If AnnotSV gives no AF, `Population_AF` is empty and `Population_source` reads `no frequency data`. |
| `Benign_match` | Geometry of the listed benign records for the call's type. `same` means a record and the call each cover at least half of the other. `contained` means every listed interval is valid and is a longer enclosure. `none` means the list is empty. `.` means the type has no benign set. `not checked` covers missing coordinates and other intervals that establish neither a reciprocal match nor containment. The column is present when the input has a `B_*_coord` column. |
| `Clinical_common` | `yes` means a record of the same SV type in the AnnotSV benign BED has a numeric AF of at least 1% and covers at least half of the call, with at least half of the record covered in return. `no` means the check found no qualifying record. `unknown` means the BED or coordinates are unavailable or the evidence is inconclusive, for example when a reciprocal match has no numeric AF. The column is present for checked rows when the input has a `B_*_coord` column or `--benign-dir` is supplied. |
| `Clinical_common_exact` | `yes` means a benign BED record of the same copy loss or gain type has exactly the same boundaries and an AF of at least 1%. `no` means the check found no such record. `unknown` means the check lacked evidence. |
| `AnnotSV_class` | AnnotSV's own class (4 or 5). `ACMG_class` is the class after the checks below: 3 when one of them moved the call, else AnnotSV's |
| `Depth_support` | for a deletion or duplication, whether its read depth shows the change (below); `.` for other types |
| `Rule`, `Rule_detail` | each check that fired (`no_depth_support`, `tandem_repeat`, `ig_tr_locus`, `mhc`, `gene_alias`) and why, in words |
| `FORMAT`, `<sample>` | the last two columns, as AnnotSV's input has them: the caller's FORMAT keys and the sample's values, with `GT` and, when the caller phased the call, `PS`. The reports pair a deletion with a small variant of the same gene by that phase (in trans when both sit in one phase set on different copies), and a deletion with no called ALT in the sample (`0/0`, `./.`, `0/.` or no `GT`) pairs with nothing. An input without FORMAT, or a table with no class 4 or 5 SV, writes neither. A sample named like a column of this table stops the step with an error, since its `GT` and `PS` would be lost |

For ACMG secondary findings, the checked table records the source VCF FILTER in `Source_filter` and genes with coding-exon loss or a breakpoint inside a transcript in `Disrupted_genes`. The secondary-findings report requires a source FILTER of PASS or unset (.), an alternate genotype, and the appropriate gene disruption, including loss of EPCAM coding sequence for the EPCAM rule. If either column is missing, check that the source VCF FILTER values reach the AnnotSV table and that step 5 can read the transcript BED. Rerun step 5 and verify that the checked table contains both columns before regenerating the report.

The ACMG secondary-findings screen sets aside a deletion or duplication as common only when `Clinical_common_exact=yes`. An overlapping common event can spare an exon the sample's event removes. Earlier checked tables lack this evidence. The reports still show their overlap and frequency evidence, and keep their calls eligible for review. `summary.json` carries `benign_match`, `clinical_common` and `clinical_common_exact` when their columns are present.

Step 05 and Nextflow pass the GRCh38 benign BED directory to `og sv postfilter --benign-dir`. The check reads each record's own AF and can find shifted matches absent from AnnotSV's list of enclosures. It converts AnnotSV's 1-based inclusive coordinates to BED before measuring overlap. The 50% reciprocal rule is the same one the couple screen uses for common deletions.

### Calls the table moves to class 3

Some class 4 and 5 calls are common or unreliable for a reason AnnotSV does not weigh. The table keeps them, with `ACMG_class` 3, AnnotSV's class in `AnnotSV_class` and the reason in `Rule_detail`. The reports and the live page's structural-variants card list such a call apart from the class 4 and 5 calls, with AnnotSV's class, the rule and `Rule_detail`, and leave it out of their count.

- **No read-depth support** (`no_depth_support`). A real deletion lowers the read depth and a real duplication raises it. `Depth_support` reads the record's own value: duphold's `DHFFC` below 0.7 for a deletion and `DHBFC` above 1.3 for a duplication, the thresholds of [step 15](15-duphold.md) (Pedersen and Quinlan 2019, PMID 31222198); for a Delly call over 1,000 bp without them, Delly's `RDCN`, judged by the rule `og sv add-callers` applies when it adds a Delly call: fewer copies than normal for a deletion and more for a duplication, using the sample-specific breakpoint and PAR rules above. Step 05 and `ANNOTSV` pass the sample's sex and `assets/par_grch38.bed` for this. With no sex given, 1 and 2 both count as normal on chrX and chrY outside the PARs, so there a deletion needs 0 or 1 copies and a duplication 2 or more. A CNVpytor read-depth call that passes the shared reference and sex checks has support. A Delly call that step 05 adds to AnnotSV's input keeps `FORMAT/GT` and Delly's `RDCN`: `og sv add-callers` writes `GT:RDCN`, with `.` for a value that is not a whole number. Over 1,000 bp such a call reads `yes`, because `og sv add-callers` set aside every call whose `RDCN` does not show the change. A Delly call over 1,000 bp with no `RDCN` value, from a VCF not written by Delly 2.x, reads `unknown` and keeps its class: nothing checked its read depth. The step's log line counts these calls apart from `not checked`. An `RDCN` that is not a whole number of copies (`1.5`, `inf`) or is negative says nothing about the change, so it reads `not checked`. With `SV_VCF` input the caller's own FORMAT fields reach the table, `RDCN` included. `no` moves the call to class 3. Other calls with no depth value show `not checked` and keep their class: that happens for a Delly call of 1,000 bp or less, when step 15 did not run (the step then annotates Manta's calls and says so), or for `SV_VCF` input without these fields. Step 15 already drops the Manta calls its depth contradicts, so in a default run this check mostly confirms; it catches an `SV_VCF` file duphold annotated but did not filter.
- **Inside a coding tandem repeat** (`tandem_repeat`). An SV whose two breakpoints lie within 10 bp of a tandem repeat that overlaps a MANE Select coding exon changes the repeat's length. Short-read SV callers place such breakpoints loosely and do not size repeats, and AnnotSV can read the change as a frameshift. A length change of a repeat is a question for a repeat genotyper (the repeats of [step 9](09-str-expansions.md)'s catalog are read there), not an SV call. ACMG's PM4 and BP3 (Richards 2015, PMID 25741868) already weigh in-frame changes inside a repeat differently from other length changes.
- **The IG and TR loci** (`ig_tr_locus`). An SV more than half inside IGH, IGK, IGL, TRA (with TRD inside it), TRB or TRG. B and T cells cut DNA out of these loci when they rearrange their receptor genes (V(D)J recombination), so DNA from blood carries such deletions in a share of its cells without any inherited change.
- **The MHC** (`mhc`). An SV more than half inside the MHC, GRCh38 chr6:28,510,120-33,480,577. Its haplotypes differ by tens of kilobases between people, and gnomAD-SV marks every SV over half inside IGH or the MHC as low confidence (FILTER `IGH_MHC_OVERLAP`, Collins 2020, PMID 32461652). CYP21A2 lies in the MHC; short reads cannot call it here, and [step 35b](35-paralogs.md) reads it from PacBio HiFi reads.
- **A pseudogene named by a disease gene's symbol** (`gene_alias`). AnnotSV joins its gene annotations by symbol. A few pseudogenes carry a disease gene's symbol as an HGNC alias or previous symbol (for example RHEBP1, whose HGNC alias is RHEB). When `Gene_name` lists that symbol and the SV reaches no transcript of the disease gene in AnnotSV's genes file, the table names the pseudogene instead, and the call moves to class 3 when no other gene is left. This needs the genes file, like the exon-edge check.

The regions are in `assets/sv_rule_regions.tsv`, one row each (`chrom`, `start` 0-based, `end`, `rule`, `action`, `name`, `source`): 2,409 coding tandem repeats, the six IG and TR loci, the MHC and 10 pseudogenes. `scripts/ci/build-sv-rule-regions.sh` writes it from four pinned downloads, each checked against its sha256: TRExplorer v2.1's GRCh38 tandem repeat catalog (the file upstream rebuilt in place on 2026-10-30, sha256 `df9c23c4…`; every repeat of 50 bp or more on a MANE Select coding exon of GENCODE 50), GENCODE 50's IG and TR genes, the MHC row of the GRCh38 assembly regions report, and HGNC's complete set of 2026-10-06 (each pseudogene whose alias or previous symbol is the approved symbol of a gene with a GenCC curation). The file is about 250 KB and ships with the repository, so the step downloads nothing. Its header names each source's terms: the TRExplorer catalog is MIT, copyright 2024 Broad Institute, with its notice in `assets/licences/TRExplorer-LICENSE.txt`; GENCODE is open access, and HGNC and the NCBI assembly regions carry no restriction on use. The e2e case `followups-ci-3-sv-rule-regions` rebuilds it with `scripts/ci/build-sv-rule-regions.sh --check`, which fails when one byte differs, so a hand edit or a drifted pin cannot ship. Step 05 mounts it into the AnnotSV image and the Nextflow `ANNOTSV` gets it as an input.

The reports (`og summary collect`) read each SV's support from step 22's consensus (`sv_merged/<sample>_sv_consensus.vcf.gz`), which runs after this step, and beside `ANNOTSV` in Nextflow. A checked row is a member of a consensus event when the event has the same contig and SV type and lists the row's own record ID under the row's caller. `SUPP_VEC` marks which caller columns voted, and `FORMAT/ID` holds each voter's original record ID (SURVIVOR 1.0.7 writes a `:` in it as `_`). A member's support is the number of callers that voted, with their names. A row that no event lists shows as "single caller", when the consensus names every vote of its caller. The support is "not known", never 1, when the consensus cannot tell:

- the row has no record ID (`.`);
- its caller is not a column of the consensus (an `SV_VCF` run labels its rows `sv_vcf`);
- its ID is a member of two events;
- or the consensus holds a vote of its caller without a readable ID. This covers the CNVpytor calls when step 22 made CNVpytor's VCF from its table, which writes no record IDs. It also covers a consensus without `FORMAT/ID`; SURVIVOR 1.0.7 always writes it, so only a file made another way lacks it.

Without the consensus file the support is "not known" too. `og sv postfilter --consensus` adds the same `Support` and `Support_callers` columns to the table, both empty when the support is not known. The reports give the reason: "not known (step 22's consensus cannot tell)" when the consensus ran, "not known (no step 22 consensus)" when it did not. When the consensus ran, the section's count line adds how many SVs it could not tell, as in `single caller: 2, not known: 3`.

Both reports list every class 4 and 5 SV in a section of their own, with its support, the exon-edge flag and the frequency. The bash report (`scripts/24-html-report.sh`, which `run-all.sh` runs) reads the table from the sample folder. The Nextflow `HTML_REPORT` gets the table from `ANNOTSV` and, with `survivor_merge` in `--tools`, the consensus, so a report written by `nextflow run` alone has the same section. A report of a run without AnnotSV lists it under the steps not run.

The test data cannot show a real class 4 or 5 call: the checks run on made-up AnnotSV tables and on AnnotSV run over a made-up annotation set. A real call needs the full annotation data and a real genome.

## ACMG Classification
| Class | Meaning | Action |
|---|---|---|
| 1 | Benign | Ignore |
| 2 | Likely benign | Ignore |
| 3 | Variant of uncertain significance (VUS) | Review if in known disease gene |
| 4 | Likely pathogenic | Investigate — check gene, inheritance, phenotype |
| 5 | Pathogenic | Investigate — known disease-causing SV |

## Important Notes
- **Class 4-5 = pathogenic/likely pathogenic** — these require manual review
- SVs >5MB in short-read WGS are usually artifacts from segmental duplications — do not trust large calls blindly
- Most SVs will be class 2-3 (benign/VUS) — this is normal for a healthy genome
- Input: step 15's `duphold/<sample>_sv_filtered.vcf.gz`, Manta's calls after duphold's depth filter, the file the Nextflow `ANNOTSV` reads, with the Delly and CNVpytor calls Manta lacks. Without it (or when Manta's `diploidSV.vcf.gz` is newer), the script annotates Manta's calls and says so. `SV_VCF=<path>` picks another file, for example Sniffles2's. Do not point it at Manta's `candidateSV.vcf.gz`: those are unfiltered candidates, not calls
- In Nextflow, `ANNOTSV` gets Delly's VCF and CNVpytor's VCF and calls table for the same sample when `delly` and `cnvpytor` are in `--tools`, and runs without them otherwise
- The annotation databases are not in the Docker image: they live in `${GENOME_DIR}/annotsv_annotations/` (see Annotation Data above)

## Independent depth for large copy-number calls

Step 05 can check large autosomal DEL and DUP intervals using step 16b's existing
500 bp WGS mosdepth windows. This measurement is independent of the caller's
copy-number estimate and shares the same read alignment. It requires a matching
GRCh38 difficult-region BED. Choose the supported WGS range with
`--sv_depth_min_bp` in Nextflow or `SV_DEPTH_MIN_BP` for the step scripts and
`run-all.sh`. The initial value, 1,000,000 bp, is a calibration setting.

Prepare a reference mask with the Genome in a Bottle v3.6 GRCh38 low-mappability
and segmental duplication union and the tandem-repeat and homopolymer union.
Use a scratch directory for the downloads, then place the derived BED in the
reference directory. The checksums below pin the source files.

```bash
giab_base=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all
curl -fsSL "$giab_base/Union/GRCh38_alllowmapandsegdupregions.bed.gz" -o lowmap.bed.gz
curl -fsSL "$giab_base/LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz" -o repeats.bed.gz
sha256sum -c <<'CHECKSUMS'
dfcfbbe52e10daa94522087f0e7c4d183da5595379c47845e2c38e594bcb9252  lowmap.bed.gz
f548d0ca1568d66b434717703d126245ecd3c58c2ea49a773820b4fb6fe4569f  repeats.bed.gz
CHECKSUMS
gzip -dc lowmap.bed.gz repeats.bed.gz | gzip -n > sv_depth_difficult_grch38.bed.gz
```

The loader handles the union and coordinate sorting. The standalone Shell
path and `run-all.sh` look for
`$GENOME_DIR/reference/sv_depth_difficult_grch38.bed.gz` by default, with
`SV_DEPTH_MASK` as an override. A direct Nextflow run uses
`--sv_depth_mask /path/to/sv_depth_difficult_grch38.bed.gz`.
Standalone step 05 can take `SV_DEPTH_REGIONS` under `GENOME_DIR`; without
it, the script checks `mosdepth/` and then `coverage/`.

**Provenance.** Step 16b writes a `*.regions.bed.gz.provenance.tsv` sidecar
with the window mode, the alignment and reference filesystem identity and
modification time, and the SHA-256 of the windows. The validator checks those
inputs and the complete 500 bp autosome grid against the reference index.
Nextflow connects the same sample and alignment to the SV caller and mosdepth.
The standalone Shell path also verifies the source VCFs' provenance sidecars.
Moving a file to a different filesystem or replacing a file invalidates its
identity. Changing the coverage bytes invalidates their digest. An arbitrary
`SV_VCF` or older coverage without provenance remains available for review
with unverified depth. The sidecar fields belong in the sample's local files.

**Method.** The validator uses fully contained 500 bp windows away from the
breakpoint confidence intervals. It masks non-ACGT reference sequence,
centromeric and heterochromatic bands, and the supplied difficult regions.
It takes GC-matched median baselines from unaffected parts of other autosomes,
excluding known large candidate spans on the control chromosomes. The call
is compared in 100 kb blocks. Usable controls must come from at least five
other autosomes. The call needs at least half of its windows, at least five
usable blocks, and usable blocks in each third. Available local controls are
checked for broad agreement with the genome-wide baseline. Very low coverage,
sparse or nonuniform data, and disagreement among controls limit the assessment.
The exact window count, block range, mask digest and method version are written
with the measured ratio. Initial effect thresholds are 1.12 / 0.88 for
directional support and 0.90–1.10 for an approximately flat profile. The
10th and 90th percentiles of usable block medians define the central range
used by these rules. These are calibration values. A weak, coherent change
may reflect mosaicism. Flat depth conflicts with a constitutional one-copy
change at this resolution and leaves lower-level mosaicism possible. X/Y
remain inconclusive pending separately validated ploidy and PAR baselines.

| Independent status | Meaning |
| --- | --- |
| `supported` | Measurable and spatially coherent change in the called direction. |
| `conflicting` | Measurable depth near the diploid baseline or coherently in the opposite direction. |
| `missing` | No independent windows available. |
| `inconclusive` | Data are present but provenance, reference, resolution or the signal is insufficient. |
| `not_applicable` | Below the configured size, outside the WGS assay, or outside the method's variant or contig scope. |

The checked TSV adds `Independent_depth_status`, `Independent_depth_source`,
`Independent_depth_ratio` and `Independent_depth_detail`. It retains the
original `AnnotSV_class`, the existing rule class, and the source FORMAT
evidence. With independent assessment requested, a Delly-only RDCN result
reads `unknown` in the legacy `Depth_support` column. A corrected RDCN is
still Delly evidence, and a depth gain can support the direction while
disagreeing with the caller's estimated number of copies. Raw caller VCFs
remain the source for caller-specific fields. The new status does not
change caller admission or consensus voting. Calls with a conflict or
unresolved in-scope evidence go to review in the general SV viewer and the
ACMG secondary findings. Existing opt-in and reporting rules still apply.
Older summaries display large calls without this evidence as unassessed.

The public HG002 coverage examples from
[issue #1829](https://github.com/GeiserX/OwnGenome/issues/1829) are modeled
as synthetic block profiles in the regression suite. Retrieving the HG002
alignment and replaying its windows on GRCh38 is a separate calibration
check. Compare the calls reaching this step with and without the
[Delly normalization patch](https://github.com/GeiserX/OwnGenome/pull/1865).
The patch can change admission before step 05.

For an isolated recheck use a separate results directory and the original
source VCFs, reference and coverage with verifiable provenance. Preserve
the old report generation for comparison or rollback. The low-level
`og sv postfilter` interface accepts explicit `--depth-*` inputs. Use it
with verified same-alignment inputs, and omit `--depth-vcf` for legacy
output. Reverting the analysis version and selecting its previous report
generation restores the prior behavior.
