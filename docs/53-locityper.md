# Step 53: Hard Loci Second Opinion (Locityper)

## What This Does

Genotypes five of the hardest polymorphic regions of the genome with Locityper: HLA-DRB1, HLA-DQB1, the KIR cluster, CYP2D6 and FCGR. For each one it names the two haplotypes of a pangenome panel that best explain the sample's reads there, with a quality. At HLA-DRB1, HLA-DQB1 and KIR the call also gets the pass or fail filter of the authors' HLA and KIR benchmark; at CYP2D6 and FCGR that filter reads "uncalibrated". Opt-in.

It is a second opinion. The report shows it beside the call of the step that owns the gene, never in its place.

## Why

At these genes a wrong call from short reads is likely, and the pipeline has one caller or none at most of them: T1K (step 08) for HLA-DRB1, HLA-DQB1 and KIR, nothing for FCGR. CYP2D6 has two, pypgx (step 32) and Cyrius (step 21), which can disagree with no way to tell which is right. With one caller a wrong call cannot be seen.

Locityper (Prodanov et al., Nat Genet 2025, PMID 41107551, doi 10.1038/s41588-025-02362-4) works another way. It does not call variants or alleles from alignments. It takes the haplotypes of many assembled genomes at a locus and finds the pair whose k-mers, read depth and read alignments fit the sample's reads best. A caller with a different method gives an independent check where the primary caller is weakest.

## Tool

- Locityper, the release `LOCITYPER_IMAGE` pins (1.7.15 today; MIT licence, https://github.com/tprodanov/locityper): `locityper preproc` and `locityper genotype` on the BAM
- `og locityper report` (OwnGenome's Rust binary, [og](rust.md), static, so it runs inside the Locityper image) for the table

## Docker Image

- `LOCITYPER_IMAGE`: the Bioconda build, `quay.io/biocontainers/locityper`. It carries Locityper, jellyfish, samtools, minimap2, strobealign, tabix and Python.

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags. The line is marked optional, so `setup.sh` pulls it only with `--locityper-data`.

## Database

```bash
./scripts/setup.sh --locityper-data ${GENOME_DIR}
# Creates: ${GENOME_DIR}/reference/locityper-hprc-v2.1-mc-grch38/ (counts.jf, db/, loci.bed, DONE)
```

The panel is the HPRC release 2 Minigraph-Cactus pangenome against GRCh38, as a VCF (`LOCITYPER_PANEL_URL`, `LOCITYPER_PANEL_VERSION` in `versions.env`). It holds the two haplotypes of each of its 232 samples. The full VCF is 6.7 GB; `setup.sh` reads only the loci and 250 kb either side, over https, through the VCF's `.tbi`, whose sha256 `LOCITYPER_PANEL_TBI_SHA256` pins. Nothing of it is committed. The pin covers the index, not the records: they are trusted as the HPRC's S3 bucket serves them over https, as for the other data `setup.sh` reads in place. A changed file with the same index would build without an error.

Then it follows Locityper's documentation (https://locityper.vercel.app, "Preparing targets"): jellyfish counts the 25-mers of `REF_FASTA` (its hash table sized to the reference's length from the `.fai`, at least 10 million entries, so a small reference does not reserve the memory all of GRCh38 needs: on the 235 Mb reference of the e2e case `ci-e2e-2-locityper` the count took 36 minutes with a table fixed at 3G entries and takes 36 seconds now, and the case went from 2,289 to 142 seconds), `locityper target` cuts the panel's haplotypes at each locus, and `locityper augment` aligns them to each other, which the weighted distance needs. A new reference, image, panel or locus list builds again. `LOCITYPER_DATA` puts the database elsewhere and `LOCITYPER_LOCI` replaces the locus list.

## The loci

`assets/locityper_loci.bed` lists them. The regions are those of the Locityper authors' own GRCh38 database of 326 loci (Zenodo record 15879519, https://zenodo.org/records/15879519), except FCGR, where their FCGR3A and FCGR2B loci overlap and are joined. That database is Timofey Prodanov's, licensed CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); the file's header names it and what changed. The HPRC panel the database is built from is public domain (https://humanpangenome.org/data-use/). `setup.sh` builds the database on your machine, and the repository ships none of the panel.

| Locus | GRCh38 region | Primary caller here |
|---|---|---|
| FCGR | chr1:161,506,762-161,681,047 | none |
| HLA-DRB1 | chr6:32,484,348-32,593,538 (the authors' HLA-DRB5 locus, which holds DRB1) | T1K, step 08 |
| HLA-DQB1 | chr6:32,652,604-32,669,077 | T1K, step 08 |
| KIR | chr19:54,723,154-54,868,521 (the whole cluster) | T1K with `KIR=true`, step 08 |
| CYP2D6 | chr22:42,122,285-42,152,960 | pypgx (step 32) and Cyrius (step 21) |

We left C4, AMY1 and LPA out. They are not in the authors' database, and on the fixture's HG002 reads a C4 call picked a haplotype with one RCCX module where HG002 has two (QV 4.6 to the true haplotype), at a quality of 161. A wrong copy number with a high quality is what a second opinion must not give.

## Input

- `${SAMPLE}/aligned/${SAMPLE}_sorted.bam` with its `.bai`, aligned to `REF_FASTA`, the reference the database was built from. Locityper reads the BAM's contigs by their order in the reference.
- The database `setup.sh --locityper-data` built, with its `DONE` (written last). `DONE` names the sha256 of the `.fai` and of the FASTA it was built from. Step 53 and the Nextflow `LOCITYPER` stop before Locityper runs when `DONE` is missing or names another `.fai` or FASTA: a FASTA with the same contigs and other bases is another reference. Hashing a GRCh38 FASTA takes about 10 to 20 seconds.

## Command

```bash
./scripts/53-locityper.sh your_name
```

With `run-all.sh`: `TOOLS=...,locityper`. It is opt-in, so a run lists step 53 only when `TOOLS` names it, and it is skipped for a sample with no BAM or without the database. In the Nextflow pipeline: `locityper` in `--tools` with `--locityper_data` (process `LOCITYPER`, for each sample with a BAM).

`locityper preproc` measures the sample's read depth, insert size and error profile on a background region, by default Locityper's own for GRCh38 (chr17:72,062,001-76,562,000). `LOCITYPER_BG_REGION` (bash) or `--locityper_bg_region` (Nextflow) picks another, for a reference without that region.

## How the table is made

`og locityper report` reads `gt/loci/<locus>/res.json.gz` and writes one row per locus. A locus Locityper did not finish reads "not called", with Locityper's exit code when it stopped. The Nextflow `LOCITYPER` task requests 32 GiB on its first attempt. If it exits with 137 or 143, Nextflow doubles the memory for one retry, up to `--max_memory`. The standalone script gives the container 24 GiB by default. Set `LOCITYPER_MEM` in GiB to change the limit. It writes the exit code to the table if Locityper stops.

The filter is the one the authors used for their HLA and KIR benchmark (Zenodo 15879519, README): a call passes with no Locityper warning, a weighted distance of 30 or less, and fewer than 1000 or fewer than 20% unexplained reads. A call whose result gives no read counts fails it, and its `total_reads` and `unexplained_reads` read `.`. The weighted distance is the edit distance from the call to the other likely genotypes, weighted by their probability: a high value means the reads fit very different genotypes about as well.

The authors set that filter on HLA and KIR genes only, so the `filter` column reads pass or fail only at a locus whose name starts with `HLA-` or `KIR` (HLA-DRB1, HLA-DQB1 and KIR here). At any other locus, CYP2D6 and FCGR here, it reads `uncalibrated`: nobody has measured what a pass means there, so the table never shows one. The `reason` column then says what the rule alone gives, for example `the authors calibrated this filter on HLA and KIR loci only; by its rule alone it passes`, or `... it fails:` with the reasons. A locus of your own list (`LOCITYPER_LOCI`) follows the same rule by its name. The reports count only `pass` rows as passing.

At HLA and KIR the cut of 30 is also older than the distance it is applied to. The authors' results came from Locityper 0.17.3, where the weighted distance was a Jaccard distance between sets of minimizers (the Zenodo README). Locityper 1.7.0 changed the estimate, and the 1.7.15 this step runs gives it as an edit distance (`dist_type` `edit` in `res.json.gz`), from the alignments `locityper augment` writes. So a pass there is the authors' rule applied to a newer measure, not a result they benchmarked.

Locityper names haplotypes of panel people, such as `HG00733.1`, not alleles. The two callers are shown side by side and not compared: an allele name from T1K and a panel haplotype are not the same kind of answer.

## Output

```
${SAMPLE}/locityper/
├── ${SAMPLE}_locityper.tsv     # one row per locus: the two haplotypes, quality, reads, filter
├── ${SAMPLE}_locityper.log     # Locityper's log
└── work/
    ├── preproc/                # the sample's depth, insert size and error profile
    └── gt/loci/<locus>/res.json.gz
```

Columns: `locus`, `region`, `status`, `genotype`, `haplotype_1`, `haplotype_2`, `quality` (Phred), `total_reads`, `unexplained_reads`, `weighted_distance`, `warnings`, `filter` (`pass`, `fail`, `uncalibrated` outside HLA and KIR, or `.` when not called), `reason`.

Both reports carry a section "Locityper Second Opinion at Hard Loci" in the medicines chapter: per locus Locityper's call with its filter, and the primary caller's call.

## How it was checked

The image test (`tests/smoke/locityper.sh`, the `LOCITYPER_IMAGE` row of `tests/smoke/commands.tsv`) repeats, inside the image, the Locityper commands that `setup.sh --locityper-data` and step 53 run (the database build, `preproc` and `genotype`) on the fixture's GIAB HG002 reads at HLA-DRB1, HLA-DQB1 and CYP2D6. It does not run `setup.sh` or `scripts/53-locityper.sh` themselves. The panel holds HG002's own two assembled haplotypes, which are the truth. Both called haplotypes at each locus must match them at QV 20 or more (one difference per 100 bases or fewer), aligned with `locityper align`. That QV measures how close each called haplotype is to HG002's true one; it is not the `quality` column, Locityper's own genotype quality.

The red control takes out of the panel HG002's haplotypes and every other haplotype within QV 20 of them, rebuilds the database and genotypes again; the same check must then fail at every locus. Leaving HG002 out with `--leave-out` is not enough: other people in the panel carry near copies of HG002's haplotypes, and the call stays close.

The same row runs the shipped `og locityper report` (`bin/og`, built by `scripts/setup.sh --og`) in the image on that run's own `res.json.gz` files: every locus must come back called, with a quality, its reads and a weighted distance. Its red control removes CYP2D6's `success` file, and CYP2D6 must then read "not called".

On the fixture in two CI runs, CYP2D6 and HLA-DQB1 came back as HG002's own two haplotypes. HLA-DRB1 came back at QV 49.9 to both of HG002's haplotypes (one base in about 98 kb): in one run one of HG002's own plus a near copy of the other, in the other two near copies. Locityper's own quality moved between the two runs (HLA-DQB1 7.8 and 5.4, HLA-DRB1 8.5 and 6.1, CYP2D6 18.7 and 28.8) and was below 20 at both HLA loci even where the call is exact. That quality is on the Phred scale (20 means a 1% chance that another genotype is right, 10 a 10% chance), and near-identical panel haplotypes compete for it; a low value there does not mean a wrong call.

## Runtime

The fixture's three loci took about 5 minutes to build and 8 minutes to augment on an Apple Silicon Mac under x86 emulation. We have not measured a whole genome yet.

## Notes

- A second opinion, not a diagnosis, and not used by PharmCAT or any other step.
- A fail does not make the primary call wrong, and a pass does not make it right: look at both and at the reads.
- The panel is 232 people. A haplotype not in it can only be called as its nearest panel haplotype.
- When Locityper is killed (exit 137, as for memory, or 143), `scripts/53-locityper.sh` still writes the table, with the loci it did not finish as "not called", and then exits with that code and an `ERROR` line, so you, or a script that runs it, see the step fail. After an exit 137, run it again with a higher `LOCITYPER_MEM` (in GiB, at most what the container engine has). `run-all.sh` does not run this script: it runs step 53 as the Nextflow `LOCITYPER` task, which retries such a kill once with twice the memory, up to `--max_memory`.

## Sources

- Prodanov T, et al. Nat Genet 2025. PMID 41107551, doi 10.1038/s41588-025-02362-4 (read 2026-11-03)
- Locityper documentation, https://locityper.vercel.app (read 2026-11-03)
- Locityper authors' databases and benchmark filter, Zenodo record 15879519, https://zenodo.org/records/15879519, CC BY 4.0 (read 2026-11-03)
- HPRC release 2 Minigraph-Cactus GRCh38 VCF, https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/, public domain (read 2026-11-03)
