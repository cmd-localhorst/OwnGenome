# Step 26b: Fine-Grained Ancestry (admixture fractions and a chromosome painting)

## What This Does

Estimates which reference groups your genome is most similar to, as fractions with a bootstrap range, at two levels: continental groups and regional ones (5 and 17 on the default panel, which leaves Oceania out; see [The groups](#the-groups)). It also paints each chromosome: each segment of each of your two copies gets the continental group it is most similar to. Opt-in.

Without the panel the step prints one line and exits 0:

```
Step 26b skipped: no fine-grained ancestry panel at <genome_dir>/reference/ancestry_fine/hgdp1kgp_v2; install it with scripts/setup.sh --ancestry-fine-panel <genome_dir>
```

## Why

[Step 26](26-ancestry.md) names the most similar of five continental groups of the 1000 Genomes Project. It gives no fractions and cannot tell a mix of two groups from a person between them. The methods behind the fractions and the painting of commercial ancestry tests are open; what differs is the reference panel. This step uses an open panel of 80 populations and open tools, so you can see the result and also where it stops being supported.

## Tools

- **bcftools** reads the panel and genotypes the panel's SNVs from your gVCF or VCF.
- **Beagle** 5.5 (Browning et al., AJHG 2021) phases your genotypes against the panel.
- **og ancestry-fine**, OwnGenome's Rust tool, counts each group's allele frequencies, projects your fractions, paints the phased chromosomes and writes the report. `scripts/setup.sh --og` installs it. [How the engines work](#how-the-engines-work) explains the projection, the bootstrap and the painting.

Licences: bcftools is MIT/Expat (GPL when it is built with the GNU Scientific Library), Beagle is GPL-3.0-or-later, and og is GPL-3.0-or-later. The step runs no tool that is licensed for academic use only. The [benchmark](#painting-accuracy-and-runtime) compares og with RFMix and ADMIXTURE, which are licensed for academic use only. Neither of them runs in the step.

## The Reference Panel

gnomAD's HGDP + 1000 Genomes callset (Koenig et al., Genome Research 2024), phased with SHAPEIT5: 4,091 people of 80 populations sequenced to about 30x on GRCh38. It is part of gnomAD's genome data, which gnomAD releases under the [Creative Commons Zero dedication](https://gnomad.broadinstitute.org/policies): open, no access agreement. By default, `setup.sh --ancestry-fine-panel` downloads all 22 autosome BCFs from gnomAD's public bucket (`resources/hgdp_1kg/phased_haplotypes_v2`, about 19 GB total), verifies each file's `crc32c` checksum, keeps the raw downloads in the downloads folder (`OG_DOWNLOADS`; pass `--no-keep-downloads` to remove each chromosome BCF after processing it), and builds the installed panel (about 1.7 GB on disk) from those local files. When `ANCESTRY_FINE_REGIONS` is set, it streams only the requested regions over HTTPS instead of downloading the full BCFs. The installed panel keeps:

- the biallelic SNVs with a minor allele frequency of 5% or more, one per 2 kb (`ANCESTRY_FINE_THIN`), for everyone in the panel: phasing reference and painting reference;
- the people's groups (`samples.tsv`), from gnomAD's metadata of the release;
- after LD pruning (r2 above 0.1 within 500 kb removed, among the unrelated reference people), the SNVs the projection uses, and each group's allele frequencies at both levels;
- Beagle's GRCh38 genetic map (HapMap, lifted from GRCh37). Beagle's server is its only host; when it does not answer, the install takes the Internet Archive's copy of the same file, which has the same pinned sha256.

The bucket reports a crc32c checksum per file. `versions.env` pins the sha256 of those checksums and sizes (`ANCESTRY_FINE_PANEL_SHA256`), and of the metadata and the map, so a file gnomAD replaces stops the install rather than changing the panel silently. A regional install (`ANCESTRY_FINE_REGIONS`) verifies that bucket listing plus the metadata and genetic map sha256 pins, while streaming only the requested slices rather than hashing the full remote BCFs.

### The groups

A group name is ours: a set of reference populations we put together and named, not a nationality. Admixed populations (between continental groups) are in no group and are never a reference: ACB, ASW, CLM, MXL, PEL, PUR, Hazara and Uygur. Related people are no reference either: a person is related when gnomAD's metadata flags it (`sample_filters.all_samples_related`).

**A group needs 10 unrelated reference people.** A regional group with fewer leaves the model: its people are no reference at either level and no painting reference. A continental group leaves with it when none of its regional groups is left. The install log and every report name the groups left out.

Why 10: a group must stand for a population. With fewer than 10 people (20 haplotypes), its allele frequencies are those of a few families, so a fraction would measure how close you are to those families. The painter alone needs much less: one reference haplotype in each continental group.

On hgdp1kgp_v2 this leaves out Oceania only: gnomAD flags 29 of its 30 people as related (second-degree or ambiguous, in three small populations), so it has one unrelated person. The next smallest group, Southern Africa, has 12. gnomAD's metadata says which kind of relative each person has but not with whom, so an unrelated subset of the 30 cannot be chosen from it. An Oceanian ancestry is then spread over the groups that are modelled, and the reports say Oceania is not one of them.

| Continental group | Regional groups (reference populations) |
|---|---|
| Africa | West Africa (YRI, ESN, GWD, MSL, Yoruba, Mandenka); East Africa (LWK, BantuKenya); Central African rainforest (Biaka, Mbuti); Southern Africa (San, BantuSouthAfrica) |
| West Eurasia (Europe, Middle East, North Africa) | Northwestern Europe (CEU, GBR, Orcadian, French); Northeastern Europe (FIN, Russian); Iberia (IBS, Basque); Italy (TSI, Tuscan, BergamoItalian); Sardinia (Sardinian); Caucasus (Adygei); Levant (Druze, Palestinian); Bedouin (Bedouin); North Africa (Mozabite) |
| Central and South Asia | Central and South Asia (GIH, PJL, BEB, STU, ITU, Balochi, Brahui, Makrani, Pathan, Sindhi, Burusho, Kalash) |
| East Asia | East Asia (CHB, CHS, CDX, JPT, KHV, Han, NorthernHan, Japanese, Dai, Daur, Hezhen, Lahu, Miao, Mongolian, Naxi, Oroqen, She, Tu, Tujia, Xibo, Yi, Cambodian); Siberia (Yakut) |
| Americas (Native American) | Americas (Karitiana, Maya, Pima, Surui, Colombian) |
| Oceania | Oceania (Bougainville, PapuanHighlands, PapuanSepik); left out of the model on hgdp1kgp_v2, see above |

Europe, the Middle East and North Africa form one continental group: at that level their populations are not well apart, and a painting with them split flips between them along every European or Middle Eastern genome. The regional level splits them.

`ANCESTRY_FINE_SAMPLE_MAP=<file>` installs a `samples.tsv` of your own (the same six columns) and fits the frequencies again; the panel's genotypes are kept. Your table is used as given, so give every regional group with reference people 10 or more, and every continental group with reference people at least one painting reference, each of them a reference person, and every reference person both groups: the install stops on a table that does not. The painter copies from each continental group's painting references, so a group with none cannot be painted.

The model is fitted again whenever `samples.tsv` changes, so after an update that changes this rule, run `setup.sh --ancestry-fine-panel` once more: it rewrites `samples.tsv` and refits the model, and reuses the panel's genotypes.

### Not in this panel

The Allen Ancient DNA Resource (AADR, release v66.p1, CC0 1.0 on the [Harvard Dataverse](https://doi.org/10.7910/DVN/FFIDCW)) has present-day people of many more regions, Greek and regional Spanish among them. It is not used here: its present-day data are array genotypes on GRCh37 in the packed EIGENSTRAT format, so they need a liftover and a converter no pinned image here has, and they are unphased, so they could not feed the painting. qpAdm models of ancient sources are not part of this step either.

## Docker Images

`BEAGLE_IMAGE`, with `BCFTOOLS_IMAGE`, `OG_IMAGE` and, for the install, `BCFTOOLS_HTTPS_IMAGE` (reads the sample list and, when `ANCESTRY_FINE_REGIONS` is set, streams regions over https; `BCFTOOLS_IMAGE` has no CA certificates). All are pinned in `versions.env`; [Image versions](versions.md) lists the tags. `BEAGLE_IMAGE` and `BCFTOOLS_HTTPS_IMAGE` are `# optional`: `setup.sh --ancestry-fine-panel` pulls them, a plain `setup.sh` does not.

## Input

- VCF from DeepVariant (step 3) and its gVCF beside it: the panel's SNVs are genotyped from the gVCF, so the sites where you match the reference count.
- Without a gVCF, a VCF that holds reference calls (0/0), such as the output of `chip-to-vcf.sh`. A variant-only VCF stops the step: from the sites where you differ from the reference alone, the fractions would lean toward the groups where those alleles are common. The rule: at least one in five of the genotyped panel SNVs must be 0/0.
- One sample per file. The step reads the first sample column only, so a gVCF or VCF that holds more than one stops it, in the script and in the pipeline (keep one with `bcftools view -s <sample>`).
- The panel, installed once: `./scripts/setup.sh --ancestry-fine-panel <genome_dir>`.

## Command

```bash
./scripts/setup.sh --ancestry-fine-panel /path/to/genome_dir   # once
./scripts/26b-ancestry-fine.sh your_name
```

`run-all.sh` runs it in the pipeline whenever the panel is installed (`ancestry_fine` in `--tools`, `--ancestry_fine_panel` set); `ANCESTRY_FINE_DIR=none` skips it. In the Nextflow pipeline the step is `ancestry_fine` in `--tools` with `--ancestry_fine_panel <genome_dir>/reference/ancestry_fine/hgdp1kgp_v2`. Settings: `THREADS` (default 4), `ANCESTRY_FINE_BOOTSTRAP` (replicates, default 100; 0 for none), `ANCESTRY_FINE_DIR` (another panel folder inside the genome directory). `ANCESTRY_FINE_BOOTSTRAP` applies to `26b-ancestry-fine.sh` only: the pipeline, and so `run-all.sh`, always runs 100 replicates.

## What the Script Does Internally

1. Genotypes the panel's SNVs from the gVCF (`bcftools convert --gvcf2vcf`, as step 25 does) and keeps a record only with the panel's two alleles. Both gVCF and VCF inputs keep only `FILTER=PASS` or `.`. LowQual, RefCall and other filtered records stay missing. Unfiltered reference blocks still count as reference. This can lower the genotype and reference counts. The VCF rule requiring one reference call in five uses those filtered counts.
2. Projects your genotypes on each level's reference frequencies with `og ancestry-fine project` and runs the bootstrap replicates.
3. Chooses chromosomes with at least 100 genotyped SNVs spanning at least 5 cM.
4. Phases those chromosomes with Beagle against the panel (`impute=false`, `seed=1`).
5. Paints them with `og ancestry-fine paint` against 200 unrelated reference people per continental group at most, taken in turn from each population (`ANCESTRY_FINE_PAINT_PER_GROUP` at install, at least 10: a lower cap stops the install, since it would undo the minimum of 10 reference people per group). [The painting](#the-painting) explains the model. It writes `work/paint/<chrom>.msp.tsv` and `work/paint/params.tsv`. A chromosome it cannot read (its phased file, panel or map missing or broken, a panel or phased file of another chromosome, a map with no marker, or no SNV shared with the panel) goes to `work/paint/failed.txt` with the reason in the log, and the others are still painted; the reports list it as not painted.
6. Writes the outputs below.

The Nextflow module (`modules/local/ancestry_fine`) runs five processes. The end-to-end case compares its fractions and painting with the Bash step.

## How the Engines Work

### The fractions

At install, `og ancestry-fine freqs` counts each group's allele frequency at every SNV of the model, from the group's reference people, and clamps it to between 0.00001 and 0.99999. Supervised ADMIXTURE climbs to the same answer when every reference person's group is given. Its likelihood then splits into one binomial per group and SNV, and the maximum of each is the group's sample frequency. og counts it exactly.

At run time, `og ancestry-fine project` finds the fractions (one per group, each 0 or more, adding up to 1) that make your genotypes most likely, with the group frequencies fixed. At each SNV, each of your two copies carries the counted allele with a probability equal to the sum of each fraction times that group's frequency. The log-likelihood of that model is concave in the fractions, so every local maximum is the global one, and any solver that converges finds it. The maximum is unique as long as no group's frequencies at your SNVs are an exact linear combination of the other groups' (a sum of their frequencies, each times a number that may be negative). It is the model `admixture -P` fits, so the answer matches ADMIXTURE's up to where ADMIXTURE stops. og climbs with EM steps sped up by SQUAREM (Varadhan and Roland 2008), and never takes a step that lowers the likelihood. It stops when no fraction moves by more than 1e-9, then checks the conditions that hold only at the maximum (Karush-Kuhn-Tucker). If they fail, the step stops with an error, so a fit that stopped short is never reported. In the benchmark, og's continental fractions had the same mean error to the truth as ADMIXTURE `-P`'s, to three decimals, in all five scenarios.

### The bootstrap range

Each replicate cuts the genotyped SNVs into blocks of 5 cM on the genetic map. The blocks are cut per chromosome, so no block holds two chromosomes. The replicate draws as many blocks as there are, with replacement. It also draws each group's reference people again, with replacement, and counts the group frequencies again from them. So the range holds the uncertainty of the frequencies as well as that of your genotypes. Each replicate has its own random stream from a fixed seed, so a rerun gives the same range with any number of threads. The step runs 100 replicates by default.

### The painting

`og ancestry-fine paint` uses a model on two levels:

1. For each continental group alone, a copying model over that group's reference haplotypes gives each site's evidence for the group. It is the Li and Stephens model as Browning, Waples and Browning published it for FLARE (AJHG 2023). The copied haplotype jumps at a rate of 4 Ne / n per Morgan (Ne 10,000, n the group's reference haplotypes). Each site differs from the copied allele with a chance of 0.01. It reads the chromosome in both directions.
2. An ancestry model over the groups calls each site's group from that evidence. Ancestry changes come at a rate T per Morgan. The evidence is weighted by 0.2, because neighbouring sites copied from one reference haplotype are not independent evidence. The group proportions start at the continental fractions of the projection. A group with a fraction of 0 is raised to 0.000001, and the proportions are scaled to add up to 1 again, so the painter can still call that group. The proportions then stay fixed. Only T is fitted, from a start of 10, by up to 5 rounds of expectation-maximisation over all the painted chromosomes. Each site gets the group with the highest posterior.

The fitted parameters go to `work/paint/params.tsv`. The sums are taken in a fixed order, so any number of threads gives the same output.

**Why this model.** FLARE has a single model whose state is the group and the copied haplotype together. That model broke unadmixed genomes into many stretches, because a few sites where another group's haplotype matches better buy an ancestry change. The two levels keep the copying inside each group, so a change of copied haplotype never costs an ancestry change. RFMix, which this step used at first, is a classifier instead: random forests trained on people it simulates from the reference people, smoothed along the chromosome. To train, it sets aside `floor(n / 10) + 1` reference people of each group, so a small group loses part of its reference. The copying model needs no training set: every reference haplotype stays a reference. Its few parameters each have a meaning, the one it fits (T) is fitted on your own genome, and all of them are written out.

## Output

| File | Contents |
|---|---|
| `ancestry_fine/${SAMPLE}_ancestry_fine.tsv` | one row per group: `level` (`continent`, `region`, or `painting` for the share of the painted genome), `code`, `group`, `fraction`, `se` (bootstrap standard error), `low` and `high` (2.5 and 97.5 percentiles of the bootstrap). Also a `left_out` row for each group the model leaves out, and a `not_painted` row (reason `painting failed`) for each chromosome the painting failed on, both with `.` in the number columns |
| `ancestry_fine/${SAMPLE}_painting.bed` | the painting: chromosome, start, end, haplotype (1 or 2), continental group code |
| `ancestry_fine/${SAMPLE}_painting.png` | chromosomes 1 to 22 to scale, two bars each, coloured by continental group; grey is not painted |
| `ancestry_fine/${SAMPLE}_ancestry_fine.txt` | the same in plain text, with what it means |
| `ancestry_fine/work/` | the genotypes, the fractions and their fit, the phased haplotypes, and the painting (`paint/`) |

The HTML and text reports have a section with the fractions, the painted shares and the picture.

## Runtime

End-to-end timings in CI on the reduced panel (the fixture's slices plus chr22:20-35 Mb), on GitHub's 4-CPU runner, from the e2e case of November 2026.

| Part | Time | Notes |
|---|---|---|
| `setup.sh --ancestry-fine-panel` on that panel | 1 min 8 s | 7,789 SNVs of 4,089 people, 1,003 of them in the model (from 2,866 reference people), 835 painting references |
| The step on the fixture's slices from a gVCF (no chromosome long enough to paint) | 3 s | 2,136 panel SNVs genotyped, 100 bootstrap replicates |
| The step with the painting of chr22:20-35 Mb | 18 s | 100 bootstrap replicates (about 5 s), Beagle phasing (about 11 s), painting with 1,670 reference haplotypes (under 1 s) |
| The same through the Nextflow pipeline, with the HTML report | 47 s | about 25 s of it is Nextflow starting |

### On a whole genome

One run of the step on the whole-genome gVCF of DeepVariant 1.6.1's public case study (GIAB's HG003), against the full panel, with `THREADS=4`. The panel has 1,012,613 SNVs, 111,071 of them in the model, and 835 painting references. The host was a shared x86-64 Linux machine, in November 2026. Peak memory is the peak resident memory of the tool's process.

| Part | Time | Peak memory |
|---|---|---|
| Genotyping the panel's SNVs from the gVCF | 1 min 30 s | |
| `og ancestry-fine project`, 100 bootstrap replicates | 4 min 45 s to 5 min 6 s | 234 MiB |
| Beagle phasing of the 22 chromosomes | 10 min 53 s | 1.9 GB |
| `og ancestry-fine paint`: 984,558 SNVs, 1,670 reference haplotypes, 5 rounds of fitting | 29 to 31 s | 647 MiB |
| The whole step | 18 min | 1.9 GB (Beagle) |

The step wrote 13 MB. `setup.sh --ancestry-fine-panel` took 73 minutes. It stores the panel in 1.7 GB and keeps gnomAD's 22 panel files, 19 GB, in the downloads folder, unless setup runs with `--no-keep-downloads`. On nine simulated whole genomes painted at weight 0.2, one per genome, the painting took 28 to 84 seconds with 4 threads on the shared host, and peaked at 628 to 640 MiB.

### Painting accuracy and runtime

The benchmark used five simulated genomes per scenario, covering chromosomes 9, 15, and 21. Both engines painted with the same references from a panel capped at 200 per group. The simulator used a fixed set of 19 held-out people who each project at least 99% to their own continental group. Three are Karitiana or Surui references for the Americas, and each of the other groups contributes four. The held-out people were removed from the phasing panel, painting map, and frequency model.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9981 | 0.9927 | 0.9988 | 0.9954 | 14 | 2663 | 140 | 1280 |
| S1 | 0.9614 | 0.9657 | 0.9704 | 0.9738 | 17 | 2850 | 207 | 1287 |
| S2 | 0.8764 | 0.8983 | 0.8829 | 0.9004 | 22 | 2779 | 216 | 1309 |
| S3 | 0.7227 | 0.6267 | 0.7469 | 0.6618 | 15 | 2123 | 182 | 1272 |
| S4 | 0.7817 | 0.6622 | 0.8049 | 0.6899 | 9 | 2880 | 206 | 1280 |

In base-pair accuracy on these genomes, og scored higher than RFMix on unadmixed genomes (S0, 0.9981 vs 0.9927) and on S3 (0.7227 vs 0.6267) and S4 (0.7817 vs 0.6622). og was slightly behind on recent two-way admixture (S1, 0.9614 vs 0.9657) and behind on recent three-way admixture (S2, 0.8764 vs 0.8983). For the recent mixes (S1 and S2), painting took about 20 seconds per genome and peaked at about 200 MB for og, compared with about 47 minutes and 1.3 GB for RFMix. Across all five scenarios, the range was 9 to 22 seconds and 140 to 216 MiB for og, and 35 to 48 minutes and 1,272 to 1,309 MiB for RFMix. The 1.1 follow-up will work on the gap in recent three-way admixture. These times and peaks cover the three benchmark chromosomes. On a whole genome, the painting takes 28 to 84 seconds and peaks at about 650 MiB ([On a whole genome](#on-a-whole-genome)).

The table comes from the seeds that the painter's evidence weight (0.2) was chosen on. On five new genomes per scenario, made with other seeds, og scored 0.9718 in S0, 0.9453 in S1, 0.8660 in S2, 0.7137 in S3 and 0.8126 in S4. In S0, RFMix painted all five new genomes without an error (1.0000). On one unadmixed Native American genome, og painted one of the two copies East Asian on 13% of the bases of the three benchmark chromosomes (accuracy 0.8723). On all 22 chromosomes, the same genome scored 0.9756, and the five new unadmixed genomes together scored 0.9939. Between the two seed sets, og's score changed by 0.026 in S0, 0.016 in S1, 0.010 in S2, 0.009 in S3 and 0.031 in S4. RFMix was run on the new seeds in S0 only. The [ancestry engine benchmark](https://github.com/GeiserX/OwnGenome/blob/main/docs/research/ancestry-engine-benchmark.md) has the simulation, the scoring, the breakpoint counts and the fraction errors.

## Interpreting Results

- **The fractions** say which reference groups your genome is most similar to, and in what proportion. They are not percentages of your ancestors from a country.
- **The bootstrap range** is how much a fraction moves when the SNVs are resampled. A regional fraction with a wide range is not supported by the data; read it as "somewhere in this range", never as one exact percentage.
- **The two levels** are two answers to one question. When the regional fractions inside West Eurasia add up to the continental one, the regional split is how the step divides it, not a second measurement.
- **The painting** shows where along each chromosome each continental group is most similar. A short segment of another group can be a real recent ancestor or noise; long segments are the stronger evidence.

## Limitations

- A label such as Iberia is a cluster we name after the reference populations in it, not a nationality or an ethnicity.
- Continental-level similarity is well supported. Country-level similarity is supported only where the panel has that country and its neighbours are genetically apart. Below that the step says little.
- Splits within Iberia are weak for every method; the panel has IBS (Spanish) and Basque only.
- Greek and Southern Italian ancestry overlap, and the panel has no Greek population at all: a Greek genome is described with Italy, the Levant and the Caucasus.
- Groups the panel samples poorly (Native American, North African) are estimated less well. The painting has 70 Native American reference haplotypes and can paint part of a Native American genome as East Asian. One simulated unadmixed Native American genome scored 0.9756 over the 22 autosomes (2.4% of its bases painted wrong). Oceania is not modelled at all on the default panel (see [The groups](#the-groups)).
- A population the panel lacks, Ashkenazi Jewish for one, gets no group of its own: its genomes are described with the nearest groups.
- The panel is small for regional answers. The smallest regional group, Southern Africa, has 12 reference people, and a regional fraction rests on that group's frequencies.
- The painting uses the continental groups only. It cannot say which part of Europe a segment is most similar to.
- A phase switch error in Beagle's phasing swaps your two copies from that point on. It changes which bar a segment is drawn on, not how many copies of each group a site has, so the painted shares hardly move. The fractions do not use the phase at all.
- In recent three-way admixture the painting is less accurate than RFMix's (S2 in the benchmark above).

## Notes

- The e2e case (`tests/e2e/ancestry-fine-grained-1.sh`) checks HG002 from its gVCF, HG002's GIAB genotypes on chr22:20-35 Mb, and a planted person whose first half comes from a Yoruba and second half from a Han Chinese person (both left out of the panel): the planted person must come out near half and half with a painting that switches at the junction. A red control in the same case moves every reference person's label to the next group and checks that the HG002 checks then fail. Three genomes simulated with `og ancestry-fine simulate` from the people left out of the panel are painted and scored against their known truth on chr22:20-35 Mb: Africa and East Asia mixed, West Eurasia and East Asia mixed, and one West Eurasian. Each floor is that genome's own measured score with a margin, so the floors catch a change in og's results on these three genomes and do not bound its accuracy on others. They have three red controls: the first genome against the panel with rotated labels, and the second genome's painting moved 1.5 Mb or over-segmented. The case also checks that Oceania is left out and named, and that og writes its fitted painting parameters for chr22. A two-sample gVCF must stop the step and the Nextflow module with the reason and no fractions.

## Links

- [gnomAD downloads](https://gnomad.broadinstitute.org/downloads), where the HGDP + 1000 Genomes resource is listed, and its [data policy](https://gnomad.broadinstitute.org/policies)
- [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html)
- [FLARE](https://github.com/browning-lab/flare), whose published copying model the painter's first level follows
- [ADMIXTURE](https://dalexander.github.io/admixture/) and [RFMix](https://github.com/slowkoni/rfmix), compared in the benchmark. Step 26b runs neither.
