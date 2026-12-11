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

1. For each continental group alone, a copying model over that group's reference haplotypes gives each site's evidence for the group. It is the Li and Stephens model as Browning, Waples and Browning published it for FLARE (AJHG 2023). The copied haplotype jumps at a rate of 4 Ne / n per Morgan (Ne 10,000, n the haplotypes it copies from). Each site differs from the copied allele with a chance of 0.01. It reads the chromosome in both directions. A group with more reference haplotypes finds a close match by chance more often, so each group is measured on about equal counts. Its haplotypes are sorted by their alleles and dealt in turn into subsets of about the size of the smallest group, and the copying model runs on each subset. The group's evidence is the mean over its subsets. No reference is dropped. The subsets depend only on which haplotypes the group holds, so the order of the panel, the names of its people and which copy of a person is written first change no call.
2. An ancestry model over the groups calls each site's group from that evidence. Ancestry changes come at a rate T per Morgan. The evidence is weighted by 0.2, because neighbouring sites copied from one reference haplotype are not independent evidence. The group proportions start at the continental fractions of the projection. A group with a fraction of 0 is raised to 0.000001, and the proportions are scaled to add up to 1 again, so the painter can still call that group. The proportions then stay fixed. Only T is fitted, from a start of 10, by up to 5 rounds of expectation-maximisation over all the painted chromosomes. Each site gets the group with the highest posterior.

Both levels read distances along the genetic map, with a floor of 0.1 cM per Mb between two sites. Around some centromeres the map is flat: it gives a block of tens of Mb the same cM. Without the floor, neither level could change group inside that block, and one call would decide all of it. The painting's output keeps the map's own cM.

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

End-to-end timings in CI on the reduced panel, on GitHub's 4-CPU runner, from the e2e case of November 2026. The panel then held the fixture's slices plus chr22:20-35 Mb. The case now also holds chr9:36-68 Mb, so its runs take a little longer.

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
| `og ancestry-fine paint`: 984,558 SNVs, 1,670 reference haplotypes, 5 rounds of fitting | 27 to 114 s | 659 to 665 MiB |
| The whole step | 18 min | 1.9 GB (Beagle) |

The step wrote 13 MB. `setup.sh --ancestry-fine-panel` took 73 minutes. It stores the panel in 1.7 GB and keeps gnomAD's 22 panel files, 19 GB, in the downloads folder, unless setup runs with `--no-keep-downloads`. The painting row was measured again for the current painter, in four runs on the same phased genome. They alternated with four runs of the painter before it, with the host at a load average of 6 to 9 on 20 cores. The current painter took 27, 34, 53 and 114 s, and peaked at 659 to 665 MiB. The painter before it took 29, 37, 40 and 42 s, and peaked at 652 to 662 MiB. So the two cost about the same, and the host load moves the time more than the painter does. With the host at a load average near 40, both painters took 13 to 18 minutes for the same painting. The current painter wrote the same output, byte for byte, in every run.

### Painting accuracy and runtime

The benchmark simulates genomes in five scenarios on chromosomes 9, 15, 16 and 21. It builds them from a fixed set of 19 held-out people who each project at least 99% to their own continental group. Three are Karitiana or Surui references for the Americas, and each other group gives four. The held-out people are removed from the phasing panel, the painting map and the frequency model. Both engines paint the same phased genomes with the same references, from a panel capped at 200 per group. The painter was tuned on genomes 1 to 30. The painter and the original floors were fixed before genomes 31 to 40 were generated for the judge run. The table reports the judge results.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9938 | 0.9948 | 0.9954 | 0.9967 | 10 | 508 | 114 | 1269 |
| S1 | 0.9567 | 0.9558 | 0.9654 | 0.9647 | 10 | 500 | 117 | 1234 |
| S2 | 0.9264 | 0.9069 | 0.9269 | 0.9104 | 11 | 507 | 108 | 1227 |
| S3 | 0.7189 | 0.6445 | 0.7511 | 0.6712 | 5 | 374 | 123 | 1219 |
| S4 | 0.8297 | 0.7228 | 0.8423 | 0.7203 | 4 | 372 | 118 | 1238 |

On the held-out judge seeds (genomes 31 to 40), S1 scored 0.9567 in accuracy and 0.9654 in dosage R², below its prior tuning-seed floors (0.9617 and 0.9694). Most of the drop is one stretch: in two S1 genomes (33 and 34), og called the wrong pair of groups across the flat map around chromosome 9's centromere (about 25 Mb, under 1 cM). The painter was kept as is, S1's regression floors are set from the held-out judge score less `max(0.01, 1 jackknife SE)` (0.9464 accuracy and 0.9553 dosage R²), and handling flat-map pericentromeric stretches is tracked for v1.1 in `ROADMAP.md`. In base-pair accuracy, og scored higher than RFMix in every admixed scenario: recent two-way (S1), recent three-way (S2), and the older mixes S3 and S4. RFMix scored higher on unadmixed genomes (S0, 0.9948 against 0.9938). RFMix calls about 2 to 4 times fewer false breakpoints. It also placed each group on the right copy more often in S0 to S2, and its stretch counts are nearer the truth in S0 to S2. Painting the four chromosomes took og 4 to 13 seconds and 108 to 172 MiB per genome. RFMix took 3 to 9 minutes and 1.2 to 1.3 GB. On a whole genome, the painting took 27 to 114 seconds and peaked at about 665 MiB ([On a whole genome](#on-a-whole-genome)).

The painter as first shipped painted one copy of an unadmixed Native American genome East Asian on 13% of its bases. A group with six times more references matched by chance more often. And a flat stretch of the genetic map around chromosome 9's centromere let one call decide 26 Mb. Balanced evidence and the map floor ([The painting](#the-painting)) fixed that genome. The [ancestry engine benchmark](https://github.com/GeiserX/OwnGenome/blob/main/docs/research/ancestry-engine-benchmark.md) has the protocol, both seed sets, the floors, the breakpoint counts and the fraction errors.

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
- Groups the panel samples poorly (Native American, North African) are estimated less well. The painting has 70 Native American reference haplotypes, fewer than any other group. Each group is measured on about equal reference counts. But a Native American population with no reference of its own is still painted from more distant ones. In the benchmark, the six unadmixed Native American genomes scored 0.984 to 0.995 on four chromosomes, where RFMix scored 0.994 to 1.000. Oceania is not modelled at all on the default panel (see [The groups](#the-groups)).
- A population the panel lacks, Ashkenazi Jewish for one, gets no group of its own: its genomes are described with the nearest groups.
- The panel is small for regional answers. The smallest regional group, Southern Africa, has 12 reference people, and a regional fraction rests on that group's frequencies.
- The painting uses the continental groups only. It cannot say which part of Europe a segment is most similar to.
- A phase switch error in Beagle's phasing swaps your two copies from that point on. It changes which bar a segment is drawn on, not how many copies of each group a site has, so the painted shares hardly move. The fractions do not use the phase at all.
- In the benchmark, the painting calls about 2 to 4 times more false breakpoints than RFMix. A short stretch of a second group is weak evidence on its own.
- Around some centromeres the genetic map is flat. The map floor lets the painter change group there, but one call can still decide a block of tens of Mb. In the benchmark, one such call cost an unadmixed East Asian genome about 8% of its bases.

## Notes

- The e2e case (`tests/e2e/ancestry-fine-grained-1.sh`) checks HG002 from its gVCF, HG002's GIAB genotypes on chr22:20-35 Mb, and a planted person whose first half comes from a Yoruba and second half from a Han Chinese person (both left out of the panel): the planted person must come out near half and half with a painting that switches at the junction. A red control in the same case moves every reference person's label to the next group and checks that the HG002 checks then fail. The case builds four genomes with `og ancestry-fine simulate` from the people left out of the panel, and scores their painting of chr22:20-35 Mb against the known truth. They are Africa and East Asia mixed, West Eurasia and East Asia mixed, one West Eurasian, and one Native American. The Native American genome comes from a Surui person, and the panel holds no Karitiana or Surui reference. It is also scored on chr9:36-68 Mb, where the map is flat across the centromere. There the painter before balanced evidence painted it East Asian: it got 0.16 of the block right, and the current painter gets all of it with no false breakpoint. The block also has a ceiling on false breakpoints, because one wrong short call there changes few bases but adds two breakpoints. Each floor is that genome's own measured score with a margin. So the floors catch a change in og's results on these four genomes, and they do not bound its accuracy on others. Four red controls must fail them. They are the first genome against the panel with rotated labels, and the second genome's painting moved 1.5 Mb or over-segmented. The fourth is the Native American genome's painting with four short wrong calls planted on the chr9 block. The earlier painter, run by hand on the Native American genome, fails its chr9 floor. The case also checks that Oceania is left out and named, and that og writes its fitted painting parameters for chr22. A two-sample gVCF must stop the step and the Nextflow module with the reason and no fractions.

## Links

- [gnomAD downloads](https://gnomad.broadinstitute.org/downloads), where the HGDP + 1000 Genomes resource is listed, and its [data policy](https://gnomad.broadinstitute.org/policies)
- [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html)
- [FLARE](https://github.com/browning-lab/flare), whose published copying model the painter's first level follows
- [ADMIXTURE](https://dalexander.github.io/admixture/) and [RFMix](https://github.com/slowkoni/rfmix), compared in the benchmark. Step 26b runs neither.
