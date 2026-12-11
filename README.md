<p align="center">
  <img src="docs/images/banner.svg" alt="OwnGenome banner" width="900"/>
</p>

<h1 align="center">OwnGenome</h1>

<p align="center">
OwnGenome was called Personal-Genome-Pipeline until November 2026.
</p>

<p align="center">
  <strong>Analyze your own whole genome sequencing (WGS) data on consumer hardware.</strong><br>
  No cloud accounts, no subscriptions, no bioinformatics degree required.
</p>

<p align="center">
  <a href="https://github.com/GeiserX/OwnGenome/releases"><img src="https://img.shields.io/github/v/release/GeiserX/OwnGenome?style=flat-square" alt="Release"></a>
  <a href="https://github.com/GeiserX/OwnGenome/actions/workflows/lint.yml"><img src="https://img.shields.io/github/actions/workflow/status/GeiserX/OwnGenome/lint.yml?style=flat-square&label=CI" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/github/license/GeiserX/OwnGenome?style=flat-square" alt="License"></a>
  <a href="https://github.com/GeiserX/OwnGenome/stargazers"><img src="https://img.shields.io/github/stars/GeiserX/OwnGenome?style=flat-square&logo=github" alt="GitHub Stars"></a>
  <a href="https://owndata.club/projects/owngenome/"><img src="https://owndata.club/assets/badge/member.svg" alt="Member of OwnDataClub"></a>
</p>

This pipeline takes raw sequencing data (FASTQ/BAM/VCF) from any vendor and runs the [analysis steps of a default run](https://geiserx.github.io/OwnGenome/pipeline-overview/#what-a-default-run-covers) to produce a full genomic profile: variant calling, pharmacogenomics, structural variants, cancer predisposition screening, polygenic risk scores, ancestry estimation, telomere length, mitochondrial analysis, and more. Everything runs locally in Docker containers, each with a hard memory limit.

**Time:** about 21 h per sample from FASTQ on a 16-thread server, measured; plan for more than a day on 8 CPUs ([runtime](https://geiserx.github.io/OwnGenome/hardware-requirements/#runtime-per-step)) | **Disk:** 500 GB per sample from a BAM, about 700 GB from FASTQ | **Cost:** Free (you just need your data)

## Features

- Takes FASTQ, BAM, VCF or Illumina ORA from any vendor (Nebula, Dante Labs, Sequencing.com, Novogene, DRAGEN), plus long reads from Nanopore and PacBio HiFi.
- Calls SNPs and indels with DeepVariant, and structural and copy number variants with Manta, Delly and CNVpytor merged into a consensus.
- Screens ClinVar and runs CPSR cancer predisposition panels, VEP annotation with CADD, SpliceAI, REVEL and AlphaMissense, and slivar prioritization.
- Pharmacogenomics with PharmCAT, pypgx (29 genes, 13 of them with copy number from the BAM, so gene deletions, duplications and hybrid genes) and CPIC drug recommendations. PharmCAT gets T1K's HLA types, and a CYP2D6 call only when pypgx and Cyrius (opt-in, non-commercial licence) agree.
- Repeat expansions, HLA typing (KIR opt-in), SMN1/SMN2 copy number and, from short reads, CYP21A2 with its 30 kb deletion and pseudogene conversions (opt-in, step 35), and from PacBio HiFi reads HBA1/HBA2, CYP21A2, GBA1, PMS2, STRC, NCF1 and OTOA with Paraphase (opt-in), telomere length, mitochondrial haplogroup, heteroplasmy and an mtDNA contamination check, Y-chromosome haplogroup (opt-in), mosaic loss of chrY or chrX with its uncertainty, ROH, ancestry, admixture fractions with a chromosome painting (opt-in) and polygenic risk scores, and the blood group antigens (ABO, Rh, Kell, Duffy, Kidd and the other systems, opt-in).
- A raw-data file in the 23andMe layout from your genome (opt-in step 40), for genealogy and health services that read chip files. The pipeline writes it; uploading it is up to you.
- A traits panel: lactase persistence, caffeine, alcohol flush, bitter taste, earwax, APOE and other replicated variants, read from the gVCF, each with the primary paper it comes from.
- Every tool runs in a Docker container with a hard memory limit and no network; CPU is a hard cap in the single-step scripts and a Docker share in the pipeline ([a shared host](https://geiserx.github.io/OwnGenome/hardware-requirements/#a-shared-host)). Each image is pinned by tag or digest in `versions.env`. The opt-in Cyrius is installed once by `setup.sh --cyrius` from PyPI, every file checked against its hash, and then runs offline too. No script uploads your data; [a few steps download public files](https://geiserx.github.io/OwnGenome/why-local/#network-calls-during-a-run) during a run.
- One Nextflow DSL2 pipeline from FASTQ, BAM or VCF to the report, and every step also as a bash script you can run on its own.
- Optional family analysis of two or more processed relatives (step 38, a pedigree file): a GLnexus joint call, a somalier check that the samples are the people the pedigree says, which allele a child got from each parent, de novo candidates with both parents, and compound heterozygotes in trans or in cis ([multi-sample](https://geiserx.github.io/OwnGenome/multi-sample/#family-analysis-step-38-opt-in)).
- Optional couple carrier screen for two partners of the pedigree (step 39): the recessive genes where both carry a change (ClinVar hits, deletions, SMN1 copy loss, FMR1 and FXN repeats) with the chance for a child, the X-linked findings, and what the screen does not see ([step 39](https://geiserx.github.io/OwnGenome/39-couple/)).
- On the live site, a page per family: a pedigree where each sequenced person opens their own page, the couple screen, who is related how as a grid, each child's stretches painted by parent, the de novo and compound-het candidates, and the members' medicines genes and haplogroups side by side ([family page](https://geiserx.github.io/OwnGenome/multi-sample/#on-the-live-site)).
- Ends in an HTML report and a MultiQC summary. Alternative callers (GATK, FreeBayes, Strelka2, Octopus, BWA-MEM2, TIDDIT, GRIDSS) are there for benchmarking.

## Quick start

### Before you begin

The machine needs these before the first command:

- **Docker** 20.10 or later, running. On a Mac or on Windows that is Docker Desktop.
- **bash** 4.4 or later. Linux has it. A Mac ships bash 3.2, so install a newer one with Homebrew.
- **Java** 17 or later and **Nextflow**, the release that `NEXTFLOW_VERSION` in `versions.env` pins. `run-all.sh` starts the Nextflow pipeline, so a full run needs both.
- **RAM:** 16 GB at least, 32 GB recommended. A 16 GB machine needs swap for step 25 ([step 25, Memory](https://geiserx.github.io/OwnGenome/25-prs/#memory)).
- **Disk:** 500 GB free per sample from a BAM, about 700 GB from FASTQ, on the disk that holds `GENOME_DIR` ([disk](https://geiserx.github.io/OwnGenome/hardware-requirements/#disk-space-breakdown)).

[Install the requirements](https://geiserx.github.io/OwnGenome/getting-started/#install-the-requirements) has the commands in order for Linux, an Intel Mac, an Apple Silicon Mac and Windows with WSL2, and one check that all four are in place.

### Run

Put the reads at `$GENOME_DIR/<sample>/fastq/<sample>_R1.fastq.gz` and `_R2.fastq.gz` (a BAM or a VCF works too), then:

```bash
git clone https://github.com/GeiserX/OwnGenome.git && cd OwnGenome
git checkout "$(git tag --list 'v[0-9]*' --sort=-v:refname | head -n 1)"   # the newest release
export GENOME_DIR=/path/to/your/data SAMPLE=your_name
./scripts/setup.sh $GENOME_DIR          # the GRCh38 reference, ClinVar, the images and og, once
./scripts/validate-setup.sh $SAMPLE
./scripts/run-all.sh $SAMPLE male       # or female
```

`scripts/setup.sh` and `scripts/validate-setup.sh` are deprecated compatibility
commands supported throughout 1.x. After installing `og`, use
`bin/og setup install` and `bin/og setup check` for new commands.


On a release tag, `setup.sh` downloads that release's `og` binaries. On `main` it builds `og` in a container instead, which takes longer. A rerun of `run-all.sh` reuses every finished step. [Full run](https://geiserx.github.io/OwnGenome/getting-started/#full-run) has the switches, and each step also runs on its own as a script. Optional databases are in [reference setup](https://geiserx.github.io/OwnGenome/00-reference-setup/). Try a small public dataset with the [quick test](https://geiserx.github.io/OwnGenome/quick-test/).

## Documentation

The full documentation is at **https://geiserx.github.io/OwnGenome/**, one page per pipeline step included.

- [Getting started](https://geiserx.github.io/OwnGenome/getting-started/): prerequisites, the install steps for each platform, platform notes (macOS, WSL2, Unraid), the full run with `run-all.sh` and its switches, the FASTQ, BAM, VCF and ORA entry paths step by step, directory layout
- [Upgrading](UPGRADING.md): what changed in each major release, and every step to move an install to it
- [Quick test](https://geiserx.github.io/OwnGenome/quick-test/): verify the setup on public data before your own
- [Hardware and storage requirements](https://geiserx.github.io/OwnGenome/hardware-requirements/): download sizes, per-step runtime, memory and disk figures
- [Reference data setup](https://geiserx.github.io/OwnGenome/00-reference-setup/): the GRCh38 reference (the no-ALT analysis set) and every database
- [Realigning after a reference change](https://geiserx.github.io/OwnGenome/realignment/): moving a BAM aligned to another GRCh38 file onto the pipeline's reference
- [Vendor compatibility guide](https://geiserx.github.io/OwnGenome/vendor-guide/): what each provider delivers and how to get it
- [Pipeline overview](https://geiserx.github.io/OwnGenome/pipeline-overview/): every step with its tool and image, which ones a default run includes, and the page for each step
- [Nextflow](https://geiserx.github.io/OwnGenome/nextflow/): the workflow runner, parallel steps and resume
- [Watch a run live](https://geiserx.github.io/OwnGenome/live-site/): each genome as a report that leads with what to take to a doctor, a page per finding, a report per family, and a folded timeline of the steps at the end of each report, behind a password. The [demo](https://geiserx.github.io/OwnGenome/demo/) replays an invented run
- [Interpreting your results](https://geiserx.github.io/OwnGenome/interpreting-results/): what each report means and what to do with it
- [Multi-sample comparison](https://geiserx.github.io/OwnGenome/multi-sample/): partners, siblings, parents
- [Long-read guide](https://geiserx.github.io/OwnGenome/long-read-guide/): Nanopore and PacBio HiFi
- [WES guide](https://geiserx.github.io/OwnGenome/wes-guide/): whole exome input
- [Chip data guide](https://geiserx.github.io/OwnGenome/chip-data-guide/): 23andMe, MyHeritage and AncestryDNA files
- [Variant caller benchmarking](https://geiserx.github.io/OwnGenome/benchmarking/): the alternative callers compared
- [HG002 variant-calling accuracy](docs/accuracy.md) for short reads on GRCh38
- [Common issues and FAQ](https://geiserx.github.io/OwnGenome/faq/) and [Troubleshooting](https://geiserx.github.io/OwnGenome/troubleshooting/)
- [Lessons learned](https://geiserx.github.io/OwnGenome/lessons-learned/), [Tool selection rationale](https://geiserx.github.io/OwnGenome/tool-rationale/), [Glossary](https://geiserx.github.io/OwnGenome/glossary/), [Resources](https://geiserx.github.io/OwnGenome/resources/)
- [Why run locally?](https://geiserx.github.io/OwnGenome/why-local/): cost comparison, privacy and security
- [Contributing](CONTRIBUTING.md): each step is a standalone script with its own page

## Disclaimer

This pipeline is for **educational and research purposes only**. It is not a medical device and has not been clinically validated. Genomic findings should always be discussed with a qualified healthcare professional before making any medical decisions. The authors are not responsible for any actions taken based on pipeline output.

Your genome data is sensitive personal information. This pipeline runs locally and no script uploads it. The only exceptions are your choice: step 14 prepares files for an imputation server and step 40 a raw-data file for genealogy services, and sending them there is up to you. Keep your data secure. A neutral sample name removes the metadata that names you; it does not anonymise the data, because genotype files (VCF, gVCF, BAM, CRAM) can identify you and your relatives through genealogy databases. [Before you share outputs](https://geiserx.github.io/OwnGenome/nextflow/#before-you-share-outputs) lists what the outputs carry.

## License

[GPL-3.0-or-later](LICENSE). OwnGenome is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. Contributions come in under the same terms ([CONTRIBUTING.md](CONTRIBUTING.md#license)).

Some data files the repository ships come from third parties, under their own terms. [NOTICE](NOTICE) lists them, and [assets/SOURCES.tsv](assets/SOURCES.tsv) records the source, version and licence of every data file under `assets/`. The Lint check fails on a data file with no row there.
