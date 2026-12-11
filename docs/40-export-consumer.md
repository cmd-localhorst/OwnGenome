# Step 40: Raw-Data Export (23andMe Layout)

## What This Does

Writes your genotypes at the sites of the 23andMe v5 chip into a file with the layout of a 23andMe raw-data download, and the same sites in the layout of an AncestryDNA download. Both are zipped. Opt-in.

## Why

Genealogy and health services that match relatives or read traits take the raw-data file a chip company gives its customers. A whole genome holds those sites too, but a VCF lists only the places where you differ from the reference, so a file made from it by hand misses most of them. This step reads the gVCF, which also records where you match the reference, so a site where you carry two reference bases gets them, and only a site the calls hold nothing for is `--`.

## Uploading is your decision

The step writes files on this machine and sends nothing anywhere. Uploading one to a service shares your genotypes at up to about 620,000 sites with it. A matching service also shows you to the relatives it finds, and them to you, and those relatives did not choose to be found. Read the service's terms first: who can see your matches, whether law enforcement can search the database, whether the file is used for research, and how to delete it. A genotype file identifies you and your close relatives whatever name you give it. Keep the file as private as the genome itself.

## Tool

- `og consumer export` (this repository, `rust/crates/og-steps`), part of OwnGenome's Rust binary `og` (`scripts/setup.sh --og` builds it; [Rust tools](rust.md)). It walks the gVCF once, reading the BGZF file on up to 4 cores, and runs in `OG_IMAGE`, the stock Ubuntu runtime.

## Docker Image

- `OG_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Data: the site table

`setup.sh --consumer-sites` builds it once into `reference/consumer/23andme_v5_sites_dbsnp<build>.tsv.gz`:

1. The 23andMe v5 site list from [23andme2vcf](https://github.com/arrogantrobot/23andme2vcf) (MIT licence), at the commit `CONSUMER_SITES_COMMIT` and checked against `CONSUMER_SITES_SHA256`: 638,463 sites with their GRCh37 position and reference base.
2. dbSNP's GRCh38 VCF of build `CONSUMER_DBSNP_BUILD` (about 30 GB), checked against `CONSUMER_DBSNP_MD5`. Each rsID takes its GRCh38 position from it, not from a liftover. The download resumes when cut, and stays in the downloads folder (see [The downloads folder](00-reference-setup.md#the-downloads-folder)).
3. UCSC's hg19ToHg38 chain (`reference/liftover/hg19ToHg38.over.chain.gz`, the file step 44 uses, checked against `HG19_TO_HG38_CHAIN_SHA256`), which gives each site's strand. UCSC allows free non-commercial use of the chain by independent researchers and nonprofit organisations; other uses require a commercial licence.

The strand says whether the GRCh37 base reads the same on GRCh38's + strand or as its complement. Some regions are inverted between the two builds. There a site's GRCh38 alleles are the complements of its GRCh37 ones, and when the GRCh37 base and its complement are both dbSNP alleles, the alleles alone cannot tell the strand. rs11249375 is one: G in GRCh37, and C with the alternates G and T in GRCh38, on an inverted block. The alleles alone would say +, because G is a GRCh38 allele, and a G/G genotype would be exported as C/C. Now, when the chain places a site at its dbSNP position, the strand of that chain block is the site's strand, and the GRCh37 base on that strand must be a dbSNP allele. Where the chain places the site elsewhere or nowhere, the alleles decide, but only when exactly one strand fits. chrM sites are +, because both builds use the same chrM sequence.

A site is dropped from the table, with its reason in `reference/consumer/23andme_v5_dropped_dbsnp<build>.tsv`, when it has no rsID (23andMe's own `i` numbers, about 17,800 sites), dbSNP has no SNV for it, dbSNP places it at two positions or on another chromosome, or its strand cannot be told: its GRCh37 base is not a dbSNP allele on the chain block's strand, or, with no chain block at its dbSNP position, on either strand, or on both strands. A site whose GRCh37 base is on the other strand in GRCh38 is written on the GRCh37 strand. A pseudoautosomal site, which dbSNP lists on chrX and chrY, keeps the chromosome of the list. The list numbers its MT sites the way hg19's chrM does, which is one or two bases off the rCRS; the table gives them dbSNP's rCRS position, the same in GRCh37 and GRCh38.

With the pinned list, dbSNP b157 and the pinned chain the table keeps 613,971 sites and drops 24,492: 17,829 with no rsID, 4,408 that are not an SNV in dbSNP, 2,069 that dbSNP merged or withdrew, 167 whose strand cannot be told, and 19 that sit on another chromosome in GRCh38. The chain gives the strand of 613,461 kept sites and the alleles that of 225; the other 285 are on chrM. 692 sites are on the - strand, 179 of them on inverted blocks where the alleles alone would have said +. The build (`og consumer build-sites`) reads dbSNP once, inflating its BGZF blocks on 4 cores, and holds only the list's rsIDs and the matching records in memory. It took about 7.5 minutes in a container limited to 4 cores; the Python build it replaced took about 22 minutes on a 20-core server. The download before it depends on your link to NCBI. All three inputs are checked against their pins, so the table is always the same: `CONSUMER_SITES_TABLE_SHA256` holds the sha256 of its content. `setup.sh --consumer-sites` keeps a table only when it is that build. It builds any other table again in its place, reusing the dbSNP download when the downloads folder still has it, and it fails when its own build differs from the pin. `validate-setup.sh` fails on a table that differs from the pin, and `run-all.sh` runs it first, so `run-all.sh` stops for every sample while such a table is there, even for a run without step 40, until the table is built again or deleted. The failure names both ways out.

The table's second line is `## table_format: 2`. A table built before each site's strand came from the chain has no such line, and it has the same file name, so an install upgraded from an earlier version still has it. That table has the wrong bases at sites on inverted blocks, so step 40 refuses it: the script, the Nextflow module and `og consumer export` all stop and name the fix. Run `./scripts/setup.sh --consumer-sites <genome_dir>` once to build it again. If you do not use step 40, delete the table instead. A raw-data file that an earlier version exported has the wrong bases at those sites: export it again before you upload it anywhere.

## Input

- `${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz` from step 03. A sample with a VCF alone has no gVCF: run step 03 again from the BAM, or give the gVCF of the same calls.
- A gVCF of one sample is read whatever its sample is called. A gVCF of several samples is read only for the column that `--sample` (the sample name) names; when no column has that name, or two do, the step stops and writes nothing. Before, it read the first column, which could be another person's.

## Command

```bash
./scripts/setup.sh --consumer-sites /path/to/genome_dir   # once: about 30 GB download, kept in the downloads folder
./scripts/40-export-consumer.sh your_name male            # or female; the sex is optional
```

With `run-all.sh`: `TOOLS=...,consumer_export` (it is opt-in, so a default run lists it as skipped; without the table it is skipped with the reason, and a run that starts from a VCF with no gVCF beside it is skipped too). In the Nextflow pipeline: `consumer_export` in `--tools` with `--consumer_sites`; the samplesheet's sex is the sex below, and a row without a gVCF is skipped with a warning.

## How each site is read

| The gVCF at the site | Written |
|---|---|
| a confident reference call (`GT 0/0`, a block or a record at the site): `GQ` 20 or more, or no `GQ`, and `FILTER` `PASS`, `.` or `RefCall` | the reference base twice, for example `AA` |
| a weak reference call: `GQ` under 20, or another `FILTER` such as `LowQual` | `--` |
| a variant record at the site, `PASS` | its two bases in alphabetical order, for example `AG` |
| compatible split SNV records at the same position, with all copies called | their combined alternate-allele dosages, for example `CG` for `A>C 1/0` and `A>G 0/1` |
| conflicting records at one position, or a call with a missing copy (`1/.`) | `--` |
| a variant record that did not pass its filter, with a non-reference allele | `--` |
| a no-call (`./.`), no record, or a record that starts before the site and is not a block | `--` |
| inside the bases of a called deletion or a longer allele | `--` |

The quality floor holds for reference answers only, the same floor step 42 (traits) uses: `GQ` 20 reads, `GQ` 19 does not, and a call without `GQ` is read as it is. A reference block with `GQ` 3 has almost no reads behind it, so its `0/0` is not a genotype a chip would report. DeepVariant writes `RefCall` on a candidate it called reference, so that filter keeps its `0/0`. A variant call keeps its bases at any `GQ`. The summary counts the weak calls as `no_call: weak reference call (GQ below 20, or filtered)`.

Then the chip's ploidy rules. With `male`, a chrX or chrY site outside the pseudoautosomal regions (`assets/par_grch38.bed`) gets one letter, and a heterozygous call there is `--`. With `female`, chrY sites are `--`. Without a sex each site keeps the ploidy of its call. A chrM site always gets one letter, and a heteroplasmic call (two bases) is `--`. A site whose strand is `-` in the table gets the complementary bases. A call of three or more alleles at a site stops the step, unless the site is on a female's chrY: a chip file holds one or two letters.

The exporter refuses gVCFs with chromosome lengths that disagree with GRCh38. To call a site inside a reference block that starts before the site, it requires a matching contig length in the gVCF header. Before it writes, the step checks the reference base of every gVCF record that starts at a site against the table. When more than 1% of them (and more than 10) differ, the gVCF is not on GRCh38 or the table is wrong, and the step stops without writing a file.

## Output

| File | Contents |
|---|---|
| `consumer_export/${SAMPLE}_23andme_v5.zip` | `${SAMPLE}_23andme_v5.txt`: a comment header, then `rsid`, `chromosome` (1-22, X, Y, MT), `position` (GRCh37) and `genotype`, tab-separated |
| `consumer_export/${SAMPLE}_ancestrydna_layout.zip` | the same sites in the AncestryDNA layout: `rsid`, `chromosome` (1-22, 23 X, 24 Y, 25 the X pseudoautosomal regions, 26 MT), `position`, `allele1`, `allele2`; a no-call is `0 0`, a one-letter site has the letter twice |
| `consumer_export/${SAMPLE}_consumer_export.tsv` | what was written: the site count, how many got a genotype, how many came from reference blocks, and each reason for a `--` with its count |

The header says the file was written by this pipeline from sequencing calls, not by 23andMe or AncestryDNA. Before zipping, the step reads both files back with a strict reader (`og consumer check`): the column header, the column count, an rsID, a chromosome and a position on every row, a genotype of one or two of `A`, `C`, `G`, `T` or `--`, one letter only on X, Y and MT, rows in chromosome and position order, each rsID once, plain ASCII with Unix line ends. A file that fails stops the step and leaves both `.txt` files unzipped in the folder to look at.

Each zip dates its file with the day of the export (`--date YYYY-MM-DD`, else `SOURCE_DATE_EPOCH`, else today in UTC) at midnight, so the same gVCF, table and day give the same bytes.

Both reports (step 24 and `generate-report.sh`) show the counts and the file names.

## Runtime

On the CI fixture (the gVCF of the fixture's 15 regions, the 7,623 sites the CI table then had) the step took under one second, container start included (e2e run 38664867748). It is not measured on a whole genome. The step reads the gVCF from start to end once, inflating its BGZF blocks on up to 4 cores, so the time grows with the size of the gVCF. Memory holds the site table (about 620,000 rows, 15 MB) and the compressed bytes of one file at a time: each file is checked and deflated line by line as it is made. On a synthetic gVCF of the size a 30x genome gives (552 MB compressed, 32 million records over every chromosome) with a table of 617,044 sites, it took about 2 seconds and at most 43 MB of memory in a Linux container on 4 cores; the Python it replaced took 30 seconds and 660 MB on the same files, and wrote the same rows.

## Notes

- The AncestryDNA file has the 23andMe v5 sites, not the sites of an AncestryDNA chip; the two chips share part of their sites. A service that matches on the sites it expects uses the ones the files have in common.
- The 23andMe file has no internal `i` sites and none of the dropped sites, so it has fewer rows than a file from 23andMe.
- In a duplicated region the list's GRCh37 position and dbSNP's GRCh38 position can sit on two different copies. The file then carries the list's position with the genotype read at dbSNP's. On the CI table this is one site of 7,338 off chrM (in SMN1/SMN2), found by the round trip below.
- `scripts/chip-to-vcf.sh` reads both files back. The e2e case `consumer-export-1` does that on the CI fixture, lifts the result to GRCh38 and checks it against the fixture's calls, chrM left out. `chip-to-vcf.sh` treats the MT positions of a 23andMe file as 23andMe numbers them, on hg19's chrM, and moves each one to the rCRS through the chain's chrM block. This file already writes rCRS positions, so `chip-to-vcf.sh` keeps its MT positions when the first line is the one this step writes (`# This data file was generated by OwnGenome`); without that line they would land one or two bases off. The e2e case `chip-mt-1-roundtrip` reads the 23andMe file back and checks that every called chrM site lands on its rCRS position with the fixture's call, and that the same file without that line is moved, as a vendor file is. The AncestryDNA file's MT positions are read as rCRS positions and keep their place.
