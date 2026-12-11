# Look Up a Variant, an rsID or a Gene

## What This Does

Answers "what is my genotype at rs4988235?", "what do I have at chr2:135851076?" or "what do I carry in CFTR?" from the files the pipeline already wrote. You do not open a VCF by hand.

- **A site** (an rsID or a GRCh38 position): your genotype from the gVCF of [step 3](03-variant-calling.md), its read depth and genotype quality, and, when you carry a variant there, its gene, consequence, ClinVar significance and gnomAD frequency from the annotated VCF of [step 13](13-vep-annotation.md).
- **A gene**: variants from the annotated VCF when available, with the same details. Otherwise, lookup lists variants from the selected gVCF or variant VCF and omits consequence, ClinVar and gnomAD annotations. Lookup counts usable genotypes across the gene from the selected gVCF or variant VCF.
- Both end with what the reports already say about the gene or the rsID: PharmCAT and CPIC, the ClinVar screen, the couple carrier screen, the traits panel and every other section of `summary.json` that names it. A ClinVar hit names its rsIDs when step 13 ran (VEP's `Existing_variation`), so an rsID query finds the hit too.
- To find which sections name a gene or rsID without reading the genome, use the list the HTML report closes with, or the search box on the live site. Both come from `<sample>_search_index.json` ([HTML report](24-html-report.md)), built with the same rule as the "in the reports" part here, so the two find the same sections. The index also holds the genes of steps 23 and 31 from their tables, which `summary.json` only counts.

## Why

Most questions about a genome are about one variant or one gene, often one a doctor, a paper or a relative named. The answer sits in two large compressed VCFs, and reading them right is easy to get wrong: a variant-only VCF has no line where you match the reference, so "no line" does not mean "reference". The gVCF does have those lines (reference blocks), and the lookup reads it that way.

## Tool

- **`og lookup query`** (OwnGenome's Rust binary, `rust/crates/og-lookup`) finds each query's region and writes the answer, for every query of the command line in one process. It reads an indexed gVCF or annotated VCF through its `.tbi` or `.csi` index, so only the region's blocks are read.

## Docker Image

- `OG_IMAGE`, pinned in `versions.env`; [Image versions](versions.md) lists the tag. `og` is a static binary, so it needs no tool from the image; it needs `./scripts/setup.sh --og` once ([The Rust core](rust.md)). The command adds no image.

## Input

| File | Needed | What it gives |
|---|---|---|
| `${SAMPLE}/vcf/${SAMPLE}.vcf.gz` (step 3) | yes | a variant call at a site |
| `${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz` (step 3) | optional, with a recorded pair, both input indexes, and the reference FASTA index (`.fai`) even for site queries | a variant or a reference genotype at a covered site |
| `${SAMPLE}/vep/${SAMPLE}_annotated.vcf.gz` (step 30) or `_vep.vcf.gz` (step 13) | no | gene, consequence, HGVS, ClinVar, gnomAD of your variants |
| `${SAMPLE}/summary.json` (`generate-report.sh`) | no | what the reports say |
| `reference/consumer/23andme_v5_sites_dbsnp<build>.tsv.gz` (`setup.sh --consumer-sites`) | no | the position of 613,971 rsIDs, also where you match the reference |
| `reference/gencode.v<release>.basic.genes.gtf` (`setup.sh`) | for gene queries | the gene's GRCh38 span |

Lookup requires a `.tbi` or `.csi` index for both files before it can validate the recorded pair. If a file lacks an index or the gVCF lacks a pair record, lookup reads the variant VCF alone and tells you. A reference site absent from the variant VCF then reads as a no call. Restore the matching variant VCF index to validate the companion. If you rebuild either index, verify and record the pair again because the record includes both index checksums. Lookup stops if a recorded pair fails validation. See [Nextflow samplesheet inputs](nextflow.md) for how to record a verified pair.

How an rsID is found, in this order: the consumer site table, then `assets/traits.tsv` and `assets/bloodtype_markers.tsv`, then the ID column and VEP's `Existing_variation` of the annotated VCF. The annotated VCF only holds variants you carry, so an rsID where you match the reference is found only through the site table. If none of them has it, look the rsID up on [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) and ask for its GRCh38 position instead.

## Command

```bash
GENOME_DIR=/path/to/data ./scripts/owngenome-lookup.sh your_name rs4988235
GENOME_DIR=/path/to/data ./scripts/owngenome-lookup.sh your_name chr2:135851076 CFTR   # several queries at once
```

On Nextflow output, which keeps the same per-sample folders, use the output directory as `GENOME_DIR`. When the reference folder is not inside it, point `REF_DIR` at it:

```bash
GENOME_DIR=./results REF_DIR=/path/to/data/reference ./scripts/owngenome-lookup.sh your_name CFTR
```

A position is `chr7:117559590`, `7:117559590` or `chr7:117,559,590`; `chrM` and `chrMT` are the same. A gene is its HGNC symbol as GENCODE names it (`CFTR`).

## Output

The answer is printed; nothing is written beside your results. A made-up example, shortened (the impact, HGVSc and rsID lines are left out):

```text
== rs1001: chr7:250 (GRCh38; from the annotated VCF (a variant called in this sample))
  genotype: C/T (heterozygous; REF C, ALT T)
  evidence: depth 33, genotype quality 40, QUAL 42.5
  variant: chr7:250 C>T C/T (heterozygous)
    gene: GENEA
    consequence: missense_variant
    HGVSp: ENSP1:p.Arg4Cys
    ClinVar (pipeline's ClinVar file): Pathogenic
    ClinVar review status: criteria provided, multiple submitters
    gnomAD genomes AF: 0.0003
  in the reports:
  PharmCAT (step 07):
    - gene=GENEA, diplotype=*1/*2, phenotype=Intermediate
```

How to read the genotype line:

| Genotype line | Meaning |
|---|---|
| `A/A (homozygous reference, inside the reference block ...)` | you match the reference here; the base is shown when the site table or a pipeline table knows it, else `ref/ref` |
| `C/T (heterozygous ...)`, `T/T (homozygous ...)` | a variant call, the alleles in the order of the gVCF's GT field |
| `no call (no gVCF record covers this position)` | the file gives no genotype evidence here |
| `no call (reference block ... has no genotype)` | the block supplies no called allele |
| `no usable call (...; VCF GT ...)` | zero read depth, genotype quality below 20, or a failed caller filter. The original GT and available depth and quality are shown |
| `A/. (half call ...)` | the file supplies one allele and leaves the other unknown |
| `this position lies inside the variant called at ...` | the position is part of a longer variant (a deletion) that starts before it |
| `filter: RefCall` (or another filter) | the caller did not pass the call; read it as uncertain |

For a gene, `N of M bases have a usable genotype call` counts bases with a complete GT that passes the checks above. Reference blocks use their minimum depth when available. The checks use the quality and depth fields the file supplies. Each base counts once, even where records overlap. A partial alternate call masks an overlapping reference block. A separate variant with a usable genotype still counts those bases if it covers them.

Two ClinVar lines can appear. `ClinVar (pipeline's ClinVar file)` comes from the ClinVar release step 13 annotated with, the one [step 6](06-clinvar-screen.md) screens against. `clinical significance (VEP cache)` is Ensembl's copy inside the VEP cache, fixed with the cache release, so it can be older than the first.

## Runtime

For a recorded pair, the launcher runs validation containers before the query container. Validation hashes the complete VCF, gVCF, and both indexes, even for a single-site query. The query container answers all queries. With indexed files, it reads the region for a site or gene query, which takes well under a second inside that container. An rsID that is in neither the site table nor the pipeline tables makes the command read the whole annotated VCF once, for all such rsIDs of the command line together, on two cores. Lookup streams a standalone variant VCF or an annotated VCF without an index for each region and prints a note. Streaming keeps only records in the queried region in memory and can take minutes on a whole genome. `bcftools index -t` speeds up these queries. An index older than its file, as when the file was replaced after the index was built, may lack a chromosome the new file has. So when such an index does not list the queried chromosome, the file is streamed whole, with a note; `bcftools index -f -t` rebuilds the index. An older index that lists the chromosome is still used: a Nextflow output directory often holds an index dated a little before its file, because the small index finishes copying first.

## Notes

- Positions are GRCh38, the pipeline's reference. A position from a GRCh37 (hg19) source points elsewhere: convert it first, or ask by rsID.
- The command reads the gVCF's first sample. It changes nothing in your results.
- The reports part reads `summary.json` as it is. After rerunning a step, rerun `generate-report.sh` so the lookup sees the new result. Sections that did not run are not read; a section from an earlier run is marked stale.
- An answer here is a reading of your own files, not a clinical result. A finding that matters goes to a genetic counsellor or physician and is confirmed by a clinical test.
