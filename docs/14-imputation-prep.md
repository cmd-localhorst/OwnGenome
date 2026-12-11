# Step 14: Imputation Preparation

## What This Does
Prepares a WGS VCF for submission to the Michigan Imputation Server (MIS) or TOPMed Imputation Server. Splits the VCF by chromosome, filters to PASS variants, and converts to the required format.

## Why
Imputation servers statistically infer missing genotypes using large reference panels. For WGS data, imputation is primarily useful for **phasing** (determining which alleles are on the same chromosome) rather than filling in missing variants. Phased data is what haplotype-level analyses need.

Polygenic scores do not need it. Step 25 can use a verified gVCF to include covered reference sites that pass the genotype checks. The report gives each score's total variant count and any available matched count. When there are no score positions to match, Step 25 reports `Variants_Matched` as `0`. When pgsc_calc drops every score at its 75% match threshold, `Variants_Matched` is `NA`. What a percentile needs is the ancestry reference panel (`setup.sh --ancestry-panel`, [step 26](26-ancestry.md)), not imputation. Use this step to phase the genome or to merge it with other samples.

## Tool
- **bcftools** (samtools/bcftools) — for VCF filtering, splitting, and indexing

## Docker Image
- `BCFTOOLS_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Command
```bash
export GENOME_DIR=/path/to/your/data
./scripts/14-imputation-prep.sh your_sample
```

The script starts one container and makes one `bcftools view` pass per chromosome, chr1-22 and chrX. Each file keeps the PASS records (and records with no filter), is written with its index under a temporary name, and is renamed when both are complete: the old index is removed first and the new one is moved in last, so an index never sits beside a VCF it was not built from. A chromosome the VCF has no record on gets no file (a file an earlier run left for it is removed), and the log names it. The commands it runs:

```bash
source versions.env   # from the repository root
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data
mkdir -p ${GENOME_DIR}/${SAMPLE}/imputation/mis_ready

docker run --rm \
  -v ${GENOME_DIR}/${SAMPLE}:/data \
  "${BCFTOOLS_IMAGE}" \
  bash -c 'for chr in $(seq -f "chr%g" 1 22) chrX; do
    bcftools view -f PASS,. -r "$chr" -Oz --write-index=tbi \
      -o /data/imputation/mis_ready/'"${SAMPLE}"'_${chr}.vcf.gz /data/vcf/'"${SAMPLE}"'.vcf.gz
  done'

# Output: 23 per-chromosome VCFs, each with its .tbi, in ${SAMPLE}/imputation/mis_ready/
```

**By default the input is variant-only.** The step reads the VCF from step 3, which lists only the sites where the sample differs from the reference. A site that is missing from it is not a confirmed homozygous-reference genotype, and an imputation server treats it as missing.

**With panel sites, hom-ref genotypes come from the gVCF.** Step 3 also writes a gVCF (`vcf/${SAMPLE}.g.vcf.gz`), which records where the sample matches the reference. Panel-site mode requires the variant VCF and gVCF, an index for each, and valid `<gvcf>.pair.tsv` provenance. See [recording a verified pair](nextflow.md#samplesheet-format). Give the step the reference panel's sites and it genotypes each of them from the gVCF: a variant call, a 0/0 call where the sample matches the reference, and no record where the genotype is missing or the reference block fails the confidence floor. Reference blocks require FILTER `PASS` or `.`, a fully called reference genotype, a minimum block GQ of at least 20 and FORMAT/MIN_DP of at least 10. Missing GQ or MIN_DP leaves the site missing. The per-chromosome files then hold those sites only.

The 0/0 calls matter when you merge this sample's files with other samples before the upload: there they tell a 0/0 genotype from a missing one. In a single-sample upload they add nothing, because the Michigan server's input QC [excludes monomorphic sites](https://genepi.github.io/michigan-imputationserver/pipeline/) (a 0/0 or 1/1 site in the only sample is one) and alleles other than A, C, G and T (a 0/0 call has the ALT `.`).

```bash
# CHROM<TAB>POS per line, or a VCF of the panel's sites, inside GENOME_DIR.
# Use normalized GRCh38 contig names, such as chr1 and chrX.
IMPUTATION_SITES=${GENOME_DIR}/reference/panel_sites.tsv ./scripts/14-imputation-prep.sh your_sample
```

If no usable panel record overlaps chr1 through chr22 or chrX, the step exits with an error and preserves the existing MIS outputs. A panel of tens of millions of sites needs a few GB of memory for this. Without `IMPUTATION_SITES` and with a gVCF present, the step prints how to use it.

## Server Options
| Server | Panel | Samples | Build | URL |
|---|---|---|---|---|
| Michigan (MIS) | HRC r1.1 | 32,470 | GRCh37/38 | imputationserver.sph.umich.edu |
| TOPMed | TOPMed r2 | 132,070 | GRCh38 native | imputation.biodatacatalyst.nhlbi.nih.gov |

## Your data leaves the machine here

This is the only step whose output is meant to be sent somewhere else. The other steps keep your genome on your disk; an imputation server receives your genotypes for every chromosome you upload. Uploading is a separate decision you make, not something the step does.

Before you upload, read the server's data policy. The Michigan server's [security page](https://genepi.github.io/michigan-imputationserver/data-sensitivity/) says it deletes the input once it is no longer needed, keeps only the number of samples and markers, and encrypts the results with a one-time password. Its [getting started guide](https://genepi.github.io/michigan-imputationserver/getting-started/) says the results are deleted 7 days after the job ends. Neither page gives an exact time for deleting inputs or backups, or says whether data is encrypted at rest. Check the TOPMed server's own terms; they are not the same service. Both need an account, so the upload is tied to your email address.

## Important Notes
- MIS requires a **minimum of 20 samples per job** — a single WGS sample is useful mainly for phasing, not imputation
- **TOPMed r2 panel is recommended for European ancestry** (132K samples, GRCh38 native — no liftover needed)
- Registration is required at the imputation server before submitting jobs
- Upload per-chromosome VCF files (not the whole-genome file)
- Servers accept `.vcf.gz` format — ensure files are bgzipped (bcftools output is bgzipped by default)
- chrX is prepared too; servers usually take it as a separate job with ploidy-aware settings
- Results include phased haplotypes and imputation quality scores (R-squared) — filter imputed variants with R2 < 0.3
