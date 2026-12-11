# Variant Caller Benchmarking

## Why Benchmark Callers?

No single variant caller is universally best. Each tool uses a different algorithm -- deep learning (DeepVariant), local haplotype assembly (GATK HaplotypeCaller), Bayesian haplotype-based calling (FreeBayes), or heuristic scoring (Strelka2) -- and each makes different tradeoffs between precision and recall. A variant found by one caller may be missed by another, and vice versa.

Benchmarking lets you:

1. **Quantify accuracy** against a known truth set (GIAB) -- precision, recall, and F1 for your data and hardware
2. **Measure concordance** between callers -- understand how much they agree and where they diverge
3. **Choose the right caller** for your use case -- highest accuracy for a clinical question, broadest sensitivity for research exploration, or fastest runtime for iterative analyses
4. **Build confidence** in your results -- variants called by two or more independent tools are far more likely to be real

For background on caller performance differences, see:
- [PLOS ONE variant caller comparison (2024)](https://doi.org/10.1371/journal.pone.0339891) -- systematic comparison of DeepVariant, GATK, and FreeBayes on WGS data
- [UMCCR BWA vs minimap2 (2021)](https://umccr.org/blog/bwa-mem-vs-minimap2/) -- alignment-level differences and their downstream effects on variant calling

---

## Available Alternative Caller Scripts

The pipeline calls with DeepVariant by default and ships five alternative caller scripts: four for short reads and Clair3 for long reads. Each writes output to a separate directory so they can run in parallel without conflicts.

The image each script runs is on [Image versions](versions.md).

| Script | Caller | Output Directory | Description |
|---|---|---|---|
| `scripts/03-deepvariant.sh` | DeepVariant (`DEEPVARIANT_IMAGE`) | `vcf/` | Default caller. Deep learning model, highest precision and F1. |
| `scripts/03a-gatk-haplotypecaller.sh` | GATK HaplotypeCaller (`GATK_IMAGE`) | `vcf_gatk/` | Widely used in clinical labs, but this script is not their full GATK Best Practices workflow: it calls the duplicate-marked step-02 BAM without base quality score recalibration (BQSR) and writes variants only (`-ERC NONE`), not a GVCF; the pipeline's gVCF is DeepVariant's, from step 03. Good precision/recall balance. |
| `scripts/03b-freebayes.sh` | FreeBayes (image set in the script) | `vcf_freebayes/` | Bayesian caller. Highest sensitivity, most false positives, single-threaded. |
| `scripts/03c-strelka2-germline.sh` | Strelka2 (image set in the script) | `vcf_strelka2/` | Fast heuristic caller (SNVs + indels). Best with BWA-MEM2 alignments. |
| `scripts/03d-octopus.sh` | Octopus (`OCTOPUS_IMAGE`) | `vcf_octopus/` | Haplotype-based caller. |
| `scripts/03e-clair3.sh` | Clair3 (`CLAIR3_IMAGE`) | `vcf_clair3/` | Long-read caller (ONT, PacBio HiFi) for a BAM from `scripts/02b-alignment-longread.sh`. |

DeepVariant, GATK, FreeBayes, Strelka2 and Octopus take the same arguments: the sample, then `male` or `female`. With `male`, each calls chrX and chrY with ploidy 1 outside the pseudoautosomal regions, so a male sample gets no heterozygous call there; see [Sex chromosomes](03-variant-calling.md#sex-chromosomes) for how each caller does it. Without the sex, the alternative callers take the one `run-all.sh` recorded for the sample.

```bash
export GENOME_DIR=/path/to/your/data
./scripts/03-deepvariant.sh your_sample male
./scripts/03a-gatk-haplotypecaller.sh your_sample male
./scripts/03b-freebayes.sh your_sample male
./scripts/03c-strelka2-germline.sh your_sample male
./scripts/03d-octopus.sh your_sample male
```

GATK and FreeBayes also accept an `INTERVALS` environment variable to restrict calling to a specific region (see the chr22 example below). Strelka2 and TIDDIT always process the full genome.

An alternative aligner is also available:

| Script | Aligner | Output Directory | Description |
|---|---|---|---|
| `scripts/02-alignment.sh` | minimap2 (`MINIMAP2_IMAGE`) | `aligned/` | Default. Faster, good for germline WGS. |
| `scripts/02a-alignment-bwamem2.sh` | BWA-MEM2 (image set in the script) | `aligned_bwamem2/` | Produces XS tags needed by Strelka2. Slightly more accurate for somatic calling. |

---

## Benchmarking Modes

There are two ways to evaluate caller performance:

### Mode 1: Pairwise Concordance (No Truth Set Required)

Compare two or more caller VCFs against each other to measure agreement. This tells you how much the callers agree, but not which one is "right."

`./scripts/benchmark-variants.sh <sample>` does this for every caller VCF it finds: `vcf/` (DeepVariant), `vcf_strelka2/results/variants/variants.vcf.gz`, and `<sample>.vcf.gz` in every `vcf_*/` directory (`vcf_gatk/`, `vcf_freebayes/`, `vcf_octopus/`, `vcf_clair3/`, or a directory of your own, named in the results by what follows `vcf_`). That is the same set that makes `run-all.sh` with `BENCHMARK=true` queue the step. It normalises each VCF once (`bcftools norm -m-both`), runs `bcftools isec` on PASS and unfiltered records for each pair, and writes `benchmark/comparison.tsv`:

| Column | Meaning |
|---|---|
| `Shared`, `A_Unique`, `B_Unique` | sites both callers have, and sites only one has. A site is shared when both have the same allele at the same position, whatever the genotype |
| `Jaccard` | `Shared / (Shared + A_Unique + B_Unique)`: agreement on which alleles are present |
| `GT_Concordant` | shared sites where the two genotypes are also the same |
| `GT_Concordance` | `GT_Concordant / Shared`; `N/A` when nothing is shared |

A site one caller calls 0/1 and the other 1/1 counts in `Shared` and in the Jaccard index, but not in `GT_Concordant`. Genotypes are compared without phase and with their alleles sorted (`1|0` equals `0/1`), and a homozygous call equals its haploid form (`1/1` equals `1`), so a caller that writes male chrX haploid still agrees with one that writes it diploid. A site with no genotype on either side (`./.`, `.`, or a record with no `GT` field) does not count as concordant.

The commands below do the allele part by hand:

Use `bcftools isec` to compute the intersection and unique calls:

```bash
source versions.env   # from the repository root
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data

# Compare DeepVariant vs GATK (PASS variants only)
mkdir -p "${GENOME_DIR}/${SAMPLE}/benchmark"

docker run --rm -v "${GENOME_DIR}:/genome" "$BCFTOOLS_IMAGE" \
  bcftools isec -p /genome/${SAMPLE}/benchmark/dv_vs_gatk \
    -f PASS \
    /genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz \
    /genome/${SAMPLE}/vcf_gatk/${SAMPLE}.vcf.gz
```

This produces four files in the output directory:

| File | Contents |
|---|---|
| `0000.vcf` | Variants unique to caller A (DeepVariant) |
| `0001.vcf` | Variants unique to caller B (GATK) |
| `0002.vcf` | Shared variants (from caller A's perspective) |
| `0003.vcf` | Shared variants (from caller B's perspective) |
| `sites.txt` | Per-site presence/absence table |

Compute Jaccard similarity (shared / union):

```bash
SHARED=$(grep -c -v '^#' "${GENOME_DIR}/${SAMPLE}/benchmark/dv_vs_gatk/0002.vcf")
UNIQUE_A=$(grep -c -v '^#' "${GENOME_DIR}/${SAMPLE}/benchmark/dv_vs_gatk/0000.vcf")
UNIQUE_B=$(grep -c -v '^#' "${GENOME_DIR}/${SAMPLE}/benchmark/dv_vs_gatk/0001.vcf")
UNION=$((SHARED + UNIQUE_A + UNIQUE_B))
echo "Jaccard: $(echo "scale=4; $SHARED / $UNION" | bc)"
```

### Mode 2: Truth Set Benchmarking (GIAB)

Compare caller output against a known-correct truth set. This gives you absolute precision, recall, and F1 scores.

**Important:** Truth set benchmarking is only valid when the query VCF was generated from the **same biological sample** as the truth set. If the truth set is HG002, you must sequence HG002 DNA, align it, call variants, and then compare those calls against the HG002 truth VCF. Running hap.py with your personal sample against the HG002 truth set produces meaningless precision/recall numbers because the "true" variants are different for every individual.

The Genome in a Bottle (GIAB) consortium publishes validated truth sets for several reference samples. The most widely used is **HG002** (Ashkenazi Jewish male), which has the most comprehensive high-confidence calls.

---

## GIAB Truth Set Setup

### The two HG002 truth sets, by name

`benchmark-variants.sh --giab <set>` downloads one of GIAB's two HG002 GRCh38 small-variant benchmarks into `${GENOME_DIR}/giab/` on first use, checks each file by md5 (also a file already there, such as one downloaded by hand: a mismatch stops the step), and runs hap.py against it with `--gender male`. v4.2.1 comes from GIAB's S3 mirror (`https://giab.s3.amazonaws.com/`, the same paths as NCBI's `ReferenceSamples/giab` tree). v5.0q has no mirror: the S3 bucket does not hold it and we know of no other public copy, so it comes from NCBI only, by the tree's `giab/ftp/` path (`https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/`). NCBI's other path to the same tree, `ReferenceSamples/giab/`, has answered 404 since 2026-10-07. Each download is tried `FETCH_TRIES` times, `FETCH_WAIT` seconds apart (by default 3 tries, 5 then 10 seconds apart), then the step stops. `GIAB_V421_URL` or `GIAB_V5Q_URL` points a set at another copy of its folder; the md5s still decide what is accepted.

| Set | What it is | Files |
|---|---|---|
| `v4.2.1` | NISTv4.2.1, chr1-22, from mapping-based calls; the long-standing benchmark | `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` (+ `.tbi`), `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` |
| `v5.0q` | the assembly-based draft from the T2T HG002 Q100 assembly (v1.1), with chrX, chrY and harder regions v4.2.1 leaves out; GIAB asks for curation of putative errors while it is a draft | `HG002_GRCh38_v5.0q_smvar.vcf.gz` (+ `.tbi`), `HG002_GRCh38_v5.0q_smvar.benchmark.bed` |

```bash
./scripts/benchmark-variants.sh HG002 --giab v4.2.1
./scripts/benchmark-variants.sh HG002 --giab v5.0q
# only the set's benchmark regions inside a BED (a chromosome, a slice):
printf 'chr20\t0\t64444167\n' > "${GENOME_DIR}/chr20.bed"
./scripts/benchmark-variants.sh HG002 --giab v5.0q --regions "${GENOME_DIR}/chr20.bed"
```

With a regions BED (`--regions`, or the set's own), hap.py compares only the contigs that BED names (`-l`); without it hap.py takes chr1-22, chrX and chrY and stops on a contig the reference lacks.

v5.0q's md5s are those of GIAB's `checksum.md5`; v4.2.1 has no checksum file, so its md5s are the ones the files had when the step was written (2026-10-07). A file that changes upstream then fails its check instead of changing the benchmark silently. The e2e case `tests/e2e/sv-mito-telomere-steps-5-giab.sh` runs both sets on the chr20 slice of the test fixture. The fixture carries both sets' files as GIAB publishes them, so the case copies them into `${GENOME_DIR}/giab/` and the step checks them by md5 there; every download is pointed at a host that never resolves, so the case fails if the step tries one. An NCBI outage cannot block it.

### Download HG002 Truth Set by hand

```bash
GENOME_DIR=/path/to/your/data
mkdir -p "${GENOME_DIR}/giab"

# HG002 truth VCF (GRCh38, v4.2.1), from GIAB's S3 mirror. Pinned to the
# NISTv4.2.1 directory: GIAB's latest/ directory moves to each new release, so
# latest/ URLs stop working.
wget -c -P "${GENOME_DIR}/giab" \
  "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"

wget -c -P "${GENOME_DIR}/giab" \
  "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi"

# HG002 high-confidence regions BED
wget -c -P "${GENOME_DIR}/giab" \
  "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
```

The BED file defines the regions where the truth set is confident. Variants outside these regions are excluded from benchmarking because the truth status is unknown.

GIAB defines the v4.2.1 benchmark on the GRCh38 no-ALT analysis set, the reference this pipeline uses (GIAB hosts the same file under `release/references/GRCh38`), so the truth set and your calls share one coordinate system and one contig list. Calls from a BAM aligned to a reference with ALT contigs lose depth, and so recall, at CYP2D6, the MHC and the other loci those contigs copy, which a benchmark then counts as caller errors.

### Alternative: NA12878 (HG001)

The pipeline's [quick-test.md](quick-test.md) uses NA12878 (HG001), which is also a valid truth set:

```bash
wget -c -P "${GENOME_DIR}/giab" \
  "https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
```

HG002 is preferred for benchmarking because its truth set covers more difficult genomic regions.

### Directory Structure After Setup

```
${GENOME_DIR}/giab/
  HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz           # Truth VCF
  HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi        # Truth VCF index
  HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed # High-confidence BED
```

---

## Running Truth Set Benchmarking with hap.py

[hap.py](https://github.com/Illumina/hap.py) (Illumina) is the standard benchmarking tool for SNP and indel callers. It decomposes complex variants, performs genotype matching, and reports precision/recall/F1 stratified by variant type.

`HAPPY_IMAGE` is a community build of hap.py 0.3.12 with RTG Tools, which `--engine=vcfeval` needs. The Bioconda image (hap.py 0.3.15) has no RTG Tools, so it stops on `--engine=vcfeval` with `rtg: command not found`. With hap.py's own engine (xcmp) the two images give the same counts on a GIAB chr20 truth slice, but the comparison engine is what decides how two spellings of one variant are matched, so the benchmark keeps vcfeval and this image.

```bash
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
source versions.env   # from the repository root: HAPPY_IMAGE, the hap.py image the script uses
# IMPORTANT: SAMPLE must be the GIAB sample that matches the truth set.
# If using HG002 truth, you must have sequenced and called variants on HG002.
SAMPLE=HG002
GENOME_DIR=/path/to/your/data
TRUTH_VCF="/genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
CONF_BED="/genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
REF="/genome/${REF_FASTA}"

# Benchmark DeepVariant against truth set
docker run --rm \
  --cpus 4 --memory 16g \
  -v "${GENOME_DIR}:/genome" \
  "${HAPPY_IMAGE}" \
  /opt/hap.py/bin/hap.py \
    "$TRUTH_VCF" \
    "/genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" \
    -r "$REF" \
    -f "$CONF_BED" \
    -o "/genome/${SAMPLE}/benchmark/deepvariant_vs_truth" \
    --threads 4

# Repeat for GATK
docker run --rm \
  --cpus 4 --memory 16g \
  -v "${GENOME_DIR}:/genome" \
  "${HAPPY_IMAGE}" \
  /opt/hap.py/bin/hap.py \
    "$TRUTH_VCF" \
    "/genome/${SAMPLE}/vcf_gatk/${SAMPLE}.vcf.gz" \
    -r "$REF" \
    -f "$CONF_BED" \
    -o "/genome/${SAMPLE}/benchmark/gatk_vs_truth" \
    --threads 4

# Repeat for FreeBayes
docker run --rm \
  --cpus 4 --memory 16g \
  -v "${GENOME_DIR}:/genome" \
  "${HAPPY_IMAGE}" \
  /opt/hap.py/bin/hap.py \
    "$TRUTH_VCF" \
    "/genome/${SAMPLE}/vcf_freebayes/${SAMPLE}.vcf.gz" \
    -r "$REF" \
    -f "$CONF_BED" \
    -o "/genome/${SAMPLE}/benchmark/freebayes_vs_truth" \
    --threads 4
```

Each hap.py run produces several output files:

| File | Contents |
|---|---|
| `*.summary.csv` | Precision, recall, F1 by variant type (SNP, INDEL) |
| `*.extended.csv` | Detailed metrics by quality tier and subtype |
| `*.vcf.gz` | Annotated VCF with TP/FP/FN labels per variant |
| `*.roc.*` | ROC curve data for quality-score-based filtering |

---

## Interpreting Results

### Key Metrics

| Metric | What It Measures | Formula |
|---|---|---|
| **Precision** | How many called variants are real (low = too many false positives) | TP / (TP + FP) |
| **Recall** | How many real variants were found (low = missing real variants) | TP / (TP + FN) |
| **F1** | Harmonic mean of precision and recall (balanced accuracy) | 2 * (Precision * Recall) / (Precision + Recall) |
| **Jaccard** | Overlap between two call sets (pairwise mode): the same allele at the same position, whatever the genotype | Shared / (Shared + Unique_A + Unique_B) |
| **GT concordance** | Shared sites where the two callers also give the same genotype (pairwise mode) | GT_Concordant / Shared |

Where:
- **TP** (True Positive) = variant called correctly
- **FP** (False Positive) = variant called but does not exist in truth
- **FN** (False Negative) = variant exists in truth but was not called

### What the Numbers Mean

- **F1 > 0.99**: Excellent. State-of-the-art for SNPs on 30X WGS.
- **F1 0.95-0.99**: Good. Typical for indels, or SNPs with a less optimal caller.
- **F1 < 0.95**: Investigate. May indicate alignment issues, low coverage, or caller misconfiguration.
- **Jaccard > 0.95**: Two callers agree on the vast majority of calls.
- **Jaccard 0.85-0.95**: Moderate agreement. Differences are mostly in low-confidence regions or indels.
- **Jaccard < 0.85**: Significant disagreement. Worth investigating the unique calls from each caller.
- **GT concordance well below 1 with a high Jaccard**: the callers find the same variants but disagree on zygosity. Look at the depth and allele balance at those sites.

### Typical Results (30X WGS, GRCh38)

These are representative numbers from published benchmarks and real pipeline runs. Your results will vary depending on coverage, sample quality, and alignment.

| Caller | SNP Precision | SNP Recall | SNP F1 | Indel Precision | Indel Recall | Indel F1 |
|---|---|---|---|---|---|---|
| DeepVariant 1.6 | 0.999+ | 0.998+ | 0.999 | 0.995+ | 0.993+ | 0.994 |
| GATK HC 4.6 | 0.998 | 0.997 | 0.998 | 0.985 | 0.980 | 0.983 |
| FreeBayes 1.3 | 0.990 | 0.998 | 0.994 | 0.950 | 0.970 | 0.960 |

Pairwise concordance (Jaccard similarity, PASS SNPs only):

| Pair | Typical Jaccard |
|---|---|
| DeepVariant vs GATK | 0.95 -- 0.98 |
| DeepVariant vs FreeBayes | 0.88 -- 0.93 |
| GATK vs FreeBayes | 0.87 -- 0.92 |

Key observations:
- DeepVariant and GATK agree on ~95-98% of SNPs. Most disagreements are in low-complexity regions and around indels.
- FreeBayes calls more variants than either (higher sensitivity), but many of the extra calls are false positives, pulling its precision down.
- Indel calling is harder than SNP calling for all tools. The gap between callers is wider for indels.
- FreeBayes is the most useful as a "second opinion" caller -- its unique calls include both real variants the other callers missed and a larger set of false positives.

---

## Practical Example: chr22-Only Benchmark

Each caller takes hours on the full genome: DeepVariant 8 h 50 min to 13 h 30 min in the end test ([runtime](hardware-requirements.md#runtime-per-step)), and in one historical run FreeBayes 9.3 h single-threaded, GATK 8.6 h and Strelka2 72 min. For a quick script validation, you can restrict GATK and FreeBayes to chromosome 22 only (~1-2% of the genome; the time per caller has not been measured here), but **full-genome runs are strongly recommended for meaningful benchmarking**.

### Step 1: Run Callers on chr22 (GATK + FreeBayes)

```bash
export GENOME_DIR=/path/to/your/data
export SAMPLE=your_sample

# DeepVariant does not support INTERVALS — use the full VCF and filter afterward
# (or run on the full genome; it is already fast enough on modern hardware)

# GATK on chr22 only
INTERVALS=chr22 ./scripts/03a-gatk-haplotypecaller.sh "$SAMPLE"

# FreeBayes on chr22 only
INTERVALS=chr22 ./scripts/03b-freebayes.sh "$SAMPLE"
```

For pairwise comparison (Step 2), extract chr22 from the DeepVariant full-genome VCF so both inputs cover the same region:

```bash
source versions.env   # from the repository root
docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
  bcftools view -r chr22 \
    "/genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" \
    -Oz -o "/genome/${SAMPLE}/vcf/${SAMPLE}_chr22.vcf.gz"

docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
  bcftools index -t "/genome/${SAMPLE}/vcf/${SAMPLE}_chr22.vcf.gz"
```

> **Note:** The chr22 extract is only needed for Step 2 (pairwise `bcftools isec`). Step 3 (hap.py truth) uses the full-genome VCF with `-l chr22`, which hap.py handles internally.

### Step 2: Pairwise Concordance

```bash
source versions.env   # from the repository root

# DeepVariant vs GATK on chr22
docker run --rm -v "${GENOME_DIR}:/genome" "$BCFTOOLS_IMAGE" \
  bcftools isec -p /genome/${SAMPLE}/benchmark/chr22_dv_vs_gatk \
    -f PASS \
    /genome/${SAMPLE}/vcf/${SAMPLE}_chr22.vcf.gz \
    /genome/${SAMPLE}/vcf_gatk/${SAMPLE}.vcf.gz

# DeepVariant vs FreeBayes on chr22
docker run --rm -v "${GENOME_DIR}:/genome" "$BCFTOOLS_IMAGE" \
  bcftools isec -p /genome/${SAMPLE}/benchmark/chr22_dv_vs_fb \
    -f PASS \
    /genome/${SAMPLE}/vcf/${SAMPLE}_chr22.vcf.gz \
    /genome/${SAMPLE}/vcf_freebayes/${SAMPLE}.vcf.gz
```

### Step 3: Truth Set Benchmark (if Using HG002)

```bash
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
source versions.env   # from the repository root: HAPPY_IMAGE, the hap.py image the script uses
# Benchmark each caller's chr22 output against GIAB truth set
for CALLER_DIR in vcf vcf_gatk vcf_freebayes; do
  LABEL=$(basename "$CALLER_DIR")
  docker run --rm \
    --cpus 4 --memory 16g \
    -v "${GENOME_DIR}:/genome" \
    "${HAPPY_IMAGE}" \
    /opt/hap.py/bin/hap.py \
      /genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
      "/genome/${SAMPLE}/${CALLER_DIR}/${SAMPLE}.vcf.gz" \
      -r "/genome/${REF_FASTA}" \
      -f /genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
      -o "/genome/${SAMPLE}/benchmark/${LABEL}_vs_truth_chr22" \
      --threads 4 \
      -l chr22
done

# Strelka2 has a different output path structure
docker run --rm \
  --cpus 4 --memory 16g \
  -v "${GENOME_DIR}:/genome" \
  "${HAPPY_IMAGE}" \
  /opt/hap.py/bin/hap.py \
    /genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    "/genome/${SAMPLE}/vcf_strelka2/results/variants/variants.vcf.gz" \
    -r "/genome/${REF_FASTA}" \
    -f /genome/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    -o "/genome/${SAMPLE}/benchmark/vcf_strelka2_vs_truth_chr22" \
    --threads 4 \
    -l chr22
```

### Step 4: Compare Summary CSVs

```bash
echo "=== DeepVariant ==="
cat "${GENOME_DIR}/${SAMPLE}/benchmark/vcf_vs_truth_chr22.summary.csv"

echo "=== GATK ==="
cat "${GENOME_DIR}/${SAMPLE}/benchmark/vcf_gatk_vs_truth_chr22.summary.csv"

echo "=== FreeBayes ==="
cat "${GENOME_DIR}/${SAMPLE}/benchmark/vcf_freebayes_vs_truth_chr22.summary.csv"

echo "=== Strelka2 ==="
cat "${GENOME_DIR}/${SAMPLE}/benchmark/vcf_strelka2_vs_truth_chr22.summary.csv"
```

> **Note:** The file names above (`vcf_vs_truth_chr22.*`) are from the manual hap.py examples. The automated `benchmark-variants.sh --truth` script uses `happy_<Caller>.*` naming (e.g., `happy_DeepVariant.summary.csv`).

---

## Output Files Summary

After a full benchmarking run, expect these files in `${GENOME_DIR}/${SAMPLE}/benchmark/`:

```
benchmark/
  # Pairwise mode (benchmark-variants.sh without --truth):
  isec_DeepVariant_vs_GATK/        # Pairwise: DeepVariant vs GATK
    0000.vcf                       #   Unique to DeepVariant
    0001.vcf                       #   Unique to GATK
    0002.vcf                       #   Shared (DV perspective)
    0003.vcf                       #   Shared (GATK perspective)
    sites.txt                      #   Per-site presence table
  isec_DeepVariant_vs_FreeBayes/   # Pairwise: DeepVariant vs FreeBayes
    ...
  isec_GATK_vs_FreeBayes/          # Pairwise: GATK vs FreeBayes
    ...
  summary.txt                      # Human-readable results table
  comparison.tsv                   # Machine-readable TSV

  # Truth mode (benchmark-variants.sh --truth <vcf> --regions <bed>):
  happy_DeepVariant.summary.csv    # hap.py: DeepVariant precision/recall
  happy_DeepVariant.extended.csv
  happy_DeepVariant.vcf.gz         # TP/FP/FN annotated VCF
  happy_GATK.summary.csv           # hap.py: GATK precision/recall
  happy_GATK.extended.csv
  happy_GATK.vcf.gz
  happy_FreeBayes.summary.csv      # hap.py: FreeBayes precision/recall
  happy_FreeBayes.extended.csv
  happy_FreeBayes.vcf.gz
  summary.txt                      # Human-readable results table
  comparison.tsv                   # Machine-readable TSV
```

---

## Tips

- **PASS filter and normalization are applied automatically.** The `benchmark-variants.sh` script filters to PASS variants and normalizes VCFs with `bcftools norm -m-both` before running `bcftools isec`. This decomposes MNPs and left-aligns indels for fairer comparison. Without this, representation differences between callers (especially FreeBayes) depress Jaccard values.
- **hap.py handles normalization internally.** It decomposes complex variants and performs genotype-aware matching, so it is more accurate than raw `bcftools isec` for truth set evaluation.
- **chr22 is representative but not definitive.** It is a good proxy for genome-wide performance on autosomes, but does not test difficult regions (centromeres, segmental duplications, sex chromosomes).
- **Runtime scales with region size.** hap.py on chr22 alone is far quicker than on the full genome; neither has been timed here.

The [HG002 accuracy report](accuracy.md) gives the offline whole-genome scores and describes the hosted chr20 release gate.
