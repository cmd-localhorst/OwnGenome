# Step 17: Cancer Predisposition Screening with CPSR

## What This Does
Screens germline variants against curated cancer predisposition gene panels to identify clinically actionable cancer risk variants. CPSR uses its own panels sourced from Genomics England PanelApp and other curated databases — these are cancer-focused and distinct from the ACMG SF list of secondary findings (which also includes cardiac and metabolic genes not covered by CPSR).

## Why
ClinVar screening (step 6) finds known pathogenic variants, but CPSR applies ACMG/AMP classification criteria to novel or rare variants in cancer predisposition genes — catching variants ClinVar hasn't yet classified.

## Tool
- **CPSR** (Cancer Predisposition Sequencing Reporter), bundled inside the PCGR image
- **`og cdna check --cpsr`** — step 6's cDNA read check on CPSR's P/LP rows

## Docker Image
- `PCGR_IMAGE`
- `PYPGX_IMAGE`, where `og cdna check` runs (as in step 6; `og` reads the BAM itself, and CI runs the Python it replaced beside it in this image)

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

The image is PCGR 2.3.2 from `ghcr.io/sigven/pcgr` (Docker Hub's `sigven/pcgr` stops at 2.2.5). `cpsr` is on its `PATH`. It needs a separate ref data bundle (`PCGR_DATA_BUNDLE`, ~7 GB) and the VEP cache of `PCGR_VEP_CACHE_RELEASE`; the three move together.

## Prerequisites

### 1. VEP Cache
PCGR 2.3.2 bundles VEP 115, which requires the **release-115** cache (~24 GB). This is different from the release-116 cache used by step 13. Both coexist in the same `vep_cache/` directory under different subdirectories (`116_GRCh38/` and `115_GRCh38/`).

### 2. PCGR ref data bundle
PCGR 2.x uses a separate ref data bundle (`20260620`, about 7 GB).
PCGR/CPSR reference data includes third-party databases with their own terms. The [PCGR bundle report](https://sigven.github.io/pcgrdb/grch38/) lists the sources and licences of the newest bundle release. Setup installs release `20260620`, so that list can differ from the installed bundle.

A plain setup installs the VEP 115 cache and this bundle by default, alongside VEP 116 for step 13.
For an existing setup, install or retry all three with:

```bash
./scripts/setup.sh --clinical-data "$GENOME_DIR"
```

The bundle goes to `pcgr_data/20260620/data/`; the caches coexist under `vep_cache/homo_sapiens/`.
Setup checks Ensembl's cache checksums and the bundle's pinned SHA-256 before extraction.
The archives stay in the downloads folder, so a rerun downloads nothing again. `--no-keep-downloads` deletes each one once it is installed.
It checks free space for each install and continues with a warning if one fails or does not fit.
`--no-clinical-data` skips all three. Without either CPSR item, `run-all.sh` skips step 17.
See [reference setup](00-reference-setup.md) for disk peaks.
A 0.x install read PCGR 2.2.5's bundle and the release-113 cache: [Upgrading](https://github.com/GeiserX/OwnGenome/blob/main/UPGRADING.md#upgrading-to-10) says what to install and what to delete.

CPSR needs 16 GB of memory on a whole genome: its trace in our end test showed a peak of 12.3-15.6 GB, and under an 8 GB limit it was killed. The script and the pipeline's `CPSR` task both give it 16 GB (`--max_memory` still caps the task).

## Command
```bash
source versions.env   # from the repository root
out="$GENOME_DIR/$SAMPLE/cpsr"
mkdir -p "$out/report"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --cpus 4 --memory 16g \
  -v ${GENOME_DIR}/vep_cache:/mnt/.vep \
  -v ${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}:/mnt/bundle \
  -v ${GENOME_DIR}/${SAMPLE}/vcf:/mnt/inputs \
  -v "$out:/mnt/outputs" \
  "${PCGR_IMAGE}" \
  cpsr \
    --input_vcf /mnt/inputs/${SAMPLE}.vcf.gz \
    --vep_dir /mnt/.vep \
    --refdata_dir /mnt/bundle \
    --output_dir /mnt/outputs/report \
    --genome_assembly grch38 \
    --sample_id ${SAMPLE} \
    --panel_id 0 \
    --secondary_findings \
    --force_overwrite
```

The command writes its reports under `cpsr/report` so the sorter can create a temporary sibling inside the mounted directory. Run by hand like this, `--sample_id` must be 3 to 40 characters long. The script and the Nextflow module handle that for you (see Notes).

## Panel Options
`--panel_id` takes one or more of these ids, comma-separated. The list is the one PCGR 2.3.2 ships (`pcgr/pcgr_vars.py`); GEP means Genomics England PanelApp. 2.3 dropped 2.2.5's panel 38 (Rhabdoid tumour predisposition), so the ids from 38 up moved down by one.

| Panel ID | Description |
|---|---|
| 0 | CPSR exploratory cancer predisposition panel (PanelApp genes, TCGA's germline study, Cancer Gene Census, other sources), the widest panel and the one this step uses |
| 1 | Adult solid tumours cancer susceptibility (GEP) |
| 2 | Adult solid tumours for rare disease (GEP) |
| 3 | Bladder cancer pertinent cancer susceptibility (GEP) |
| 4 | Brain cancer pertinent cancer susceptibility (GEP) |
| 5 | Breast cancer pertinent cancer susceptibility (GEP) |
| 6 | Childhood solid tumours cancer susceptibility (GEP) |
| 7 | Colorectal cancer pertinent cancer susceptibility (GEP) |
| 8 | Endometrial cancer pertinent cancer susceptibility (GEP) |
| 9 | Familial Tumours Syndromes of the central & peripheral Nervous system (GEP) |
| 10 | Familial breast cancer (GEP) |
| 11 | Familial melanoma (GEP) |
| 12 | Familial prostate cancer (GEP) |
| 13 | Familial rhabdomyosarcoma (GEP) |
| 14 | GI tract tumours (GEP) |
| 15 | Genodermatoses with malignancies (GEP) |
| 16 | Haematological malignancies cancer susceptibility (GEP) |
| 17 | Haematological malignancies for rare disease (GEP) |
| 18 | Head and neck cancer pertinent cancer susceptibility (GEP) |
| 19 | Inherited MMR deficiency (Lynch syndrome) (GEP) |
| 20 | Inherited non-medullary thyroid cancer (GEP) |
| 21 | Inherited ovarian cancer (without breast cancer) (GEP) |
| 22 | Inherited pancreatic cancer (GEP) |
| 23 | Inherited polyposis and early onset colorectal cancer (GEP) |
| 24 | Inherited predisposition to acute myeloid leukaemia (AML) (GEP) |
| 25 | Inherited susceptibility to acute lymphoblastoid leukaemia (ALL) (GEP) |
| 26 | Inherited predisposition to GIST (GEP) |
| 27 | Inherited renal cancer (GEP) |
| 28 | Inherited phaeochromocytoma and paraganglioma (GEP) |
| 29 | Melanoma pertinent cancer susceptibility (GEP) |
| 30 | Multiple endocrine tumours (GEP) |
| 31 | Multiple monogenic benign skin tumours (GEP) |
| 32 | Neuroendocrine cancer pertinent cancer susceptibility (GEP) |
| 33 | Neurofibromatosis Type 1 (GEP) |
| 34 | Ovarian cancer pertinent cancer susceptibility (GEP) |
| 35 | Parathyroid Cancer (GEP) |
| 36 | Prostate cancer pertinent cancer susceptibility (GEP) |
| 37 | Renal cancer pertinent cancer susceptibility (GEP) |
| 38 | Sarcoma cancer susceptibility (GEP) |
| 39 | Sarcoma susceptibility (GEP) |
| 40 | Thyroid cancer pertinent cancer susceptibility (GEP) |
| 41 | Tumour predisposition - childhood onset (GEP) |
| 42 | Upper gastrointestinal cancer pertinent cancer susceptibility (GEP) |
| 43 | DNA repair genes pertinent cancer susceptibility (GEP) |

## Output
- `${SAMPLE}.cpsr.grch38.html` — Interactive HTML report with classified variants
- `${SAMPLE}.cpsr.grch38.classification.tsv.gz` — Tab-separated variant classifications (gzipped; read it with `zcat`)
- Every variant in the panel genes gets one of the five ACMG/AMP classes: Pathogenic, Likely pathogenic, VUS, Likely benign, Benign
- In the TSV, `CLASSIFICATION` is the final class and `ASSERTION_AUTHORITY` says whose it is: ClinVar's, unless ClinVar has no record or a conflicted one, then CPSR's own (`CPSR_CLASSIFICATION`, which every variant has). PCGR 2.2.5 named the final column `FINAL_CLASSIFICATION`; the reports (`og summary collect`) read either. The file names are the same in both versions.
- `${SAMPLE}_cpsr_cdna_check.tsv` — step 6's cDNA read check on CPSR's P/LP rows (final class or CPSR's own), in the columns of step 6's `clinvar/${SAMPLE}_clinvar_cdna_check.tsv`. The rows are read from `VAR_ID` (or `GENOMIC_CHANGE`) and keep CPSR's contig names (`13`, not `chr13`); the BAM is read under either name. It needs the sample's BAM, `aligned/${SAMPLE}_sorted.bam` with its `.bai` (`ALIGN_DIR` picks another folder), and the GENCODE exons `setup.sh` installs; without either, every row is "not checked" with the reason. In Nextflow step 6's `CLINVAR_CDNA_CHECK` process runs it after `CPSR` (source `cpsr`) under the name `CPSR_CDNA_CHECK`, so the run's process table and the live view count it under step 17, with the samplesheet's BAM and `--gencode_exons`, and publishes the table to `cpsr/`; the HTML report puts it beside each P/LP row there too. Its image comes from a `withName: 'CPSR_CDNA_CHECK'` selector (a setting for step 6's `CLINVAR_CDNA_CHECK` does not reach it).

A CIGAR `N` operation does not support a deletion allele in the cDNA read check. For a cDNA check made with an older version, rerun step 17 and regenerate the OwnGenome report to refresh the deletion read counts. The check is separate from the CPSR classification table.

### What the reports show

The final class is ClinVar's whenever ClinVar has a trusted record, so the breakdown by `CLASSIFICATION` can count as Pathogenic a row CPSR's own rules class Benign (BA1, common in gnomAD), and it never shows CPSR's own Likely Benign on an allele ClinVar holds as Likely Pathogenic. Both reports keep the breakdown by final class and add:

- the ClinVar release in CPSR's bundle (the `source_version` of the `clinvar` row in the bundle's `data/grch38/.METADATA/tsv/*_metadata.tsv`, recorded by `bin/write_manifest.sh` as `cpsr_clinvar_release`) beside the date of the ClinVar file step 6 used. The bundle's release is older, so the two can disagree on a variant ClinVar reclassified in between;
- how many final P/LP rows CPSR's own class calls benign or likely benign;
- every row where ClinVar's class (`CLINVAR_CLASSIFICATION`) and CPSR's own (`CPSR_CLASSIFICATION`) disagree on P/LP, in either direction, with CPSR's ACMG codes (`ACMG_CODE`). A table without `CPSR_CLASSIFICATION` shows no disagreement and says so;
- the P/LP rows whose depth (`DP_CONTROL`) is below step 6's depth floor (DP 10 unless step 6 ran with another), as low-confidence calls. CPSR writes no genotype quality, so only depth is compared;
- the cDNA read check of the P/LP rows, when step 17 wrote it, and the flagged rows.

The live report shows classification disagreements and low-confidence calls for review. It preserves the reported genotype and mode of inheritance. One heterozygous P/LP variant in a recessive cancer predisposition gene can indicate carrier status. The variant class describes the allele, and personal cancer risk depends on the condition, genotype, and clinical evidence.

## Runtime
17 to 36 minutes per genome, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)); it depends on the variant count.

## Notes
- **Sample id length:** CPSR accepts sample ids of 3 to 40 characters (PCGR 2.3.2, `SAMPLE_ID_MIN_LENGTH` and `SAMPLE_ID_MAX_LENGTH` in `pcgr/pcgr_vars.py`); any other length stops it before it reads the VCF. When your id is outside that range, the pipeline gives CPSR a padded or shortened id (`S1` becomes `S1_cpsr`, a longer id is cut to its first 40 characters, both by `bin/cpsr_sample_id`) and renames its files back to `${SAMPLE}.cpsr.*`, so CPSR's own report title shows that id.
- The ref data bundle (~7 GB) and VEP cache only need to be downloaded once — shared across all samples.
- **PCGR 2.x breaking changes:** The CLI changed completely from 1.x. The old `--pcgr_dir` flag (which internally appended `/data`) is replaced by `--refdata_dir` and `--vep_dir` as separate mount points. The single monolithic data bundle is split into a smaller ref data bundle + the standard Ensembl VEP cache. Docker volume mounts changed from a single `:/genome` to four separate mounts for VEP, bundle, inputs, and outputs.
- **Data bundle freshness:** The `20260620` bundle dates from June 2026 (ClinVar 2026-06, GENCODE 49). Check the [PCGR releases page](https://github.com/sigven/pcgr/releases) periodically for updated bundles — newer bundles include more recent ClinVar classifications and gene-disease annotations.
- **VEP cache version:** PCGR 2.3.2 requires the VEP release-115 cache, while step 13 uses release-116. Both coexist in `vep_cache/homo_sapiens/` (subdirectories `116_GRCh38/` and `115_GRCh38/`). You need both if running both steps.
- Use `--panel_id 0` for the comprehensive cancer superpanel (500+ genes) — cancer-focused.
- CPSR 2.3 classifies every variant in the target genes by itself; 2.2's `--classify_all` is gone and 2.3 refuses it. `--clinvar_trust_level` (0 to 4, default 0) decides when CPSR's class replaces ClinVar's; the step keeps the default.
- `--secondary_findings` adds genes from the ACMG secondary-findings list when step 17 runs. Set `CPSR_SECONDARY_FINDINGS=false` with step 17 or `run-all.sh` to hide secondary findings. With direct Nextflow, pass `--cpsr_secondary_findings false`. The sample keeps the setting for later runs. See [Turn off secondary findings](results/secondary-findings.md#turn-off-secondary-findings).
- CPSR is complementary to ClinVar screening — ClinVar finds known variants, CPSR classifies novel ones.
- CPSR classifies each record of the VCF on its own. When the caller writes one complex allele as two records a few bases apart, CPSR classes each part, and a part can come out Likely Benign while ClinVar holds a better reviewed record for the whole allele. Step 6 matches such a pair as one combined allele too and marks the part hits "part of a combined allele" in its hits table, so read a CPSR class of a part next to that row.
- The same ref data bundle is used by PCGR for somatic analysis (not relevant for germline WGS).
