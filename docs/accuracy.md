# HG002 variant-calling accuracy

The whole-genome benchmark uses the public Genome in a Bottle (GIAB)
sample HG002 to measure variant-calling accuracy from FASTQ on GRCh38.
The input is the [HG002 data freeze's](https://github.com/human-pangenomics/HG002_Data_Freeze_v1.0#illumina)
PCR-free Illumina HiSeq whole genome from the downsampled FASTQ pair.
The archived report contains no measured aligned depth for the baseline BAM.

DeepVariant 1.10.0 calls SNVs and indels. We score its PASS calls against
the [Q100 v5.0q draft](https://doi.org/10.64898/2026.09.23.752440) and
[v4.2.1](https://doi.org/10.1016/j.xgen.2022.100128) on GRCh38. Each score
uses that truth set's benchmark regions. v4.2.1 covers the autosomes.
Q100 also includes benchmark regions on chrX and chrY. The difficult-region
union, its complement, and the tandem-repeat subset come from
[GIAB's v3.6 stratifications](https://github.com/usnistgov/giab-stratifications).
The subsets can overlap.

Truvari scores OwnGenome's Manta 1.6.0 calls against the Q100 v5.0q SV
truth VCF and benchmark BED. Both callsets use PASS SVs of at least 50 bp.
Truvari skips standalone breakends because they lack a measured length.
Refinement uses MAFFT because the default aligner hit memory allocation
errors in this run. The benchmark settings follow
[the benchmark's usage instructions](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/NIST_HG002_v5.0q_variant-benchmarksets_README.md).

Precision divides matched query calls by assessed query calls. Recall
divides matched truth calls by truth calls in the benchmark regions.
F1 is the harmonic mean of precision and recall.

The offline benchmark scored the FASTQ run on 2026-11-28. It used pipeline
revision `3ccca49c65f82d4b7f180cc81ef473e1b6541a24`.
[Pipeline revision](https://github.com/GeiserX/OwnGenome/commit/3ccca49c65f82d4b7f180cc81ef473e1b6541a24)

The public HG002 accuracy run omitted step 50 (MEGAnE) because its GRCh38
k-mer set was unavailable. MEGAnE has a separate chr20 Alu benchmark
and Bash-to-Nextflow parity check in the release E2E suite. Whole-genome
step 50 execution is still pending a completed all-in release run that records
MEGAnE output. [Step 50 benchmark and E2E case](50-mei.md)

## Whole-genome scores

| Benchmark | Region | Class | Precision | Recall | F1 |
|---|---|---|---:|---:|---:|
| Q100 v5.0q | All | SNV | 0.995357 | 0.983920 | 0.989605 |
| Q100 v5.0q | All | Indel | 0.960130 | 0.883390 | 0.920163 |
| Q100 v5.0q | Difficult | SNV | 0.978805 | 0.927293 | 0.952353 |
| Q100 v5.0q | Difficult | Indel | 0.949825 | 0.854163 | 0.899457 |
| Q100 v5.0q | Outside difficult | SNV | 0.999516 | 0.999129 | 0.999323 |
| Q100 v5.0q | Outside difficult | Indel | 0.997928 | 0.996127 | 0.997027 |
| Q100 v5.0q | Tandem repeats | SNV | 0.960429 | 0.907855 | 0.933402 |
| Q100 v5.0q | Tandem repeats | Indel | 0.955750 | 0.888266 | 0.920773 |
| GIAB v4.2.1 | All | SNV | 0.998155 | 0.993138 | 0.995640 |
| GIAB v4.2.1 | All | Indel | 0.993567 | 0.987959 | 0.990755 |
| GIAB v4.2.1 | Difficult | SNV | 0.990293 | 0.964722 | 0.977340 |
| GIAB v4.2.1 | Difficult | Indel | 0.991050 | 0.983162 | 0.987090 |
| GIAB v4.2.1 | Outside difficult | SNV | 0.999866 | 0.999468 | 0.999667 |
| GIAB v4.2.1 | Outside difficult | Indel | 0.999734 | 0.999151 | 0.999442 |
| GIAB v4.2.1 | Tandem repeats | SNV | 0.990931 | 0.992801 | 0.991865 |
| GIAB v4.2.1 | Tandem repeats | Indel | 0.989010 | 0.977141 | 0.983039 |
| Q100 v5.0q | All | SV | 0.876108 | 0.231196 | 0.365848 |

## Whole-genome comparison floors

The offline comparison uses 51 floors across the 17 rows scored on
2026-11-28 at the pipeline revision above. These floors apply when
replaying the whole-genome benchmark. The release workflow checks only
the hosted chr20 scores described below.
[Whole-genome floors](https://github.com/GeiserX/OwnGenome/blob/main/assets/hg002-accuracy-full-genome.tsv)
· [Baseline counts](https://github.com/GeiserX/OwnGenome/blob/main/rust/crates/og-dev/tests/data/hg002-accuracy-baseline.tsv)

For each row, the false-positive and false-negative allowances are 5% of
the corresponding baseline error count, rounded up and bounded to 5–250
calls. The precision floor adds the false-positive allowance at fixed
query true positives. The recall floor moves the false-negative allowance
from truth true positives to false negatives. The F1 floor uses half of
each allowance, rounded down to whole calls, to catch smaller simultaneous
drops in precision and recall. Each floor rounds down to six decimal places.
These allowances are regression budgets for a single archived
whole-genome run.

The scoring script records the SHA-256 of each summary, truth VCF,
confident-region BED, reference, query VCF, and applicable stratification
files alongside the summary. The offline checker requires the expected
benchmark name and checks the summary hash and pinned input hashes.
It exits with status 1 when evidence is missing, hashes differ, a required row is
absent, or any metric falls below its floor.

## Hosted release benchmark

GitHub-hosted CI runs the shipped Nextflow DEEPVARIANT process once
with the WGS model and `--intervals chr20`. It starts from a prealigned
public HG002 GRCh38 chromosome 20 BAM from the DeepTrio case study.
The workflow checks the BAM, its index, the reference, the GIAB v4.2.1
truth VCF, and the confident-region BED against pinned SHA-256
checksums. It uses the pipeline's pinned DeepVariant, samtools, and
bcftools images and the pinned hap.py scorer. Hap.py scores PASS SNVs
and indels in the v4.2.1 confident regions on chr20.
[DeepTrio public input](https://github.com/google/deepvariant/blob/r1.10/docs/deeptrio-wgs-case-study.md#download-hg002-hg003-and-hg004-bam-files)

Two independent GitHub-hosted x86 jobs calibrated the floors on
2026-11-29. Both measured the same six scores. For each metric, use
the lower observed score and apply the error allowance above to that
run's counts. If the scores tie, use the lower floor. Round each floor
down to six decimals.
[Calibration job 1](https://github.com/Amigadelasmigas/OwnGenome/actions/runs/46302426039/job/141470118896)
· [Calibration job 2](https://github.com/Amigadelasmigas/OwnGenome/actions/runs/46302426039/job/141470119215)

| Class | Metric | Lowest calibration score | Absolute margin | Floor |
|---|---|---:|---:|---:|
| SNV | Precision | 0.999381179 | 0.000071179 | 0.999310 |
| SNV | Recall | 0.995443904 | 0.000238904 | 0.995205 |
| SNV | F1 | 0.997408656 | 0.000070656 | 0.997338 |
| Indel | Precision | 0.998108991 | 0.000428991 | 0.997680 |
| Indel | Recall | 0.994047619 | 0.000444619 | 0.993603 |
| Indel | F1 | 0.996074165 | 0.000175165 | 0.995899 |

The hosted workflow removes unused preinstalled toolchains and
Docker images. It requires at least 20.34 GB free on the benchmark and
Docker filesystems after cleanup, including 25% headroom above the
observed 16.27 GB of extra disk use.

The evidence includes the six scores, callset checksums, GNU time output,
a Nextflow task trace, and sampled runner memory and disk use. On pull
requests, a second run narrows the region in the Nextflow caller to 500 kb.
The workflow requires that the same accuracy check reject its SNP recall.

To prepare a release, dispatch `HG002 Accuracy` from `main` while it points
to the release commit. If the evidence is missing or expired after main
advances, dispatch the benchmark again from the protected release tag.
The tag's peeled commit must be on main.

```bash
gh workflow run hg002-accuracy.yml --ref v1.0.0
```

In GitHub Actions, wait for that exact HG002 Accuracy run to succeed.
With the CLI, pass its run ID to `gh run watch` with `--exit-status`.
Then dispatch Release from the same tag.

```bash
gh workflow run publish-release.yml --ref v1.0.0 -f tag=v1.0.0
```

Release requires the latest main-push attempt of each release workflow on
the tagged commit, including the E2E and strict Docs checks. If a selective
retry omitted a required job, choose **Re-run all jobs** in that workflow.

Release checks the latest qualifying HG002 dispatch on the tagged commit and
downloads that run attempt's artifact. The validator checks the archived
score and binary source. Before publication, Release confirms that the
approved CI and HG002 attempts are still current. Choose **Re-run all jobs**
in Release to refresh approval after a publisher-only retry. Pull requests
that change benchmark paths run the accuracy dry run once they carry the
`hg002-accuracy` label.

Use `publish-release.yml` for releases. The legacy `release.yml` workflow
is disabled, and release tags are protected against updates and deletions.

## Published comparisons

Chen et al. reported SNV precision 0.9990, recall 0.9937, and F1 0.9963
for BWA-MEM and DeepVariant on 30× PCR-free HG002 NovaSeq WGS in the
v4.2.1 GRCh38 benchmark regions. OwnGenome's v4.2.1 SNV floors are 0.998080,
0.993063, and 0.995602. Their BWA-MEM and GATK SNV precision of 0.9877,
recall of 0.9922, and F1 of 0.9899 would miss all three floors. The
library and aligner differ from the OwnGenome run.
[Chen et al., Tables S2 and S3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11610747/)

Figure 7 of the Roche and Google comparison shows about 0.9983 SNV F1
and 0.9957 indel F1 for DeepVariant 1.9 on 30× PCR-free HG002 NovaSeq
data in v4.2.1. OwnGenome's v4.2.1 All indel F1 floor is 0.990556.
The library and caller version differ.
[Roche and Google, Figure 7](https://diagnostics.roche.com/content/dam/acadia/whitepaper/399/747/SBX002_Google%20DV%20white%20paper_v1-0-0326-MC-US-17767.pdf)

The Constellation study reported Manta 1.6.0 SV F1 of 0.330 against its
Q100 v1.1 benchmark. The standard Illumina Methods describe a GRCh38 BAM
at 65×. Its truth set and Truvari settings differ from the OwnGenome run.
[Constellation, Figure 2D and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12633143/)

## Reproduce the run

Run from the repository root on an x86-64 Linux machine with Docker and
[the setup prerequisites](getting-started.md). Use separate checkouts so
setup and calling use the historical pipeline while read preparation and
scoring use the pinned benchmark helper. Set the four paths below to
absolute paths. Put the data and evidence on a disk with enough space for
[the full run and reference data](hardware-requirements.md).

```bash
set -euo pipefail
PIPELINE=/path/to/hg002-pipeline
SCORER=/path/to/hg002-scoring
export GENOME_DIR=/path/to/data
EVIDENCE=/path/to/evidence

git worktree add --detach "$PIPELINE" 3ccca49c65f82d4b7f180cc81ef473e1b6541a24
git worktree add --detach "$SCORER" 5a8418ac03452459b60b67b16de103ebee527467
mkdir -p "$EVIDENCE"
"$SCORER/scripts/ci/hg002-accuracy.sh" reads "$GENOME_DIR"
cd "$PIPELINE"
```

The download helper uses FETCH_TRIES and FETCH_WAIT from the environment.
The settings control total attempts and the delay in seconds between them.

In the historical pipeline checkout, use the standard setup command and the optional installers listed in
`assets/everything.tsv`. The run scope above omits the MEGAnE k-mer installer.

```bash
./scripts/setup.sh "$GENOME_DIR"
while IFS=$'\t' read -r kind flag _; do
    if [[ "$kind" == setup && "$flag" != --megane-kmers ]]; then
        STR_EXTRA_LOCI=yes ./scripts/setup.sh "$flag" "$GENOME_DIR" < /dev/null
    fi
done < assets/everything.tsv
```

Use `TOOLS` and the switches from `assets/everything.tsv` to launch the
HG002 run. The run used a Nextflow executor cap of 16 CPUs and 30 GB
of memory. Published results used hard links on the same filesystem as
the Nextflow work directory. `run-all.sh` writes the HTML report.

```bash
unset EVERYTHING
TOOLS=$(awk -F '\t' '$1 == "tool" && $2 != "mei" && $2 != "html_report" {
    printf "%s%s", sep, $2
    sep = ","
}' assets/everything.tsv)
export TOOLS
while IFS=$'\t' read -r kind name value _; do
    if [[ "$kind" == switch ]]; then
        export "${name}=${value}"
    fi
done < assets/everything.tsv
cat > "$EVIDENCE/executor.config" <<'NFCONF'
executor {
    cpus = 16
    memory = '30 GB'
}
NFCONF
INPUT=fastq THREADS=16 ./scripts/run-all.sh HG002 male \
    -c "$EVIDENCE/executor.config" --max_memory '30.GB' --publish_dir_mode link
```

## Reproduce the scores

Use a fresh EVIDENCE directory and the VCFs from the run. The
scoring script verifies the benchmark downloads and reference with the
hashes in `versions.env`. It runs the pinned hap.py container with
vcfeval for genotype-aware comparison and the pinned Truvari container
with MAFFT refinement.

```bash
cd "$SCORER"
./scripts/setup.sh --og "$GENOME_DIR"
./scripts/ci/hg002-accuracy.sh score "$GENOME_DIR" "$EVIDENCE"
sv_summary="$EVIDENCE/q100-sv/refine.variant_summary.json"
gate=assets/hg002-accuracy-full-genome.tsv
./bin/og dev evidence accuracy \
    "$EVIDENCE/q100.extended.csv" "$EVIDENCE/v421.extended.csv" \
    "$sv_summary" "$gate" versions.env
```

## Check the offline floors with altered calls

Use hap.py's annotated v4.2.1 VCF to select confirmed true SNVs from the
DeepVariant VCF. The first control removes one SNV for every 100 truth-matched
query calls. The second adds one false SNV for every 100 assessed query
calls. The added sites are within the v4.2.1 benchmark regions, at least 20
bases from every input variant and region boundary. The offline checker uses
the same thresholds for the measured run and both controls.

The controls removed 38,841 true SNV calls and added 38,938 false SNV
calls in their respective callsets.

The offline checker exited with status 1 for both controls on the v4.2.1
All SNV row. Removing calls lowered recall to 0.981597 against a floor of
0.993063. Adding calls lowered precision to 0.986686 against a floor
of 0.998080.

The offline comparison tests also replay the baseline with synthetic count
changes. The small-variant control increases false positives and false negatives
in every row. Three SV controls exercise the precision, recall, and F1
floors individually. A separate replay places 5,000 extra SNV false
positives in each outside-difficult SNV row and its corresponding All
row. The two altered VCFs above exercise the scorer and offline checker together.
[Offline comparison tests](https://github.com/GeiserX/OwnGenome/blob/main/rust/crates/og-dev/tests/release-hg002-accuracy.rs)

```bash
v421=HG002_GRCh38_1_22_v4.2.1_benchmark
reference="$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
./bin/og dev evidence accuracy-controls \
    "$GENOME_DIR/HG002/vcf/HG002.vcf.gz" "$EVIDENCE/v421.vcf.gz" \
    "$EVIDENCE/input/$v421.vcf.gz" "$EVIDENCE/input/${v421}_noinconsistent.bed" \
    "$reference" "$EVIDENCE/removed.vcf" "$EVIDENCE/added.vcf"

source "$SCORER/versions.env"

for control in removed added; do
    docker run --rm --user "$(id -u):$(id -g)" -v "$EVIDENCE:/evidence" "$BCFTOOLS_IMAGE" \
        bcftools sort -T /evidence/tmp -Oz -o "/evidence/$control.vcf.gz" "/evidence/$control.vcf"
    docker run --rm --user "$(id -u):$(id -g)" -v "$EVIDENCE:/evidence" "$BCFTOOLS_IMAGE" \
        bcftools index -t "/evidence/$control.vcf.gz"
    ./scripts/ci/hg002-accuracy.sh score "$GENOME_DIR" "$EVIDENCE" "$control.vcf.gz"
    status=0
    ./bin/og dev evidence accuracy \
        "$EVIDENCE/q100.extended.csv" "$EVIDENCE/$control.extended.csv" \
        "$sv_summary" "$gate" versions.env 2> "$EVIDENCE/$control.gate.log" || status=$?
    test "$status" -eq 1
    grep -q '^og dev evidence: accuracy gate failed:' "$EVIDENCE/$control.gate.log"
done
```
