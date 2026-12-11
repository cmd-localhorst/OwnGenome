# Step 3d: Octopus Variant Caller (Alternative)

Haplotype-aware Bayesian variant caller. Optional 5th caller for benchmarking or potential FreeBayes replacement.

---

## What It Does

Octopus jointly calls SNPs and indels using a haplotype-based model that considers multiple candidates simultaneously. Unlike GATK's fixed-ploidy model, Octopus uses a variable-ploidy approach that handles complex regions more accurately.

## Why

- **Better than FreeBayes in benchmarks** — higher precision with comparable sensitivity, and significantly faster
- **Lower memory than FreeBayes** — typically < 8 GB vs FreeBayes' 13+ GB peaks
- **Multithreaded** — unlike FreeBayes which is single-threaded
- **Haplotype-aware** — considers multiple variant candidates in a window, reducing false calls from alignment artifacts

## Tool

**Octopus** v0.7.4 — Bayesian haplotype-based mutation calling.

- Paper: Cooke et al., Nature Biotechnology 2021 (doi:10.1038/s41587-021-00861-3)
- Source: [github.com/luntergroup/octopus](https://github.com/luntergroup/octopus)

## Docker Image

- `OCTOPUS_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Command

```bash
export GENOME_DIR=/path/to/data
./scripts/03d-octopus.sh <sample_name> [male|female]

# Test on one chromosome first:
INTERVALS=chr22 ./scripts/03d-octopus.sh <sample_name> [male|female]
```

For a bounded region, use 1-based inclusive coordinates. For example, `INTERVALS=chr22:100-101` calls both bases and `INTERVALS=chr22:100-100` calls one base. Use spaces between regions and choose regions that do not overlap. The script converts the bounds to Octopus coordinates for every sex.

With `male`, chrX and chrY are called with ploidy 1 outside the pseudoautosomal regions (`assets/par_grch38.bed`), as step 03 does, so a male sample gets no impossible heterozygous call there. Octopus sets ploidy per contig, not per region, so those parts are called in a run of their own and joined with the rest. `female` calls every contig as Octopus does by default: diploid, except chrY and chrM, which it calls haploid. With no sex, the sex `run-all.sh` recorded for the sample in `logs/run_status.tsv` counts; with none there either, Octopus' default holds and a note says so.

## Output

| File | Location | Description |
|---|---|---|
| VCF | `vcf_octopus/<sample>.vcf.gz` | Germline variant calls |
| Index | `vcf_octopus/<sample>.vcf.gz.tbi` | Tabix index; the step writes it with bcftools when Octopus did not |
| Run record | `vcf_octopus/<sample>.run` | How the VCF was called: `INTERVALS`, the BAM and its content stamp, the reference and the image |

## Runtime

Not measured here, for the whole genome or for `INTERVALS=chr22`. The [runtime table](hardware-requirements.md#runtime-per-step) lists an estimate for Octopus (~2-4 h), not a measurement.

| Dataset | Threads | Memory |
|---|---|---|
| 30X WGS | 8 | ~8-12 GB |
| chr22 only | 4 | < 4 GB |

## Notes

- Outputs to `vcf_octopus/` to maintain isolation from the default DeepVariant calls
- A rerun keeps a finished VCF only when its index is there and its run record matches this run: the same `INTERVALS`, reference, image and BAM (by size, modification time and the sha256 of its first and last MiB). Otherwise it calls again ([reruns](03-variant-calling.md#alternative-callers-reruns))
- Supports `ALIGN_DIR` variable for BWA-MEM2 alignments: `ALIGN_DIR=aligned_bwamem2 ./scripts/03d-octopus.sh sample`
- The next run regenerates older bounded VCFs for female or unspecified sex to restore the first base of each interval.
- The benchmark script (`benchmark-variants.sh`) auto-discovers `vcf_octopus/` for pairwise concordance analysis
- Octopus is a good candidate to replace FreeBayes (which is slow, single-threaded, and memory-heavy) as the default alternative caller
