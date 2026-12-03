# Hardware and Storage Requirements

Everything you need to know about disk space, RAM, CPU, and runtime before starting. This page is the one place for the download sizes, the per-step runtimes and the totals; the other pages link here instead of repeating them.

## TL;DR

- **1 sample:** 500 GB free disk from a BAM, about 700 GB from FASTQ ([disk](#total-disk-requirements)), 16 GB RAM ([RAM](#ram-requirements)), 4+ CPU cores
- **2 samples:** 1 TB free disk, 32 GB RAM, 8+ CPU cores (recommended)
- **First-time setup downloads:** ~73 GB for the default run, ~248 GB with the optional annotation databases ([table](#shared-reference-data-one-time))
- **Time per sample:** a default `run-all.sh` from FASTQ took about 20-21 h on a 16-thread server, measured on 30-40x genomes; on 8 CPUs plan for more than a day (not measured). DeepVariant is most of it: 8 h 50 min to 13 h 30 min ([runtime](#runtime-per-step))
- **GRIDSS (step 4b, opt-in):** needs a 32 GB container on its own, so 32 GB of RAM or more

---

## Disk Space Breakdown

### Per-Sample Storage

| Data | Size | When Created | Can Delete After? |
|---|---|---|---|
| Raw FASTQ (gzipped) | 60-90 GB | You bring this | Keep (original data) |
| Sorted BAM + index | 80-120 GB | Step 2 (alignment) | After all BAM-dependent steps complete |
| VCF + index | 80-200 MB | Step 3 (variant calling) | Keep (needed by many steps) |
| Manta SV VCF | 1-5 MB | Step 4 | Keep |
| AnnotSV TSV | 25-35 MB | Step 5 | Keep |
| ClinVar hits | <1 MB | Step 6 | Keep |
| PharmCAT report | 1-5 MB | Step 7 | Keep |
| ExpansionHunter output | <1 MB | Step 9 | Keep |
| TelomereHunter output | 50-200 MB | Step 10 | Keep |
| VEP annotated VCF (`.vcf.gz`) | less than its 2-5 GB uncompressed size (the bgzipped size is not measured here) | Step 13 | Keep (comprehensive annotation) |
| CPSR report + data | 50-200 MB | Step 17 | Keep |
| CNVpytor .pytor file + calls | 5-15 GB | Step 18 | .pytor file can be deleted |
| Delly BCF + VCF | 5-20 MB | Step 19 | Keep VCF, delete BCF |
| Mito analysis output | 50-200 MB | Step 20 | Keep |
| **Subtotal per sample** | **150-250 GB** | | |
| Trimmed FASTQ pair, in `<sample>/nextflow/work` | 60-90 GB | `run-all.sh` from FASTQ: fastp | After a good run |
| Second copy of the BAM, in `work/` (none when published by hard link) | 80-120 GB | `run-all.sh` from FASTQ: alignment | After a good run |
| **Peak per sample from FASTQ, until `work/` is deleted (estimate)** | **~290-460 GB** | | |

A run from FASTQ needs more space than a run from a BAM. Until you delete `<sample>/nextflow/work`, it holds the trimmed reads (60-90 GB, [step 1b](01b-fastp-qc.md)) and a second copy of the BAM (80-120 GB) when the BAM is published by copying (`publish_dir_mode = 'copy'`, the default in `nextflow.config`). The alignment writes no SAM file: minimap2 is piped into `samtools fixmate`, `sort` and `markdup` in one task. The peak is an estimate summed from the rows above, not a measurement: the subtotal (150-250 GB) plus the trimmed reads (60-90 GB) plus the second BAM (80-120 GB) is 290-460 GB. It leaves out the temporary files `samtools sort` writes in the task's work directory while it aligns; they are removed when the task ends, and their size has not been measured here. `run-all.sh` passes `--publish_dir_mode link`, so the BAM is stored once, when a probe link from `work/` to the output directory works and it runs as root or Linux's `fs.protected_hardlinks` is 0. It chooses nothing when you pass `--publish_dir_mode` (your mode is used) or `-w`, `-work-dir`, `-c` or `-config`, or set `NXF_WORK` (the copy default stays, unless your config sets another mode). Once the run succeeded and the results look right, delete `<sample>/nextflow/work`; the next run then starts from scratch.

### Shared Reference Data (One-Time)

One row per download, in GB as `wget` and `du -h` count them (1 GB = 2^30 bytes); the download sizes were read from each server on 2026-10-02 (the two step 17 rows on 2026-10-03). Each total is the sum of the rows above it; the `setup.sh` line is the sum of the rows it names. [Reference setup](00-reference-setup.md) has the commands, under a heading per database with the same size.

**Default run** (`setup.sh` downloads all these rows. `--no-clinical-data` skips both VEP caches and the PCGR bundle):

| Resource | Download | On disk | Used by |
|---|---|---|---|
| GRCh38 no-ALT analysis set, FASTA + `.fai` (unpacked by `setup.sh`) | ~0.8 GB | ~3 GB | every step |
| ClinVar VCF + chr-renamed and pathogenic-only copies | ~0.2 GB | ~0.4 GB | step 6 |
| AnnotSV annotations | ~5 GB | ~20 GB | step 5 |
| VEP cache, release 116 | ~26 GB | ~30 GB | step 13 |
| PCGR/CPSR ref data bundle (20260620) | ~7 GB | ~7 GB | step 17 |
| VEP cache, release 115 | ~24 GB | ~28 GB | step 17 (CPSR's own VEP) |
| Docker images | ~10-15 GB | ~10-15 GB | every step |
| **Total, default run** | **~73-78 GB** | **~98-103 GB** | |
| With `--no-clinical-data` (first three rows + Docker images) | ~16-21 GB | ~33-38 GB | |

While a VEP cache installs, the tarball and the unpacked tree are on disk together (`install_vep_cache` in `scripts/lib/common.sh`; the tarball then stays in the downloads folder): 56 GB peak for release 116 and 52 GB for release 115. The bundle needs 15 GB peak. Setup adds a 5 GB margin to each check and warns when it skips an item. The three clinical downloads add about 57 GB to transfer and 65 GB on disk. Allow 1 to 3 hours. To retry only these downloads, run `./scripts/setup.sh --clinical-data "$GENOME_DIR"`.

**Optional** (only for the step named):

| Resource | Download | Used by |
|---|---|---|
| Fine-grained ancestry panel (gnomAD HGDP + 1000 Genomes, phased) | ~19 GB, kept in the downloads folder; the installed panel takes 1.7 GB | step 26b, `setup.sh --ancestry-fine-panel` |
| T1K HLA index (built from IPD-IMGT/HLA) | ~0.05 GB | step 8, built on first run |
| CNVpytor GC/mask files | ~0.09 GB | step 18, `setup.sh --cnvpytor-data` |
| PyPGx bundle | ~0.4 GB | step 32, `setup.sh --pypgx-data` |
| GATK somatic resources and indexes | ~3 GiB | steps 29 and 49, `setup.sh --somatic-data` |
| Classic BWA index | Built locally, ~5 GB on disk and ~5.4 GB RAM during the build | step 04b, `setup.sh --bwa-index` |
| AADR ancient panel, 1240K (7.1 GB `.geno`; 1.05 GiB kept, 9.6 GiB of extra disk at the peak while it builds) | ~7.1 GB (the `.geno`) plus three small files | step 44, `setup.sh --ancient-panel` |

Use `setup.sh --everything` to install the full set of [optional step resources](00-reference-setup.md#install-data-for-an-everything-run). Reserve space for both the installed resources and the largest installer’s temporary files.

### Annotation Databases (Optional, for Steps 30-31)

These databases enable deeper pathogenicity scoring via vcfanno (step 30) and variant prioritization via slivar (step 31). All are optional — the pipeline detects which are present and skips missing tracks.

| Resource | Download | License |
|---|---|---|
| CADD v1.7 whole-genome SNVs | ~81.5 GB | Non-commercial |
| CADD v1.7 gnomAD indels | ~1.2 GB | Non-commercial |
| SpliceAI masked SNV scores | ~27 GB | Academic and not-for-profit only |
| SpliceAI masked indel scores | ~64 GB | Academic and not-for-profit only |
| REVEL v1.3 | ~0.6 GB | [REVEL terms](00-reference-setup.md#revel-v13-06-gb) |
| AlphaMissense | ~0.6 GB | CC BY-NC-SA 4.0 |
| gnomAD v4.1 gene constraint | ~0.09 GB | ODC-ODbL |
| **Total, annotation databases** | **~175 GB** | |

The REVEL authors make the scores freely available for non-commercial use. The [Zenodo record](https://doi.org/10.5281/zenodo.7072866) lists ODbL 1.0. The authors give a contact for other uses on the [REVEL download page](https://sites.google.com/site/revelgenomics/downloads).

### Total Shared Data

| Scenario | Download Size |
|---|---|
| Default run | ~73-78 GB |
| Default run + annotation databases | ~248-253 GB |

Setup keeps the raw downloads in the downloads folder ([The downloads folder](00-reference-setup.md#the-downloads-folder)), so they stay on disk after the install: about 69 GB for a plain setup and about 344 GB for `--everything`. `bin/og setup plan` prints the figure for your options and the free disk. `setup.sh --no-keep-downloads` deletes each one once it is installed, and `bin/og setup prune` deletes them later.

### Total Disk Requirements

| Scenario | Minimum Free Space |
|---|---|
| 1 sample, core steps only (2-3-6-7) with the step scripts | 200 GB |
| 1 sample from a BAM, full pipeline | 500 GB |
| 1 sample from FASTQ with `run-all.sh`, until `<sample>/nextflow/work` is deleted | 700 GB (the estimated peak above plus ~100 GB of default reference data is ~560 GB; the rest is room for the sort's temporary files, not measured) |
| 2 samples, full pipeline, `work/` deleted after each FASTQ run | 1 TB |
| 2 samples + keeping intermediates | 1.5 TB |

> **Tip:** After the pipeline completes, the single largest file is the BAM (80-120 GB per sample, the figure every page uses). If you're done with all BAM-dependent steps (4, 9, 10, 15, 16, 18, 19, 20), you can keep it as a CRAM with [step 34](34-cram-archive.md) (about half the size), or delete the BAM entirely if you keep the FASTQ (you can always re-align).

---

## RAM Requirements

Every step runs in a Docker container with a hard `--memory` limit. The two entry points set it differently. A step script passes its own `--cpus` and `--memory`. The pipeline gives each task the CPUs and memory that `conf/base.config` gives its label, or its name where a step's request follows its script, doubles the memory on the one retry after an out-of-memory exit, and caps both at `--max_cpus` and `--max_memory`.

| Step | Script: CPUs / memory | Pipeline: CPUs / memory |
|---|---|---|
| 2 (minimap2 alignment) | `THREADS` (8) / 32 GB | 8 / 32 GB (minimap2 piped into samtools, one task) |
| 3 (DeepVariant) | `THREADS` (8) / `DV_MEM` (32 GB) | 8 / 32 GB |
| 4 (Manta) | `THREADS` (8) / 16 GB | 8 / 16 GB |
| 4a (TIDDIT) | `THREADS` (4 standalone) / `TIDDIT_MEM` (16 GiB) | Run after Nextflow with `TIDDIT=true` |
| 6 (ClinVar screen) | 2 / 2 GB | 2 / 4 GB |
| 7 (PharmCAT) | up to 2 / 4 GB | 2 / 4 GB |
| 9 (ExpansionHunter) | `THREADS` (4) / 4 GB | 4 / 8 GB |
| 10 (TelomereHunter) | `THREADS` (4) / 4 GB | 4 / 8 GB |
| 13 (VEP) | `THREADS` (8) / 2 GB per thread, at least 8 GB | 8 / 16 GB |
| 17 (CPSR) | 4 / 16 GB | 4 / 16 GB (CPSR needs 16 GB) |
| 18 (CNVpytor) | 4 / 8 GB | 4 / 8 GB |
| 19 (Delly) | 4 / 8 GB | 4 / 8 GB |
| 25 (PRS): scoring files written as pgsc_calc reads them | no limit | `PRS_PREPARE` 1 / 2 GB |
| 25 (PRS): score positions genotyped from the gVCF | 2 / 8 GB | `PRS_SCORE_SITES` 2 / 4 GB |
| 25 (PRS): pgsc_calc, each of its tasks | `PGSC_MAX_MEMORY` (three quarters of the RAM) | `PRS` 4 / 24 GB, given to pgsc_calc as `--max_memory` |
| 38 (GLnexus joint call) | `THREADS` (8) / `GLNEXUS_MEM` (32 GiB) | 4 / 32 GiB, capped by `--max_memory` |
| 44 (ancient populations): smartpca | `THREADS` (8) / 8 GB | `ANCIENT_PCA` 4 / 8 GB |
| `setup.sh --ancient-panel`: smartpca over the whole AADR release | `THREADS` (8) / 12 GB | not a pipeline task |
| 50 (MEI): MEGAnE | `THREADS` (8) / 16 GB | `MEI` 8 / 16 GB |
| 50 (MEI): AnnotSV on the insertions and the calls table | 4 / 8 GB for AnnotSV, 1 / 2 GB for the table | `MEI_REPORT` 4 / 8 GB with `--annotsv_annotations`, 1 / 2 GB without |
| 53 (Locityper) | `THREADS` (8) / `LOCITYPER_MEM` (24 GiB) | 8 / 32 GiB, capped by `--max_memory` |

Steps 4a, 38 and 53 check the container engine's memory at script startup. A limit of N GiB requires the engine to report at least N decimal GB (N × 1,000,000,000 bytes). The scripts stop before starting the tool if the engine reports less. Set `TIDDIT_MEM`, `GLNEXUS_MEM`, or `LOCITYPER_MEM` in whole GiB to change the corresponding script's limit.

TIDDIT removes its private workspace after each call. Set `TIDDIT_KEEP_WORK=true` to keep the workspace and log when a call fails. TIDDIT prints the workspace path when it keeps it.

These are limits, not measured peaks. The two step 44 rows were measured on a 4-CPU GitHub runner on public HG002 ([step 44, Runtime](44-ancient.md#runtime)): the setup's containers held 7.6 GiB of anonymous memory at most (the sampler does not record which container, convertf or smartpca), and the largest container's whole charge, file cache included, reached 11.6 of its 12 GiB; step 44's smartpca used 1.2 GiB. The peaks measured for each task in the end test are in the [runtime table](#runtime-per-step): on 30-40x genomes the alignment task (minimap2 and samtools together) peaked at 18.3-18.4 GB and DeepVariant at 15.9-16.5 GB. For step 25, `PRS_PREPARE` (`og prs format`) peaked at 677 to 698 MB on all 15 scores, and on the nine scores measured before the four small lipid and blood-pressure scores joined the list pgsc_calc's first task, run on one thread, needed about 14 to 18 GB on a GitHub runner without a genome, and 12.7 to 13.5 GiB on the three end-test genomes ([step 25, Memory](25-prs.md#memory)). Your own run records pgsc_calc's task peaks in `prs/pgsc_calc/pipeline_info/execution_trace.txt`; the `PRS` row of the pipeline's trace is only the launcher.

**Minimum system RAM:** 16 GB. `run-all.sh` passes the machine's RAM as `--max_memory` (the container engine's when it has less, as on Docker Desktop and colima), so on a 16 GB machine the 32 GB tasks run capped at about 15 GB. A task that needs more is killed (exit 137); its one retry asks for double, and the cap cuts that back to the same 15 GB. With the step scripts, lower DeepVariant's shards and memory with `THREADS` and `DV_MEM`, for example `THREADS=4 DV_MEM=12g ./scripts/03-deepvariant.sh <sample> [male|female]`. Steps 4a, 38 and 53 read `TIDDIT_MEM`, `GLNEXUS_MEM` and `LOCITYPER_MEM`, respectively. Most other step scripts set a fixed `--memory` limit. Step 25's pgsc_calc is the exception that does not fit: its first task needs about 14 to 18 GB on the default scores and was killed under a 14.1 GB limit when the host has no swap, so a 16 GB machine needs swap for it ([step 25, Memory](25-prs.md#memory)).
**Recommended:** 32 GB or more, so minimap2 and DeepVariant get close to the 32 GB they ask for.
**GRIDSS (step 4b, opt-in):** its container takes 32 GB (a 23.75 GiB Java heap; the rest stays for native memory, BWA and the file cache), so it needs a machine with 32 GB or more even when nothing else runs.
**Java tools:** every Java tool (GATK, Picard, GRIDSS, Beagle, hap-ibd, HaploGrep 3, haplocheck, PharmCAT, Exomiser, and RTG Tools inside `hap.py` in `scripts/benchmark-variants.sh`) gets an explicit heap of at most three quarters of its container or task memory less 256 MiB: 1.25 GiB in 2 GB, 2.75 GiB in 4 GB, 5.75 GiB in 8 GB, 11.75 GiB in 16 GB, 23.75 GiB in 32 GB. The rest stays for the memory Java uses outside its heap and for the file cache, which counts against the same limit. Every Java launch also passes `-XX:+ExitOnOutOfMemoryError`, so an out-of-heap failure exits with code 3 instead of 1; Nextflow retries exit 3 once with double memory (matching cgroup OOM kills, exit 137) and raises the heap with it. A container or task under 1 GB is refused before the tool starts. The rule is in `scripts/lib/jvm-heap.sh` and `modules/local/jvm_heap.nf`.
**Scattered callers (steps 03a, 03b, and 29 with `INTERVALS=genome`):** each worker's container has an 8 GiB limit. The scripts run at most `THREADS`/2 workers, with a minimum thread allowance of one, and reduce that count to fit the bytes Docker or Podman reports. `SCATTER_JOBS` can lower the count. If the engine reports less than 8 GiB, the script stops before launching a worker. Standalone preflight checks the nominal machine class in decimal GB, and scatter sums the exact bytes in the container limits so simultaneous workers fit in the engine's memory.

---

## CPU Requirements

Each pipeline task asks for the CPUs that `conf/base.config` gives its label or its name: 1, 2, 4 or 8. The 8-CPU tasks are minimap2 (the index, and the alignment with its duplicate marking in the same task), fastp, DeepVariant, Manta and VEP. `--max_cpus` and `--max_memory` cap each task; `run-all.sh` passes the machine's CPU count (or `THREADS`) and its RAM. They do not limit how much runs at once: Nextflow starts tasks until their requests fill the machine's CPUs and RAM. Docker Desktop and colima run the containers in a VM that is usually smaller than the Mac. When `docker info` reports fewer CPUs or less memory than the host, `run-all.sh` passes the VM's figures instead, in whole GB. It also writes them to `<sample>/nextflow/executor.config` and passes that file with `-c`. Nextflow then fills the VM, not the Mac, and a task that does not fit waits for room instead of being killed inside the VM. On native Linux the engine reports the host's figures, and nothing changes. `MAX_JOBS` is no longer read.

**DeepVariant's shards.** `run-all.sh` runs DeepVariant with at most 8 shards, however many cores the machine has, and fewer when `--max_cpus` (`THREADS`) is lower. More cores help the steps that run beside it. To give DeepVariant more, run `scripts/03-deepvariant.sh` with `THREADS=N` (its `--cpus` and `--num_shards`), or pass `-c` with a `withName: 'DEEPVARIANT'` block:

```groovy
// dv16.config, used as: ./scripts/run-all.sh <sample> <sex> -c dv16.config
process {
    withName: 'DEEPVARIANT' {
        cpus = 16
    }
}
```

`--max_cpus` still caps it. Its memory at 16 shards has not been measured; the request stays at 32 GB. The shard count is part of DeepVariant's command, so changing it makes `-resume` run DeepVariant again. `make_examples` runs one process per shard; upstream says `call_variants` on CPU scales sub-linearly ([DeepVariant details](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details.md#call_variants)).

- **Minimum:** 4 cores. DeepVariant then runs 4 shards and, extrapolated from the 8-CPU run, likely takes more than a day on its own (not measured).
- **Recommended:** 8 to 16 cores. On 8, each 8-CPU task runs alone ([what runs at once](#what-runs-at-once)); on 16, the BAM steps run beside DeepVariant. On a 16-thread server a default run from FASTQ took about 20-21 h ([runtime](#runtime-per-step)).

### A shared host

Each step has a hard memory limit. On the `run-all.sh` path, CPU is a Docker share (Nextflow passes `--cpu-shares`, 1024 per requested CPU), not a cap. An idle machine lends a task every core, and on a busy one the pipeline's tasks outweigh a default container (1024). Only the single-step scripts use hard `--cpus` caps. The repo sets no low-priority option.

To let the other services on the machine win, give the pipeline fewer shares and a smaller total in a config file:

```groovy
// shared-host.config, used as:
//   THREADS=6 ./scripts/run-all.sh <sample> <sex> --max_memory 24.GB -c shared-host.config
// This value replaces the docker profile's container options, so it repeats --network none.
// A process with container options of its own keeps them instead and does not
// get the lower share: EXOMISER and MITO_VARIANTS (in their modules), and
// VNTYPER and CNVPYTOR (the docker profile in nextflow.config). Give
// those a withName block of their own with their options plus --cpu-shares.
process.containerOptions = '--network none --cpu-shares 256'
// PRS runs on the host. Its nested pgsc_calc sets its own network policy.
process {
    withName: 'PRS' {
        containerOptions = '--cpu-shares 256'
    }
}
// Everything running at once stays within this. Keep it at least --max_cpus and
// --max_memory, or Nextflow refuses the tasks that ask for more.
executor {
    cpus   = 6
    memory = 24.GB
}
```

Check the shares on a running task: `docker ps` lists the pipeline's containers as `nxf-...`, and `docker inspect -f '{{.HostConfig.CpuShares}}' <container>` should print 256. On Docker Desktop and colima, `run-all.sh` already writes an `executor` block with the VM's CPUs and memory to `<sample>/nextflow/executor.config`. It passes that file before your options, so each setting in an `executor` block of your own (`-c`) wins over it; a setting you leave out keeps the VM's figure. Keep `THREADS` and `--max_memory` no larger than your block, or Nextflow refuses the tasks that ask for more. Without a block of your own, `run-all.sh` never books less than a cap you set: `THREADS`, `--max_cpus` or a whole-GB `--max_memory` above the VM's figure raises the CPUs or memory in `executor.config` to it, and a `--max_memory` in other units leaves the memory to Nextflow. The run then starts as it would without the VM's figure, and a task the VM cannot hold can be killed (exit 137); `run-all.sh` prints a `[Resources]` line that says so.

### Runtime per step

The figures below are measured, from our end test: three real 30-40x human whole genomes, run with `run-all.sh` in October 2026 on a 16-thread, 62 GB desktop-class server with the data on an SSD, while the server ran its other services. DeepVariant ran on the CPU. Each task had its default request from `conf/base.config`; on this path a task's CPUs are a Docker share, not a cap, so a task could use more cores than it asked for when the host had them free. fastp and the alignment have two runs, from the two samples that started from FASTQ in these runs (the third sample's alignment ran on an earlier version of the pipeline that split it into two tasks, and is left out); the other steps have one run per sample, and a step that ran again on a sample counts every completed run. Each figure is the range across those runs, taken from Nextflow's trace: the task's wall time, its `peak_rss` and its average `%cpu` (in cores). `peak_rss` adds up the resident memory of the task's processes, shared and file-mapped pages included, so it can be more than the container was charged: CPSR showed up to 15.6 GB under its 8 GB limit and was not killed there; on another whole genome it was killed at that limit, so CPSR now asks for 16 GB.

DeepVariant 1.10 with 8 shards took 8 h 50 min to 13 h 30 min. In the 13.5 h run, on an 8-CPU, 24 GB budget, `make_examples` took about 10.5 h, `call_variants` about 3 h and `postprocess_variants` under an hour; on a busy host `make_examples` ran at about half the speed it reached on a quiet one. Upstream reports 1 h 9 min on a 96-vCPU cloud machine ([DeepVariant r1.10 metrics](https://github.com/google/deepvariant/blob/r1.10/docs/metrics.md)), about 110 vCPU-hours, which agrees.

A step the end test did not run says "not measured"; where it shows a time, that is the step page's estimate. Step pages link here instead of giving their own figure.

Both ends of each measured figure are also in `assets/steps.tsv` (`hours_low` and `hours`). Until a box has run a step under Nextflow, `og run eta` uses the lower end as the low end, never scaled, and the upper end as the high end; only the high end is multiplied by 16 / cores, on a box with fewer than 16 cores, and it is never scaled down. A step this table does not measure, including one that shows only an estimate, gets no number. Once the box has a trace of the step, it uses the step's own times from the last 5 runs on that box instead ([How long is left](run-state.md#how-long-is-left)).

| Step | Wall time | Peak memory | CPU (cores) | Notes |
|---|---|---|---|---|
| 1 ORA to FASTQ | not measured (estimate ~30 min) | | | only for Illumina ORA input |
| 1b fastp | 15-20 min | 1.4 GB | 7.1-7.7 | |
| 2 minimap2 index | 1-3 min | 11.4 GB | 1.0-1.6 | once per reference |
| 2 Alignment (minimap2, fixmate, sort, markdup) | 3 h 51 min - 5 h 21 min | 18.3-18.4 GB | 7.4-8.1 | one task |
| 3 DeepVariant | 8 h 50 min - 13 h 30 min | 15.9-16.5 GB | 7.3-8.9 | 8 shards; 1 h 9 min on 96 vCPUs upstream |
| 4 Manta | 22-41 min | 1.0-1.2 GB | 7.8-7.9 | |
| 5 AnnotSV | 1-1.5 min | 1.3-1.7 GB | 0.8-1.0 | |
| 6 ClinVar screen | 30 s - 1 min | 42 MB | 0.8-1.0 | |
| 7 PharmCAT | 30 s - 1 min | 0.6-0.8 GB | | the VCF preprocessor 25-48 s, then PharmCAT 6-16 s |
| 8 HLA typing (T1K) | 35 min - 1 h 5 min | 2.8-3.0 GB | 1.1-1.6 | plus 12-26 s once to build the index |
| 9 ExpansionHunter | 2-6 s | 0.2 GB | 1.1-2.2 | |
| 9b Stranger | about 1 s | | | |
| 10 TelomereHunter | 1 h 11 min - 1 h 32 min | 0.1 GB | 1.0 | |
| 11 ROH | 10-18 s | 53 MB | 0.9-1.0 | |
| 12 Mito haplogroup | 4-22 s | 0.2 GB | | the chrM extraction, haplogrep3 and haplocheck together |
| 13 VEP | 4 h 3 min - 4 h 37 min | 2.6-3.0 GB | 5.7-6.1 | PASS records only, 8 forks |
| 14 Imputation prep (opt-in) | not measured (estimate ~10 min) | | | |
| 15 duphold | 3-4 min | 1.0 GB | 3.2-4.1 | plus about a second for its filter |
| 16 indexcov | 1-3 s | | | |
| 16b mosdepth | 2-3 min | 1.9 GB | 2.7-3.5 | the time is the genome-wide pass only; the gene callability pass adds 3.5-4 min (measured on public HG002 30x, without `--fast-mode`, which costs it about 37% more CPU time), so the step takes about 6-7 min on 30x ([step 16b](16b-mosdepth.md#runtime)) |
| 17 CPSR | 17-36 min | 12.3-15.6 GB (`peak_rss`, see above) | 1.8-2.3 | |
| 18 CNVpytor | 14-20 min | 1.4-2.7 GB | 2.3-3.7 | |
| 19 Delly | 21 min - 3 h 19 min | 1.2-3.1 GB | 1.0-1.1 | five runs: 21 and 25 min on two samples, 1 h 35 min to 3 h 19 min in three runs on the third |
| 20 Mito variants (Mutect2) | 1-2 min | 1.3-2.5 GB | 2.7-3.2 | |
| 21 Cyrius (opt-in) | not measured (estimate ~5-15 min) | | | `setup.sh --cyrius` installs it once |
| 22 SV consensus | 2-10 s | | | SURVIVOR's preparation, merge and sort together |
| 23 Clinical filter | 2.5-6.5 min | under 50 MB | 0.9-1.2 | measured when `bin/csq_rank.awk` ranked the PASS records, most of the time; `og vcf csq-rank` replaced it ([stage by stage](#the-clinical-filter-stage-by-stage)) |
| 24 HTML report | not measured in the end test (estimate ~1-3 min) | | | `run-all.sh` runs it after the pipeline, outside the trace; measured apart on the same genomes: 11-15 s, 0.4 GB, and as long again for the text report ([the report step](#the-report-step)) |
| 25 PRS | 54 min - 1 h 17 min per sample, plus 6-11 min once per run | see notes | | genotyping the score positions 21-31 min (1.1 GB), then pgsc_calc 33-51 min with 24 GB granted ([its tasks' memory](25-prs.md#memory)); preparing the scoring files 6-11 min, 11.3-12 GB, once per run |
| 26 Ancestry (opt-in) | not measured on a genome | | | [step 25's panel numbers](25-prs.md#the-reference-panel-on-a-github-hosted-runner) were measured on a test target |
| 26b Fine-grained ancestry (opt-in) | not measured in the end test | | | one run on a public whole-genome gVCF with the full panel and 4 threads: 18 min, peak 1.9 GB (Beagle); the painting 29-31 s and 647 MiB ([step 26b](26b-ancestry-fine.md#on-a-whole-genome)). In CI on a reduced panel: 1 min 19 s for the fractions and one painted chromosome |
| 27 CPIC lookup | 3-5 s | | | |
| 28 MultiQC | about 3 s | 0.1-0.2 GB | | |
| 29 Somatic (opt-in) | not measured (estimate ~2-6 h) | | | under 5 min on a few genes with `INTERVALS` (estimate) |
| 30 vcfanno | not measured (estimate ~5-15 min, plus 2-3 min with CADD) | | | not in the end test |
| 31 slivar | 4-10 min | under 50 MB | 0.9-1.2 | almost all of it the prioritising pass |
| 32 pypgx | 5.5-10 min | 3.9-4.1 GB | 2.0-2.4 | plus 5-10 s for the CYP2D6 depth check |
| 36 PGx consensus | 1-7 s | | | |
| 3d Octopus (alternative) | not measured (estimate ~2-4 h) | | | |
| 4b GRIDSS (opt-in) | not measured (estimate ~4-8 h) | | | |

| Run | Runtime |
|---|---|
| Default `run-all.sh` from FASTQ, 16 threads | 20 h 14 min and 20 h 52 min, measured (two runs; one stopped at PRS and finished it with a 39-minute `-resume`) |
| Default `run-all.sh` from a BAM, 16 threads | not measured end to end; the two FASTQ runs less their fastp and alignment come to about 14.5-17 h |
| `-resume` that runs pgsc_calc again, and what follows it | 39-52 min, measured (two runs) |
| DeepVariant alone, 8 shards | 8 h 50 min - 13 h 30 min, measured (three runs) |
| DeepVariant alone, 96 vCPUs | 1 h 9 min (upstream r1.10 metrics) |
| DeepVariant alone, 4 CPUs | likely more than a day (extrapolated, not measured) |
| Default `run-all.sh`, 8 CPUs | not measured; plan for more than a day, because each 8-CPU task then runs alone |

### The report step

`run-all.sh` writes both reports ([step 24](24-html-report.md)) after the pipeline, outside Nextflow's trace, so the end test above has no time for them. We measured them apart on the same three genomes in November 2026, on `main` at e7d5919 and on the same server, while it ran other work (load average 10-14). Both scripts then ran the Python renderer `bin/render_report.py`. Step 24, the Nextflow `HTML_REPORT` module and `scripts/generate-report.sh` now run `og report render` instead, and we have not measured it on these genomes yet, so the numbers below are the Python renderer's. Each command ran three times per genome in the pinned Python image, in its own container capped at one CPU and under `nice -n 19`. The genome folder was mounted read-only and every output went to a scratch folder. Wall time and peak memory come from `getrusage` of the child process.

| Command | Wall time | Peak memory | What it does |
|---|---|---|---|
| `scripts/24-html-report.sh` with `render_report.py` (HTML, search index, charts) | 11.2-14.5 s | 403-424 MB | collects `summary.json` from every step's output, then renders |
| `scripts/generate-report.sh` with `render_report.py`, the text report | 11.6-12.7 s | 403-424 MB | collects `summary.json` again, then renders the text |
| `render_report.py --summary` (render only, from a written `summary.json`) | 0.40-0.42 s | 62-73 MB | |
| `run_delta.py` (what changed since the previous run) | 0.11-0.16 s | 19-21 MB | |

So the reports cost about 25 s per sample, not 1-3 minutes, and almost all of it is collecting the summary, which each of the two scripts does once. Under `cProfile` (one HTML run), 82% of the collection was `sec_variants` reading every record of the sample's small-variant VCF in Python, and 9% the ROH section. Rendering is under half a second. The HTML report was 2.0-2.7 MiB and the search index 8.3-12.2 MiB.

Since then the Rust `og summary collect` writes `summary.json`, `og report render` renders it, and `generate-report.sh` renders from the `summary.json` step 24 wrote unless a step output is newer than it, so a run collects each sample once. `run_delta.py` is gone: `og run delta` makes the comparison.

To time today's step the same way, per genome (`<genome_dir>` holds the sample folder, `<scratch>` is empty and writable, run from the repo root; `bin/og` runs the build `scripts/setup.sh --og` puts in `bin/.og/`):

```sh
IMG=$(. ./versions.env; echo "$PYTHON_IMAGE")
cat > <scratch>/tm.py <<'PY'
import resource, subprocess, sys, time
s = time.perf_counter()
rc = subprocess.run(["bash", "-o", "pipefail", "-c", sys.argv[1]]).returncode
r = resource.getrusage(resource.RUSAGE_CHILDREN)
print(f"rc={rc} wall={time.perf_counter() - s:.2f}s maxrss_MB={r.ru_maxrss / 1024:.0f}")
PY
docker run --rm --cpus 1 --network none -v <genome_dir>:/genome:ro -v "$PWD/bin":/pgp-bin:ro \
  -v "$PWD/assets":/pgp-assets:ro -v <scratch>:/out "$IMG" nice -n 19 python3 /out/tm.py \
  "/pgp-bin/og report render --assets /pgp-assets --sample <sample> --sample-dir /genome/<sample> \
   --json /out/summary.json -o /out/report.html --search-index /out/search_index.json \
   --charts-json /out/charts.json >/dev/null"
```

The text report is the same line with `-o /out/report.txt` and no `--search-index` or `--charts-json`; render only replaces `--assets` and `--json` with `--summary /out/summary.json`, as `generate-report.sh` does.

### The clinical filter, stage by stage

These numbers were measured before the ranker moved to Rust. [Step 23](23-clinical-filter.md)'s main pipe then streamed every PASS record of the VEP VCF through `bin/csq_rank.awk`, which `og vcf csq-rank` has since replaced with the same output:

```sh
bcftools view -f PASS <vep.vcf.gz> | awk -v keep=noncommon <call floors> -f bin/csq_rank.awk | bcftools view -Oz -o rare_pass.vcf.gz
```

A second pipe does the same for the ClinVar tier (`bcftools +split-vep -i` on `ClinVar_CLNSIG` before the awk). We put `pv` on each edge of both pipes and timed each stage alone, on the same three genomes, in the `BCFTOOLS_IMAGE` container of `versions.env` (bcftools 1.24, mawk 1.3.4) under `nice -n 19` with no CPU cap. Each VEP VCF was 1.2-1.3 GB bgzipped and gave a 19.6-20.3 GiB stream of PASS records.

| Stage | Wall time | Rate |
|---|---|---|
| The main pipe, as shipped | 157-171 s | 117-131 MiB/s on the PASS edge, 2.1-2.3 MiB/s out of the awk |
| The same pipe with `--threads 2` on both `bcftools view` | 154-173 s | 120-134 MiB/s; the same records |
| `bcftools view -f PASS` alone, to `/dev/null` | 28 s | 740 MiB/s |
| the same with `--threads 2` | 24 s | 855 MiB/s |
| `bgzip -dc` alone | 16 s | 1.27 GiB/s |
| `csq_rank.awk` alone, from a file of the PASS stream | 135 s | 154 MiB/s |
| `bcftools view -Oz` alone, on the 357-373 MiB the awk keeps | 2.5 s (1.1 s with `--threads 2`) | 152 MiB/s |
| The ClinVar pipe | 70-77 s | 261-294 MiB/s on the PASS edge, limited by `+split-vep -i` |
| the same with `--threads 2` on the first view | 79 s | 265 MiB/s |

The rows without a range were measured on one genome. The awk is the saturated stage: alone it takes about 135 of the pipe's 157-171 s, while `bcftools` decodes the same stream in 28 s and compresses the result in 2.5 s. `--threads 2` only speeds up the stages that already wait for the awk, so the pipe stays within the noise of the run without it (its records were identical, checked by checksum without the `##bcftools_viewCommand` header line). The floor a faster ranker can reach on this pipe is the decode, about 25-30 s. The two pipes together, about 4 minutes, are most of the step's 2.5-6.5 minutes in the end test; the tier filters that follow read only the small `rare_pass.vcf.gz`.

The commands, inside the `BCFTOOLS_IMAGE` container with `bin/` mounted at `/pgp-bin` (`bin/csq_rank.awk` is gone from `main`; `git show 3150ebc2:bin/csq_rank.awk` gives it back to repeat the measurement). `pv` is not in that image: we mounted the host's `pv` binary into the container and put it on the `PATH` (that build links only against glibc, which the image also has; a static `pv` works the same way):

```sh
export LC_ALL=C TIMEFORMAT='%R s wall, %U s user, %S s sys'
rank() { awk -v keep="$1" -v min_gq=30 -v min_dp=10 -v het_lo=0.2 -v het_hi=0.8 -v hom_lo=0.8 -f /pgp-bin/csq_rank.awk; }
P() { pv -f -c -N "$1" -b -t -a -i 30; }
time { bcftools view -f PASS "$VCF" | P pass | rank noncommon | P ranked | bcftools view -Oz -o rare.vcf.gz; }
time { bcftools view --threads 2 -f PASS "$VCF" | P pass | rank noncommon | P ranked | bcftools view --threads 2 -Oz -o rare_t2.vcf.gz; }
time { bcftools view -f PASS "$VCF" | P pass > /dev/null; }
time { bgzip -dc "$VCF" | P raw > /dev/null; }
bcftools view -f PASS "$VCF" > pass.vcf
time { P in < pass.vcf | rank noncommon > ranked.vcf; }
time { P in < ranked.vcf | bcftools view -Oz -o enc.vcf.gz; }
time { bcftools view -f PASS "$VCF" | P pass | bcftools +split-vep - -c ClinVar_CLNSIG \
  -i 'ClinVar_CLNSIG~"athogenic" && ClinVar_CLNSIG!~"onflicting"' | P clinvar | rank all | bcftools view -Oz -o clinvar.vcf.gz; }
```

### What runs at once

From FASTQ, the pipeline trims, aligns and marks duplicates first. indexcov then checks the sex from the BAM index, and from that moment DeepVariant and every step that reads only the BAM are ready together. The steps that read the VCF, pypgx included, wait for DeepVariant.

```
FASTQ ──> fastp ──> minimap2 + markdup (one task)  ──> BAM ──> indexcov (sex check)
                                                                   │
        ┌──────────────────────────────────────────────────────────┤
        ▼                                                          ▼
DeepVariant (8 CPUs)                      BAM steps: Manta, Delly, CNVpytor, ExpansionHunter,
        │                                 TelomereHunter, HLA, mito variants, mosdepth
        ▼                                                          │
VCF steps: ClinVar, PharmCAT, pypgx (also                          ▼
reads the BAM), VEP, CPSR, ROH, PRS,      SV chain: duphold, AnnotSV, SURVIVOR merge
vcfanno, slivar
        │                                                          │
        └─────────────────> HTML report, MultiQC <─────────────────┘
```

Nextflow starts a task only when its CPUs and memory fit in what is left of the machine's. On a host with 8 CPUs, every 8-CPU task (fastp, the alignment with its duplicate marking, DeepVariant, Manta, VEP) runs alone, and the light SV chain steps wait for it: about 18 h behind DeepVariant in the observed run, after which they finished in seconds. On 16 CPUs, DeepVariant leaves 8 free for the BAM steps.

---

## Internet Bandwidth

### One-Time Downloads

About 73 GB for a default run and 248 GB with the annotation databases; the [table above](#shared-reference-data-one-time) has every download. The VEP caches come from slow servers, so use `wget -c` to resume.

### Ongoing Downloads

- **ClinVar updates:** ~200 MB/month (optional but recommended for latest pathogenic variant classifications)
- **Docker image updates:** Variable (only when you want newer tool versions)

> **Network during a run:** after setup, a few scripts still fetch public files (PGS scoring files, and the data of the opt-in steps they are asked for); no step container has network. None of these calls sends sample data. [Why run locally?](why-local.md#network-calls-during-a-run) lists each one.

---

## Storage Tips

### Save Disk Space

1. **Keep the BAM as a CRAM** after all BAM-dependent steps complete: `./scripts/34-cram-archive.sh <sample>` writes the CRAM, checks it against the BAM, and with `--delete-bam` then deletes the BAM ([step 34](34-cram-archive.md)). The CRAM is about half the size of the BAM, and it can only be read with the same reference FASTA, so keep that file.

2. **Delete the kept raw downloads** with `bin/og setup prune` once setup is done, or install with `setup.sh --no-keep-downloads`. A later `--refresh` then downloads them again.

3. **Delete intermediate files:**
   - `<sample>/nextflow/work` once a `run-all.sh` run succeeded and the results look right (the next run then starts from scratch)
   - CNVpytor `.pytor` files (5-15 GB each)
   - Delly `.bcf` files (after converting to VCF)

4. **Keep your original FASTQ or ORA files.** A BAM from a default, trimmed run does not hold your original reads: fastp cut bases and dropped reads before alignment, so FASTQ extracted from that BAM is only what fastp kept. Delete the BAM rather than the FASTQ if you need the space; you can re-align.

### Storage Medium Recommendations

| Medium | Suitable For | Notes |
|---|---|---|
| NVMe SSD | Active analysis | Fastest. 10-50x faster than HDD for random reads. |
| SATA SSD | Active analysis | Good performance. Adequate for all pipeline steps. |
| HDD (7200 RPM) | Storage / archive | Adequate for sequential I/O (alignment, VEP). Random access steps (DeepVariant) will be slower. |
| Network storage (NFS/SMB) | Archive only | Too slow for active analysis. Use for long-term storage after pipeline completes. |
| USB external drive | Emergency only | Severely bottlenecks I/O-intensive steps. |

---

## Cloud Cost Comparison

If you don't have suitable hardware, cloud instances work well:

| Provider | Instance | vCPUs | RAM | Cost/hr |
|---|---|---|---|---|
| AWS | c5.4xlarge | 16 | 32 GB | ~$0.68 |
| GCP | n2-standard-16 | 16 | 64 GB | ~$0.78 |
| Azure | Standard_D16s_v5 | 16 | 64 GB | ~$0.77 |
| Hetzner | CCX33 | 8 | 32 GB | ~$0.18 |

Multiply the hourly price by the run time: plan for more than a day on 8 vCPUs (not measured). On 16 vCPUs `run-all.sh` still gives DeepVariant 8 shards; a default run from FASTQ took about 20-21 h on a 16-thread server ([runtime](#runtime-per-step)), and a cloud vCPU may be slower or faster than that server's threads. Add ~$0.10/GB/month for persistent disk storage. A 500 GB disk costs ~$50/month.

> **Tip:** Spot or preemptible instances cost less, but a preemption stops the run. `-resume` reuses every task that finished and starts the running one over, and DeepVariant is a single task of 8 h 50 min to 13 h 30 min with 8 shards (three measured runs).
