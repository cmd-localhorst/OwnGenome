# Keeping versions up to date

This page is for maintainers. It says how a pinned version gets bumped, what checks the bump, which pins are held on purpose and what still has to be checked by hand.

## Who updates what

| What | Where it is pinned | Who proposes the bump |
|---|---|---|
| Container images | [`versions.env`](https://github.com/GeiserX/OwnGenome/blob/main/versions.env), copied into `conf/containers.config` and [Image versions](versions.md) | Renovate, one PR per tool |
| Nextflow | `NEXTFLOW_VERSION` in `versions.env`, the `setup-nextflow` pins in the workflows, the `NXF_VER=` lines in the docs | Renovate, after approval on the dependency dashboard |
| actionlint, gitleaks and ShellCheck | `ACTIONLINT_VERSION` and `GITLEAKS_VERSION` in `lint.yml`, and the `version:` of its action-shellcheck step | Renovate |
| Renovate CLI used by the dry run | `RENOVATE_VERSION` in `renovate-dry-run.yml` and the command at the end of this page | Renovate, one PR for both |
| IPD-IMGT/HLA release (step 8) | `HLA_DB_RELEASE` in `versions.env` | Renovate, from the `v<x.y.z>-alpha` tags of `ANHIG/IMGTHLA` |
| pgsc_calc (steps 25 and 26) | `PGSC_CALC_VERSION` in `versions.env`, copied into `conf/containers.config` | Renovate, after approval on the dependency dashboard. `PGSC_CALC_SHA256`, `PGSC_CALC_NF_SCHEMA` and the `PGSC_*_IMAGE` lines move with it by hand ([PRS](25-prs.md#maintenance)) |
| Python of the docs build | `python-version` in `docs.yml` | Renovate, after approval on the dependency dashboard |
| Aldy, the alternative CYP2D6 caller | its version in [Cyrius](21-cyrius.md), in the prose and the `pip install` line | Renovate |
| GitHub Actions (`uses:` lines) | the workflows | Dependabot, monthly |
| Zensical, the docs site builder | `docs/requirements-docs.txt` | Dependabot, monthly |
| Data releases: VEP cache, PCGR bundle, pypgx bundle, AnnotSV annotations, Yleaf data, gnomAD constraint, the GRIDSS blacklist commit | the variables at the end of `versions.env` | nobody: bump them by hand, together with the image they belong to. Guard's `coupled-versions` job fails while the VEP cache, pypgx bundle, AnnotSV or Yleaf data disagrees with its image |
| GENCODE gene lines (step 8) and exons (steps 6 and 39) | `GENCODE_RELEASE` in `versions.env` | nobody: it moves with a VEP major, to the GENCODE release of that Ensembl release (the VEP major minus 66). The `coupled-versions` job fails until it does |
| VerifyBamID2 marker panel (step 33) | `VB2_PANEL_TAG` in `versions.env`, with the panel checksums | nobody: it moves with `VERIFYBAMID2_IMAGE`. The `coupled-versions` job fails while the tag and the image version differ |
| Delly exclude list (step 19) | The commit in the download URL in `rust/crates/og-setup/src/install/base/data.rs` | nobody: a commit of dellytools/delly, moved by hand |
| IPD-KIR release (step 8 with `KIR=true`) | `KIR_DB_RELEASE` in `versions.env` | nobody: the monthly freshness report says when a newer release exists |
| Parascopy data (step 35) | `PARASCOPY_DATA_VERSION` and `PARASCOPY_DATA_RECORD` in `versions.env`, and the `PARASCOPY_FILES` checksums in `rust/crates/og-setup/src/install/tools.rs` | nobody: the monthly freshness report says when the record has a newer version |
| Cyrius lock (step 21) | `CYRIUS_VERSION` in `versions.env` and every wheel in `scripts/cyrius-constraints.txt` | nobody: resolved again by hand in `PYTHON_IMAGE`, as the lock's header says. The freshness report says when PyPI has a newer Cyrius |
| The site table of step 40: the 23andMe v5 site list commit, the dbSNP build and the table's hash | `CONSUMER_SITES_COMMIT`, `CONSUMER_DBSNP_BUILD`, their checksums and `CONSUMER_SITES_TABLE_SHA256` in `versions.env` | nobody: dbSNP releases a build every year or two, and the site list has not changed since 2019. A new build, a new commit or a change to `og consumer build-sites` needs one full build. A new dbSNP build names a new file. A new commit or a change to `og consumer build-sites` keeps the file name, and `setup.sh` keeps a table that is still the pinned build, so remove that table from `reference/consumer/` first. Then run `setup.sh --consumer-sites` (about 30 GB) and record the sha256 of the unpacked table in `CONSUMER_SITES_TABLE_SHA256` (the command is under this table). Until the new sha256 is recorded, that run ends with an error that prints it, and `validate-setup.sh` fails on the table. CI never builds the full table. The monthly freshness report says when NCBI publishes a newer build |

The hash of the site table of step 40 is the sha256 of its unpacked content, because the gzip wrapper holds the time it was written. Run this from the repository root after the build, with `GENOME_DIR` set to the folder you gave `setup.sh`. `gzip -t` stops it when the table is missing or broken, so it never prints the hash of an empty input:

```bash
export GENOME_DIR=/path/to/your/data
. ./versions.env
table="${GENOME_DIR}/reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz"
gzip -t "$table" && gzip -dc "$table" | sha256sum
```

Three pins are floors, not versions that drift: Node 24 in `renovate-dry-run.yml`, Java 17 in the workflows that run Nextflow, and `manifest.nextflowVersion` in `nextflow.config`. Nothing proposes a bump for them, on purpose.

Renovate runs only its regex managers ([`renovate.json`](https://github.com/GeiserX/OwnGenome/blob/main/renovate.json)), so it never touches what Dependabot owns ([`.github/dependabot.yml`](https://github.com/GeiserX/OwnGenome/blob/main/.github/dependabot.yml)).

## Turning Renovate on

The Renovate GitHub App is installed on this repository only and runs in Interactive mode: it keeps a dependency dashboard issue and opens PRs on the schedule below. Majors (VEP) and every Python, Nextflow, pgsc_calc and PCGR update wait for a tick on the dashboard; ticking a box under "Awaiting Schedule" opens that PR at once. The mode and the app's repository list are set on [developer.mend.io](https://developer.mend.io/) and in the GitHub app settings; the dry run workflow below checks the config before Renovate reads it.

## What a Renovate PR looks like

- It is opened on a Monday, before 06:00 UTC, with the labels `dependencies` and `automated`.
- One tool per PR. No group rules.
- The title starts with `deps:` (`ci:` for actionlint, gitleaks, ShellCheck and the Renovate CLI).
- It changes the tool's line in `versions.env` and the same string in `conf/containers.config` and `docs/versions.md`. Those two generated files are written by `scripts/ci/gen-containers-config.sh` and `scripts/ci/gen-versions-doc.sh`, which copy the string from `versions.env` as it is, so the PR leaves them exactly as the scripts would. If a check still says one of them is stale, run both scripts on the branch and commit the result.
- For an image, Renovate does not edit version strings outside those three files. One is checked by CI, so these PRs go red until you change it on the branch by hand:
    - bcftools and VEP: the two tags written in the `--check-versions` self-test of `scripts/ci/gen-containers-config.sh`, which Guard runs against the real `versions.env`.
- A major update (VEP 116 to 117, for example), every PCGR update, every Python update, every Nextflow update and every pgsc_calc update waits on the dependency dashboard. Nothing is opened until you tick its box there.

Renovate reads biocontainer tags (`1.0.9--h5ca1c30_0`) as version, then build number, and ignores the conda build hash in between, which changes from one version to the next. It keeps the Python build (`py312` in `3.9.5--py312h6e8b409_0`): only tags for the same Python are proposed. A new build of the same version (mosdepth `0.3.14--h05c3d44_0` to `0.3.14--h87be163_2`) is proposed as a patch: same tool version, rebuilt by Bioconda. A biocontainer tag in any other shape is never proposed. VEP tags (`release_116.0`) are read as major and minor.

## What checks a bump

Every PR that changes `versions.env` runs:

- **Guard**: `conf/containers.config` matches `versions.env` and every Nextflow process has an image.
- **Renovate dry run**: every image is still found in every file it is copied to, and `docs/versions.md` is exactly what `scripts/ci/gen-versions-doc.sh` writes from `versions.env`. When it is not, the job prints the command to run.
- **Container test** (`container-test.yml`): runs each image whose line changed on the fixture, with its row of `tests/smoke/commands.tsv`, and checks what the tool wrote. Every image has a row; `tests/smoke/README.md` names the few that cannot run their real job on a runner (VEP's offline cache, the CPSR data bundle). Its `pinned-images` job runs `setup.sh --pull-only` on the images pinned by digest and checks that none is left dangling, so `docker image prune` keeps them, on Docker's classic image store and on its containerd image store.
- **E2E**: runs the real tools on a small slice of a public genome. [Testing](testing.md#the-e2e-job) lists the steps it covers and the ones no CI job can run (offline VEP, CPSR, AnnotSV, GRIDSS).

A bump whose real job neither the container test nor the E2E job can run (offline VEP, CPSR) is not tested by CI. Run that step by hand on a sample before merging.

## Held pins

Each hold is a rule in `renovate.json` with its reason in the rule's `description`. Most of them are also noted on the tool's line in `versions.env`.

| Pin | Rule | Why | When it ends |
|---|---|---|---|
| ExpansionHunter 5.0.0 | disabled, including Bioconda rebuilds | [5.0.0 is Apache-2.0](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/LICENSE.txt). [Upstream's default branch uses PolyForm Strict 1.0.0](https://github.com/Illumina/ExpansionHunter/blob/master/LICENSE.txt) | read the proposed tag's licence and the image's conda-meta licence before changing the hold. A PolyForm Strict version must become opt-in with a notice, like Cyrius |
| pypgx 0.26.0 | only `0.26.0--` tags | 0.27.0 pulled pandas 3.0 and broke every gene while its smoke test still passed | upstream releases the pandas fix and a pypgx-bundle tag of the same version exists; move `PYPGX_BUNDLE_VERSION` with it |
| plink2 2.00a5.10 | disabled | the only versioned tag `pgscatalog/plink2` ships, and the build pgsc_calc uses | a newer tag from that publisher |
| Manta, Strelka2, duphold, Octopus, GRIDSS | disabled | legacy: archived or quiet upstream | bump by hand after a run on the fixture |
| minimap2+samtools image (`MINIMAP2_SAMTOOLS_IMAGE`) | disabled | BioContainers tags it with a hash, not a version; the Nextflow alignment task needs both tools in one image | never by itself: it moves by hand with `MINIMAP2_IMAGE` and `SAMTOOLS_IMAGE`. `scripts/ci/check-images.sh` fails a bump of either until the versions comment of `MINIMAP2_SAMTOOLS_IMAGE` names the new release. Request the new pair in [BioContainers/multi-package-containers](https://github.com/BioContainers/multi-package-containers) (`combinations/hash.tsv`), pin the tag it publishes and update that comment; the container test runs both tools' version commands in it |
| Sniffles 2.8.0 | none needed | 2.8.1 has no biocontainer tag in the normal shape yet | Renovate proposes it once the tag exists |
| hap.py 0.3.12 (`HAPPY_IMAGE`) | none needed | the hap.py biocontainer (0.3.15) has no RTG Tools, so it cannot run `--engine=vcfeval` | a biocontainer that ships RTG Tools |
| Beagle (steps 26b and 51) | disabled | its tag is not a version Renovate can read (`5.5_27Feb25.75f`, a date) | bump by hand after step 26b runs on the e2e fixture; check upstream yourself, because the freshness report cannot order a date tag and can miss a newer Beagle build |
| pgsc_calc images (`ghcr.io/pgscatalog/...`) | disabled | they are the images pgsc_calc's `conf/modules.config` names at `PGSC_CALC_VERSION` | never by themselves: they move with a pgsc_calc release |

## What to check by hand

- **Image licences**: before any image bump, read the upstream licence at the proposed tag. For a Bioconda image, also check the licence fields of every package in its conda-meta files. A version or build number alone does not prove the licence. Keep ExpansionHunter held until that review is complete.
- **PharmCAT**: diff the diplotype table on the HG002 fixture between the old and the new image, and run the CPIC parser tests on a `report.json` from the new version.
- **VEP major**: move `VEP_CACHE_RELEASE` to the new major and `GENCODE_RELEASE` (`versions.env`) to the new major minus 66 in the same PR, download the new cache (about 26 GB) and rerun step 13. CI cannot run the offline cache.
- **gnomAD-SV** (`GNOMAD_SV_VERSION`, `GNOMAD_SV_SHA256`, [step 05](05-annotsv.md#gnomad-sv-frequencies-and-mane-select-transcripts)): `setup.sh --annotsv-data` merges the new release's common SVs into AnnotSV's `benign_*_SV_GRCh38.sorted.bed` files, but it does not remove the rows of the earlier release. Those old rows stay in the benign set, so `B_*_AFmax`, `Population_AF` and `Benign_match` can still come from them, and `setup.sh` prints a note saying so. For a clean benign set, move `annotsv_annotations/` aside and run `./scripts/setup.sh --annotsv-data <genome_dir>` again: it downloads the AnnotSV bundle (about 5.3 GB) and merges only the pinned release. Rerun step 05 on the samples after that. Only gnomAD-SV 4.1 has been pinned so far, so this matters from the first bump.
- **PCGR/CPSR**: move `PCGR_DATA_BUNDLE` and `PCGR_VEP_CACHE_RELEASE` with the image. Download the new bundle once, measure its size and sha256, and set `PCGR_DATA_BYTES`, `PCGR_DATA_SHA256` and `PCGR_DATA_MEASURED_FOR` (`<image tag> <bundle date>`) in the same PR: the server publishes no checksum, and `scripts/ci/check-coupled-versions.sh` fails until all of them move together. Then rerun step 17 on a sample with an earlier result. CI does not run CPSR on a sample. The image test checks that `cpsr --help` still lists every flag step 17 passes, that `cpsr --version` names the release line of the image tag and the `pcgrr` R package its full release, and runs the bundled VEP with `--database` on 50 variants.
- **Python**: resolve `scripts/cyrius-constraints.txt` again in the new image, as its header says, and rerun step 21 on a test BAM.
- **Nextflow**: the PR runs the stub and E2E jobs on the new version. The prose names `NEXTFLOW_VERSION` rather than a number, and the fake nextflow of the fake-docker suite reads it from `versions.env`, so a patch needs no hand edit. A new release line (26.10 to 27.04, say) also needs the line named in `nextflow.config`, `nextflow.yml` and the prose of [Nextflow Execution](nextflow.md) and [Lessons Learned](lessons-learned.md) moved by hand.
- **PGS scoring files and old PRS summaries**: after a scoring file update, rerun step 25 and treat its output as a new baseline ([PRS](25-prs.md#maintenance)). A `<sample>_prs_summary.tsv` whose header has `Variants_Used` comes from the scoring path used before 2026-10-01: its `Score` is plink2's average, its `Variants_Used` a dosage sum, and its PGS000738 row (a vitiligo score) is labelled schizophrenia. Rerun step 25 rather than reuse or compare it ([Lessons Learned](lessons-learned.md#a-prs-summary-with-a-variants_used-column-comes-from-the-old-scoring-path)).
- **pypgx, when the hold ends**: check out the matching pypgx-bundle tag and compare the gene calls on the fixture.
- **Images pinned by digest** (`name:tag@sha256:...`): after the bump, run `./scripts/setup.sh --pull-only`. On Docker's classic image store an image pulled by digest has no tag, so it is dangling and `docker image prune` deletes it (the containerd image store keeps the digest reference as its name, so it is not dangling there); `setup.sh` gives it a local tag, `localhost/pgp-pinned/<name>:sha256-<digest>`, and a pruned one is restored the same way. Tasks still run the digest reference. The old image keeps its own tag, so a prune no longer removes it: list the tags with `docker images --format '{{.Repository}}:{{.Tag}}' | grep '^localhost/pgp-pinned/'` and `docker rmi` the ones whose digest is no longer in `versions.env`.

## Checking a change to the Renovate config

The [Renovate dry run](https://github.com/GeiserX/OwnGenome/blob/main/.github/workflows/renovate-dry-run.yml) workflow runs on every PR that changes `renovate.json`, `versions.env`, `conf/containers.config`, a page in `docs/`, a workflow, `scripts/ci/gen-versions-doc.sh`, `scripts/lib/common.sh` or `tests/demo/retake-screenshots.sh`, and by hand. It runs Renovate's lookups with no app and no write access (`--platform=local --dry-run=lookup`), validates `renovate.json`, and fails when:

- an `*_IMAGE` line of `versions.env` is not a detected dependency;
- a package name carries a `:` or `@`;
- `docs/versions.md` does not hold exactly the images of `versions.env`, or `conf/containers.config` holds one it does not;
- a tool would get a different update in one file than in another;
- a pin that is not an image (Nextflow, actionlint, gitleaks, ShellCheck, the Renovate CLI, the HLA database, pgsc_calc, Aldy, the docs build's Python) is not detected in every place the text pins it;
- a lookup failed, or a dependency was skipped for any reason other than a rule that disables it.

The lookup job's summary lists every dependency with the update Renovate would propose, or why it proposes none. The full debug log is the `renovate-dry-run-log` artifact. A second job, `versions-doc`, fails when `docs/versions.md` is not what `scripts/ci/gen-versions-doc.sh` writes from `versions.env`.

To run the same lookups on your machine, with Node 24:

```bash
LOG_LEVEL=debug npx --yes renovate@44.264.1 --platform=local --dry-run=lookup
```
