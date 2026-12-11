# The Rust Core

`scripts/setup.sh` and `scripts/validate-setup.sh` are deprecated compatibility
commands supported throughout 1.x. After installing `og`, use
`bin/og setup install` and `bin/og setup check` for new commands.


This page is for contributors. OwnGenome's own tools are Rust, in a single binary, `og`, and no owned Python is left (see [No owned Python](#no-owned-python)). This page says how the Rust code is laid out, how the binary reaches the pipeline, how it stays byte-for-byte compatible with the Python it replaces, and what CI checks.

Steps 04, 05, 07 and 25 call `og` (the filters of `og sv` and `og pgx`, and `og prs format`), step 06 and its Nextflow module `CLINVAR_SCREEN` call `og clinvar`, step 33 calls it (`og qc sex-loss`, the mosaic loss of Y or X), steps 23 and 31 and their Nextflow modules call it (`og vcf csq-rank` and `og table constraint-join`), step 27 and `CPIC_LOOKUP` call it (`og pgx cpic-report`), and so do steps 09b, 21 and 32: the CYP2D6 depth check (`og pgx cyp2d6-bed`, `cyp2d6-measure`, `cyp2d6-check`) and the RFC1 motif count (`og str motif`) replaced their Python. Steps 06, 17 and 31 and their Nextflow modules run the reads at the variant in `og`: the cDNA read check and scan (`og cdna check`, `og cdna scan`) and the phase of the compound-het pairs (`og comphet phase`); step 32 and its module read the BAM's contig names with `og bam contigs`. `scripts/setup.sh` calls it for the STRchive catalog, Exomiser's zips, the genetic map and the masked reference. Step 26b calls `og ancestry-fine`, step 43 and `setup.sh --archaic` call `og archaic`, and step 44 and `setup.sh --ancient-panel` call `og ancient`. Step 40 calls `og consumer`. Step 38 and the Nextflow family workflow call `og family`. So a run that reaches those steps needs the binary: run `./scripts/setup.sh --og` once after setup and after each pull. The pieces below are the base every port builds on.

## Layout

```
rust/
  Cargo.toml            the workspace (edition 2024); Cargo.lock pins every crate
  rust-toolchain.toml   the Rust release, the one OG_BUILDER ships
  og.sh                 build, download and check the binary
  crates/pycompat/      Python-exact formatting and parsing
  crates/og-io/         plain, gzip and BGZF input, universal newlines, atomic writes
  crates/og-vcf/        VCF records read in place, INFO kept in order, GT and CSQ fields; csq-rank
  crates/og-bam/        BAM reading as pysam does it, on a statically linked htslib
  crates/og-clinvar/    step 06's ClinVar star table, combined alleles, hit rows and always-report sites
  crates/og-pgx/        og pgx: PharmCAT's report read into typed gene calls (step 27)
  crates/og-filters/    the VCF filters of steps 04, 05 and 07
  crates/og-qc/         og qc sex-loss: mosaic loss of Y or X for step 33
  crates/og-setup/      what setup.sh runs once: the STRchive catalog, zips, the genetic map
  crates/og-steps/      the step helpers: constraint-join, prs format, step 40's consumer export; og family (step 38); og pgx outside-calls|hla-concordance|pypgx-summary (steps 08, 32, 36); og paraphase (step 35b)
  crates/og-summary/    the step tables of steps 20, 25 and 33: og mito, og prs table, og qc sample; og summary collect, the whole summary.json with its post pass (og report render runs it for steps 24 and HTML_REPORT and generate-report.sh), or one group with --only a|b|c; og roh summary (step 11)
  crates/og-pedigree/   the pedigree rules: families files, members, kinship, PARs
  crates/og-chip/       step 49, clonal haematopoiesis: og chip prepare, report, check-table
  crates/og-cn/         copy number from depth (steps 32, 35, 41, 46): og cn bed, call, intervals, check-bam, marker-regions, marker-read
  crates/og-bloodtype/  step 41, blood groups: og bloodtype report, check-markers, systems
  crates/og-ancestry/   steps 26b, 43 and 44: og ancestry-fine, og archaic, og ancient
  crates/og-reports/    the opt-in step reports of steps 45, 47, 48 and 50 to 53, and step 37's Y tree tools
  crates/og-lookup/     the genotype lookup of scripts/owngenome-lookup.sh: og lookup query, resolve, report
  crates/og-fresh/      og dev freshness: the monthly freshness issue's upstream lookups, typed answers
  crates/og-recheck/    og recheck: newer databases since a run, the rerun and the ClinVar lock
  crates/og-render/     og report render|index|charts: the reports from summary.json (render: both reports, every section, called by steps 24, HTML_REPORT and generate-report.sh; a section that cannot be written says so in place and the rest is written)
  crates/og-live/       og live serve|results|family|demo, og view serve: the live site, all ported (serve with its login, ingest port and results)
  crates/og-couple/     og couple screen|genes: step 39's couple screen
  crates/og-mcp/        og mcp: a local, read-only MCP server over a run and its report, on stdio (experimental; mcp.md)
  crates/og-admix/      what the fine-ancestry engines share (panel, map, ref.geno, RNG, simulator), and the painting and the projection
  og/                   the binary: og <tool> [args]
bin/og                  the shim tasks call; runs bin/.og/og-linux-<arch> (og-darwin-<arch> on a Mac)
tests/rust/             the CPython answers the tests replay (vectors/), the image test
```

Each ported tool becomes a subcommand named after its file in `bin/` without `.py`, in kebab-case. Today `og` has `og qc sex-loss` (step 33), `og version`, `og --tree-hash`, `og map`, `og setup mask-fasta`, `og run state|tasks|eta|headroom|delta`, `og dev parity-compare`, `og pgx cyp2d6-bed|cyp2d6-measure|cyp2d6-check`, `og str motif|catalog`, `og cdna check|scan` (were `clip_check.py` and `cdna_scan.py`), `og comphet phase` (was `comphet_phase.py`), `og bam contigs`, `og setup unzip|genetic-map` and two hidden ones the tests drive: `og pycompat-probe` and `og bam-fetch-probe`. The filters of steps 04, 05 and 07 are grouped by step: `og sv svlen-fix` and `og sv inv-filter` (were `sv_svlen_fix.py` and `manta_inv_filter.py`), `og pgx refblock-fill` and `og pgx mito-merge` (were `pgx_refblock_fill.py` and `pgx_mito_merge.py`). Step 05 builds AnnotSV's input with `og sv add-callers` and checks its class 4 and 5 calls with `og sv postfilter` (were `cnvpytor_to_vcf.py` and `annotsv_postfilter.py`); both apply one read-depth rule for long Delly calls (`og-steps::sv`). Step 39's couple screen applies the same rule. `og str catalog` (was `strchive_convert.py`) builds the STRchive catalog of steps 09 and 9b; `og setup unzip` and `og setup genetic-map` replace two small Python programs inside `setup.sh`. Step 25 has `og prs format` (a port of `collect_summary.py prs-format`, named by what it works on) and `og prs table` (was `prs-table`). Step 33 has `og qc sample` (was `sample-qc`), and step 20 has `og mito annotate|deletions|copies` (were `mito-annotate`, `mito-deletions` and `mito-copies`). Steps 23 and 31 use `og vcf csq-rank` and `og table constraint-join` (ports of the awk programs `bin/csq_rank.awk` and `bin/constraint_join.awk`, named by what they work on). Step 27 uses `og pgx cpic-report` and `og pgx step36-outside` (were the two commands of `pgx_parse.py`). Step 49 runs `og chip prepare`, `og chip report` and `og chip check-table` (were the commands of `chip_report.py`). Steps 32, 35, 41 and 46 run `og cn bed`, `og cn call`, `og cn intervals`, `og cn check-bam`, `og cn marker-regions` and `og cn marker-read` ([Copy number from depth](cn-loci.md)); they replace `hba_copy_number.py`, `lpa_kiv2.py`, `copy_number.py` (the catalog tests compare against frozen outputs from its pinned historical version) and the marker reader of `traits_report.py`. Step 41 runs `og bloodtype report` (was `bloodtype_report.py`), which reads the marker sites through the VCF's index. Step 26b runs `og ancestry-fine panel-map|check-map|freqs` at install and `og ancestry-fine project|chroms|paint|report` in the step; `og ancestry-fine simulate` builds test genomes. Step 43 runs `og archaic table|strict|genotypes|report` (were the four commands of `archaic_report.py`), and the archaic jobs of `public-evidence.yml` run `og archaic compare|genomes` (were the two commands of `archaic_compare.py`), and step 44 runs `og ancient select|lift|person-geno|align|report` (were the five commands of `ancient_report.py`); `og ancient lift` reads UCSC's chain file with `og-intervals::chain`. Step 40 runs `og consumer build-sites`, `og consumer export` and `og consumer check` (were the three commands of `export_consumer.py`). Step 38 and the Nextflow family workflow run `og family plan`, `prepare`, `check`, `report`, `segments` and `ibd` (were `family_report.py`, `family_segments.py` and `ibd_report.py`), and index the phased family VCF with `og vcf index` (was a `pysam.tabix_index` one-liner). `og family report` reads the joint VCF once, compresses each child's inheritance table on its own thread, and stops with exit 2 on a joint VCF that is not sorted. Step 39 and the Nextflow `COUPLE_CARRIER` process run `og couple screen`, and `og couple genes` rebuilds the carrier list (were the two commands of `couple_report.py`); the screen computes every couple before it writes a file. The opt-in steps read their tool's output with `og y str-bed|str-report` (45), `og viral report` (47), `og exomiser prepare|report` (48), `og mei report|annotsv-input` (50), `og mocha report` (51), `og vntyper report` (52) and `og locityper report` (53); they replaced `ystr_report.py`, `viral_report.py`, `exomiser_report.py`, `mei_report.py`, `mocha_report.py`, `vntyper_report.py` and `locityper_report.py`. Step 37 places the sample on the current YFull YTree with `og y tree-positions` and `og y tree-place` (were the two commands of `y_tree_place.py`), lists its private SNPs with `og y private-snps` (was `y_private_snps.py`) and writes Yleaf's marker positions with `og y yleaf-positions` (was `yleaf_run.py positions`; Yleaf's prediction runs through Yleaf's own command line in `YLEAF_IMAGE`). Steps 08, 32 and 36 run `og pgx hla-concordance`, `og pgx pypgx-summary` and `og pgx outside-calls` (were the three commands of `pgx_outside_calls.py`), and step 35b runs `og paraphase check-bam|table` (were `paraphase_report.py`). Both write their two output files together or not at all. `scripts/owngenome-lookup.sh` runs `og lookup query` ([genotype lookup](lookup.md)), which answers every query of the command line in one process; `og lookup resolve` and `og lookup report` are its two halves, with the command lines that `bin/genome_lookup.py` had. `og recheck` replaced `owngenome_recheck.py` ([Newer databases since a run](recheck.md)). `og dev freshness` replaced `scripts/ci/freshness.py`, the monthly freshness issue of `freshness.yml`. Any failed lookup makes it exit 1. With `--unreachable-warns`, a lookup whose upstream did not answer (no connection, a timeout, HTTP 5xx or 429 after the retries, or HTTP 403, which an upstream that refuses a whole network answers) is listed under its own heading as a warning and does not change the exit; `freshness.yml` passes it only in the pull-request dry run, so a third-party outage does not block a pull request, and the monthly report stays strict. `og dev build cn-intervals|callability|sv-rule-regions` rebuild the committed tables `bin/cn_loci.tsv` (its interval rows), `assets/callability_genes.tsv` and `assets/sv_rule_regions.tsv`; they replaced `scripts/ci/build-cn-intervals.py` and the Python inside `build-callability.sh` and `build-sv-rule-regions.sh`. Those scripts keep the downloads (`curl` through `scripts/ci/lib/fetch-pinned.sh`, each file checked against its sha256) and hand `og` the folder, so `og dev build` reads local files only. Both ask the network through the host's `curl` (the config on stdin, so no token reaches the process list), which keeps a TLS stack out of the static binary and its cross-builds.

Step 22 runs `og sv consensus-check` after SURVIVOR to verify the caller votes and keep groups that describe the same event.

Every verb the 1.0.0 release still has to port is already registered, each in its own module, as a stub that prints `og <verb>: not ported yet` on stderr and exits 2: `og map svg`. A port fills its module's body and does not edit `og/src/main.rs`, the workspace member list or a crate's module list. `rust/og/tests/port_scaffold.rs` lists these verbs and fails when one has no line in `og --help` (`og dev --help` for an `og dev` verb) or reaches a router's "unknown" error. `og report charts` writes the five chart specs and their inline SVG on their own; the steps get the same file from `og report render --charts-json`, so no step calls `og report charts`.

`og ancestry-fine simulate` builds an admixed genome with known truth from held-out people of the fine-ancestry panel: an unphased VCF and a BED of each copy's ancestry. `og ancestry-fine project` and `og ancestry-fine paint` are tested against it, and the benchmark scores them on it. It and the parts the projection and the painter share (the panel reader, the genetic map, `model/ref.geno` and a seeded xoshiro256** generator) live in `og-admix`.

`og dev docs-check` keeps the docs true to the default `--tools` of `nextflow.config`. While that list lacks `clinvar` or `cpsr`, a page that calls secondary findings a default screen fails it. `cargo test` runs it on the checkout and on planted pages (`rust/crates/og-dev/tests/screen_docs_default_screen.rs`).

The results producer is `og live results`. `og dev steps-check` checks `assets/steps.tsv` against `run-all.sh`, `main.nf`, `modules/local` and the summary's sections, and fails on a row for a step that nothing runs; `cargo test` runs it on the checkout and on planted mistakes (`rust/crates/og-dev/tests/port_live_switch.rs`).

The rules: no `unsafe` (the workspace forbids it), `cargo clippy -D warnings`, `cargo fmt`, and few, well-known crates (`indexmap`, `flate2`, `zlib-rs`, `memchr`, `smallvec`, `rustc-hash` and `rust-htslib` so far, declared in `rust/Cargo.toml` and locked in `Cargo.lock`). The musl builds also link `mimalloc` as their allocator: musl's own lets a long multi-threaded read hold several times its live memory.

## Command lines

Every `og` command keeps the help rules, and a new verb keeps all of them. `rust/og/tests/rv_og_cli_conventions.rs` checks the help rules, and that `og run state --out FILE` prints nothing on stdout.

- **Help.** `og <tool> [verb] --help` and `-h` print the command's usage on stdout and exit 0, without reading an input or writing a file. A help word after `--` is an argument, not a help request. A command whose own parser has a fuller usage is listed in `OWN_HELP` in `og/src/main.rs`; `og` answers any other command from its line of `og --help` or `og dev --help`. So a new verb answers `--help` as soon as it has its line there; under a tool-wide `OWN_HELP` entry (such as `clinvar` or `run`), the tool's own parser answers it instead.
- **`og --help`** starts with how to run a genome (`./scripts/run-all.sh`, `./scripts/validate-setup.sh`, `og run`, `og recheck`, `og lookup`, the reports), then lists the pipeline helpers the steps run. It lists no `og dev` line: `og dev --help` lists the developer and CI tools. `og run` inspects a run; it never starts one.
- **Output.** A result goes to stdout, or to the file `--out FILE` names. Messages, warnings and errors go to stderr only: `og run state` says `Run state written: FILE` on stderr. A verb that writes a fixed set of files, such as a step helper, takes their names as options.
- **Exit codes.** 0: done. 1: a file could not be read or written. 2: a refused command line, with the usage and the error on stderr. 3: a partial result or nothing found, such as `og lookup` for a query it cannot find or `og map` for a run with no map.

Some older verbs keep an older form for now. For example, `og run state` writes `<sample>/run_state.json` when no `--out` is given ([Where a run stands](run-state.md)); `og report render` prints its count of sections by state on stdout; `og dev freshness --out FILE` writes the report to the file and also prints it.

`og summary collect` exits 0 whenever it writes `summary.json`, whatever its sections say: a caller reads each section's `state` in `summary.json`, never the exit code.

## Building

```bash
./scripts/setup.sh --og
```

`scripts/setup.sh <genome_dir>` does the same when `og` is missing or stale, after it pulls the images. `--og` builds only `og`. This puts four binaries in `bin/.og/` (ignored by git):

- `og-linux-x86_64` and `og-linux-aarch64`, two static musl builds for the pipeline's containers. Both are kept because an Apple Silicon host runs amd64 images under emulation, where `uname -m` says `x86_64`.
- `og-darwin-arm64` and `og-darwin-x86_64`, for a Mac that hosts the live site (`scripts/owngenome-live.sh`), whose genome map runs `og map` on the host. They are built with `--no-default-features`, which leaves out the cargo feature `bam`: that host never reads a BAM. The feature only turns off the BAM tools; htslib is still linked, through `og-summary` and `og-setup`. The BAM tools (`og pgx cyp2d6-*`, `og str motif`, `og cdna check|scan`, `og comphet phase`, `og bam contigs`, `og bam-fetch-probe`) say so and exit 2 there. Every Linux build has the feature, since it is on by default.

- **From a checkout of `main` or a branch,** it builds them from `rust/` inside `OG_BUILDER`, a pinned [cargo-zigbuild](https://github.com/rust-cross/cargo-zigbuild) image (`versions.env`). Docker is the only thing it needs; no Rust on the host. The cargo cache lives in `rust/target/og-build/`.
- **From a checkout of a release tag** (`vX.Y.Z`), it downloads the release's four binaries, checks them against the release's `SHA256SUMS` and, when `gh` is installed and logged in, against the build attestation (`gh attestation verify`). A release without binaries falls back to a build. A tag checkout downloads only the four binaries; `THIRD-PARTY-LICENSES.txt` is a separate asset of the release.

Beside the binaries a build writes `bin/.og/THIRD-PARTY-LICENSES.txt`, which every release ships. The binaries link about seventy crates statically (MIT, Apache-2.0, BSD-3-Clause, ISC, Zlib, Unicode-3.0 and others), and `hts-sys` builds the C libraries htslib and htscodecs into them; those licences ask that a binary carry their notices. The new `og` writes the file itself inside `OG_BUILDER`: `og dev licences notices` asks `cargo metadata --filter-platform` for each of the four targets (the macOS pair without default features, as it is built) and follows the normal dependencies from `og`, so build and dev dependencies and procedural macros, which leave no code in the binary, are not listed. The file lists every crate with its version and licence, and then each distinct licence text once. The texts come from each crate's own LICENSE, COPYING, NOTICE and similar files; a crate that builds C (it sets `links`) also gives the ones in its folders, which is how htslib's `htslib/LICENSE` and htscodecs' `htslib/htscodecs/LICENSE.md` get in without a copy that could go stale. Two parts of the binaries are no crate, so `rust/og.sh` names their notices with `--extra NAME=FILE`: the Rust standard library (the toolchain's `COPYRIGHT-library.html`, turned into text) and musl, the C library of the Linux pair (musl's `COPYRIGHT`, which the builder image's zig ships). A licence file that cannot be read stops the build. A crate is credited for every target whose dependency graph reaches it, even where the linker then drops its unused code. The build stops when a crate's licence is outside the allow list (`ALLOWED` in `rust/crates/og-dev/src/licences.rs`: 0BSD, Apache-2.0, Apache-2.0 WITH LLVM-exception, BSD-3-Clause, ISC, MIT, Unicode-3.0, Unlicense, Zlib), so a new dependency under another licence needs a decision first. A crate that ships no licence file gets the MIT text with its authors when MIT is among its licences, and stops the build otherwise.

For day-to-day work on the Rust code a host toolchain is quicker: `cd rust && cargo test`. A plain `cargo build` stamps the binary `unknown`, which the check below refuses, so use `scripts/setup.sh --og` for a binary the pipeline will run.

The image's Rust release (1.93.0) and `rust/rust-toolchain.toml` must agree, or the build downloads a toolchain first. `OG_BUILDER` has no `_IMAGE` suffix on purpose: no pipeline step runs it, so it has no smoke row and Renovate does not bump it. Bump the image and the toolchain file together, by hand.

## How a task runs it

A Nextflow task has `bin/` on its PATH, so a module calls `og <tool>` by its bare name. A bash step calls `/pgp-bin/og <tool>` inside the image it already uses. Either way it starts `bin/og`, a `#!/bin/sh` shim that runs `bin/.og/og-linux-$(uname -m)`, or exits 127 with `ERROR: og is not built for <arch>; run scripts/setup.sh --og`. On macOS the same shim runs `bin/.og/og-darwin-$(uname -m)` (`ERROR: og is not built for macOS <arch>` when it is missing); any other system gets exit 127.

The binary is static and starts through `/bin/sh`. `tests/rust/og-in-images.sh` checks it in `OG_IMAGE` (stock Ubuntu), Cyrius's `PYTHON_IMAGE`, `BCFTOOLS_IMAGE`, `MANTA_IMAGE`, and `PARASCOPY_IMAGE` on every platform each image publishes.

## The stale-binary check

`bin/.og` is not in git, so after a pull or an edit it can hold a binary built from other code. Results would then come from code the checkout does not show. To stop that:

- The build stamps the binary with a source hash of two git object IDs: the tree of `rust/` as it is on disk and the blob of `assets/imprinted_regions.tsv`. The table is embedded at compile time. Any edit to either input, committed or not, changes the hash. The `tree-hash` verb and stamp format retain their names.
- `rust/og.sh check` reads the stamp from each binary with `grep`, without running it, and compares it with the checkout's. The macOS pair is optional, because no pipeline step runs it, but a stale one is refused like a Linux one.
- `run-all.sh` (even with `SKIP_VALIDATION=true`), `main.nf` and `validate-setup.sh` run that check. A binary built from another `rust/` stops them with `run scripts/setup.sh --og`.
- `bin/og` and the required Linux build must be present for `validate-setup.sh` to pass. Its check uses `--required`. With `SKIP_VALIDATION=true`, or with `nextflow run main.nf` directly, the check runs without `--required` (`REQUIRED=false`): a missing Linux build passes silently, and the first step that needs it stops when `bin/og` exits 127.
- `run_manifest.tsv` gets a row `run og_tree_hash`, so a result names the Rust code that made it (`not built` before the first build).

## Matching Python byte for byte

A port must write exactly what the Python tool wrote. Most differences hide in number formatting, so the shared primitives live in `pycompat`, each one written to return what CPython 3.15 returns:

| Module | What it covers |
|---|---|
| `fmt` | `repr(float)` (also `str` and `f"{x}"`); the `f`, `e`, `g` and `%` format types at any precision; `{:,}` and `{:,.Nf}`; `{:0Nd}`; `%-Ns` and `%Ns`; `round(x)` and `round(x, n)`, both rounding the exact binary value half to even (`round(0.35, 1) == 0.3`, `round(2.675, 2) == 2.67`) |
| `num` | `float(str)` and `int(str)` with Python's whitespace, signs and underscores; `math.fsum`; the builtin `sum`, which since Python 3.12 is a compensated sum and so differs from a plain loop |
| `json` | `json.dumps` with `indent` (none or a number), `separators`, `ensure_ascii` (surrogate pairs for astral characters), `sort_keys` and `allow_nan`; `json.loads` with `NaN` and `Infinity`, where a duplicate key keeps its first place and takes the last value |
| `csv` | `csv.writer`, `csv.reader` and `csv.DictReader` for the default dialect, with `QUOTE_MINIMAL` or `QUOTE_NONE` and any delimiter; a port of CPython's `_csv.c` state machine |
| `text` | `str.split`, `strip`/`lstrip`/`rstrip`, `isspace`/`isdigit`/`isdecimal`/`isalpha`, `upper`/`lower` with full case mapping, `s[start:stop]` in code points, and `html.escape` |
| `value` | over a value `json.loads` read: `bool(v)`, `str(v)`, `repr(v)`, `v or w` and `d.get(k) or default` |
| `mtime` | `os.path.getmtime` as a float (`sec + nsec * 1e-9`, so times a few hundred nanoseconds apart can be equal), `os.stat().st_mtime_ns`, `glob.glob` in its own order (`**` with `recursive`), `glob.escape`, `fnmatch`, `max(paths, key=os.path.getmtime)` with its tie rule, and `sorted()` of paths; paths are bytes, and a byte that is not UTF-8 compares as its `surrogateescape` character. Unix only |

`og-io` reads a path or `-` as plain text, gzip or BGZF (sniffed by the magic bytes; NUL padding after a gzip member is skipped, as Python's `gzip` does), splits lines as Python's text mode does (`\n`, `\r\n` and a lone `\r`), decodes UTF-8 strictly or with `replace`, and writes a file under a temporary name before renaming it into place.

`og-bam` reads an indexed BAM through `rust-htslib`, which builds htslib from source and links it statically into `og` on all four targets. Its curl, S3, GCS, bzip2 and lzma features are off: `og` reads local BAM files only, and only CRAM needs bzip2 and lzma. `fetch` is htslib's own region query, the call pysam makes, so a region returns the same reads; `reference_end`, `cigarstring` and `get_blocks` are rebuilt from the CIGAR the way pysam computes them. htslib adds about 700 KB to each binary. The fetch smoke checks it: `crates/og-bam/tests/data` holds a 2 kb slice of the test fixture's BAM at CYP2D6, a list of regions with the edge cases (a read's first and last base, a base inside a deletion, a placed unmapped read, a contig without reads) and what pysam fetched there (`fetch.pysam.tsv`). `cargo test` and `og bam-fetch-probe` must write the same lines, and CI checks that samtools returns those reads too (`crates/og-bam/tests/samtools_fetch.sh`).

Known limits, each an error in Rust where Python would go on: ints beyond 128 bits, a lone surrogate in a JSON string, non-ASCII digits in `float()` and `int()`, a string `indent`, JSON nested deeper than 1000 levels (`RecursionError`; CPython 3.14 reads about 100,000 on a default stack), and `repr()` of a string that holds a character above U+00FF, which also covers `str()` of a list or dict holding one (`value` returns `Unsupported`; `str()` of the string itself works). The first five never appear in what the pipeline reads. The U+00FF limit can: a port that turns a list or dict into text must handle that error, and the PR that ports it says how.

### The differential test

A cargo test of `og` (`og/src/probe.rs`, module `vectors`) checks every `pycompat` operation against CPython. CPython (`python3 -I` in the pinned `PYTHON_IMAGE`) wrote its result once for a fixed set of hard cases and for 1000 random cases per operation; the cases and results are committed in `tests/rust/vectors/pycompat` (its README says how they were made). `og pycompat-probe` reads the same cases and must write the same lines, byte for byte. The hard cases are the values that catch a formatting bug, each with both signs in every float operation: binary ties (0.125, 2.675, 0.35, 1.005), 1e-05 and 1e16 where `repr` switches layout, -0.0, NaN, infinity and the float limits; and the fixed broken number, integer and JSON texts. A test checks that each hand-picked float is a case of every float operation. The random cases add subnormals, random bit patterns, numbers exactly halfway between two shortest `repr` candidates, astral characters, and CRLF and lone CR (both as lines without their endings and as `readline()` results with them). A failure prints the first cases that differ.

To add a primitive: write it in `pycompat` with unit tests and add an operation to `og/src/probe.rs`. Its CPython answers are recorded the way `tests/rust/vectors/README.md` describes, with no Python in the checkout.

## No owned Python

Write source in Rust, shell or Nextflow. Guard runs og dev python-gate on tracked files and new files Git does not ignore. It rejects Python files, including notebooks, Cython, templates, Snakemake rules and symlinks with those names. A shebang that names an interpreter or package runner also fails.

The gate counts interpreter names and package runners in scripts, Makefiles, justfiles, container build files, Nextflow, Rust, JavaScript, TypeScript, workflows, actions and command tables. A name is bounded by anything other than an ASCII letter, digit or underscore. The scan includes comments, strings, labels, image names and paths. It also counts source spellings for the pinned interpreter image variable, the old oracle variable, common hex-escaped interpreter names and Python heredoc openers. It does not interpret code or expand program names assembled at runtime.

The file tests/python-allow.tsv stores the count already reviewed for each path, including mentions and third-party invocations. The gate fails when a file exceeds its count and shows the matching lines. It also fails when a count falls below its limit. Lower the count after removing a mention and delete the row when none remain. A new file starts at zero. Review the diff before adding or increasing a count. A replacement that keeps the same count needs review as well. The raw heredoc scan can flag a Rust shift such as `1 << py`, and a per-file count can cover that reviewed false positive.

Legacy third-party invocations run in pinned images, including PharmCAT, eKLIPse, Cyrius, HipSTR and the Zensical docs builder. The docs workflow installs its packages from the hash-locked docs/requirements-docs.txt. No count can allow an owned Python file or a Python shebang.

Run og dev python-gate --list to inspect the counted lines. For new tests, use Cargo or a tests/test_*.sh script.

## CI

- Guard's **`rust`** job runs `cargo fmt --check`, `cargo clippy -D warnings`, and the non-Chrome Cargo tests, the differential test against the committed CPython answers among them. Nothing in the job installs Python. The `ci-ok` gate requires it on every pull request. The job checks that planted faults fail, including a planted failing test (`--features planted-failure`), mistakes in the live ops card (`-p og-live --features fault-inject`), and a planned verb removed from `og/src/main.rs`. Cargo runs `og dev contract --static`, `og dev report-only` and `og dev params-doc` on the checkout. The parameter check requires a one-to-one match between the rows in `docs/parameters.md` and the parameters of `nextflow_schema.json`. Cargo also runs `og dev helpers --static` and `--list`. The `helper-binaries` job runs the same verb through `scripts/ci/check-container-helpers.sh` with the binary from the `og` job.
- Guard's **`chrome`** job runs all `og-browser` tests and the `og-live` integration tests that use `chrome_or_skip`. The `ci-ok` gate requires it. The job checks that a planted page error and an unavailable browser both fail in CI.
- Guard's **`og-musl`** job makes the four builds (both musl ones and the macOS pair) through `scripts/setup.sh --og`, and runs the checks that use `bin/og`. The `ci-ok` gate requires it. An edit to `rust/` must make `rust/og.sh check` and `nextflow run main.nf -stub` refuse the stale binaries before any task runs. The case `reports-stale-step` checks its `summary.json` with `og dev schema`. The job also runs `cn-engine-calls` and `og dev everything-check`; `og dev python-gate` runs in the `images` job, because it reads docs pages too, and a pull request that changes only docs pages skips `og-musl`. Every test marked `# og-leg: OG_REQUIRED` runs with `OG=bin/og` and `OG_REQUIRED=1`. A planted failing test proves the job picks up marked tests. Add the marker to new tests that need this run.
- **Guard, job `unit-tests`**: `tests/test_og_check.sh` runs the check on planted trees (no binary, a stale one, an edit that is uncommitted, untracked or committed, a file git ignores, a binary stamped `unknown`, a fresh and a stale macOS pair, a tree hash that cannot be computed, a release download with a bad checksum or attestation, without the macOS pair, with `gh` not logged in, with a network error, without binaries, or whose copy into `bin/.og` fails), and checks that `run-all.sh`, `validate-setup.sh` and `write_manifest.sh` act on it.
- **Rust** (`rust.yml`, on a pull request that touches the Rust code, the shim or `versions.env`): times a cold and a cached build, runs `og` by bare name in the four images on amd64 and arm64 (QEMU), runs that check once more with a wrong-arch binary planted, which must fail, runs the fetch smoke with both binaries (arm64 under QEMU) and with samtools in `SAMTOOLS_IMAGE`, which must all match `fetch.pysam.tsv`, and keeps the binaries as the artifact `og-binaries`.
- **E2E** (`e2e.yml`): a pull request that changes `rust/` runs the smoke cases and every e2e case whose row in `scripts/ci/e2e-case-paths.tsv` has a glob that matches `bin/og`, the cases that run `og` on real tool output ([Which cases a pull request runs](testing.md#which-cases-a-pull-request-runs)). A merge to main that changes `rust/` runs every case.
- **Release** (`publish-release.yml`) builds the four binaries and `THIRD-PARTY-LICENSES.txt` from the tagged commit and writes their `SHA256SUMS`. A read-only job validates the commit, its CI checks, the hosted full-chr20 HG002 scores and the binary checksums. The publisher downloads the validated files by artifact ID, checks the remote tag, attests the binary digests to the tag commit, and uploads the release files. To retry an older tag with missing or expired accuracy evidence, dispatch HG002 Accuracy from the protected tag. Then dispatch Release with that tag as the workflow ref and the tag input. A pull request that changes Rust or the workflow builds the binaries as a dry run. [HG002 release benchmark](accuracy.md#hosted-release-benchmark)
- **`og dev licences notices`**: `cargo test -p og-dev --test licences` runs it through real `cargo metadata` on a planted workspace. The crates the binary links must all be credited, each text once; build, dev, procedural-macro, other-target and feature-off crates must not be; an extra part's HTML notices must come out as text; and a crate under SSPL-1.0, one with no licence text that MIT cannot cover, a licence file it cannot read and a missing extra file must each stop it.
- **`og dev licences check`**: the Lint job `data-sources` runs it on the checkout and then on a copy with a planted file under `assets/` that has no row, which must fail. It checks that every file under `assets/` has a row in `assets/SOURCES.tsv` and carries the header phrase its row names, and that `NOTICE` names every third-party row.

[Testing](testing.md) has the rest of CI.

## CI evidence and fixture verbs

`og dev evidence clashes` reads two gzip VCFs and gzip archaic tables.
`og dev evidence hg002-gvcf` reads a gzip truth VCF, plain BED, plain FASTA
and FAI, and a plain sites table. `og dev evidence y-bench` reads the current
YFull tree as plain JSON and a plain calls table. `og dev renovate-check`
reads a plain log and plain repository sources. Text uses strict UTF-8 and
universal newlines (LF, CRLF and CR). Compression is explicit, even when a
filename is misleading.

Evidence, `og dev fixture comphet`, `og dev fixture trim-pharmcat` and the
Renovate summary stage output beside its resolved destination. A file symlink
stays a symlink, existing permission bits are preserved, and read-only files
and directory destinations fail. New files use the caller's umask.
The VNtyper downloader follows the same destination policy, uses a private
`mktemp -d` directory, and removes it on handled failures and signals. It needs
GNU `mv -T` (`gmv` on macOS) so a directory can never receive a temporary BAM.

Comphet stages all three files and checks all three destinations before the
first rename. A bad later destination leaves previous outputs intact.
Three renames are still not one transaction. A crash or a filesystem failure
between renames can publish only part of the new set. Unhandled SIGKILL can
leave temporary files. Single-file outputs are replaced by one rename. Publication replaces the file
and does not update other hard links. Those links still refer to the old inode.

The shared runner fails the command if stdout or stderr cannot be written or
flushed. This includes the evidence status and Renovate table. A configured
Renovate summary must also be written and flushed successfully.
Guard runs the FASTA offset regression in debug and release profiles.

### Input and destination refusal rule

These evidence, fixture and Renovate verbs may refuse any input that is
malformed, outside the numeric ranges or size limits below, or not representable
by the JSON reader. They may also refuse any destination beside which they
cannot stage a sibling temporary file. A refusal always exits nonzero with a
specific message. It leaves every existing output byte-identical, with its mode
and link target unchanged. The crash and multi-file publication limits above
still apply.

- Evidence numeric fields use ASCII unsigned integers from 0 through
  18446744073709551615. A reference lookup needs a position of at least 1.
  Spans must fit that range. Calculated FASTA offsets must fit 0 through
  9223372036854775807 and address a byte inside the file.
- Every FAI row needs at least five columns and nonzero bases per line.
- `MAX_ANNOTATIONS` is an ASCII signed integer from -9223372036854775808
  through 9223372036854775807.
- Evidence and Renovate text records have a 16 MiB (16777216-byte) limit.
  The PharmCAT reader has no separate file-size limit and materializes JSON.
- The JSON reader accepts signed 128-bit integers (-2^127 through 2^127-1),
  Unicode scalar strings and at most 1000 nested arrays or objects.
  It cannot represent lone surrogates, including in unused fields.
- Destinations need a writable parent and a regular writable target when one
  exists. Resolution follows at most 40 final symlinks. Temporary sibling names
  must fit the filesystem's name limit. A 255-byte basename is refused cleanly
  before any output write because its temporary sibling name is longer.

Inputs produced by the real tools are never refused: bcftools/DeepVariant VCF,
samtools faidx, header-free BED intervals, PharmCAT report JSON and Renovate
debug log. A BED file with a UCSC column header, a `track` line or a `browser`
line is refused, as the Python refused it: remove those lines first.

Valid JSON nested up to the reader's 1000 levels is accepted. The Python stopped
with a RecursionError at a few hundred levels when it copied or wrote such a
value. That was a limit of the interpreter, not a check on the input, so the
Rust commands do not copy it.

`refusals_preserve_bytes_modes_and_link_targets` pins the rule through each CLI.
Each table row runs with a regular output and with a symlink. It checks nonzero
exit, the specific diagnostic, unchanged bytes, mode and link target, and no
leftover temporary file. Adding a refusal case needs one row.

Examples of refusals follow. This is not an exhaustive input grammar.
The final-LF normalization has a positive byte test.

- BED fields use spaces and tabs as separators. Other Python whitespace
  (Unicode White_Space and U+001C through U+001F) fails with `unsupported whitespace`.
- Renovate present fields of the wrong type fail with `not a map of package file lists`.
  This includes map-valued updates and numeric dependency names, current values,
  or update values. Falsy warnings and packages with no dependencies remain valid.
- PharmCAT truthy strings or objects where lists belong fail with `is not a list`.
- PharmCAT truthy non-object alleles fail with `is not an object`.
- Evidence positions with underscores, non-ASCII digits, negative values or
  values outside u64 fail with `not a number`.
- Four-field truth VCF rows and blank FAI rows fail with `fewer than 5 columns`.
- Text records over 16 MiB, including ignored headers or log lines, fail with
  `record exceeds 16777216 bytes`.
- Clash VCF rows need a tab after ALT. A newline in the ALT field of a short
  row fails with `missing trailing VCF columns`.
- A truth VCF record without its final LF gets one in the output. Valid VCF ends with LF.

- Zero-byte gzip VCFs or selected gzip tables fail with `wrong compression (expected gzip)`.
- Every FAI row needs nonzero bases per line, including unused rows.
  A zero width fails with `a row has 0 bases per line`.
- `MAX_ANNOTATIONS` must parse as a signed 64-bit ASCII integer.
  Underscores, non-ASCII digits and out-of-range values fail with
  `MAX_ANNOTATIONS ... is not a whole number` (exit 2).
- Staging needs a writable parent directory, even for an existing writable file.
  A parent with no write bits fails with `parent directory is not writable`.
  Other access failures report the operating system error.
- The FASTA reader accepts plain files only. A gzip magic prefix fails with
  `wrong compression (expected plain)`, including gzip with a long FNAME.
- A VCF header after the first truth record fails with
  `VCF header after first data record`. The previous destination stays intact.
- FASTA offsets use checked subtraction, division, multiplication, addition
  and remainder. Overflow, a position beyond the file, or an offset outside
  the signed file-offset range fails with `invalid FASTA offset`.

- A nonblank unused FAI row with fewer than five columns fails with
  `a row has fewer than 5 columns`.
- A truth position that fits u64 but whose REF span does not fails with
  `position span overflows`.
- A destination whose temporary sibling name is too long fails with the
  filesystem diagnostic `File name too long`.
- JSON integers outside signed 128-bit range and escaped lone surrogates fail
  with `Integer beyond 128 bits` and `Lone surrogate`, even in unused fields.
  Excess nesting fails with `nested deeper than 1000 levels`.

Renovate skips genuine JSON syntax errors only. Reader limitations fail the
command before an earlier matching config or the summary can be used.
`TooDeep` has its own error variant. The reader currently puts integer and
surrogate limitations in `JsonError::Decode`, so the loader distinguishes those
static reasons inside that variant. Other decode errors remain skippable.

## CI readers

`og dev pharmcat diplotypes REPORT` prints sorted, unique `GENE\tA1/A2` rows from flat or source-nested reports. `--called` prints the called count and names on stderr. `--called-lines` prints one called gene per line for e2e checks. An unreadable report exits 2 without a count. A valid empty report succeeds with a zero count.

`og dev nf-trace requests TRACE --want FILE --executor-cpus N --executor-mem-gb N` checks initial requests, doubled retry memory and the executor budget. The expectation table is [nf-trace-requests.tsv](https://github.com/GeiserX/OwnGenome/blob/main/scripts/ci/nf-trace-requests.tsv). `og dev nf-trace attempts TRACE --name-glob PATTERN --want '1:137:32,2:0:64' --nextflow-exit RC` checks a retry sequence. Both accept one explicit path, refuse globs, parse quoted TSV records and reject conflicting duplicates. Identical duplicate task IDs count once. Exit 1 means the check found a mismatch. Exit 2 means input or arguments could not be assessed.

`og dev smoke` supplies `mini-ref SRC ORIG MINI POS LEN`, `long-reads HAP1 HAP2 OUT.gz`, `eh-catalog REF OUT END`, `csv-cell FILE KEY=VALUE[,KEY=VALUE] COLUMN` and `check KIND FILE`. Check kinds are `hap-ibd`, `ibdmix`, `rfmix`, `project`, `eigen` and `parascopy`. `rfmix` reads the `.msp.tsv` that `og ancestry-fine paint` writes in RFMix's layout. `project` reads a table of group and fraction, one row per group, that the smoke row builds from the `.Q` file of `og ancestry-fine project`: each fraction lies between 0 and 1, they sum to 1, `POPA` and `POPB` each have one row, and `POPA` is 0.9 or more. Mini-reference bases use a fixed Rust seed. Long-read gzip headers are deterministic. These synthetic fixtures do not change pipeline output files. Smoke references are limited to 1,003,000 bases. CSV lookups and table checks read one record at a time.

CI integer cells accept surrounding whitespace, signs and digit separators. Trace cells deliberately refuse Unicode digits and negative resource values. Smoke coordinates accept Unicode decimal digits and use signed 128-bit integers. Integers beyond the target range fail. Decimal and nonfinite coordinates fail. Duplicate trace rows retain the first concrete exit status and reject later conflicts.

The shared `og-io` reader consumes LF, CRLF and lone CR records with storage bounded by the longest line. Smoke JSON checks require one document and typed fields. Catalogs must be arrays and genotypes must be nonempty strings. This deliberately rejects malformed values that Python truthiness or `len()` accepted. Numeric depth strings remain supported; booleans are refused. Smoke fixtures and assertions build `og` on first use if the default binary is missing. An explicit `OG` is used as supplied.

Step 42 uses `og traits table`, `og traits phase-sites` and `og traits check`.
The readers retain only catalog sites. The trait and genotype-rule output
columns and readings stay the same.
