# oxo-flow-snparcher — Variant calling for non-model organisms: trimming, alignment and per-sample gVCFs

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Official port of [`harvardinformatics/snparcher`](https://github.com/harvardinformatics/snparcher) @ `v2.3.1` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-snparcher/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-snparcher/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

Point this workflow at a directory of paired-end FASTQ files plus a reference
genome, and it returns per-sample gVCFs, a cohort joint-genotyping VCF,
hard-filtered clean SNP/indel call sets, a callable-sites BED, and an
interactive QC dashboard. Each read pair is trimmed and filtered with fastp,
aligned to your reference with BWA-MEM, and called with GATK HaplotypeCaller
(or DeepVariant, opt-in) using low-coverage-appropriate defaults
(`-ploidy 2`, `--emit-ref-confidence GVCF`, `--min-pruning 1`); a QC stage
aggregates fastp and samtools metrics for every sample into a single TSV
report. The pipeline is designed for non-model organisms where no population
panel exists — it assumes diploid calls from a single sample at a time.

Input types match upstream's sample sheet: local paired FASTQs (default),
SRA accessions (downloaded with sra-tools), or external BAMs (staged into the
workflow). All upstream branches are ported except the structurally
impossible ones listed in the [Fidelity](#fidelity) table.

## Installation

### 1. Install oxo-flow

Requires oxo-flow >= 0.12.0. Use >= 0.29.0 for fastp/genmap
temporary-output parity: older engines do not honor wildcard
`protected_output` patterns in the sweep, so they delete fastp's JSON
(deviation 15). GenomicsDB archives remain gated by the short/long twins on
every engine (deviation 18). CI and the verification runs in this repository
use the pinned release asset oxo-flow v0.38.0 (checksum-verified; see CI):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note: the
bioconda package may lag behind releases; other platform binaries are on the
[releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-snparcher.git
cd oxo-flow-snparcher
```

### 3. Requirements

- **Reference data**: the only external reference input is your genome — a
  FASTA file (plain or gzip-compressed), passed at run time as
  `reference_source=/path/to/genome.fa.gz` (the committed default points at
  the tiny `test/fixtures/ref/genome.fa` fixture, so set it before real
  runs). The workflow bgzip-compresses and indexes it itself
  (`prepare_reference` + `index_reference`), so no pre-built indices are
  required. For the default single-library cohort (`config.library_ids = "u1"`),
  reads go in `raw/<sample>_1.fastq.gz` / `raw/<sample>_2.fastq.gz` for every
  sample listed in `[[sample_groups]]`. For a multi-library cohort, give each
  library its own pair `raw/<sample>_<library>_1.fastq.gz` /
  `raw/<sample>_<library>_2.fastq.gz` for every value in `config.library_ids`
  (the legacy per-sample name is accepted only when `library_ids` has one
  entry, so a multi-library run cannot silently align one pair twice; a
  partial or empty per-library pair fails closed instead of falling back to
  the legacy name). `library_ids` may be a comma-separated string
  (`u1,u2`) or a TOML array (`["u1","u2"]`); SRA groups must give each
  library a distinct accession (duplicates are rejected).
- **Long-contig references**: `long_contig_mode` defaults to `false`
  (short-contig/TBI; all contigs ≤ 536,870,911 bp). Set
  `long_contig_mode=true` (e.g. `--arg long_contig_mode=true` or a host
  profile) for any reference with a contig longer than the TBI 512 Mb limit.
  `auto` fails fast: engine 0.36.1 evaluates cluster `when` gates once at plan
  time before runtime state exists (engine issue #1627; related plan-time wildcard drop #1625; deviation 13).
- **Compute**: up to 8 CPUs and 8 GB per rule — `bwa_mem` uses 8 threads,
  `fastp` 4, and `gatk_haplotypecaller` a 7 GB Java heap (1 thread).
- **Tools**: delivered as conda environments with exact pinned direct
  dependencies (`envs/*.yaml`, conda-forge + bioconda: fastp 1.3.6, bwa
  0.7.19, samtools 1.24, gatk4 4.6.2.0, sambamba 1.0.1, sra-tools 3.2.1,
  mosdepth 0.3.3, bcftools 1.23.1, vcftools 0.1.16, bedtools 2.31.1, clam
  1.1.4, genmap 1.3.0, glnexus 1.4.1, htslib 1.25, plink2 2.0.0b1.post4,
  plink 1.90, admixture 1.3.0, python 3.12.16 (gatk env also pins python
  3.10.22 for the interval-list helper), pandas 2.3.3, numpy 2.5.5, zarr
  3.4.2, R 4.5.3 with tidyverse/plotly/flexdashboard; plus minimal
  `envs/python.yaml`, `envs/coreutils.yaml`, and explicit Python pins in
  `qc_subsample`/`qc_vcftools`/`gatk` for script/helper calls), so conda or
  mamba must be installed at
  runtime; oxo-flow creates the environments on first run. The DeepVariant
  branch uses `envs/deepvariant.yaml`: DeepVariant 1.10.0 prebuilt release
  binaries and models are fetched at environment-build time from Google's
  public GCS bucket (pinned by GCS generation and md5; helper bundle
  `envs/_tools/deepvariant_1_10_0`), with Python 3.10.14, TensorFlow 2.16.1,
  tf-keras 2.16.0, Keras 3.5.0, JAX/jaxlib 0.4.30, ml-dtypes 0.3.2
  (upstream's JAX 0.4.35 needs ml-dtypes>=0.4 while TF 2.16.1 pins
  ~=0.3.1, so 0.4.30 is the compatible JAX), etils 1.7.0, intervaltree
  3.1.0, ml_collections 0.1.1, psutil 5.9.8, pandas 1.3.4, scikit-learn
  1.0.2, pysam 0.20.0, Pillow 9.5.0, altair 5.5.0, jsonschema 4.17.3,
  ipython 8.22.2, protobuf 4.21.9, and bioconda samtools/bcftools 1.15.1,
  parallel 20260922, unzip 6.0, crcmod 1.7. The launcher extracts each
  verified zipapp with Python (never invoking its `/usr/bin/python3` stub)
  and runs the entry script with the env's `sys.executable`; no container
  runtime or runtime network is needed.
  **Known host blocker:** the official 1.10.0 native modules (`_message.so`,
  `examples_from_stream.so`) require GLIBC >= 2.34. The bench host is Rocky
  Linux 8 / glibc 2.28: the env builds and its Python stack imports, and the
  pure-Python `runtime_by_region_vis --help` and `run_deepvariant --help`
  work, but the four native-bearing entrypoints (`make_examples`,
  `call_variants`, `postprocess_variants`, `vcf_stats_report`) exit with an
  explicit GLIBC >= 2.34 message instead of failing opaquely. Run this
  opt-in branch on a glibc >= 2.34 host, or build DeepVariant 1.10.0 from
  source against the host glibc.
  A `# helper-bundle-sha256` line in `envs/deepvariant.yaml` (checked by
  `test/run.sh`) makes any edit under `envs/_tools/deepvariant_1_10_0`
  invalidate the bench env key. The installer also accepts an optional
  `OXO_DV_ARTIFACT_CACHE` directory (`<dir>/<version>/<artifact path>`,
  verified by size + md5) as a build-time cache for slow/flaky egress; it is
  not required.

## Usage

```bash
# 1. install oxo-flow (see Requirements)
# 2. prepare data: raw/<sample>_1.fastq.gz / raw/<sample>_2.fastq.gz
#    (or raw/<sample>_<library>_{1,2}.fastq.gz for multi-library runs;
#    tiny examples in test/fixtures/raw/)
# 3. set your reference genome
oxo-flow run main.oxoflow reference_source=/path/to/genome.fa.gz
# 4. preview the plan
oxo-flow dry-run main.oxoflow
# 5. run a subset
oxo-flow run main.oxoflow --samples first:2
```

The sample sheet of upstream snpArcher (`sample_id, input_type, input,
library_id, mark_duplicates`) is represented by the sample groups in
`main.oxoflow` (`[[sample_groups]]`). Each sample has one input unit per
library; multiple libraries are selected through `config.library_ids`
(one per-library FASTQ/SRA source per library; multiple input units inside
one library and multi-row sheets are not ported) and a metadata `input_type`:

| input_type | upstream `input` | oxo-flow declaration | branch |
|---|---|---|---|
| `fastq` (default) | local read pairs | `raw/<sample>_{1,2}.fastq.gz` (single library) or `raw/<sample>_<library>_{1,2}.fastq.gz` per `config.library_ids` | `fastp` → alignment |
| `srr` | SRA accession | group metadata `accession = "SRR..."` (comma-separated, aligned with `config.library_ids`, distinct per library, for multiple libraries) | `download_sra` (prefetch/fasterq-dump, ffq ENA fallback) → `fastp_srr` → alignment |
| `bam` | external BAM path | group metadata `bam_path = "/path/to/sample.bam"` | `stage_external_bam` (symlink) → indexing/calling |
| `gvcf` | external gVCF path | group metadata `gvcf_path = "/path/to/sample.g.vcf.gz"` | `normalize_external_gvcf_for_gatk` (recompress + index) → joint genotyping; gVCF samples skip trimming/alignment/calling entirely, exactly like upstream |

Example SRA, external-BAM and external-gVCF groups are documented in the
header of `main.oxoflow`. Each gvcf sample needs its own group (the
`gvcf_path` metadata is per group, like `bam_path`). The per-sample
`mark_duplicates` column is mapped to the global `mark_duplicates` config
key (upstream applies it per sample), with an optional per-sample override
via the `[workflow]` `metadata_file` table — see [Per-sample
`mark_duplicates` override](#per-sample-mark_duplicates-override).

### Per-sample `mark_duplicates` override

Upstream snpArcher reads `mark_duplicates` from each sample-sheet row
(default `true`); the port maps it to the global `config.mark_duplicates`
key (default `false`). To override the global key per sample, set
`[workflow]` `metadata_file` to a sample-keyed TSV/CSV/JSON table with a
`mark_duplicates` column:

```text
# metadata/samples.tsv
sample	mark_duplicates
sample1	true
sample2	false
```

```toml
[workflow]
metadata_file = "metadata/samples.tsv"
```

Precedence: a sample whose row defines the column uses that row's value
(`true` routes it through sambamba `markdup_library` →
`merge_dedup_libraries`; `false` through the no-markdup merge path). A
sample with no row — or a table without the column — falls back to the
global `config.mark_duplicates` exactly as before, so workflows that never
add the column behave byte-identically to earlier versions. Values must be
lowercase `true`/`false`; any other value is treated as "no override" and
falls back to the global key. The table is a lookup only: it does not
define the sample set (`[[sample_groups]]` does), and `input_type` routing
is unaffected. The `when` gates are the two-part form
`(config.mark_duplicates || {meta.mark_duplicates} == 'true') &&
{meta.mark_duplicates} != 'false'` (markdup) and
`(!config.mark_duplicates || {meta.mark_duplicates} == 'false') &&
{meta.mark_duplicates} != 'true'` (no-markdup) — each reduces exactly to
today's `config.mark_duplicates` truthiness when the column is absent.
This uses the engine's `metadata_file` + `{meta.*}` `when`-baking (engine
PR #234, post-v0.16.0); CI installs the pinned v0.38.0 release asset.

### Branch toggles

Every upstream branch is gated by a config key, all defaulting to the same
values as upstream's default config — with the port's documented deviations
that `mark_duplicates` and `joint_genotyping` default OFF so the default plan
runs the same 12 upstream rules the port has always run plus the internal mode
validation/resolve step (upstream defaults: both ON), and that
`long_contig_mode` defaults to `false` with `auto`/non-boolean values rejected
(deviation 13; upstream resolves the mode while building the DAG from the
`.fai`, whereas the port requires an explicit mode because engine 0.36.1
cluster execution evaluates `when` once at plan time, issue #1627).

| config key | default | activates |
|---|---|---|
| `mark_duplicates` | `false` | sambamba `markdup_library` → `merge_dedup_libraries` (upstream default `true`); per-sample override via the optional `[workflow]` `metadata_file` `mark_duplicates` column |
| `variant_tool` | `"gatk"` | `"deepvariant"` switches per-sample calling to `deepvariant_call*` (conda: `envs/deepvariant.yaml`); `"bcftools"` switches joint calling to the per-region `bcftools_call*` (see Fidelity) |
| `joint_genotyping_enabled` | `false` | GATK `create_db_mapfile` → `joint_genomics_db_import` → `joint_genotype_gvcfs`; for DeepVariant: `glnexus_joint` (upstream default `true`) |
| `generate_filtered_vcf` | `false` | `variant_filtration` GATK hard filters (upstream default `true`) |
| `callable_sites_enabled` | `false` | `mosdepth*`/clam coverage + genmap mappability → `callable_sites.bed` (upstream default `true`) |
| `modules_postprocess_enabled` | `false` | postprocess module (upstream default `false`; requires callable sites + joint genotyping) |
| `modules_qc_enabled` | `false` | qc module (upstream default `false`; requires joint genotyping — consumes the joint VCF) |
| `intervals_enabled` | `false` | interval scatter: `picard_intervals` → per-interval `gatk_haplotypecaller_interval*` → `concat_interval_gvcfs` (gVCF mode) and `create_db_intervals` → `gatk_genomics_db_import_interval` → `gatk_genotype_gvcfs_interval` → `concat_interval_vcfs` (joint mode). Runtime fan-out via engine `output_pattern`; requires engine ≥ 0.17 (upstream default `true` — see deviations) |
| `long_contig_mode` | `"false"` | static plan-time indexing mode: `false` selects short-contig/TBI twins; `true` selects long-contig/CSI twins and archive (use `true` for any reference with a contig > 2**29 - 1 = 536,870,911 bp). `"auto"` and non-boolean/non-string TOML values fail fast in `validate_long_contig_mode`: engine 0.36.1 evaluates cluster `when` gates once at plan time (issue #1627, deviation 13) |
| `intervals_scatter_count` | `50` | `--scatter-count` of both SplitIntervals calls (upstream `num_gvcf_intervals`) |
| `intervals_db_scatter_factor` | `0.15` | DB shard count = `db_scatter_factor × samples × num_gvcf_intervals` (upstream `db_scatter_factor`) |
| `intervals_min_nmer` | `500` | picard `ScatterIntervalsByNs MIN_NMER` (upstream `min_nmer`) |
| `intervals_min_contig_length` | `0` | filter_picard_intervals `--min-contig-length` (upstream `min_contig_length`) |
| `intervals_db_max_intervals_per_shard` | `200` | split-db shard cap (upstream `db_max_intervals_per_shard`) |
| `intervals_db_max_contigs_per_shard` | `200` | split-db shard cap (upstream `db_max_contigs_per_shard`) |
| `bcftools_min_mapq` | `20` | bcftools mpileup `-q` (upstream `min_mapq`) |
| `bcftools_min_baseq` | `20` | bcftools mpileup `-Q` (upstream `min_baseq`) |
| `bcftools_max_depth` | `250` | bcftools mpileup `-d` (upstream `max_depth`) |

Parameter keys (`gatk_het_prior`, `deepvariant_model_type`,
`callable_sites_max_depth`, `callable_sites_max_depth_k`,
`callable_sites_min_sample_depth`, `callable_sites_fraction`,
`callable_sites_merge_distance`,
`callable_sites_kmer`, `callable_sites_min_score`, `postprocess_contig_size`,
`postprocess_maf`, `postprocess_missingness`, `postprocess_exclude_scaffolds`,
`qc_min_depth`, `qc_max_sample_missingness`, `qc_exclude_scaffolds`,
`qc_clusters`, `qc_google_api_key`, `sample_metadata`) mirror upstream's
config values; pass overrides as `oxo-flow run main.oxoflow key=value`.
`sample_metadata` is upstream's optional qc-module metadata CSV
(sample_id/long/lat columns) that feeds the dashboard's terrain-map panel —
set it alongside `modules_qc_enabled=true` and `qc_google_api_key`.

## Live verification

- `normalize_external_gvcf_for_gatk` + `joint_genomics_db_import` +
  `joint_genotype_gvcfs` + `generate_coords_file`: live-verified on
  bioinfo-wsx 2026-08-28 (external gVCF cohort, 0 failed; the run also
  fixed two gvcf-cohort bugs — `parse_bam_stats` and
  `combine_qc_metrics.py` now skip gvcf samples, PR #13).
- bcftools caller branch (`bcftools_regions` → `bcftools_call` →
  `bcftools_concat_regions`): live-verified 2026-08-28 on macOS (engine
  0.16.0 + output_pattern from engine-235, conda). The runtime `.fai`
  scan instantiated one deferred `bcftools_call` per contig (1-contig
  fixture → exactly one region) and produced real variants in
  `results/vcfs/regions/L000000.vcf.gz` (GT:PL:AD for all samples,
  AC/AN=6); 30 succeeded / 0 failed / 34 skipped.
- interval-scatter branch (`picard_intervals` → `create_gvcf_intervals` /
  `create_db_intervals` → per-interval HaplotypeCallers / per-shard
  GenomicsDBImport + GenotypeGVCFs → `concat_interval_gvcfs` /
  `concat_interval_vcfs`): live-verified 2026-08-28 on macOS (same
  engine). The SplitIntervals scans instantiated per-interval
  HaplotypeCallers per sample (1-contig fixture → 1 interval) and 22 db
  shards (DB_SCATTER = 0.15 × 3 samples × 50), each shard run through
  GenomicsDBImport + GenotypeGVCFs and concatenated to
  `results/vcfs/raw.vcf.gz` (30 real variants, all 3 samples); 85
  succeeded / 0 failed / 37 skipped, 117 outputs verified.
- v2.3.1 QC `--grm-maf` floor (2026-12-14, engine 0.35.0, plink2
  `v2.0.0-b.1.4`): a 10-sample/13-SNP VCF (one chr1 variant at MAF 0.05,
  the other twelve at MAF 0.25/0.75) was compressed/indexed to
  `results/qc/plink_input.vcf.gz` (`bcftools view -Oz` + `bcftools index -c`)
  and run with
  `oxo-flow run --no-color main.oxoflow --samples first:3 -t qc_plink -j 2 modules_qc_enabled=true`.
  Result: N=10, PCS=9, `GRM_MAF=0.079057`; plink2 logged "1 variant removed
  due to allele frequency threshold(s)" and kept 12 for PCA. A 3-sample VCF
  gave N=3, PCS=2, `GRM_MAF=0.144338`; a 2-sample VCF exited 1 with the N<3
  message. Repeating the 10-sample case under
  `LANG=de_DE.UTF-8 LC_ALL=de_DE.UTF-8` kept `GRM_MAF=0.079057`.
- Temp sweep gate (2026-12-14, engine 0.35.0): a synthetic workflow with a
  `temporary = true` producer, a completed consumer and a `when = "false"`
  twin consumer, run as
  `oxo-flow run --no-color --workdir <tmp> <tmp>/twin.oxoflow`, retained
  `out/archive` and logged "temporary rule 'producer' kept: dependents not
  complete yet (consumer_long)"; a control producer whose only consumer
  completed was deleted in the same run. The workflow lives in `test/run.sh`
  under "temp sweep gate".
- The qc module's plink steps need **≥ 2 samples** (a 1-sample cohort
  prunes to an empty VCF and `qc_plink` fails with "No samples in .vcf
  file" — upstream behaves the same on a single-sample cohort).
- The qc dashboard's NJ phylogeny panel needs **≥ 3 samples**: with 2
  samples the live (bioinfo-wsx) run dies at `ape::nj()` ("cannot build
  an NJ tree with less than 3 observations") — upstream behaves the same
  on a 2-sample cohort; the fixture ships a third haplotype (`sample3`,
  every second planted SNP is ALT) as the minimum the upstream
  dashboard's phylogeny needs (PR #11).

## Source

Ported from **[harvardinformatics/snparcher](https://github.com/harvardinformatics/snparcher)**,
version `v2.3.1` (commit `f05b766591731551dce6053a1674e8d76ad566c0`, MIT).
Created 2026-08-15; this workflow may lag behind upstream releases. Upstream
license and attribution are recorded in [NOTICE.md](NOTICE.md).

## Fidelity
> **Port-side renames of upstream rules** (for upstream claim tracing): `concat_interval_gvcfs_stage` → `concat_interval_gvcfs` / `concat_interval_gvcfs_long`; `concat_interval_vcfs_stage` → `concat_interval_vcfs` / `concat_interval_vcfs_long`; `drop_indel_SNPs` → `postprocess_drop_indel_snps` / `postprocess_drop_indel_snps_long`. The commercial families (see Excluded) cover: `parabricks_haplotypecaller`, `parse_sentieon_stats`, `sentieon_combine_gvcf`, `sentieon_haplotyper` (plus the `sentieon_dedup`/`sentieon_*` gate rules).


### v2.3.1 refresh (2026-12-14)

Delta from `v2.3.0 @ 445797b` (`compare v2.3.0...v2.3.1`, tag commit `f05b766`), adopted or declined per area with upstream-file evidence:

| Area (upstream file) | Verdict | Evidence |
|---|---|---|
| QC `plink` rule (`workflow/modules/qc/Snakefile`) | adopted | second plink2 call passes `--pca $PCS --grm-maf $GRM_MAF`; `GRM_MAF` is the rounded-up `0.25/sqrt(N)` floor (`awk 'BEGIN { printf "%.6f", int(0.25 / sqrt(n) * 1e6 + 1) / 1e6 }'`), needed because plink2 2.0.0b1 refuses a PCA containing variants below it while QC keeps SNPs down to MAF 0.01; `PCS = min(qc_pca_dims, N-1)` reproduces upstream's `min(N-1, 10)` at the default `qc_pca_dims = 10` (deviation 16). The N<3 failure text is upstream's v2.3.0–v2.3.1 text (`modules.qc.*` keys), correcting a pre-existing port divergence rather than a v2.3.1 delta. The shell runs under `set -euo pipefail` (upstream's strict Snakemake shell) and computes `GRM_MAF` under `LC_ALL=C`, so a failed plink2 cannot be masked and a comma-decimal host locale cannot produce an invalid `--grm-maf` |
| QC plink env (`workflow/modules/qc/envs/plink.yml`) | adopted | `plink2 >=2.0.0b1` (the release that added `--grm-maf`), `plink` unchanged |
| `fastp` temp trimmed reads (`workflow/rules/fastq.smk`) | adopted | `results/filtered_fastqs/..._1/2.fastq.gz` are temp; the JSON is kept. Ported as rule-level `temporary = true` + `protected_output = [JSON]` (deviation 15) |
| `genmap_index` temp index (`workflow/rules/callable_sites.smk`) | adopted | `temporary = true`; only `genmap_mappability` reads the index, and the mappability bedgraph is retained |
| GenomicsDB archives temporary (`joint_gvcf.smk`, `joint_gvcf_intervals.smk`) | adopted, gated | cohort `results/gatk_genomics_db/` + `.tar` and per-shard `L{db_interval}.tar` are declared `temporary = true`; the source gVCFs are kept. The engine's sweep requires every DAG dependent to complete, and the when-false short/long genotyper twin never does, so these archives are currently retained (deviation 18; fastp/genmap_index prune normally) |
| EXIT-trap `\|\| true` hardening (`#366`, 9 upstream files) | not ported | upstream guards NFS `rm -rf` cleanup failures so a finished job is not failed by its trap; the port's traps remove job-private `mktemp` directories and this refresh is limited to the QC fix and temp markers (deviation 17) |
| Tests / changelog / website docs (`tests/*`, `website/*`, `pyproject.toml`) | not-applicable | upstream test-suite, packaging and docs surfaces; the port's equivalents are `test/run.sh`, `metadata.json` and this README. The `contigs4admixture.py` delta is `open()` mode/style only — behavior is already identical. The `callable_coverage_thresholds.py` `zip(..., strict=True)` hardening is adopted, so the verbatim script stays byte-identical to v2.3.1 |

### v2.3.0 re-port (2026-11-19)

Delta from the `v2.2 @ e0e7a947` baseline (`compare v2.2...v2.3.0`, 7 commits), adopted or declined per area with upstream-file evidence:

| Area (upstream file) | Verdict | Evidence |
|---|---|---|
| Callable-sites coverage mask redesign (`callable_sites.smk`, `scripts/callable_coverage_thresholds.py`) | adopted | new config keys `callable_sites_max_depth` / `_max_depth_k` / `_min_sample_depth`, `fraction` 1.0→0.25; script delta matches upstream 1:1 (251/251 change lines); old `min_coverage`/`max_coverage` keys removed |
| cSRA expected-reads census (`workflow/scripts/csra_expected_reads.awk`, added upstream) | adopted | `scripts/csra_expected_reads.awk` byte-identical to upstream (`diff` empty); wired into the `download_sra` cSRA branch |
| SRA env deps (`workflow/envs/sra.yaml`) | adopted | `samtools>=1.23` + `coreutils` added; dependency set equals upstream at v2.3.0 |
| QC flagstat parsing (`rules/qc_metrics.smk`) | adopted | description-keyed lookups (`primary`, `primary duplicates`, `primary mapped %`, `properly paired %`) and `N/A`→NA for unpaired BAMs in `scripts/parse_bam_stats.py` / `combine_qc_metrics.py` |
| Long-contig interval-list shared-contig rewrite (`scripts/interval_list_tools.py`) | adopted | verbatim delta 54/54 (`shared_contigs` + `rewrite_pathological_contig_chunk`); fixes the release-noted double genotyping of contigs split across shards (delete `results/intervals/db/` on long-contig projects) |
| gVCF archives + GenomicsDB mapfile (`variant_calling/gatk_gvcf.smk`, `genomicsdb_mapfile.smk`, added upstream) | adopted | new `archive_*_gvcf*` rules and the `_long` caller/joint families keep the plain work gVCF + `.idx` for GATK (`get_gatk_joint_gvcf`); `write_joint_gvcf_mapfile.py` selects one representative path per sample and never emits an index companion |
| Hard-filter call set (`hard_filters.smk`) | adopted | `filtered.vcf.gz` stays the call set with FILTER tags retained; `compress_filtered_vcf` / `compress_*_raw_vcf` produce the archives |
| bcftools / DeepVariant sample naming (`bcftools.smk`, `deepvariant.smk`, `joint_gvcf*.smk`) | adopted | samples named by `sample_id` (`--sample_name {sample}`, `--sample-name-map`) instead of the BAM read-group `SM` |
| Postprocess (`modules/postprocess/Snakefile`) | adopted | `-T` streaming callable filter; indels anchored at non-callable bases dropped; excluded scaffolds removed by `update_bed` (no `-t ^` branch) |
| QC module (`modules/qc/Snakefile`, `qc/scripts/*`) | adopted | two-sided MAF (`AF>0.99`) with `-f .,PASS` after a `fill-tags` AF recompute (PASS retained post hard filtering); seeded `+prune --random-seed 42` (reruns give the same PCA/ADMIXTURE); QC indexes CSI; `qcctgN` contig labels unconditional (`scripts/contig_map.py`); `plink2` split into bed-then-PCA with `min(N-1, qc_pca_dims)` PCs and a ≥3-sample floor; ADMIXTURE private work dir (symlinked bed/fam); dashboard `qc_dashboard_render.R` + `qc_dashboard_interactive.Rmd` swapped to the verbatim v2.3.0 files (107 changed lines, `min_depth` param, kmeans clamp, FILTER/PASS tally); `min_depth` wipe-out now hard-fails in `scripts/vcftools_individuals.py` |
| Startup assertions (`workflow/Snakefile`, `rules/common.smk`: ploidy guards, FASTQ-row shape, duplicate accessions, reference-source form, `exclude` bool coercion, `maf ≤ 0.5`) | declined (except duplicate SRA accessions) | Snakemake start-up Python asserts over the job graph; the oxo-flow DAG build exposes no rule-level assert hook — equivalents are engine features, not port files. Explicit duplicate accessions in a sample group's comma-separated SRA metadata are rejected by `scripts/select_library_accession.sh` |
| QC module sample-sheet rework (`modules/qc/Snakefile` `samples=` + dtype `converters`) | declined | module-local sample-sheet loader; the port feeds cohorts through the engine's `--samples`, there is no sheet to coerce |
| Sentieon / Parabricks deltas (`sentieon.smk`, `parabricks.smk` touched by 2.3.0) | declined | commercial families stay `not_applicable` (see Excluded and `metadata.excluded`) |
| Packaging/docs surfaces (`pixi.lock`, `pyproject.toml`, `run-*.sh`, `tests/*`, `website/*`) | not-applicable | upstream packaging/CI/docs; the port's equivalents are `envs/*.yaml`, `test/run.sh` and this README |

108 upstream rules ported from v2.3.1 (up from 89 at v2.2; v2.3.1 changes no
rule set) plus the internal `validate_long_contig_mode` config guard and the
`bcftools_final_bam` selector rule (110 rules total), covering every branch that
can be expressed in oxo-flow's DAG. Commands are ported verbatim
(same flags, same output paths); upstream's snakemake `{{...}}` shell escaping
is unwrapped to literal braces, and snakemake `{params.*}`/`{resources.*}`
references are resolved to their upstream values or to `{config.*}` keys.
The two runtime-fan-out branches (interval scatter, bcftools caller) are
ported with the engine's `output_pattern` primitive (issue #227 item 5,
merged in oxo-flow 0.17): a producer rule whose outputs are enumerated by a
filesystem scan after it completes, instantiating one downstream consumer per
discovered value. These branches require an engine with `output_pattern`
support; older engines ignore the key and the when-gates keep the default
plan unchanged.

| Upstream rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| `prepare_reference` (local branch) | `prepare_reference` | samtools 1.24 (bgzip) | identical command; url/accession branches not ported (config `reference_source` is a local path) |
| `index_reference` | `index_reference` | samtools 1.24, bwa 0.7.19 | identical command (faidx + dict + bwa index) |
| `fastp` | `fastp` / `fastp_srr` | fastp 1.3.6 | identical flags; `{sample}/{sample}/u1` fan-out for single-row sheets with empty `library_id`; SRA-downloaded reads via `fastp_srr` |
| `download_sra` | `download_sra` | sra-tools 3.2.1, ffq, curl, pigz | identical prefetch→fasterq-dump→pigz flow with ffq/ENA fallback; in multi-library runs `accession` is a comma-separated list aligned with `config.library_ids` (distinct per library; duplicates rejected by `scripts/select_library_accession.sh`; the metadata value is constrained by `[wildcard_constraints] accession` to accession-safe characters plus commas so multi-library lists pass oxo-flow 0.38 wildcard validation and unsafe values never render into shell) and outputs are keyed by library (`{library}_{1,2}.fastq.gz`, accession recorded in the log); fasterq-dump `--tmpdir` dropped (oxo-flow has no per-rule tmpdir) |
| `bwa_mem` | `bwa_mem` | bwa 0.7.19, samtools 1.24 | identical command incl. read group `ID:{sample}.{library} SM:{sample} LB:{library} PL:ILLUMINA` (`LB` is the upstream library id; matches multi-library fan-out); raw BAM is temp like upstream |
| `merge_library_bams` | `merge_library_bams` | samtools 1.24 | per-library merge, single input unit in the default path |
| `merge_library_level_bams` | `merge_library_level_bams` | samtools 1.24 | no-markdup path (`results/bams/merged/{sample}.bam`) |
| `markdup_library` / `merge_dedup_libraries` | `markdup_library` / `merge_dedup_libraries` | sambamba 1.0.1, samtools 1.24 | identical commands; gated on `mark_duplicates` (default `false`; upstream default `true` — see deviations below; per-sample override via the `metadata_file` `mark_duplicates` column) |
| `index_bam_csi` | `index_bam_csi` / `index_bam_csi_markdup` / `index_bam_csi_external` | samtools 1.24 | identical (`samtools index -c`), one per BAM-producing branch |
| `stage_external_bam` | `stage_external_bam` | — | external BAM inputs symlinked into `results/bams/input/` then run through the standard callers |
| `normalize_external_gvcf_for_gatk` / `archive_gatk_gvcf` (gvcf input type) | `normalize_external_gvcf_for_gatk` | bcftools 1.23 | external gVCF inputs recompressed + tabix-indexed to `results/gvcfs/{sample}.g.vcf.gz` (upstream long-contig mode's archive command) and fed straight into joint genotyping; gVCF samples skip calling. Upstream short mode feeds the raw external path to the mapfile; the port normalizes so the uniform `results/gvcfs/{sample}.g.vcf.gz` pattern holds. Upstream refuses gvcf inputs with non-GATK callers; the port accepts them in the GLnexus path (normalized gVCFs are valid GLnexus input) — see deviations |
| `gatk_haplotypecaller` (standard mode) | `gatk_haplotypecaller` / `_markdup` / `_external` | gatk4 4.6.2.0 | identical flags incl. `-ploidy 2 --emit-ref-confidence GVCF --min-pruning 1 --min-dangling-branch-length 1` (low-coverage defaults); `-Xmx7000m` = upstream default profile `mem_mb_reduced`; threads 1 as upstream |
| `picard_intervals` (interval mode) | `picard_intervals` | picard 3.5.0 | identical `ScatterIntervalsByNs` call (`MAX_TO_MERGE=500`, `OUTPUT_TYPE=ACGT` = upstream `ScatterIntervalsByNs` block) |
| `create_gvcf_intervals` (interval mode) | `create_gvcf_intervals` | gatk4 4.6.2.0 | upstream `intervals.smk:59` checkpoint: one `SplitIntervals --scatter-count N --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION` per sample, then the per-interval file list is enumerated by the engine's `output_pattern` scan (see deviations) |
| `gatk_haplotypecaller` (interval mode) | `gatk_haplotypecaller_interval` / `_markdup` / `_external` (short mode) + `_long` twins | gatk4 4.6.2.0 | deferred consumers, instantiated once per discovered interval; same flags as standard mode plus `-L {interval}` from the scattered list; long-contig mode writes plain `.vcf` (no `.gz`, no index) since GATK silently omits the index for `-O *.vcf.gz` on long contigs |
| `concat_interval_gvcfs` | `concat_interval_gvcfs` | bcftools 1.23 | `bcftools concat -D -a` over the per-interval gVCFs + `bcftools sort` + `index -t`, one per sample |
| `create_db_intervals` (interval mode) | `create_db_intervals` | gatk4 4.6.2.0, python | upstream `intervals.smk:89` checkpoint: `DB_SCATTER = db_scatter_factor × samples × num_gvcf_intervals` (computed from `{config.samples_list}`), `SplitIntervals --subdivision-mode INTERVAL_SUBDIVISION`, then `scripts/interval_list_tools.py split-db` re-shards to the per-shard interval/contig caps |
| `gatk_genomics_db_import` (interval mode) | `gatk_genomics_db_import_interval` | gatk4 4.6.2.0 | deferred consumer, one import per db shard (`-L {db_interval}`, mapfile + `--merge-input-intervals` like the cohort rule) |
| `gatk_genotype_gvcfs` (interval mode) | `gatk_genotype_gvcfs_interval` | gatk4 4.6.2.0 | deferred consumer, `gendb://` per-shard GenotypeGVCFs → `results/vcfs/intervals/L{db_interval}.vcf.gz` |
| `concat_interval_vcfs` | `concat_interval_vcfs` / `concat_interval_vcfs_long` | bcftools 1.23 | `bcftools concat -D -a` + sort + index over the per-shard VCFs → `results/vcfs/raw.vcf.gz` (+ `.tbi` short mode, `.csi` long mode) |
| `bcftools_regions` (bcftools caller) | `bcftools_regions` | bcftools 1.23 | upstream `bcftools.smk:13` checkpoint: enumerates reference contigs from the runtime `.fai` into per-contig marker files + `regions.tsv`; the file list is runtime-discovered via `output_pattern` |
| `bcftools_call` (bcftools caller) | `bcftools_call` | bcftools 1.23 | deferred consumer, one mpileup+call per region (`-q/-Q/-d` from config, `-r "$CONTIG"`, `--ploidy`, `-v`); `bcftools_final_bam` selects each sample's final BAM + `.csi` from config/metadata routing (see deviation 11) |
| `bcftools_concatenate_vcfs` (bcftools caller) | `bcftools_concat_regions` | bcftools 1.23 | `bcftools concat -D -a` + sort + index over the per-region VCFs → `results/vcfs/raw.vcf.gz` |
| `deepvariant_call` | `deepvariant_call` / `_markdup` / `_external` | DeepVariant 1.10.0 (conda: `envs/deepvariant.yaml`) | identical `run_deepvariant` invocation (on PATH; `/opt/deepvariant/bin` is container-absolute); gated on `variant_tool = "deepvariant"` |
| `create_db_mapfile` | `create_db_mapfile` | python (script) | identical logic, ported as `scripts/write_joint_gvcf_mapfile.py` |
| `joint_genomics_db_import` | `joint_genomics_db_import` | gatk4 | identical GenomicsDBImport flow incl. `TILEDB_DISABLE_FILE_LOCKING` and `--merge-input-intervals` from `scripts/interval_list_tools.py` (merge threshold 50 = upstream `GENOMICSDB_MERGE_CONTIG_THRESHOLD`) |
| `joint_genotype_gvcfs` | `joint_genotype_gvcfs` | gatk4 | identical (tar-extract → `gendb://` GenotypeGVCFs → `results/vcfs/raw.vcf.gz`); temp raw VCF like upstream |
| `glnexus_joint` | `glnexus_joint` | glnexus, bcftools 1.23 | identical DeepVariant-config GLnexus join; `mem_gbytes` = `mem_mb_reduced/1024` rounded to 8, computed from the default profile (see deviations) |
| `variant_filtration` | `variant_filtration` | gatk4, bcftools | identical RPRS/FS_SOR/MQ/QUAL hard filters, `--invalidate-previous-filters true`, then `bcftools index -f -t` |
| long-contig (CSI) indexing — `_resolve_long_contig_mode` (common.smk) + `compress_interval_raw_vcf` (interval mode) + postprocess module `regions_to_index` | `validate_long_contig_mode` + `resolve_long_contig_mode` + `*_long` twins (`gatk_haplotypecaller_interval_long`/`_markdup_long`/`_external_long`, `concat_interval_gvcfs_long`, `create_db_mapfile_long`, `gatk_genomics_db_import_interval_long`, `gatk_genotype_gvcfs_interval_long`, `concat_interval_vcfs_long`, `variant_filtration_long`, `postprocess_basic_filter_long`, `postprocess_strict_filter_long`, `postprocess_subset_indels_long`, `postprocess_subset_snps_long`, `postprocess_drop_indel_snps_long`) | bcftools 1.24, gatk4 4.6.2.0 | config `long_contig_mode` is an explicit static selector: `false` (default) short-contig/TBI; `true` long-contig/CSI for references with any contig > `TBI_MAX_CONTIG_LENGTH = 2**29 - 1` (536,870,911 bp); `"auto"` and non-boolean/non-string TOML values fail fast in `validate_long_contig_mode` because engine 0.36.1 evaluates cluster `when` gates once at plan time (issue #1627; related #1625). Long mode emits `.csi` (`bcftools index -c`) and keeps GATK consumers on plain `.vcf` + `.idx`; the postprocess module follows the same twin pattern (`.csi` produced and consumed end-to-end); short mode is byte-identical to a run without the key (see deviations 3, 10, 13, 14) |
| `collect_fastp_stats` | `collect_fastp_stats` | python (script) | identical logic, ported as `scripts/collect_fastp_stats.py` |
| `bam_stats` | `bam_stats` / `_markdup` / `_external` | samtools 1.24 | identical (coverage + flagstat -O tsv); outputs temp like upstream |
| `parse_bam_stats` | `parse_bam_stats` | python (script) | identical logic, ported as `scripts/parse_bam_stats.py` |
| `combine_qc_metrics` | `combine_qc_metrics` | python (script) | identical report format; gather via `expand_inputs` |
| `mosdepth` | `mosdepth` / `_markdup` / `_external` | mosdepth 0.3.3 | identical (`--d4 -t {threads}`), per BAM branch |
| `clam_collect` | `clam_collect` | clam | identical (`clam collect -o depths.zarr`); one cohort-level instance gathers every sample's D4 file |
| `callable_coverage_thresholds` | `callable_coverage_thresholds` | python (script) | identical logic, ported verbatim as `scripts/callable_coverage_thresholds.py` |
| `clam_loci` | `clam_loci` | clam | identical incl. per-sample mode and `-m/-M` from the thresholds TSV |
| `coverage_bed` | `coverage_bed` | python, bedtools | identical logic, ported verbatim as `scripts/callable_zarr_to_bed.py` |
| `genmap_index` | `genmap_index` | genmap | identical index-mode switching on decompressed FASTA size (skew ≥ 5 GB, sampled ≥ 2 GB) |
| `genmap_mappability` | `genmap_mappability` | genmap | identical (`-K 150 -E 2 -bg -T`) |
| `mappability_bed` | `mappability_bed` | awk, bedtools | identical score filter + `-d 100` merge |
| `callable_sites_bed` | `callable_sites_bed` | bedtools | identical sort/merge of coverage + mappability BEDs |
| postprocess module (`filter_individuals`, `basic_filter`, `update_bed`, `strict_filter`, `subset_snps`, `subset_indels`, `drop_indel_SNPs`) | `postprocess_filter_individuals` … `postprocess_drop_indel_snps` | bcftools 1.23, awk, bedtools, tabix | identical commands; `scripts/write_include_samples.py` for the sample list; AF upper bound computed as `1 - maf` (upstream `1-{params.maf}`) |
| qc module (`contig_map`, `vcftools_individuals`, `subsample_snps`, `prepare_plink_inputs`, `copy_qc_report`, `plink`, `setup_admixture`, `admixture`, `generate_coords_file`, `qc_dashboard`) | `qc_contig_map` … `qc_dashboard` | vcftools 0.1.16, bcftools 1.23, plink2 ≥2.0.0b1/plink, admixture, R | identical commands; logic ported to `scripts/contig_map.py`, `vcftools_individuals.py`, `prepare_plink_inputs.py`, `contigs4admixture.py`, `generate_coords.py`, `qc_dashboard_render.R`. `qc_plink` includes v2.3.1's `--grm-maf 0.25/sqrt(N)` floor and `min(N-1, qc_pca_dims)` PCA dimensions. `generate_coords_file` reads the optional `sample_metadata` CSV (lat/long) into `results/qc/coords.txt`, consumed by the dashboard's terrain-map panel when `qc_google_api_key` is set; without metadata it writes the empty placeholder (upstream's own else branch) so the panel just prints its placeholder text |
| `setup` / `download_reads` / `map_samples` / `call_variants` / `qc_report` / `callable_sites` / `gvcfs` (Snakefile aggregation targets) | n/a | — | Snakemake target rules, no commands of their own |

### Remaining exclusions

| Item | Why excluded | Evidence |
|---|---|---|
| parabricks (all `parabricks_*` rules) | requires `--nv` GPU passthrough (upstream `parabricks.smk` runs `--nv` images with `nvidia-docker`); the conda-only workflow has no `--nv` GPU passthrough support and no GPU device declaration; additionally NVIDIA EULA/license enforcement cannot be guaranteed in CI | `variant_calling/parabricks.smk` (every rule is `--nv`) |
| sentieon (all `sentieon_*` rules) | proprietary tool gated on a `SENTIEON_LICENSE` server and a pre-installed license; cannot be distributed or verified in a community port | `config/config.yaml` `sentieon` section; `workflow/rules/sentieon.smk` |
| `denovo` and `structural_variants` pipeline sections | do not exist as rules in upstream v2.3.0 | grep of `workflow/` at e0e7a94 finds neither rule set, and the 7-commit `v2.2...v2.3.0` compare adds or modifies no file carrying either |
| multi-library / multi-unit rows (library_id, input_unit) | `{library}` fan-out via the `library` [[values]] table (`values_from = "config.library_ids"`, default `u1` = the single-library port byte-identical); `--arg library_ids=u1,u2` uses per-library FASTQ pairs (`fastp` then `bwa_mem`/`markdup` fan out per library), and each aggregate (`merge_library_level_bams`, `merge_dedup_libraries`, `collect_fastp_stats`) runs once per sample gathering every library through a non-`library` expand variable. SRA groups provide one accession per library as a comma-separated metadata list aligned with `library_ids` (distinct per library; explicit duplicates rejected; a TOML-array `library_ids` renders as space-separated ids, which the selector accepts). | upstream multi-row sample sheets expose arbitrary per-row input paths and multiple input units per library; the port maps one unit per library via the `library_ids` list and requires per-library FASTQ/accession sources (the historical single-library `raw/<sample>_{1,2}` name is rejected when `library_ids` has more than one entry; a partial or empty per-library FASTQ pair fails closed rather than falling back to the legacy name) |

### Documented deviations from upstream

1. **Default config differs from upstream**: upstream defaults `mark_duplicates: true`, `joint_genotyping: true`, `generate_filtered_vcf: true`, `callable_sites.enabled: true`; the port defaults all of these to `false` so its default plan is byte-identical to the previous 12-rule port. Flip the keys to get upstream's full pipeline.
2. **postprocess/qc modules consume `results/vcfs/raw.vcf.gz`**, not upstream's `FINAL_VCF` (which is the hard-filtered VCF when `generate_filtered_vcf: true` and GATK is used). The modules were run on the raw joint VCF. The difference only matters when combining GATK + `generate_filtered_vcf` + a module, and reproduces upstream behavior for the DeepVariant path.
3. **Postprocess module long-contig CSI mode**: upstream conditionally uses CSI indexes when contigs exceed 512 Mb (`regions_to_index`); the port's postprocess rules follow the calling side's `*_long` twin pattern — `postprocess_basic_filter_long`/`postprocess_strict_filter_long`/`postprocess_subset_indels_long`/`postprocess_subset_snps_long`/`postprocess_drop_indel_snps_long` emit `.csi` (`bcftools index -c`; `tabix -C` for the SNP-positions file) and consume the `.csi`-indexed upstream VCFs of the chain when `long_contig_mode` selects long mode. Short mode is unchanged (`.tbi` everywhere, byte-identical plans).
4. **`glnexus_joint` memory**: upstream computes `mem_gbytes` from the default profile's `mem_mb_reduced`; the port inlines the resulting value 8 (with the same `if < 1 then 1` clamp).
5. **QC-metrics and callable-sites branches with non-fastq input types**: `combine_qc_metrics` expands `results/qc_metrics/fastp/{sid}.json` and `results/qc_metrics/bam/{sid}.json` over every sample. fastq/srr groups produce both; bam-only groups produce only the BAM JSON (`parse_bam_stats` runs for every non-gvcf sample and the fastp expand entry is dropped with a warning), so the combined report uses the BAM metrics alone. The callable-sites `expand_inputs` gather `results/callable_sites/depths/{sid}.per-base.d4`; fastq/srr groups get them from `mosdepth`/`mosdepth_markdup` and bam-only groups from `mosdepth_external`, so bam-only cohorts can also compute callable sites. Pure gvcf cohorts have no fastp/BAM-QC or depth producer (`parse_bam_stats` skips gvcf samples), so `combine_qc_metrics` and callable-sites have zero live expand inputs and fail at plan time. Use fastq/srr/bam groups when combining QC metrics or computing callable sites.
6. **`fasterq-dump --tmpdir` dropped** (no per-rule tmpdir in oxo-flow); SRA downloads use the current directory.
7. **gvcf inputs are accepted on any caller**: upstream hard-fails gvcf inputs with non-GATK callers (bcftools/deepvariant/parabricks); the port normalizes them regardless, so the DeepVariant GLnexus path also accepts them. Normalized gVCFs are valid GLnexus input, so this is a relaxation, not a behavior change.
8. **`coords.txt` is always produced in qc mode**: upstream only creates it when the metadata CSV actually has lat/long rows; the port writes the same file empty otherwise (upstream's own placeholder branch), so the dashboard's map panel shows its placeholder text instead of being absent.
9. **Interval scatter runs one `SplitIntervals` per sample** (gVCF mode): upstream's `create_gvcf_intervals` checkpoint runs once for the whole cohort and downstream per-interval rules address the shared `results/intervals/{sample}/...` per-sample subdirectory; the engine's `output_pattern` gives each producer instance its own scan domain, so the port runs the split per sample (identical inputs → identical interval lists) and the per-interval HaplotypeCallers read `results/intervals/gvcf/{sample}/{interval}-scattered.interval_list`. Functionally equivalent, N × the split work (N = samples); the per-sample scans are independent, so a scatter of 50 × 20 samples costs 20 short GATK calls instead of 1.
10. **No standalone `compress_interval_raw_vcf` step**: upstream re-compresses the per-shard raw VCFs before concatenation; the port's `concat_interval_vcfs` consumes the per-shard VCFs directly (`bcftools concat -D -a` is format-agnostic) and `bcftools sort` normalizes coordinate order. The long-contig (CSI) side of that step IS ported (`concat_interval_vcfs_long` emits `raw.vcf.gz` + `.csi`; `archive_gatk_gvcf` is folded into `concat_interval_gvcfs_long`, which writes the GATK-consumable plain `.vcf` + `.idx` that upstream stages in `results/gvcfs/work/` and never emits a separate durable gz+csi archive — nothing consumes one in the port's interval chain).
11. **`bcftools_call` consumes declared per-sample selected links**: `bcftools_final_bam` mirrors upstream `get_final_bam` (external `bam` input → `results/bams/input`; otherwise the per-sample `mark_duplicates` metadata override when present, else global `mark_duplicates` → `results/bams/markdup` or `results/bams/merged`) and symlinks both the BAM and its `.csi` index into `results/bcftools/final/`. `bcftools_call` / `bcftools_call_long` consume only those selected links via their declared globs, so a stale BAM from a previously enabled branch can never win by file-existence priority; a missing selected BAM/index or an empty BAM set fails closed (nonzero) instead of exiting 0. The rule keeps `optional = "any"` for its three alternative branch inputs and declares the unconditional on-disk `{config.reference_source}` input so clean-tree oxo-flow 0.38 plans (which resolve optional inputs against files already on disk before planned producers run) still schedule the selector; the branch routing remains purely config/metadata driven.
12. **The interval and bcftools branches need an engine with `output_pattern`** (oxo-flow ≥ 0.17). On older engines the key is ignored and the fresh wildcards (`{interval}`, `{db_interval}`, `{region}`) stay unbound, so `validate`/`lint`/`dry-run` still pass (when-gates keep both branches off by default) but those branches must not be enabled there.
13. **Long-contig mode is selected statically at plan time; engine `auto` and malformed TOML types are rejected**: engine 0.36.1's local executor re-evaluates `when` at dispatch, but the cluster path evaluates `when` once in `plan_submissions` before any job runs and never re-checks at dispatch (engine issue #1627; related plan-time wildcard drop #1625). A runtime-marker auto-selection therefore scheduled both short and long twins, plus the long archive, on the cluster; they raced the shared `results/gvcfs/{sample}.g.vcf.gz` and left mismatched `.tbi`/`.csi` indexes. `long_contig_mode` is now a static plan-time selector: `false` (default; TOML bool or string) gates short twins on `config.long_contig_mode == false`; `true` gates long twins/archive on `config.long_contig_mode == true`. Engine comparison operators fail open for TOML numbers/lists/tables (all `==`/`!=` comparisons evaluate false, and arrays such as `["true"]` render as `true` in templates), so `validate_long_contig_mode` is a plan-time guard with `when = "!(config.long_contig_mode == true) && !(config.long_contig_mode == 'true') && !(config.long_contig_mode == false) && !(config.long_contig_mode == 'false')"`; it runs before `resolve_long_contig_mode` and fails fast for `auto`, invalid strings, numbers, lists and tables. `resolve_long_contig_mode` is unconditional (`when = "true"`, no inputs, depends on the guard): `false` succeeds as a no-op writing `SHORT`, `true` writes `LONG`, and its direct fallback rejects `auto`/other values. No `when` uses `file_exists()` or marker files; `resolve` clears legacy `.long_contig.flag`/`.short_contig.flag` files. Default/false plans run short twins only (plus mode validation/resolve: 13 rules); true plans run long twins plus archive; invalid/auto plans schedule guard+resolve and no twins, then fail fast before any calling/archive output. Index-producing short/long twins remove the opposite `.tbi`/`.csi` at start; `test/test_index_cleanup.py` executes all 39 actual index-producing rule shells with seeded opposite indexes and asserts cleanup + selected index publication. `test/test_cluster_parity.py` executes the real engine mock-SLURM cluster path on fresh/`--rerun` runs for standard GATK/archive, external-BAM and `intervals_enabled` `output_pattern` chains (including typed invalid TOML failures and short→long mode-switch cleanup), proving exactly one twin with matching `.tbi`/`.csi` and no duplicate output race. The bcftools, DeepVariant, postprocess and gvcf-input long chains are covered by dry-run plan gates, static audits and direct boundary-stub shell tests (not full mock-SLURM chains). Wildcard-bearing twins rerun on reference flips in explicit modes; `auto` reference flips fail fast and execute zero twins. Changing the reference or mode in an existing work directory still requires a fresh run or `--rerun`; cluster/benchmark profiles must pass `long_contig_mode=true` for long references (and `false` for short references if overriding the default).
14. **GATK cannot read `.csi`-indexed VCFs** (verified with GATK 4.6.2.0: VariantFiltration and GenomicsDBImport reject `.csi`, accepting `.tbi`/`.idx`; GATK also silently writes no index for `-O x.vcf.gz` on long contigs). Upstream's long-mode `variant_filtration` feeds `raw.vcf.gz` + `.csi` to GATK and fails; the port's `variant_filtration_long` converts to plain `.vcf` in-shell (`bcftools view -O v`), filters, and re-indexes with `bcftools index -f -c`. GenomicsDBImport reads the plain work gVCFs via GATK `.idx` (created by `gatk IndexFeatureFile` in `concat_interval_gvcfs_long`); GATK reads plain `.vcf` without any index for streaming tools, but db import strictly requires `.idx`. Memory: the port mirrors upstream's default GATK heap (`-Xmx7000m` = upstream profile `mem_mb_reduced: attempt * 7000`). A fully homozygous-reference interval over a contig at the CSI limit can exhaust this heap at gVCF finalization (GATK materializes the whole hom-ref block's depth array for `getMedianDP`; a 600 Mb hom-ref block peaks around 7.2 GB and dies with `OutOfMemoryError` at the default heap — verified live, upstream-inherited since upstream assigns whole contigs to intervals too, `BALANCING_WITHOUT_INTERVAL_SUBDIVISION`). Raise `-Xmx` in the two interval HaplotypeCaller rules (short and long) for such references. The postprocess module is bcftools-only, so its long mode needs no GATK workaround: the `*_long` twins produce and consume `.csi` directly. Two long-chain fixes on top of PR #17: `concat_interval_gvcfs_long` and `concat_interval_vcfs_long` stage bgzip-compressed, indexed copies of the plain per-interval gVCFs / per-shard VCFs in `results/{gvcfs,vcfs}/work/` before concatenating — `bcftools concat` cannot read the plain `.g.vcf`/`.vcf` files the long HaplotypeCaller and GenotypeGVCFs emit (GATK `.idx` convention). One long-chain fix on top of PR #17: `concat_interval_gvcfs_long` stages bgzip-compressed, indexed copies of the plain per-interval gVCFs in `results/gvcfs/work/` before concatenating — `bcftools concat` cannot read the plain `.g.vcf` files the long HaplotypeCaller emits.

15. **Upstream `temp()` maps to the engine's `temporary = true`, not `temp_output`**: in oxo-flow 0.35.0 `temp_output` removes files only when a rule **fails** (failure-only cleanup), while `temporary = true` is the success-path sweep after every dependent completes. The port therefore uses `temporary = true` for `fastp`/`fastp_srr` trimmed reads, `genmap_index`, and the cohort/per-shard GenomicsDB archives. `temporary` is rule-level, so the fastp JSON — which upstream keeps and `collect_fastp_stats` rereads on a rerun — is declared `protected_output`; the sweep skips protected outputs, and so does `oxo-flow clean`. This needs an engine that honors `protected_output` in the end-of-run sweep (oxo-flow ≥ 0.29.0): on older engines the JSON would be swept, and a later rerun that needs `collect_fastp_stats` would regenerate fastp. Leaf temporary rules keep their outputs; none of the fastp/genmap rules is a leaf when its branch is enabled. With `[engine]` disk thresholds configured the sweep only runs under disk pressure; this workflow declares none, so the sweep runs unconditionally, subject to its all-dependents-completed gate (deviation 18). This refresh converts only the four v2.3.1 markers; the port's earlier `temp_output` declarations (raw BAMs, `bam_stats`, `mosdepth`, …) and upstream's pre-v2.3.1 `temp()` on `download_sra` FASTQs predate it and are not converted — auditing them is a follow-up.
16. **`qc_pca_dims` knob kept**: upstream hardcodes 10 PCs (`min(N-1, 10)`); the port keeps `qc_pca_dims` (default 10, byte-identical to upstream) and caps it at `N-1`. Setting it above 10 intentionally diverges.
17. **Upstream's EXIT-trap `|| true` hardening (#366) is not ported**: a failed cleanup can still fail an otherwise finished rule. The fix is mechanical (`trap '... || true' EXIT`) and is tracked as a follow-up; this refresh is limited to the QC `--grm-maf` fix and the temp markers.
18. **GenomicsDB temp archives are gated by the short/long twins**: `joint_genomics_db_import[_long]` and `gatk_genomics_db_import_interval[_long]` declare their archives `temporary = true` per upstream, but both the short and long genotyper rules declare the same tar as input. Exactly one twin is enabled by its `when` gate; the other is skipped and never checkpoint-completed, and the engine's sweep/reclaim deletes only when every DAG dependent is completed. A synthetic engine workflow (verified on 0.35.0 and still exercised on pinned 0.38.0) reproduces this (`temporary rule 'producer' kept: dependents not complete yet (consumer_long)`), so these archives are currently retained. They will prune if the engine treats when-false consumers as satisfied or the long branch moves to a distinct archive path. `fastp`/`fastp_srr` were live-verified to prune; `genmap_index` has a single ungated consumer and its directory sweep was verified by DAG inspection and a synthetic rule-level sweep, not a live GenMap run.
19. **`reference_source` freshness needs `--rerun` or a fresh directory**: `prepare_reference` keeps upstream's `input = []` (a local `reference_source` is not a declared input), so the engine's freshness check sees only the declared output. Changing `reference_source` while keeping `reference_name` and an existing `results/reference/<name>.fa.gz` leaves `prepare_reference` "outputs up-to-date" on a plain run (verified with engine 0.36.1 dry-run); use `--rerun` or a fresh run directory when switching the source. The rule records `reference_source=<path>` in its log, clears stale output first, rejects missing/empty/non-FASTA/short-text sources, validates the compressed output with `bgzip -t`, and uses pipefail so a failed `gunzip` can never be masked by an empty `bgzip` stream.
20. **Fail-closed shell hardening, multi-library read groups, long-contig routing and SRA validation**: every rule shell runs `set -euo pipefail`; multi-step tool sequences stage outputs in job-private `mktemp -d` directories under `${TMPDIR:-/tmp}` (staging VCF/gVCF/interval outputs before moving them into declared paths), clear stale declared outputs at start, validate required outputs before publishing (BGZF/CSI/gzip magic, BAM `samtools quickcheck` + `@HD/@SQ/@RG` header, `.bai` `samtools idxstats`, non-empty FASTA/VCF/TSV/interval-list) and fail closed on tool failure. `prepare_plink_inputs.py` requires the contig map's `original_contig`, `plink_contig` and `admixture_id` columns (matching upstream), and both it and `vcftools_individuals.py` check every bcftools/vcftools exit status and declared output (`--FILTER-summary`, `--depth`, `--het`, `--missing-indv`), fail loudly with the tool/flag and log path, distinguish legitimate zero-variant VCFs (all samples retained with an explicit log note) from zero-sample VCFs (explicit error), and clear stale outputs on failure. `qc_subsample_snps` no longer uses `eval` (the scaffold exclusion token is passed as one quoted argument) and fails on any pipeline stage/index/query failure. `bwa_mem` sets the read-group `LB:{library}` (matching upstream's library id; single-library default `u1`, multi-library `u1,u2` produce distinct `LB` labels) and its pipeline relies on `pipefail` so a complete-looking BWA stream followed by a BWA failure still fails; `markdup_library` validates the staged BAM and `.bai` before discarding the generated `.bai`. `filter_picard_intervals` is a shell rule calling `python3 scripts/interval_list_tools.py filter`. Engine 0.36.1 normalizes `script` fields to `python <tokens>`, so the old explicit `script = "python ..."` prefix was redundant and the actual failure on the audit host was that the rule's environment had no Python on PATH (exit 127). `envs/gatk.yaml` now pins `python=3.10.22`, and the `qc_subsample`/`qc_vcftools` script-rule envs pin `python=3.12.16`; the static audit rejects explicit interpreter prefixes and shell metacharacters in `script` fields. `download_sra` treats a failed `vdb-dump --info` as fatal (no `|| true` on the assignment), requires a numeric `SEQ`, allows a missing `PRIM` only as an explicit logged `PRIM=0`, rejects non-numeric `PRIM`, and only tolerates `|| true` on the log-only grep and a separately validated sample count. `[wildcard_constraints] accession = "^[A-Za-z0-9._/-]+(,[A-Za-z0-9._/-]+)*$"` admits the documented multi-library comma list while filtering unsafe metadata characters out of the plan; `scripts/select_library_accession.sh` accepts comma- or whitespace-separated lists (including a TOML-array `library_ids` rendered as `u1 u2`) and rejects count mismatches and duplicate accessions; `fastp`'s legacy per-sample fallback is refused when a per-library FASTQ pair is partial or empty. `long_contig_mode` defaults to `"false"` and accepts TOML booleans or the strings `"true"`/`"false"`; `"auto"` and any other value, including TOML numbers/lists/tables, fail fast in `validate_long_contig_mode` and `resolve_long_contig_mode` (engine 0.36.1 plan-time `when` evaluation, issue #1627; related #1625). Every rule resolves to an exact-pinned conda spec (or the checksum-pinned DeepVariant repo-local installer); no docker/singularity directives remain.

Version pinning: upstream envs declare only `>=` ranges with no lockfile;
every direct dependency in every `envs/*.yaml` spec is exact-pinned and was
dry-run solved for linux-64 (conda-forge + bioconda) at audit time
(2026-12-19): fastp 1.3.6, samtools 1.24, bwa 0.7.19, gatk4 4.6.2.0, picard
3.5.0, bcftools 1.23.1 (1.24 in the GATK env, 1.25 in the GLnexus env),
sra-tools 3.2.1, mosdepth 0.3.3, vcftools 0.1.16, sambamba 1.0.1, bedtools
2.31.1, clam 1.1.4, genmap 1.3.0, glnexus 1.4.1, htslib 1.25, plink2
2.0.0b1.post4 (`>=2.0.0b1` upstream floor, required for `--grm-maf`), plink
1.90, admixture 1.3.0, python 3.12.16, pandas 2.3.3, numpy 2.5.5, zarr
3.4.2, coreutils 9.12, and the QC dashboard's R 4.5.3 stack (r-tidyverse
2.0.0, r-plotly 4.12.1, r-flexdashboard 0.6.3, r-rmarkdown 2.32, r-ape
5.8_1, r-reshape2 1.4.5, bioconductor-ggtree 4.0.5, r-ggmap 4.0.2, r-ggplot2
4.0.5). The DeepVariant env pins its complete Python stack (TF 2.16.1,
tf-keras 2.16.0, Keras 3.5.0, JAX 0.4.30, etils, intervaltree,
ml_collections, psutil, etc.), its wheel build backend (`setuptools==70.3.0`,
`wheel==0.44.0`) and its GCS artifact manifest (`artifacts.json`: generation
+ md5 per object); its helper-bundle SHA-256 is embedded in the spec so
`_tools` edits change the bench env hash. `test/test_env_pins.py` audits the
exact pins, env references and absence of container directives; setting
`RUN_ENV_SOLVE=1` runs the linux-64 dry-run solves. Upstream default-profile
thread overrides (fastp 6, bwa_mem 16) are runtime knobs; the port keeps the
rules' own declarations (4 and 8).

## Test

Run the acceptance suite (validate + lint + dry-run, static checks,
env-pin/container audit, executed boundary-stub shell/script tests, dry-run
plan-gate tests and mutation sensitivity checks) against the committed
fixture data:

```bash
bash test/run.sh
# optional linux-64 env solve audit (needs conda + conda-forge/bioconda egress):
RUN_ENV_SOLVE=1 python3 test/test_env_pins.py
```

The suite requires Python 3.11+ (`tomllib`) and an `oxo-flow` binary (`OXO`,
default `oxo-flow`; CI installs the checksum-verified v0.38.0 release asset).
`test/run.sh` runs:
- `test/test_env_pins.py`: exact env pins, env references, helper-bundle
  hash, DeepVariant GLIBC>=2.34 boundary, no container directives, every
  shell strict with no unapproved `|| true`, `script` rules limited to
  existing relative `scripts/*.py` paths with no explicit interpreter prefix
  or shell metacharacters, every rule invoking Python (script field or shell)
  backed by a direct Python pin in its own conda env, static plan-time
  structural long-contig gates (every `_long`/archive/compress and `.gz.tbi`
  rule must carry its static gate; no `file_exists`/markers; guard/resolve
  validation; default false), and `bash -n` on every rendered rule shell.
- `test/test_plink_inputs.py` / `test/test_vcftools_individuals.py`:
  executed bcftools/vcftools failure injection, stale-output cleanup,
  zero-variant/zero-sample paths, AD-only vs DP vs AD+DP paths, zero-variant
  GT/AD/GT+DP VCFs, numeric filters and BGZF/CSI validation using
  deterministic stub tools.
- `test/test_rules_core.py` / `test/test_rules_sweep.py` /
  `test/test_scripts_misc.py`: boundary-stub execution of the fixed rule
  shells (bwa/markdup/prepare_reference/resolve_long_contig_mode/validate_long_contig_mode/
  qc_subsample_snps/qc_plink/qc_admixture, normalize/concat/interval/
  postprocess/callable-sites metrics, bcftools/DeepVariant branches,
  long-path twins and compress/archive rules, the intervals_enabled GATK
  chain `picard_intervals -> filter_picard_intervals ->
  create_gvcf_intervals -> gatk_haplotypecaller_interval ->
  concat_interval_gvcfs`, and `bwa_mem` complete-stream-then-failure
  pipefail), failure/rerun/stale injection, numeric assertions and
  DeepVariant CLI/installer boundary tests. The complex `download_sra` port
  is covered by executed boundary-stub shells for the ENA fallback and for
  the prefetch→fasterq-dump and prefetch→sam-dump | collate | fastq paths
  (per-library accession selection, output counts and failure cleanup), as
  well as shell syntax/static fail-closed checks. This is not a full
  executed matrix over all 110 rules: the suite executes the 39
  index-producing short/long twin shells, the mode validation/resolve shells
  and the other boundary-stub tests above (plus direct unit tests for the
  Python helper scripts); the remaining rules are covered by
  `validate`/`lint`/dry-run plan checks, `bash -n`, static audits and
  pre-existing live evidence.
- `test/test_plans.py`: engine 0.38.0 dry-run plan gates for static
  long-contig modes (default/false short only, bool/string true long only,
  stale marker files ignored, auto/invalid schedule guard+resolve with no
  twins, and TOML typed invalid values 1/0/2/-1/1.0/[]/["true"]/{x=1}
  planned through the guard), external-BAM
  GATK twins, synthetic local engine `run` probes for explicit modes and
  auto/typed-invalid fail-fast (including no-wildcard twins sharing one output
  path and valid false/true mode output assertions),
  single/multi-library `LB` labels, all branch toggles, input types
  (fastq/srr/bam/gvcf, including bam-only QC/callable success and pure-gvcf
  expand failure), single-instance GLnexus cohorts with no SCI-AGG-RACE
  warning, and `reference_source` staleness + `--rerun` semantics, plus 0.38 clean-tree scheduling of the selected `bcftools_final_bam` branch and the multi-library SRA wildcard-constraint mutation/unsafe-value checks; plan-only external-BAM/gVCF tests write tiny `input.bam`/`input.g.vcf.gz` fixtures in the temp workdir.
- `test/test_cluster_parity.py`: executed engine mock-SLURM cluster path
  (vendored Apache-2.0 shims from oxo-flow v0.36.1's test fixtures) on fresh
  and `--rerun` runs: default/false/true/auto standard GATK+archive twins,
  external-BAM trio, reference flips with wildcard-bearing twins, short→long
  mode-switch stale-index cleanup, typed invalid TOML modes (1/0/2/-1/1.0/[]/
  ["true"]/{x=1}) failing fast, and the `intervals_enabled` `output_pattern`
  chain; asserts exactly one twin, matching `.tbi`/`.csi` indexes, and no
  duplicate output race. bcftools/DeepVariant/postprocess/gvcf-input long
  chains are dry-run/static + direct boundary-stub verified, not full
  mock-SLURM chains.
- `test/test_mutations.py`: 54 revert-sensitivity cases proving focused
  tests fail when each fix is reverted (including long/short static gates,
  auto/typed-invalid guard fail-fast, static+plan gate deletion for
  `postprocess_drop_indel_snps_long`, all index-cleanup lines, cluster auto
  race regression, external guard, interval filter interpreter, script-field
  prefix, Python env pin and BWA pipefail, plus GLnexus index-filter /
  cohort-expansion / unexpected-input guards, `genmap_mappability`
  partial-output cleanup, SRA per-library accession substitutions in the
  prefetch / fasterq-dump / sam-dump / pigz / output-move paths, selector
  duplicate and TOML-array handling, and the fastp partial-pair legacy
  guard).

The temp-marker checks need Python 3.11+ (`tomllib`). CI runs the pinned
v0.38.0 engine; protected-output sweep semantics were live-verified on
engine 0.35.0 and the synthetic twin/control sweep regression runs in CI.
The DeepVariant branch remains an opt-in glibc>=2.34 boundary (fail-fast
GLIBC>=2.34 guard tested offline; not executed on the glibc 2.28 bench
host).

Environment smoke test on the csu-bioinfo bench host (Rocky Linux 8,
glibc 2.28, 2026-12-18; built from the pinned GCS artifacts via the
build-time `OXO_DV_ARTIFACT_CACHE`): Python 3.10.14 / TensorFlow 2.16.1 /
Keras 3.5.0 / JAX 0.4.30 imports load, and all three installed small models
(`wgs`, `pacbio`, `ont`) deserialize directly with `keras.models.load_model`
(`KERAS_BACKEND=jax`), reporting shapes `(None, 70, 3)` WGS and
`(None, 106, 3)` PacBio/ONT. `run_deepvariant --help` and the pure-Python
`runtime_by_region_vis --help` render usage (absl exits 1 after `--help`
usage). The four native-bearing entrypoints (`make_examples`,
`call_variants`, `postprocess_variants`, `vcf_stats_report`) exit with the
documented GLIBC >= 2.34 message; `objdump -p` on the release zipapp's
`_message.so` shows versioned requirements up to `GLIBC_2.34` (including
`GLIBC_2.32`/`2.33`), which the glibc 2.28 host cannot provide.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md). The upstream snpArcher project is MIT-licensed; its
license text is included verbatim at [LICENSE.upstream](LICENSE.upstream).
