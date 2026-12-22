# oxo-flow-snparcher — Variant calling for non-model organisms: trimming, alignment, per-sample gVCFs, joint genotyping, callable sites, postprocessing and QC dashboard

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-snparcher-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Port of [`harvardinformatics/snparcher`](https://github.com/harvardinformatics/snparcher) @ `v2.3.1` — same tools and pinned versions; see [Fidelity](#fidelity) for the documented deviations. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-snparcher/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-snparcher/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

Point this workflow at a directory of paired-end FASTQ files plus a reference
genome, and it trims/filters reads with fastp, aligns with BWA-MEM, and calls
variants with GATK HaplotypeCaller (or DeepVariant / bcftools, opt-in) using
low-coverage-appropriate diploid defaults (`-ploidy 2`, `--emit-ref-confidence
GVCF`, `--min-pruning 1`). Optional upstream branches add duplicate marking,
cohort joint genotyping, hard filtering, callable sites, postprocessing, QC
metrics and an interactive QC dashboard.

**What you get by default.** A default run (with the shipped config) produces:

| Output | Path |
|---|---|
| Reference copied/compressed and indexed | `results/reference/{config.reference_name}.fa.gz` (+ `.fai`, `.dict`, `.gzi`/BWA index files) |
| Per-sample merged BAM + index | `results/bams/merged/{sample}.bam` (+ `.csi`) — or `results/bams/markdup/{sample}.bam` when `mark_duplicates=true` |
| Per-sample gVCF + index | `results/gvcfs/{sample}.g.vcf.gz` (+ `.tbi` in short mode, `.csi` in long mode) |
| Per-sample QC metrics + cohort report | `results/qc_metrics/fastp/{sample}.json`, `results/qc_metrics/bam/{sample}.json`, `results/qc_metrics/qc_report.tsv` |
| Logs | `logs/...` (per rule) |

**Optional branches (all off by default;** flip the listed config key to
produce them — see [Branch toggles](#branch-toggles) and
[Outputs](#outputs)):

- `mark_duplicates=true` — sambamba duplicate marking (writes `results/bams/markdup/`).
- `joint_genotyping_enabled=true` — GATK GenomicsDBImport + GenotypeGVCFs (or
  GLnexus for DeepVariant) → `results/vcfs/raw.vcf.gz`; requires the joint VCF
  consumers.
- `generate_filtered_vcf=true` — GATK hard-filtered call set
  `results/vcfs/filtered.vcf.gz`.
- `callable_sites_enabled=true` — mosdepth/clam/GenMap callable-sites BED
  `results/callable_sites/callable_sites.bed`.
- `modules_postprocess_enabled=true` — clean SNP/indel call sets under
  `results/postprocess/` (requires callable sites + joint genotyping).
- `modules_qc_enabled=true` — PLINK PCA/relatedness, ADMIXTURE and the
  interactive dashboard under `results/qc/` (requires joint genotyping; QC
  needs >= 3 samples remaining after the depth and missingness filters, and
  the NJ-tree dashboard panel also needs >= 3 samples).
- `intervals_enabled=true` and/or `variant_tool="bcftools"`/`"deepvariant"` —
  runtime-fan-out interval scatter / per-region calling (requires an engine
  with `output_pattern`, i.e. >= 0.17).

**Contents:** [Installation](#installation) · [Requirements](#3-requirements) ·
[Usage](#usage) · [Input types](#input-types-and-sample-groups) ·
[Configuration](#configuration-defaults-and-units) · [Outputs](#outputs) ·
[Troubleshooting and limitations](#troubleshooting-and-limitations) ·
[Fidelity](#fidelity) · [Test](#test) · [Verification notes](#verification-notes)

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.38.0** (tested with, and CI pinned to, v0.38.0; the
workflow uses `metadata_file` with `{meta.*}` when-baking (>= 0.16),
`output_pattern` (>= 0.17), `protected_output` sweep support (>= 0.29), and
`[wildcard_constraints]`; older engines are unsupported for this port).
`main.oxoflow` declares `min_version = 0.38.0`.

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.38.0
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note: the
bioconda package may lag behind releases; verify `oxo-flow --version` is >=
0.38.0; other platform binaries are on the [releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-snparcher.git
cd oxo-flow-snparcher
```

Run commands from the repository root: `raw/`, `results/`, `logs/` and the
default fixture reference are relative to the working directory.

### 3. Requirements

- **conda or mamba** must be available at runtime: every rule runs in a
  pinned conda environment (`envs/*.yaml`, created on first run).
- **Reference genome**: the only external reference input is a genome FASTA
  (plain or gzip-compressed), passed at run time as
  `reference_source=/path/to/genome.fa.gz` (default
  `test/fixtures/ref/genome.fa` is the tiny fixture). The workflow
  bgzip-compresses and indexes it itself (`prepare_reference` +
  `index_reference`), so no pre-built indices are needed. Change
  `reference_name` (default `my_organism`) to label outputs under
  `results/reference/`.
- **Reads (default `fastq` input)**: paired FASTQs at
  `raw/<sample>_1.fastq.gz` / `raw/<sample>_2.fastq.gz` (or
  `raw/<sample>_<library>_1.fastq.gz` / `..._2.fastq.gz` per library in
  `config.library_ids` for multi-library runs). `raw/` is the run input
  directory; `test/fixtures/raw/` is a separate test copy. Samples are the
  ones declared in `[[sample_groups]]` (default `sample1`, `sample2`,
  `sample3`); the workflow does not auto-discover samples.
- **Other input types** (`srr`, `bam`, `gvcf`) use group metadata instead of
  FASTQs — see [Input types and sample groups](#input-types-and-sample-groups).
- **Long-contig references**: `long_contig_mode` defaults to `false`
  (short-contig/TBI; all contigs <= 536,870,911 bp). Set
  `long_contig_mode=true` for any reference with a contig longer than the TBI
  512 Mb limit. `"auto"` and invalid TOML types fail fast at plan time
  (`validate_long_contig_mode`); pass the mode explicitly on cluster profiles.
- **Compute**: up to 8 CPUs and 8 GB per rule — `bwa_mem` uses 8 threads,
  `fastp` 4, `gatk_haplotypecaller` a 7 GB Java heap (1 thread).
- **Tools**: conda environments with exact pinned direct dependencies
  (`envs/*.yaml`: fastp 1.3.6, bwa 0.7.19, samtools 1.24, gatk4 4.6.2.0,
  sambamba 1.0.1, sra-tools 3.2.1, mosdepth 0.3.3, bcftools 1.23.1, vcftools
  0.1.16, bedtools 2.31.1, clam 1.1.4, genmap 1.3.0, glnexus 1.4.1, htslib
  1.25, plink2 2.0.0b1.post4, plink 1.90, admixture 1.3.0, python 3.12.16,
  pandas 2.3.3, numpy 2.5.5, zarr 3.4.2, R 4.5.3 with
  tidyverse/plotly/flexdashboard, plus small helper envs).
  The opt-in **DeepVariant** branch uses `envs/deepvariant.yaml`:
  DeepVariant 1.10.0 prebuilt binaries/models fetched at environment-build
  time from Google's public GCS bucket (pinned by generation/md5; helper
  bundle `envs/_tools/deepvariant_1_10_0`), Python 3.10.14 / TensorFlow
  2.16.1 / Keras 3.5.0 / JAX 0.4.30, samtools/bcftools 1.15.1. **Known host
  blocker:** the prebuilt 1.10.0 native modules (`_message.so`,
  `examples_from_stream.so`) require **GLIBC >= 2.34**; on older hosts (e.g.
  glibc 2.28) the env builds and pure-Python entrypoints work, but
  `make_examples`, `call_variants`, `postprocess_variants` and
  `vcf_stats_report` exit with an explicit GLIBC >= 2.34 message. Run this
  opt-in branch on a glibc >= 2.34 host or build DeepVariant from source
  against the host glibc. A `# helper-bundle-sha256` line in
  `envs/deepvariant.yaml` makes helper edits change the env key; an optional
  build-time `OXO_DV_ARTIFACT_CACHE` directory can cache artifacts. Exact
  version pins are in the `envs/*.yaml` specs (the DeepVariant spec pins its
  complete Python stack); [docs/fidelity.md](docs/fidelity.md) summarizes the
  main toolchain and the DeepVariant stack.

## Usage

### Shipped fixture run (three toy samples)

```bash
# raw/ already contains the sample1/2/3 fixture FASTQs; defaults use them
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow

# preview a subset first
oxo-flow run main.oxoflow --samples first:2

# full default run with your reference genome
oxo-flow run main.oxoflow reference_source=/path/to/genome.fa.gz
```

### Running on your own data

1. Put FASTQ pairs in `raw/` (the run input directory): `raw/<sample>_1.fastq.gz`
   and `raw/<sample>_2.fastq.gz`, or per-library
   `raw/<sample>_<library>_{1,2}.fastq.gz` with `config.library_ids = "u1,u2"`.
   (`test/fixtures/raw/` is the test copy, not the run input.)
2. Edit `[[sample_groups]]` in `main.oxoflow` — **this is the sample list**
   (hard-coded sample names `sample1`/`sample2`/`sample3` are only the shipped
   fixtures):

   ```toml
   [[sample_groups]]
   name = "cohort"
   samples = ["my_sampleA", "my_sampleB"]
   metadata = { input_type = "fastq" }
   ```

   For `srr`, `bam` or `gvcf` samples, add groups with the matching metadata
   (examples in [Input types and sample groups](#input-types-and-sample-groups)).
3. Set your reference: pass
   `reference_source=/path/to/genome.fa.gz reference_name=my_organism` on the
   command line or edit `[config]` (local FASTA path, plain or gzipped).
4. Choose branches (all off by default). For example, to reproduce upstream's
   full default pipeline (including interval scatter):

   ```bash
   oxo-flow run main.oxoflow --samples first:2 \
     reference_source=/path/to/genome.fa.gz \
     mark_duplicates=true joint_genotyping_enabled=true \
     generate_filtered_vcf=true callable_sites_enabled=true \
     intervals_enabled=true
   ```

   Preview with `dry-run` first; add `modules_postprocess_enabled=true`,
   `modules_qc_enabled=true`, or `variant_tool=deepvariant`/`bcftools` as
   needed — see [Branch toggles](#branch-toggles).
5. Validate, preview a subset, then run the full cohort:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow
   oxo-flow run main.oxoflow --samples first:2 reference_source=/path/to/genome.fa.gz
   oxo-flow run main.oxoflow -j 8 reference_source=/path/to/genome.fa.gz
   ```

Change `reference_source` only with a fresh work directory or `--rerun`
(deviation 19: the source is not a declared input, so freshness checks only
the output). To rerun a subset, use `--samples first:N` or `-t <rule>`.

### Input types and sample groups

The upstream sample sheet (`sample_id, input_type, input, library_id,
mark_duplicates`) is represented by `[[sample_groups]]` in `main.oxoflow`.
Each sample has one input unit per library; multiple libraries are selected
through `config.library_ids` (one per-library FASTQ/SRA source per library;
multiple units inside one library and multi-row sheets are not ported), and a
group metadata `input_type`:

| `input_type` | upstream `input` | oxo-flow declaration | branch |
|---|---|---|---|
| `fastq` (default) | local read pairs | `raw/<sample>_{1,2}.fastq.gz` (single library) or `raw/<sample>_<library>_{1,2}.fastq.gz` per `config.library_ids` | `fastp` -> alignment |
| `srr` | SRA accession | group metadata `accession = "SRR..."` (comma-separated, aligned with `config.library_ids`, distinct per library) | `download_sra` (prefetch/fasterq-dump, ffq ENA fallback) -> `fastp_srr` -> alignment |
| `bam` | external BAM path | group metadata `bam_path = "/path/to/sample.bam"` | `stage_external_bam` (symlink) -> indexing/calling |
| `gvcf` | external gVCF path | group metadata `gvcf_path = "/path/to/sample.g.vcf.gz"` | `normalize_external_gvcf_for_gatk` (recompress + index) -> joint genotyping; gVCF samples skip trimming/alignment/calling |

Example group blocks (as commented in `main.oxoflow`):

```toml
[[sample_groups]]
name = "sra"
samples = ["my_sra_sample"]
metadata = { input_type = "srr", accession = "SRR12345678" }

[[sample_groups]]
name = "external"
samples = ["my_bam_sample"]
metadata = { input_type = "bam", bam_path = "/path/to/sample.bam" }

[[sample_groups]]
name = "external_gvcfs"
samples = ["my_gvcf_sample"]
metadata = { input_type = "gvcf", gvcf_path = "/path/to/sample.g.vcf.gz" }
```

Each gvcf sample needs its own group (`gvcf_path` is per group, like
`bam_path`). The per-sample `mark_duplicates` column is mapped to the global
`mark_duplicates` key, with an optional per-sample override via
`[workflow] metadata_file` (next section).

### Per-sample `mark_duplicates` override

Upstream reads `mark_duplicates` per sample-sheet row (default `true`); the
port maps it to global `config.mark_duplicates` (default `false`). To override
per sample, set `[workflow] metadata_file` to a sample-keyed TSV/CSV/JSON
table with a `mark_duplicates` column:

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

Precedence: a sample with a row uses that row's lowercase `true`/`false`
(`true` routes through sambamba `markdup_library` -> `merge_dedup_libraries`;
`false` through the no-markdup merge path via `merge_library_level_bams`). A
sample with no row, or a table without the column, falls back to the global
`config.mark_duplicates`; any other value is ignored for the override. The
table is a lookup only: it does not define the sample set (`[[sample_groups]]`
does) and does not change `input_type`. Requires `metadata_file` +
`{meta.*}` when-baking (oxo-flow >= 0.38.0 here).

### Branch toggles

Every upstream branch is gated by a config key. Defaults follow upstream
except where noted: `mark_duplicates`, `intervals_enabled`,
`joint_genotyping_enabled`, `generate_filtered_vcf` and
`callable_sites_enabled` default **off** (upstream defaults them on) so the
default plan is the minimal calling + QC-metrics path; `long_contig_mode`
defaults to `"false"` and rejects `"auto"`/invalid values at plan time.

| Config key | Default | Activates / effect |
|---|---|---|
| `mark_duplicates` | `false` | sambamba `markdup_library` -> `merge_dedup_libraries` (upstream default true); per-sample override via `metadata_file` |
| `variant_tool` | `"gatk"` | `"gatk"`, `"deepvariant"` (per-sample `deepvariant_call*`, `envs/deepvariant.yaml`), or `"bcftools"` (per-region calling) |
| `joint_genotyping_enabled` | `false` | GATK `create_db_mapfile` -> `joint_genomics_db_import` -> `joint_genotype_gvcfs` -> `results/vcfs/raw.vcf.gz`; GLnexus for DeepVariant (upstream default true) |
| `generate_filtered_vcf` | `false` | GATK hard filters -> `results/vcfs/filtered.vcf.gz` (upstream default true) |
| `callable_sites_enabled` | `false` | mosdepth/clam coverage + genmap mappability -> `results/callable_sites/callable_sites.bed` (upstream default true) |
| `modules_postprocess_enabled` | `false` | postprocess clean SNP/indel sets (requires callable sites + joint genotyping; upstream default false) |
| `modules_qc_enabled` | `false` | PLINK PCA/relatedness + ADMIXTURE + dashboard under `results/qc/` (requires joint genotyping, consumes the raw joint VCF; upstream default false) |
| `intervals_enabled` | `false` | interval scatter: `picard_intervals` -> per-interval calling -> `concat_interval_gvcfs` / `concat_interval_vcfs` into `results/vcfs/raw.vcf.gz`; requires `output_pattern` engine support (upstream default true) |
| `long_contig_mode` | `"false"` | Static plan-time indexing mode: `false` = short-contig/TBI twins, `true` = long-contig/CSI twins and archive (use for any contig > 536,870,911 bp). `"auto"`/invalid values fail fast |
| `intervals_scatter_count` | `50` | `SplitIntervals --scatter-count` (upstream `num_gvcf_intervals`) |
| `intervals_db_scatter_factor` | `0.15` | DB shard count = factor × samples × intervals (upstream `db_scatter_factor`) |
| `intervals_min_nmer` | `500` | picard `ScatterIntervalsByNs MIN_NMER` (bp) |
| `intervals_min_contig_length` | `0` | filter_picard_intervals `--min-contig-length` (bp; 0 disables) |
| `intervals_db_max_intervals_per_shard` | `200` | Max intervals per split-db shard |
| `intervals_db_max_contigs_per_shard` | `200` | Max contigs per split-db shard |
| `bcftools_min_mapq` | `20` | bcftools mpileup `-q` (Phred mapping quality) |
| `bcftools_min_baseq` | `20` | bcftools mpileup `-Q` (Phred base quality) |
| `bcftools_max_depth` | `250` | bcftools mpileup `-d` (reads) |
| `expected_coverage` | `"low"` | `"low"` sets GATK min-pruning/min-dangling to 1/1; other values use 2/4 |
| `ploidy` | `2` | Ploidy passed to GATK HaplotypeCaller and bcftools (DeepVariant is diploid-only) |
| `library_ids` | `"u1"` | Comma-separated string or TOML array of library/unit ids; multi-library example `"u1,u2"` |
| `[workflow] metadata_file` | unset | Optional sample-keyed table with a `mark_duplicates` column (per-sample override; see above) |

### Configuration defaults and units

| Key | Default | Unit / meaning |
|---|---|---|
| `reference_name` | `my_organism` | Label used in `results/reference/{reference_name}.*`. |
| `reference_source` | `test/fixtures/ref/genome.fa` | Local genome FASTA path (plain or gzip); copied/compressed and indexed by the workflow. |
| `gatk_het_prior` | `0.005` | GenotypeGVCFs heterozygosity prior (`--heterozygosity`). |
| `deepvariant_model_type` | `"WGS"` | DeepVariant `--model_type` (e.g. `WGS`, `WES`, `PACBIO`, `ONT`). |
| `callable_sites_min_sample_depth` | `1` | Minimum reads a sample needs at a site to count as data. |
| `callable_sites_fraction` | `0.25` | Fraction (0–1) of samples that must have data at a site. |
| `callable_sites_max_depth` | `"auto"` | Summed-depth cutoff: `"auto"` (outlier test) or a multiple of the cohort median; `"auto"` uses `callable_sites_max_depth_k` (default `4` robust SDs). |
| `callable_sites_merge_distance` | `100` | Merge callable intervals separated by at most this many bp. |
| `callable_sites_kmer` | `150` | GenMap k-mer length (bp) used for mappability. |
| `callable_sites_min_score` | `1` | Minimum GenMap mappability score retained. |
| `postprocess_contig_size` | `10000` | Exclude postprocess contigs shorter than this many bp (0 disables). |
| `postprocess_maf` | `0.01` | Remove postprocess SNPs with MAF below this fraction (0 disables). |
| `postprocess_missingness` | `0.75` | Remove postprocess SNPs with missingness above this fraction (1 disables). |
| `postprocess_exclude_scaffolds` | `"mtDNA,Y"` | Comma-separated scaffolds excluded by postprocess (`""` disables). |
| `qc_min_depth` | `2` | Minimum depth to include a sample in QC. |
| `qc_max_sample_missingness` | `0.49` | Drop samples missing more than this fraction of sites before PLINK PCA/GRM. |
| `qc_exclude_scaffolds` | `""` | Comma-separated scaffolds excluded from QC (`""` disables). |
| `qc_clusters` | `3` | Number of k-means clusters for the PCA plot. |
| `qc_pca_dims` | `10` | Maximum PCA dimensions, capped at N-1 (upstream hardcodes 10). |
| `qc_google_api_key` | `""` (sensitive) | Optional Google Maps API key for the dashboard terrain panel; declared sensitive and overridable via `--qc_google_api_key "$GOOGLE_MAPS_API_KEY"`. |
| `sample_metadata` | `""` | Optional QC metadata CSV (sample_id/long/lat) for the terrain-map panel. |
| `[defaults] memory` | `"8G"` | Per-rule default memory; per-rule resources override (e.g. `bwa_mem` 8 threads, `gatk_haplotypecaller` 7 GB heap). |

## Outputs

Default and opt-in outputs (relative to the working directory; `{name}` =
`config.reference_name`, `{sample}` = sample ID):

```text
results/reference/{name}.fa.gz (+ .fai .dict .gzi BWA index files)  default
results/bams/merged/{sample}.bam (+ .csi)                          default (or results/bams/markdup/ if mark_duplicates=true)
results/bams/input/{sample}.bam (+ .csi)                           external bam input
results/gvcfs/{sample}.g.vcf.gz (+ .tbi short / .csi long)        default per-sample gVCF
results/gvcfs/work/...                                             long-contig plain work VCF/gVCF + .idx
results/qc_metrics/fastp/{sample}.json                             default (fastq/srr samples)
results/qc_metrics/bam/{sample}.json                               default (fastq/srr/bam samples)
results/qc_metrics/qc_report.tsv                                   default combined QC metrics report
results/vcfs/raw.vcf.gz (+ .tbi/.csi)                              joint_genotyping_enabled=true (or intervals/bcftools)
results/vcfs/filtered.vcf.gz (+ index)                             generate_filtered_vcf=true
results/vcfs/regions/{region}.vcf.gz                               variant_tool="bcftools"
results/bcftools/final/{sample}.bam(.csi)                          variant_tool="bcftools" selected BAM links
results/interval_gvcfs/{sample}/{interval}.g.vcf(.gz)              intervals_enabled=true
results/intervals/...                                              intervals_enabled=true interval lists
results/callable_sites/callable_sites.bed                          callable_sites_enabled=true
results/postprocess/clean_snps.vcf.gz, clean_indels.vcf.gz, ...    modules_postprocess_enabled=true
results/qc/qc_dashboard.html, plink.*, snpqc.txt, ...              modules_qc_enabled=true
results/gatk_genomics_db/ (+ .tar)                                 joint_genotyping_enabled=true (archive currently retained; see limitations)
logs/...                                                           per-rule logs
```

**How to inspect results.** Default run: check
`results/qc_metrics/qc_report.tsv` for per-sample fastp/BAM metrics and
`results/gvcfs/{sample}.g.vcf.gz` for calls. With joint genotyping enabled,
inspect `results/vcfs/raw.vcf.gz` (and `results/vcfs/filtered.vcf.gz` when
hard filtering is on); postprocess adds `results/postprocess/clean_snps.vcf.gz`
and `clean_indels.vcf.gz`; QC adds `results/qc/qc_dashboard.html` and PLINK/ADMIXTURE
tables. Logs are under `logs/` (each rule declares its log path). The gVCFs
cover every contig in the reference; callable-sites and postprocess outputs
depend on their gates being enabled.

## Troubleshooting and limitations

| Symptom / limitation | Cause / fix |
|---|---|
| New sample names are ignored / fixture samples run | Edit `[[sample_groups]]` `samples` in `main.oxoflow`; the default `sample1`/`sample2`/`sample3` are the shipped fixtures. `raw/` (not `test/fixtures/raw/`) is the run input directory. |
| Changing `reference_source` silently reuses the old reference | The source path is not a declared input; use `--rerun` or a fresh work directory when switching reference (deviation 19). |
| `long_contig_mode` errors / wrong index type on a long contig | Use `long_contig_mode=true` for any contig > 536,870,911 bp; `"auto"` and invalid TOML types fail fast at plan time (engine evaluates cluster `when` once at plan time). Short mode produces `.tbi`, long mode `.csi`; set the mode explicitly on cluster profiles. |
| QC fails with fewer than 3 samples, or dashboard fails with fewer than 3 | `qc_plink` needs >= 3 samples remaining after the depth and missingness filters (`qc_min_depth`, `qc_max_sample_missingness`); otherwise it exits 1 with "QC needs at least 3 samples". The dashboard NJ phylogeny also requires >= 3 samples (the fixture ships three haplotypes). Use a larger cohort or skip the QC module. |
| Default run lacks joint VCF / filtered VCF / callable sites / dashboard | Expected: `intervals_enabled`, `joint_genotyping_enabled`, `generate_filtered_vcf`, `callable_sites_enabled`, `modules_postprocess_enabled`, `modules_qc_enabled` and `mark_duplicates` default to `false` (upstream defaults most on). Flip them as needed. |
| DeepVariant fails with GLIBC error | The prebuilt DeepVariant 1.10.0 native modules require GLIBC >= 2.34; run on a glibc >= 2.34 host or build DeepVariant from source. The env builds on older hosts but native entrypoints exit with an explicit message. |
| `modules_postprocess_enabled` / QC module plans nothing or fails | Postprocess requires callable sites + joint genotyping; QC requires joint genotyping and consumes `results/vcfs/raw.vcf.gz` (not the filtered VCF). |
| GenomicsDB archives are retained after a successful run | `temporary = true` sweep keeps archives while the when-false short/long genotyper twin never completes (deviation 18); fastp trimmed reads and `genmap_index` prune normally, and the fastp JSON is protected. |
| gvcf-only cohort fails QC-metrics/callable-sites expand | Pure gvcf cohorts have no fastp/BAM-QC or depth producer. fastq/srr groups produce both fastp and BAM metrics; bam-only groups produce only the BAM JSON (`parse_bam_stats` runs; the fastp entry is dropped), so the combined report uses BAM metrics alone; depths for bam-only groups from `mosdepth_external` are used for callable sites. Use fastq/srr/bam groups when combining QC metrics or computing callable sites. |
| SRA group fails / duplicate accessions | `accession` metadata is a comma-separated list aligned with `config.library_ids`, distinct per library; unsafe characters are rejected by `[wildcard_constraints] accession`. |
| Multi-library run uses legacy read names | With more than one `library_ids`, provide `raw/<sample>_<library>_{1,2}.fastq.gz` (or one accession per library); legacy `raw/<sample>_{1,2}.fastq.gz` is accepted only for a single library, and a partial pair fails closed. |
| QC terrain map panel is blank | Set `sample_metadata` to a sample_id/long/lat CSV and pass `--qc_google_api_key "$GOOGLE_MAPS_API_KEY"` (or leave the placeholder; it is expected without them). |
| Missing reference/indices or tool errors | Pass `reference_source` as a local plain/gzipped FASTA (pre-built indices are not required). Inspect `logs/<rule>...`; rule shell outputs are validated fail-closed and stale outputs cleared. |
| `intervals_enabled` or `variant_tool="bcftools"` branch has unbound wildcards | These runtime-fan-out branches require `output_pattern` engine support (oxo-flow >= 0.17; this port pins 0.38.0). |

## Source

Ported from **[harvardinformatics/snparcher](https://github.com/harvardinformatics/snparcher)**,
version `v2.3.1` (commit `f05b766591731551dce6053a1674e8d76ad566c0`, MIT).
Created 2026-08-15; this workflow may lag behind upstream releases. Upstream
license and attribution are recorded in [NOTICE.md](NOTICE.md).

## Fidelity

108 upstream v2.3.1 rules are ported plus two port-only rules
(`validate_long_contig_mode`, `bcftools_final_bam`) = **110 rules total** (matching `metadata.json`).
Commands use the same flags and output paths; the full rule-by-rule mapping,
port-side rule renames, remaining exclusions (parabricks/sentieon, multi-unit
rows, etc.), documented deviations 1–20 and version pinning are in
[docs/fidelity.md](docs/fidelity.md).

Key deviations to know before using it:

- Defaults differ from upstream: `mark_duplicates`, `intervals_enabled`,
  `joint_genotyping_enabled`, `generate_filtered_vcf` and
  `callable_sites_enabled` default to `false` here (upstream defaults them
  `true`); flip them all for upstream's full pipeline.
- Postprocess/QC consume `results/vcfs/raw.vcf.gz`, not upstream's
  filtered `FINAL_VCF`.
- `long_contig_mode` is explicit at plan time (`false`/`true`; `"auto"`
  rejected); see the troubleshooting table.
- `gvcf` inputs are accepted on any caller; `fasterq-dump --tmpdir` is
  dropped; interval scatter runs one `SplitIntervals` per sample; see
  [docs/fidelity.md](docs/fidelity.md) for all deviations.

## Test

```bash
bash test/run.sh
# optional linux-64 env solve audit (needs conda + conda-forge/bioconda egress):
RUN_ENV_SOLVE=1 python3 test/test_env_pins.py
```

The suite needs Python 3.11+ (`tomllib`) and an `oxo-flow` binary (`OXO`,
default `oxo-flow`; CI installs the checksum-verified v0.38.0 asset). It runs
validate/lint/dry-run, static/env-pin/container/bundle-hash checks, executed
boundary-stub shell and script tests, dry-run plan gates, mock-SLURM
cluster-parity tests and 54 mutation-sensitivity cases against the shipped
fixtures. Detailed layers and honest coverage limits (not all 110 rules have
executed shell tests; the remaining rules are covered by plan/static checks
and the recorded end-to-end runs) are in [docs/testing.md](docs/testing.md).
The temp-sweep gate and cluster-parity tests are part of `test/run.sh`.

## Verification notes

Historical end-to-end verification records (external gVCF cohort, bcftools
caller, interval scatter, QC `--grm-maf`, temp sweep) and the DeepVariant
environment smoke-test boundary are in
[docs/verification.md](docs/verification.md).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md). The upstream snpArcher project is MIT-licensed; its
license text is included verbatim at [LICENSE.upstream](LICENSE.upstream).
