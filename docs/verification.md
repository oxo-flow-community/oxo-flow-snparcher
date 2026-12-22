# Verification notes

Historical end-to-end verification records and environment smoke-test notes
for oxo-flow-snparcher. These are maintainer records; see the README for
user instructions.

## End-to-end verification

- `normalize_external_gvcf_for_gatk` + `joint_genomics_db_import` +
  `joint_genotype_gvcfs` + `generate_coords_file`: live-verified on
  a Linux workstation 2026-08-28 (external gVCF cohort, 0 failed; the run also
  fixed two gvcf-cohort bugs — `parse_bam_stats` and
  `combine_qc_metrics.py` now skip gvcf samples, an earlier fix).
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
- The qc module's plink steps need **≥ 3 samples remaining after the depth
  and missingness filters** (`qc_min_depth`, `qc_max_sample_missingness`):
  `qc_plink` exits 1 with "QC needs at least 3 samples, but N remain after
  the depth and missingness filters" when fewer than 3 remain (the 2-sample
  run above); a 1-sample cohort likewise fails (it prunes to an empty VCF).
- The qc dashboard's NJ phylogeny panel needs **≥ 3 samples**: with 2
  samples the live (a Linux workstation) run dies at `ape::nj()` ("cannot build
  an NJ tree with less than 3 observations") — upstream behaves the same
  on a 2-sample cohort; the fixture ships a third haplotype (`sample3`,
  every second planted SNP is ALT) as the minimum the upstream
  dashboard's phylogeny needs (an earlier fixture update).

## DeepVariant environment smoke-test boundary

An environment smoke test on an offline Linux host (Rocky Linux 8, glibc
2.28, 2026-12-18; built from the pinned GCS artifacts via the build-time
`OXO_DV_ARTIFACT_CACHE`) established the boundary for the opt-in DeepVariant
branch:

- Python 3.10.14 / TensorFlow 2.16.1 / Keras 3.5.0 / JAX 0.4.30 imports load.
- All three installed small models (`wgs`, `pacbio`, `ont`) deserialize
  directly with `keras.models.load_model` (`KERAS_BACKEND=jax`), reporting
  shapes `(None, 70, 3)` for WGS and `(None, 106, 3)` for PacBio/ONT.
- `run_deepvariant --help` and the pure-Python `runtime_by_region_vis --help`
  render usage (absl exits 1 after `--help` usage).
- The four native-bearing entrypoints (`make_examples`, `call_variants`,
  `postprocess_variants`, `vcf_stats_report`) exit with the documented
  GLIBC >= 2.34 message; `objdump -p` on the release zipapp's `_message.so`
  shows versioned requirements up to `GLIBC_2.34` (including
  `GLIBC_2.32`/`GLIBC_2.33`), which the glibc 2.28 host cannot provide.
- The env therefore builds and loads its pure-Python entrypoints on older
  hosts, but the native-bearing entrypoints must run on a glibc >= 2.34 host
  or against a source build for the host glibc. The offline test suite covers
  the fail-fast GLIBC >= 2.34 guard (see [docs/testing.md](testing.md)).


