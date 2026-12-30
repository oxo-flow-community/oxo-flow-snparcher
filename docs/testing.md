# Testing and test scope

The repository's offline acceptance suite runs with only Python 3.11+
(`tomllib`), bash and an `oxo-flow` binary (`OXO`, default `oxo-flow`; CI
installs the checksum-verified v0.38.0 release asset). No upstream data or
network access is needed for the default run.

```bash
bash test/run.sh
# optional linux-64 env solve audit (needs conda + conda-forge/bioconda egress):
RUN_ENV_SOLVE=1 python3 test/test_env_pins.py
```

`test/run.sh` first runs the workflow-level gates (no container directives in
tracked `*.oxoflow`; DeepVariant helper-bundle SHA-256 matches
`envs/deepvariant.yaml`; env-spec pin checks; `validate`, `lint` and dry-run;
per-sample `mark_duplicates` metadata override dry-runs in both directions;
debug output has no unexpanded `{wildcards}`; `qc_plink` shell assertions for
the `--grm-maf` floor, PCA cap, 3-sample floor and `set -euo pipefail`;
v2.3.1 temporary-marker assertions; and the synthetic temp-sweep gate) and
then the per-module tests:

- `test/test_env_pins.py`: exact env pins, env references, helper-bundle
  hash, DeepVariant GLIBC >= 2.34 boundary, no container directives, every
  shell strict with no unapproved `|| true`, `script` rules limited to
  existing relative `scripts/*.py` paths with no explicit interpreter prefix
  or shell metacharacters, every rule invoking Python (script field or shell)
  backed by a direct Python pin in its own conda env, static plan-time
  structural long-contig gates (every `_long`/archive/compress and `.gz.tbi`
  rule must carry its static gate; no `file_exists`/markers; guard/resolve
  validation; default false), and `bash -n` on every rendered rule shell.
- `test/test_plink_inputs.py` / `test/test_vcftools_individuals.py`: executed
  bcftools/vcftools failure injection, stale-output cleanup,
  zero-variant/zero-sample paths, AD-only vs DP vs AD+DP paths, zero-variant
  GT/AD/GT+DP VCFs, numeric filters and BGZF/CSI validation using
  deterministic stub tools.
- `test/test_rules_core.py` / `test/test_rules_sweep.py` /
  `test/test_scripts_misc.py`: boundary-stub execution of the fixed rule
  shells (bwa/markdup/prepare_reference/resolve_long_contig_mode/
  validate_long_contig_mode/qc_subsample_snps/qc_plink/qc_admixture,
  normalize/concat/interval/postprocess/callable-sites metrics,
  bcftools/DeepVariant branches, long-path twins and compress/archive rules,
  the `intervals_enabled` GATK chain `picard_intervals ->
  filter_picard_intervals -> create_gvcf_intervals ->
  gatk_haplotypecaller_interval -> concat_interval_gvcfs`, the gated
  interval HaplotypeCaller markdup/external twins, interval joint-genotyping
  short/long twins and mapfile fail-closed paths, the long joint-genotype
  index/cleanup path, and `bcftools_concat_regions` short/long region-list
  concat/sort/index behavior, plus `bwa_mem` complete-stream-then-failure
  pipefail), failure/rerun/stale injection, numeric assertions and
  DeepVariant CLI/installer boundary tests. The
  complex `download_sra` port is covered by executed boundary-stub shells for
  the ENA fallback and for the prefetch->fasterq-dump and
  prefetch->sam-dump | collate | fastq paths (per-library accession
  selection, output counts and failure cleanup), as well as shell
  syntax/static fail-closed checks.
- `test/test_index_cleanup.py`: executes all 39 index-producing short/long
  rule shells with seeded opposite `.tbi`/`.csi` indexes and asserts the
  cleanup plus the selected index publication, and explicitly checks failed
  long interval HaplotypeCaller/genotype shells remove stale `.vcf.idx`
  companions (and stale output) fail-closed.
- `test/test_plans.py`: engine 0.38.0 dry-run plan gates for static
  long-contig modes (default/false short only, bool/string true long only,
  stale marker files ignored, auto/invalid schedule guard+resolve with no
  twins, and TOML typed invalid values 1/0/2/-1/1.0/[]/["true"]/{x=1}
  planned through the guard), external-BAM GATK twins, synthetic local engine
  `run` probes for explicit modes and auto/typed-invalid fail-fast (including
  no-wildcard twins sharing one output path and valid false/true mode output
  assertions), single/multi-library `LB` labels, all branch toggles, input
  types (fastq/srr/bam/gvcf, including bam-only QC/callable success and
  pure-gvcf expand failure), single-instance GLnexus cohorts with no
  SCI-AGG-RACE warning, and `reference_source` staleness + `--rerun`
  semantics, plus 0.38 clean-tree scheduling of the selected
  `bcftools_final_bam` branch and the multi-library SRA wildcard-constraint
  mutation/unsafe-value checks; plan-only external-BAM/gVCF tests write tiny
  `input.bam`/`input.g.vcf.gz` fixtures in the temp workdir.
- `test/test_cluster_parity.py`: executed engine mock-SLURM cluster path
  (vendored Apache-2.0 shims from oxo-flow v0.36.1's test fixtures) on fresh
  and `--rerun` runs: default/false/true/auto standard GATK+archive twins,
  external-BAM trio, reference flips with wildcard-bearing twins, short->long
  mode-switch stale-index cleanup, typed invalid TOML modes
  (1/0/2/-1/1.0/[]/["true"]/{x=1}) failing fast, the `intervals_enabled`
  `output_pattern` chain, gated interval HaplotypeCaller markdup/external
  short/long twins (with stale `.vcf.idx` removal on long rerun), and
  interval joint-genotyping short/long twin families; asserts exactly one
  twin, matching `.tbi`/`.csi` indexes, and no duplicate output race. bcftools/DeepVariant/postprocess/
  gvcf-input long chains are dry-run/static + direct boundary-stub verified,
  not full mock-SLURM chains.
- `test/test_docs_accuracy.py`: static guards for the user docs — engine
  flags must precede KEY=VALUE overrides in README commands, the
  upstream-default recipe includes `intervals_enabled=true`, the documented
  QC minimum matches the `qc_plink` N<3 shell floor, the README pointers to
  `docs/testing.md` and `docs/verification.md` resolve to substantive
  content, the DeepVariant smoke-test notes and exact pin summary are
  present, and `metadata.json` scope/rule-count/formatting stay consistent —
  plus executed engine dry-runs of the README own-data commands.
- `test/test_mutations.py`: 64 revert-sensitivity cases proving focused
  tests fail when each fix is reverted (including long/short static gates,
  auto/typed-invalid guard fail-fast, static+plan gate deletion for
  `postprocess_drop_indel_snps_long`, all index-cleanup lines, cluster auto
  race regression, external guard, interval filter interpreter, script-field
  prefix, Python env pin and BWA pipefail, plus GLnexus index-filter /
  cohort-expansion / unexpected-input guards, `genmap_mappability`
  partial-output cleanup, SRA per-library accession substitutions in the
  prefetch / fasterq-dump / sam-dump / pigz / output-move paths, selector
  duplicate and TOML-array handling, and the fastp partial-pair legacy
  guard, plus interval caller/genotype/bcftools-concat stale-index and
  fail-closed guards and mapfile index/empty-input/stale-output guards).
  The new gated branch tests execute the real rendered rule shells and
  scripts with deterministic tool stubs (or marker shells for mock-SLURM
  gate parity); they are not live engine/cluster runs.

## Coverage limits

This is not a full executed matrix over all 110 rules: the suite executes the
39 index-producing short/long twin shells, the mode validation/resolve shells
and the other boundary-stub tests above (plus direct unit tests for the Python
helper scripts); the remaining rules are covered by `validate`/`lint`/dry-run
plan checks, `bash -n`, static audits and pre-existing live evidence recorded
in [docs/verification.md](verification.md).

The temp-marker checks need Python 3.11+ (`tomllib`). CI runs the pinned
v0.38.0 engine; protected-output sweep semantics were live-verified on engine
0.35.0 and the synthetic twin/control sweep regression runs in CI. The
DeepVariant branch remains an opt-in glibc >= 2.34 boundary: the fail-fast
GLIBC >= 2.34 guard is tested offline, and the native entrypoints were not
executed on the glibc 2.28 smoke-test host — see
[docs/verification.md](verification.md).
