#!/usr/bin/env python3
"""Revert-sensitivity (mutation) checks for the audit tests.

Each case copies the repository, reverts one fix, and runs the focused test
that must catch the regression.  The test must fail semantically (FAILED,
not SyntaxError/ImportError), proving the suite is sensitive to the fix.

Focused runtime/plan selectors need the oxo-flow engine binary.  When the
engine is unavailable those focused suites skip; the mutation then cannot be
evaluated in this environment, and the case is reported as skipped (not as a
false "was not caught" failure).  A genuine pass of an unskipped focused test
under a mutation still fails, and with the engine available an unexpected
skip fails loudly for investigation.
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

ENGINE_AVAILABLE = bool(shutil.which(os.environ.get("OXO") or "oxo-flow"))

MUTATIONS = [
    {
        "name": "plink_bcftools_exit_ignored",
        "path": "scripts/prepare_plink_inputs.py",
        "replacements": [
            ("    if proc.returncode != 0:\n        raise ToolError(",
             "    if False:  # mutation: ignore tool exit status\n        raise ToolError("),
        ],
        "module": "test_plink_inputs.py",
        "selector": "PreparePlinkInputsTest.test_annotate_failure_fails_clears_stale_and_never_indexes",
    },
    {
        "name": "plink_bgzf_validation_removed",
        "path": "scripts/prepare_plink_inputs.py",
        "replacements": [
            ('            _validate_vcf_gz(staged_vcf, "bcftools annotate output")\n',
             "            pass  # mutation: skip BGZF/VCF validation\n"),
        ],
        "module": "test_plink_inputs.py",
        "selector": "PreparePlinkInputsTest.test_invalid_annotate_bgzf_fails_validation",
    },
    {
        "name": "vcftools_exit_ignored",
        "path": "scripts/vcftools_individuals.py",
        "replacements": [
            ("    if proc.returncode != 0:\n        option = next(",
             "    if False:  # mutation: ignore vcftools exit status\n        option = next("),
        ],
        "module": "test_vcftools_individuals.py",
        "selector": "VcftoolsIndividualsTest.test_each_tool_failure_fails_loudly_without_outputs",
    },
    {
        "name": "vcftools_output_validation_removed",
        "path": "scripts/vcftools_individuals.py",
        "replacements": [
            ("    if not os.path.isfile(path) or os.path.getsize(path) == 0:\n        raise ToolError(",
             "    if False:  # mutation: accept missing/empty outputs\n        raise ToolError("),
        ],
        "module": "test_vcftools_individuals.py",
        "selector": "VcftoolsIndividualsTest.test_each_missing_or_empty_tool_output_is_rejected",
    },
    {
        "name": "bwa_rg_lb_reverted_to_sample",
        "path": "main.oxoflow",
        "replacements": [("LB:{library}", "LB:{sample}")],
        "module": "test_rules_core.py",
        "selector": "BwaMemTest.test_rg_library_label_single_and_multi_library",
    },
    {
        "name": "bwa_stale_clear_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f "{output[0]}"\nWORK=$(mktemp -d "${TMPDIR:-/tmp}/bwa_mem_XXXXXX")',
             'WORK=$(mktemp -d "${TMPDIR:-/tmp}/bwa_mem_XXXXXX")'),
        ],
        "module": "test_rules_core.py",
        "selector": "BwaMemTest.test_bwa_failure_is_not_masked_and_clears_stale",
    },
    {
        "name": "markdup_stale_clear_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f "{output[0]}" "{output[0]}.bai"\nWORK=$(mktemp -d "${TMPDIR:-/tmp}/markdup_library_XXXXXX")',
             'WORK=$(mktemp -d "${TMPDIR:-/tmp}/markdup_library_XXXXXX")'),
        ],
        "module": "test_rules_core.py",
        "selector": "MarkdupLibraryTest.test_sambamba_failure_clears_stale_bam_and_bai",
    },
    {
        "name": "qc_plink_grm_maf_not_rounded_up",
        "path": "main.oxoflow",
        "replacements": [
            ("int(0.25 / sqrt(n) * 1e6 + 1) / 1e6",
             "int(0.25 / sqrt(n) * 1e6) / 1e6"),
        ],
        "module": "test_rules_core.py",
        "selector": "QcPlinkTest.test_numeric_pca_cap_and_grm_maf_floor",
    },
    {
        "name": 'auto_guard_and_resolve_accept_auto',
        "path": 'main.oxoflow',
        "replacements": [
            ('when = "!(config.long_contig_mode == true) && !(config.long_contig_mode == \'true\') && !(config.long_contig_mode == false) && !(config.long_contig_mode == \'false\')"', 'when = "false"'),
            ('    auto)\n        echo "ERROR: config.long_contig_mode=\'auto\' is not supported: engine 0.36.1 evaluates when gates once at cluster plan time before a runtime marker can be written (engine issue #1627). Set long_contig_mode=false for references whose contigs are all <= 536870911 bp, or long_contig_mode=true for references with any contig > 536870911 bp." | tee -a "{log}" >&2\n        exit 1\n        ;;\n', '    auto)\n        echo "SHORT" > "{output[0]}"\n        ;;\n'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongModeRuntimeTest.test_runtime_explicit_modes_execute_one_twin_and_auto_fails',
    },

    {
        "name": 'guard_disabled_typed_invalid_accepted',
        "path": 'main.oxoflow',
        "replacements": [
            ('when = "!(config.long_contig_mode == true) && !(config.long_contig_mode == \'true\') && !(config.long_contig_mode == false) && !(config.long_contig_mode == \'false\')"', 'when = "false"'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongModeRuntimeTest.test_runtime_toml_typed_invalid_values_fail_fast',
    },

    {
        "name": 'guard_disabled_cluster_typed_invalid_accepted',
        "path": 'main.oxoflow',
        "replacements": [
            ('when = "!(config.long_contig_mode == true) && !(config.long_contig_mode == \'true\') && !(config.long_contig_mode == false) && !(config.long_contig_mode == \'false\')"', 'when = "false"'),
        ],
        "module": 'test_cluster_parity.py',
        "selector": 'ClusterParityTest.test_cluster_toml_typed_invalid_modes_fail_fast',
    },
    {
        "name": "prepare_reference_gunzip_failure_masked",
        "path": "main.oxoflow",
        "replacements": [
            ('''    if ! gunzip -c "$SRC" > "$WORK/reference.fa" 2>> "{log}"; then
        echo "ERROR: gunzip failed while decompressing reference_source: $SRC" | tee -a "{log}" >&2
        exit 1
    fi''',
             '''    gunzip -c "$SRC" > "$WORK/reference.fa" 2>> "{log}" || true'''),
        ],
        "module": "test_rules_core.py",
        "selector": "PrepareReferenceTest.test_gunzip_failure_is_not_masked_and_clears_stale",
    },
    {
        "name": "env_pin_fastp_unpinned",
        "path": "envs/fastp.yaml",
        "replacements": [("  - fastp=1.3.6", "  - fastp")],
        "module": "test_env_pins.py",
        "selector": "EnvPinAuditTest.test_every_env_spec_exact_pinned_and_referenced",
    },
    {
        "name": "container_directive_reintroduced",
        "path": "main.oxoflow",
        "replacements": [('conda = "envs/fastp.yaml"', 'docker = "fastp"')],
        "module": "test_env_pins.py",
        "selector": "EnvPinAuditTest.test_no_container_directives_in_workflow_or_envs",
    },
    {
        "name": 'long_gate_allows_auto',
        "path": 'main.oxoflow',
        "replacements": [
            ('&& (config.long_contig_mode == true)', '&& (config.long_contig_mode != false)'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongContigModePlanTest.test_auto_and_invalid_never_schedule_twins',
    },

    {
        "name": 'short_gate_allows_auto',
        "path": 'main.oxoflow',
        "replacements": [
            ('&& (config.long_contig_mode == false)', "&& (config.long_contig_mode == false || config.long_contig_mode == 'auto')"),
        ],
        "module": 'test_plans.py',
        "selector": 'LongContigModePlanTest.test_auto_and_invalid_never_schedule_twins',
    },

    {
        "name": 'external_gatk_short_guard_removed',
        "path": 'main.oxoflow',
        "replacements": [
            ('when = "config.variant_tool == \'gatk\' && !config.intervals_enabled && wildcard.input_type == \'bam\' && (config.long_contig_mode == false)"', 'when = "config.variant_tool == \'gatk\' && !config.intervals_enabled && wildcard.input_type == \'bam\'"'),
        ],
        "module": 'test_plans.py',
        "selector": 'ExternalBamLongGuardPlanTest.test_true_schedules_long_and_archive_not_short',
    },

    {
        "name": 'cluster_auto_dual_twin_race_regression',
        "path": 'main.oxoflow',
        "replacements": [
            ('when = "!(config.long_contig_mode == true) && !(config.long_contig_mode == \'true\') && !(config.long_contig_mode == false) && !(config.long_contig_mode == \'false\')"', 'when = "false"'),
            ('&& (config.long_contig_mode == false)', '&& (config.long_contig_mode == false || (config.long_contig_mode == \'auto\' && !file_exists(\\"results/reference/.long_contig.flag\\")))'),
            ('&& (config.long_contig_mode == true)', '&& (config.long_contig_mode != false && (config.long_contig_mode != \'auto\' || !file_exists(\\"results/reference/.short_contig.flag\\")))'),
            ('    auto)\n        echo "ERROR: config.long_contig_mode=\'auto\' is not supported: engine 0.36.1 evaluates when gates once at cluster plan time before a runtime marker can be written (engine issue #1627). Set long_contig_mode=false for references whose contigs are all <= 536870911 bp, or long_contig_mode=true for references with any contig > 536870911 bp." | tee -a "{log}" >&2\n        exit 1\n        ;;\n', '    auto)\n        echo "SHORT" > "{output[0]}"\n        ;;\n'),
        ],
        "module": 'test_cluster_parity.py',
        "selector": 'ClusterParityTest.test_cluster_auto_fails_fast_no_twins',
    },

    {
        "name": 'postprocess_long_gate_removed_static_audit',
        "path": 'main.oxoflow',
        "replacements": [
            ('name = "postprocess_drop_indel_snps_long"\ndescription = "Remove SNPs that overlap indels (genotype length > 1) (long-contig CSI indexing)"\ninput = [\n    "results/postprocess/clean_snps_prefilter.vcf.gz",\n    "results/postprocess/clean_snps_prefilter.vcf.gz.csi",\n]\nwhen = "config.modules_postprocess_enabled && config.callable_sites_enabled && (config.long_contig_mode == true)"', 'name = "postprocess_drop_indel_snps_long"\ndescription = "Remove SNPs that overlap indels (genotype length > 1) (long-contig CSI indexing)"\ninput = [\n    "results/postprocess/clean_snps_prefilter.vcf.gz",\n    "results/postprocess/clean_snps_prefilter.vcf.gz.csi",\n]\nwhen = "config.modules_postprocess_enabled && config.callable_sites_enabled"'),
        ],
        "module": 'test_env_pins.py',
        "selector": 'EnvPinAuditTest.test_long_contig_gates_are_plan_time_static',
    },

    {
        "name": 'postprocess_long_gate_removed_plan_audit',
        "path": 'main.oxoflow',
        "replacements": [
            ('name = "postprocess_drop_indel_snps_long"\ndescription = "Remove SNPs that overlap indels (genotype length > 1) (long-contig CSI indexing)"\ninput = [\n    "results/postprocess/clean_snps_prefilter.vcf.gz",\n    "results/postprocess/clean_snps_prefilter.vcf.gz.csi",\n]\nwhen = "config.modules_postprocess_enabled && config.callable_sites_enabled && (config.long_contig_mode == true)"', 'name = "postprocess_drop_indel_snps_long"\ndescription = "Remove SNPs that overlap indels (genotype length > 1) (long-contig CSI indexing)"\ninput = [\n    "results/postprocess/clean_snps_prefilter.vcf.gz",\n    "results/postprocess/clean_snps_prefilter.vcf.gz.csi",\n]\nwhen = "config.modules_postprocess_enabled && config.callable_sites_enabled"'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongContigModePlanTest.test_auto_and_invalid_never_schedule_twins',
    },

    {
        "name": 'index_cleanup_lines_removed',
        "path": 'main.oxoflow',
        "replacements": [
            ('rm -f "results/deepvariant/{sample}.vcf.gz.csi" "results/gvcfs/{sample}.g.vcf.gz.csi"', ''),
            ('rm -f "results/gvcfs/{sample}.g.vcf.gz.csi"', ''),
            ('rm -f "results/gvcfs/{sample}.g.vcf.gz.tbi"', ''),
            ('rm -f "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/basic.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/basic.vcf.gz.tbi"', ''),
            ('rm -f "results/postprocess/clean_indels.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/clean_indels.vcf.gz.tbi"', ''),
            ('rm -f "results/postprocess/clean_snps.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/clean_snps.vcf.gz.tbi"', ''),
            ('rm -f "results/postprocess/clean_snps_prefilter.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/clean_snps_prefilter.vcf.gz.tbi"', ''),
            ('rm -f "results/postprocess/filtered.vcf.gz.csi"', ''),
            ('rm -f "results/postprocess/filtered.vcf.gz.tbi"', ''),
            ('rm -f "results/vcfs/filtered.vcf.gz.csi"', ''),
            ('rm -f "results/vcfs/filtered.vcf.gz.tbi"', ''),
            ('rm -f "results/vcfs/intervals/L{db_interval}.vcf.gz.csi"', ''),
            ('rm -f "results/vcfs/raw.vcf.gz.csi"', ''),
            ('rm -f "results/vcfs/raw.vcf.gz.tbi"', ''),
            ('rm -f "results/vcfs/regions/{region}.vcf.gz.csi"', ''),
            ('rm -f "results/vcfs/regions/{region}.vcf.gz.tbi"', ''),
        ],
        "module": 'test_index_cleanup.py',
        "selector": 'IndexCleanupTest.test_every_index_producing_short_long_twin_clears_opposite_index',
    },

    {
        "name": 'resolve_false_writes_wrong_mode',
        "path": 'main.oxoflow',
        "replacements": [
            ('        echo "mode=explicit-false" >> "{log}"\n        echo "SHORT" > "{output[0]}"', '        echo "mode=explicit-false" >> "{log}"\n        echo "WRONG" > "{output[0]}"'),
        ],
        "module": 'test_rules_core.py',
        "selector": 'ResolveLongContigModeTest.test_true_and_false_write_long_and_short_and_clear_legacy_flags',
    },
    {
        "name": "filter_picard_explicit_python_prefix",
        "path": "main.oxoflow",
        "replacements": [
            ("python3 scripts/interval_list_tools.py filter",
             "python scripts/interval_list_tools.py filter"),
        ],
        "module": "test_rules_sweep.py",
        "selector": "FilterPicardIntervalsTest.test_success_filters_short_contigs_and_is_a_shell_rule",
    },
    {
        "name": "script_field_python_prefix",
        "path": "main.oxoflow",
        "replacements": [
            ('script = "scripts/collect_fastp_stats.py {input} {output}"',
             'script = "python scripts/collect_fastp_stats.py {input} {output}"'),
        ],
        "module": "test_env_pins.py",
        "selector": "EnvPinAuditTest.test_script_rules_reference_existing_python_files",
    },
    {
        "name": "bwa_pipefail_disabled",
        "path": "main.oxoflow",
        "replacements": [
            ('set -euo pipefail\nmkdir -p "$(dirname "{output[0]}")" "$(dirname "{log}")"\nrm -f "{output[0]}"\nWORK=$(mktemp -d "${TMPDIR:-/tmp}/bwa_mem_XXXXXX")',
             'set -euo\nmkdir -p "$(dirname "{output[0]}")" "$(dirname "{log}")"\nrm -f "{output[0]}"\nWORK=$(mktemp -d "${TMPDIR:-/tmp}/bwa_mem_XXXXXX")'),
        ],
        "module": "test_rules_core.py",
        "selector": "BwaMemTest.test_bwa_complete_stream_then_failure_needs_pipefail",
    },
    {
        "name": "python_script_env_pin_removed",
        "path": "envs/qc_subsample.yaml",
        "replacements": [
            ("  - bcftools=1.23.1\n  - python=3.12.16",
             "  - bcftools=1.23.1"),
        ],
        "module": "test_env_pins.py",
        "selector": "EnvPinAuditTest.test_python_rules_declare_python_direct_dependency",
    },
    {
        "name": "deepvariant_glibc_guard_relaxed",
        "path": "envs/_tools/deepvariant_1_10_0/deepvariant_1_10_0/cli.py",
        "replacements": [("if ver is not None and ver < (2, 34):",
                          "if ver is not None and ver < (2, 28):")],
        "module": "test_scripts_misc.py",
        "selector": "DeepVariantCliTest.test_glibc_guard_fail_fast_boundaries",
    },

    {
        "name": "fastp_multi_library_prefers_legacy_pair",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ -s "{input[0]}" ] && [ -s "{input[1]}" ]; then
    SRC1="{input[0]}"
    SRC2="{input[1]}"
elif [ -e "{input[0]}" ] || [ -e "{input[1]}" ]; then
    echo "ERROR: fastp: incomplete or empty per-library FASTQ pair for {sample}/{library} (need non-empty {input[0]} and {input[1]}; refusing to fall back to legacy raw/{sample}_1/2.fastq.gz)" | tee -a "{log}" >&2
    exit 1
elif [ -s "{input[2]}" ] && [ -s "{input[3]}" ] && [ "$NLIBS" -eq 1 ]; then
    SRC1="{input[2]}"
    SRC2="{input[3]}"''',
             '''if [ -s "{input[2]}" ] && [ -s "{input[3]}" ]; then
    SRC1="{input[2]}"
    SRC2="{input[3]}"
elif [ -s "{input[0]}" ] && [ -s "{input[1]}" ]; then
    SRC1="{input[0]}"
    SRC2="{input[1]}"'''),
        ],
        "module": "test_rules_core.py",
        "selector": "FastpMultiLibraryTest.test_multi_library_uses_distinct_per_library_reads",
    },
    {
        "name": "fastp_multi_library_legacy_guard_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('''elif [ -s "{input[2]}" ] && [ -s "{input[3]}" ] && [ "$NLIBS" -eq 1 ]; then''',
             '''elif [ -s "{input[2]}" ] && [ -s "{input[3]}" ]; then'''),
        ],
        "module": "test_rules_core.py",
        "selector": "FastpMultiLibraryTest.test_multi_library_legacy_pair_fails_closed_no_duplicate_reads",
    },
    {
        "name": "merge_library_aggregate_fanout_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('{ pattern = "results/bams/library/{sample}/{sample}/{lib}.bam", variables = { lib = "config.library_ids" } }',
             '{ pattern = "results/bams/library/{sample}/{sample}/{library}.bam", variables = { library = "config.library_ids" } }'),
            ('{ pattern = "results/bams/library_markdup/{sample}/{sample}/{lib}.bam", variables = { lib = "config.library_ids" } }',
             '{ pattern = "results/bams/library_markdup/{sample}/{sample}/{library}.bam", variables = { library = "config.library_ids" } }'),
        ],
        "module": "test_plans.py",
        "selector": "MultiLibraryPlanTest.test_per_library_fastp_sources_and_single_instance_aggregates",
    },
    {
        "name": "collect_fastp_fanout_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('{ pattern = "results/fastp/{sample}/{sample}/{lib}.json", variables = { lib = "config.library_ids" } }',
             '{ pattern = "results/fastp/{sample}/{sample}/{library}.json", variables = { library = "config.library_ids" } }'),
        ],
        "module": "test_plans.py",
        "selector": "MultiLibraryPlanTest.test_per_library_fastp_sources_and_single_instance_aggregates",
    },
    {
        "name": "glnexus_index_filter_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('glnexus_cli --dir "$glnexus_db" --mem-gbytes "$glnexus_mem_gbytes" \\\\\n    --config DeepVariant --threads {threads} "${GVCFFILES[@]}" 2>> {log} \\\\\n    | bcftools view -Oz -o "$WORK/raw.vcf.gz" - 2>> {log}\nbcftools index -f -t "$WORK/raw.vcf.gz" 2>> {log}', 'glnexus_cli --dir "$glnexus_db" --mem-gbytes "$glnexus_mem_gbytes" \\\\\n    --config DeepVariant --threads {threads} {input} 2>> {log} \\\\\n    | bcftools view -Oz -o "$WORK/raw.vcf.gz" - 2>> {log}\nbcftools index -f -t "$WORK/raw.vcf.gz" 2>> {log}'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GlnexusJointTest.test_glnexus_receives_only_gvcfs_not_indexes",
    },
    {
        "name": "bcftools_final_bam_existence_priority_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ "$INPUT_TYPE" = "bam" ]; then
    SRC="results/bams/input/{sample}.bam"
elif [ "$USE_MARKDUP" -eq 1 ]; then
    SRC="results/bams/markdup/{sample}.bam"
else
    SRC="results/bams/merged/{sample}.bam"
fi''',
             '''if [ -f "results/bams/markdup/{sample}.bam" ]; then
    SRC="results/bams/markdup/{sample}.bam"
elif [ -f "results/bams/merged/{sample}.bam" ]; then
    SRC="results/bams/merged/{sample}.bam"
else
    SRC="results/bams/input/{sample}.bam"
fi'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "BcftoolsFinalBamTest.test_config_and_metadata_select_branch_ignoring_stale_files",
    },
    {
        "name": "bcftools_empty_input_exit0_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('''echo "ERROR: no final BAM found for any sample — failing bcftools_call for region {region}" | tee -a {log} >&2
    exit 1''',
             '''echo "no final BAM found for any sample — skipping bcftools_call for region {region}" >> {log}
    exit 0'''),
            ('''echo "ERROR: no final BAM found for any sample — failing bcftools_call_long for region {region}" | tee -a {log} >&2
    exit 1''',
             '''echo "no final BAM found for any sample — skipping bcftools_call_long for region {region}" >> {log}
    exit 0'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "BcftoolsCallBranchesTest.test_empty_bam_fails_closed_and_stale_outputs_cleared",
    },
    {
        "name": "clam_collect_fanout_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('{ pattern = "results/callable_sites/depths/{sid}.per-base.d4", variables = { sid = "config.samples_list" } }',
             '{ pattern = "results/callable_sites/depths/{sample}.per-base.d4", variables = { sample = "config.samples_list" } }'),
            ('# <sample>.per-base.d4', '# {sample}.per-base.d4'),
        ],
        "module": "test_plans.py",
        "selector": "CallableCohortPlanTest.test_clam_collect_is_one_cohort_instance_over_all_samples",
    },
    {
        "name": "clam_collect_empty_store_accepted",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ ! -d "{output[0]}" ] || [ -z "$(find "{output[0]}" -type f -size +0c -print -quit)" ]; then
    rm -rf "{output[0]}"
    echo "ERROR: clam_collect produced no non-empty Zarr store at {output[0]}" | tee -a "{log}" >&2
    exit 1
fi''',
             '''[ -e "{output[0]}" ]'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "ClamCollectTest.test_empty_or_missing_store_fails_closed",
    },
    {
        "name": "genmap_index_scratch_in_results",
        "path": "main.oxoflow",
        "replacements": [
            ('WORK=$(mktemp -d "${TMPDIR:-/tmp}/genmap_index_XXXXXX")',
             'WORK=$(mktemp -d "results/callable_sites/genmap_index_work_XXXXXX")'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GenmapIndexTest.test_private_tmpdir_scratch_stale_clear_and_nonempty_index",
    },
    {
        "name": "genmap_index_stale_clear_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('''mkdir -p results/callable_sites "$(dirname "{log}")"
rm -rf "{output[0]}"
: > "{log}"

# Decompress into a job-private directory under TMPDIR''',
             '''mkdir -p results/callable_sites "$(dirname "{log}")"
: > "{log}"

# Decompress into a job-private directory under TMPDIR'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GenmapIndexTest.test_private_tmpdir_scratch_stale_clear_and_nonempty_index",
    },
    {
        "name": "mappability_bed_empty_accepted",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ ! -s "$WORK/mappability.bed" ]; then
    echo "ERROR: mappability_bed produced an empty BED (no regions passed min_score={config.callable_sites_min_score})" | tee -a {log} >&2
    exit 1
fi
''', ''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "CallableBedPipelinesTest.test_mappability_bed_success_and_pipeline_failure",
    },
    {
        "name": "callable_sites_bed_empty_accepted",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ ! -s "$WORK/callable_sites.bed" ]; then
    echo "ERROR: callable_sites_bed produced an empty BED (coverage and mappability did not intersect)" | tee -a {log} >&2
    exit 1
fi
''', ''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "CallableBedPipelinesTest.test_callable_sites_bed_success_and_failure",
    },
    {
        "name": "download_sra_ignores_library_accession",
        "path": "scripts/select_library_accession.sh",
        "replacements": [
            ('accession="${ACCS[$idx]}"', 'accession="${ACCS[0]}"'),
        ],
        "module": "test_scripts_misc.py",
        "selector": "LibraryAccessionSelectionTest.test_selects_per_library_accession_and_rejects_mismatches",
    },
    {
        "name": "collect_fastp_empty_input_allowed",
        "path": "scripts/collect_fastp_stats.py",
        "replacements": [
            ('if len(argv) < 3:', 'if len(argv) < 2:'),
        ],
        "module": "test_scripts_misc.py",
        "selector": "MapfileAndMetricsScriptsTest.test_collect_fastp_and_combine_numeric",
    },
    {
        "name": "genmap_index_empty_index_accepted",
        "path": "main.oxoflow",
        "replacements": [
            ('''if [ "$INDEX_OK" -ne 1 ]; then
    rm -rf "{output[0]}"
    echo "ERROR: genmap_index produced no non-empty index at {output[0]}" | tee -a "{log}" >&2
    exit 1
fi''',
             ''': # mutation: accept a missing/empty genmap index'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GenmapIndexTest.test_failure_empty_and_missing_index_fail_closed",
    },
    {
        "name": "glnexus_expand_variable_sample_race_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('{ pattern = "results/gvcfs/{sid}.g.vcf.gz", variables = { sid = "config.samples_list" } },\n]\nwhen = "config.joint_genotyping_enabled && config.variant_tool == \'deepvariant\' && (config.long_contig_mode == false)"',
             '{ pattern = "results/gvcfs/{sample}.g.vcf.gz", variables = { sample = "config.samples_list" } },\n]\nwhen = "config.joint_genotyping_enabled && config.variant_tool == \'deepvariant\' && (config.long_contig_mode == false)"'),
            ('{ pattern = "results/gvcfs/{sid}.g.vcf.gz", variables = { sid = "config.samples_list" } },\n]\nwhen = "config.joint_genotyping_enabled && config.variant_tool == \'deepvariant\' && (config.long_contig_mode == true)"',
             '{ pattern = "results/gvcfs/{sample}.g.vcf.gz", variables = { sample = "config.samples_list" } },\n]\nwhen = "config.joint_genotyping_enabled && config.variant_tool == \'deepvariant\' && (config.long_contig_mode == true)"'),
        ],
        "module": "test_plans.py",
        "selector": "GlnexusCohortPlanTest.test_glnexus_is_one_instance_with_no_agg_race_warning",
    },
    {
        "name": "glnexus_unexpected_non_gvcf_accepted",
        "path": "main.oxoflow",
        "replacements": [
            ('''        *)
            echo "ERROR: glnexus_joint received unexpected non-gVCF input: $f" | tee -a "{log}" >&2
            exit 1
            ;;''',
             '''        *)
            GVCFFILES+=("$f")
            N_GVCF=$((N_GVCF + 1))
            ;;'''),
            ('''        *)
            echo "ERROR: glnexus_joint_long received unexpected non-gVCF input: $f" | tee -a "{log}" >&2
            exit 1
            ;;''',
             '''        *)
            GVCFFILES+=("$f")
            N_GVCF=$((N_GVCF + 1))
            ;;'''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GlnexusJointTest.test_unexpected_non_gvcf_input_fails_closed",
    },
    {
        "name": "genmap_mappability_partial_cleanup_removed",
        "path": "main.oxoflow",
        "replacements": [
            ("trap 'rc=$?; if [ \"$rc\" -ne 0 ]; then rm -f \"$OUT_CLEAN\"; fi' EXIT",
             ": # mutation: drop partial-output cleanup trap"),
        ],
        "module": "test_rules_sweep.py",
        "selector": "GenmapMappabilityTest.test_partial_failure_cleans_up_output",
    },
    {
        "name": "fastp_single_library_partial_pair_falls_back_to_legacy",
        "path": "main.oxoflow",
        "replacements": [
            ('''elif [ -e "{input[0]}" ] || [ -e "{input[1]}" ]; then
    echo "ERROR: fastp: incomplete or empty per-library FASTQ pair for {sample}/{library} (need non-empty {input[0]} and {input[1]}; refusing to fall back to legacy raw/{sample}_1/2.fastq.gz)" | tee -a "{log}" >&2
    exit 1
elif [ -s "{input[2]}" ] && [ -s "{input[3]}" ] && [ "$NLIBS" -eq 1 ]; then''',
             '''elif [ -s "{input[2]}" ] && [ -s "{input[3]}" ] && [ "$NLIBS" -eq 1 ]; then'''),
        ],
        "module": "test_rules_core.py",
        "selector": "FastpMultiLibraryTest.test_single_library_partial_per_library_pair_fails_closed_not_legacy",
    },
    {
        "name": "download_sra_prefetch_accession_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('if prefetch --max-size 1T -O "$WORK" "${ACCESSION}" 2>> {log}; then',
             'if prefetch --max-size 1T -O "$WORK" {accession} 2>> {log}; then'),
        ],
        "module": "test_rules_core.py",
        "selector": "DownloadSraMultiLibraryTest.test_prefetch_fasterq_path_uses_per_library_accession",
    },
    {
        "name": "download_sra_fasterq_accession_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('        fasterq-dump "$SRA" \\\n            -O "$OUT" \\',
             '        fasterq-dump "$WORK/{accession}/{accession}.sra" \\\n            -O "$OUT" \\'),
        ],
        "module": "test_rules_core.py",
        "selector": "DownloadSraMultiLibraryTest.test_prefetch_fasterq_path_uses_per_library_accession",
    },
    {
        "name": "download_sra_sam_dump_accession_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('        if ! sam-dump -u "$SRA" 2>> {log} \\',
             '        if ! sam-dump -u "$WORK/{accession}/{accession}.sra" 2>> {log} \\'),
        ],
        "module": "test_rules_core.py",
        "selector": "DownloadSraMultiLibraryTest.test_prefetch_sam_dump_path_uses_per_library_accession",
    },
    {
        "name": "download_sra_pigz_accession_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('        pigz -p {threads} "$OUT"/${ACCESSION}*.fastq',
             '        pigz -p {threads} "$OUT"/{accession}*.fastq'),
        ],
        "module": "test_rules_core.py",
        "selector": "DownloadSraMultiLibraryTest.test_prefetch_fasterq_path_uses_per_library_accession",
    },
    {
        "name": "download_sra_output_move_accession_reverted",
        "path": "main.oxoflow",
        "replacements": [
            ('    [ ! -f "$OUT/${ACCESSION}_1.fastq.gz" ] || mv "$OUT/${ACCESSION}_1.fastq.gz" {output[0]}',
             '    [ ! -f "$OUT/{accession}_1.fastq.gz" ] || mv "$OUT/{accession}_1.fastq.gz" {output[0]}'),
        ],
        "module": "test_rules_core.py",
        "selector": "DownloadSraMultiLibraryTest.test_prefetch_fasterq_path_uses_per_library_accession",
    },
    {
        "name": "selector_duplicate_accession_accepted",
        "path": "scripts/select_library_accession.sh",
        "replacements": [
            ('''for i in "${!ACCS[@]}"; do
    for j in "${!ACCS[@]}"; do
        if [ "$i" -lt "$j" ] && [ "${ACCS[$i]}" = "${ACCS[$j]}" ]; then
            echo "ERROR: duplicate accession '${ACCS[$i]}' in metadata '$ACCESSIONS'; every library must carry a distinct accession." >&2
            exit 1
        fi
    done
done''',
             ': # mutation: accept duplicate accessions'),
        ],
        "module": "test_scripts_misc.py",
        "selector": "LibraryAccessionSelectionTest.test_rejects_explicit_duplicate_accessions",
    },
    {
        "name": "selector_whitespace_library_ids_rejected",
        "path": "scripts/select_library_accession.sh",
        "replacements": [
            ('    value=$(printf \'%s\' "$1" | tr -d \'[]"\' | tr \',\' \' \')',
             '    value=$(printf \'%s\' "$1" | tr -d \'[]"\')'),
        ],
        "module": "test_scripts_misc.py",
        "selector": "LibraryAccessionSelectionTest.test_accepts_whitespace_and_toml_array_library_ids",
    },
    {
        "name": "generate_coords_bare_python_prefix",
        "path": "main.oxoflow",
        "replacements": [
            ('python3 scripts/generate_coords.py "$SAMPLE_METADATA"',
             'python scripts/generate_coords.py "$SAMPLE_METADATA"'),
        ],
        "module": "test_env_pins.py",
        "selector": "EnvPinAuditTest.test_shell_rules_invoke_python3_not_bare_python",
    },
    {
        "name": "interval_hc_short_csi_cleanup_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz.csi"', ''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalHaplotypeCallerTwinsTest.test_markdup_and_external_short_long_success_flags_and_stale_cleanup",
    },
    {
        "name": "interval_hc_long_idx_cleanup_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f {output}\nrm -f "{output[0]}.idx"', 'rm -f {output}'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalHaplotypeCallerTwinsTest.test_failure_injection_clears_stale_outputs_and_index",
    },
    {
        "name": "interval_genotype_long_idx_cleanup_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f "{output[0]}" "{output[0]}.idx"', 'rm -f "{output[0]}"'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalJointGenotypingTest.test_interval_genotype_tar_gatk_failure_and_nonempty_checks",
    },
    {
        "name": "bcftools_concat_opposite_index_cleanup_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('rm -f "results/vcfs/raw.vcf.gz.csi"', ''),
            ('rm -f "results/vcfs/raw.vcf.gz.tbi"', ''),
        ],
        "module": "test_rules_sweep.py",
        "selector": "BcftoolsConcatRegionsTest.test_short_long_success_region_order_counts_and_rerun",
    },
    {
        "name": "bcftools_concat_open_all_flag",
        "path": "main.oxoflow",
        "replacements": [
            ('bcftools concat -D -f "$LIST" -Ou',
             'bcftools concat -D -a "$LIST" -Ou'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "BcftoolsConcatRegionsTest.test_short_long_success_region_order_counts_and_rerun",
    },
    {
        "name": "bcftools_concat_empty_output_guard_removed",
        "path": "main.oxoflow",
        "replacements": [
            ('if [ ! -s "$WORK/raw.vcf.gz" ] || [ ! -s "$WORK/raw.vcf.gz.tbi" ]; then',
             'if false; then'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "BcftoolsConcatRegionsTest.test_pipeline_empty_output_index_and_empty_input_fail_closed",
    },
    {
        "name": "mapfile_index_companion_accepted",
        "path": "scripts/write_joint_gvcf_mapfile.py",
        "replacements": [
            ('    ".g.vcf.idx", ".g.vcf.gz.idx", ".g.vcf.gz.tbi", ".g.vcf.gz.csi",',
             '    ".g.vcf.idx", ".g.vcf.gz.idx", ".g.vcf.gz.tbi",'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalJointGenotypingTest.test_create_db_mapfile_long_script_preference_fail_closed_and_stale_cleanup",
    },
    {
        "name": "mapfile_empty_input_guard_removed",
        "path": "scripts/write_joint_gvcf_mapfile.py",
        "replacements": [
            ('    if not order:\n        fail(output, "no gVCF inputs found (only index or empty inputs); refusing to write an empty mapfile")',
             '    if False:\n        fail(output, "no gVCF inputs found")'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalJointGenotypingTest.test_create_db_mapfile_long_script_preference_fail_closed_and_stale_cleanup",
    },
    {
        "name": "mapfile_stale_output_not_removed_on_fail",
        "path": "scripts/write_joint_gvcf_mapfile.py",
        "replacements": [
            ('        if output and os.path.exists(output):\n            os.remove(output)',
             '        if False:\n            os.remove(output)'),
        ],
        "module": "test_rules_sweep.py",
        "selector": "IntervalJointGenotypingTest.test_create_db_mapfile_long_script_preference_fail_closed_and_stale_cleanup",
    },
]


class MutationSensitivityTest(unittest.TestCase):
    def test_focused_tests_fail_when_each_fix_is_reverted(self):
        ignore = shutil.ignore_patterns(
            ".git", "results", "logs", "__pycache__", "*.pyc", ".oxo-flow",
            ".pytest_cache")
        for case in MUTATIONS:
            with self.subTest(case["name"]):
                with tempfile.TemporaryDirectory() as tmp:
                    copy = Path(tmp) / "repo"
                    shutil.copytree(ROOT, copy, ignore=ignore, symlinks=True)
                    target = copy / case["path"]
                    text = target.read_text()
                    mutated = text
                    for old, new in case["replacements"]:
                        self.assertIn(old, mutated,
                                      f"mutation anchor missing in {case['path']}: {old!r}")
                        mutated = mutated.replace(old, new)
                    self.assertNotEqual(mutated, text)
                    target.write_text(mutated)
                    proc = subprocess.run(
                        [sys.executable, "-B", str(copy / "test" / case["module"]),
                         case["selector"]],
                        cwd=str(copy), capture_output=True, text=True, timeout=180,
                    )
                    output = proc.stdout + proc.stderr
                    if proc.returncode == 0 and "FAILED" not in output and "skipped" in output:
                        # The focused suite reported a skip and exited 0. With no
                        # engine binary the runtime/plan focused tests skip, so the
                        # mutation cannot be evaluated here — report a skip, not a
                        # false "was not caught" failure (CI runs this same check
                        # with the pinned engine, where no skip occurs). When the
                        # engine IS available a skip is unexpected: fail loudly.
                        if not ENGINE_AVAILABLE:
                            self.skipTest(
                                "cannot evaluate %s: focused suite %s skipped "
                                "(engine unavailable; set OXO)" % (case["name"], case["selector"]))
                    self.assertNotEqual(
                        proc.returncode, 0,
                        f"{case['name']} was not caught by {case['selector']}:\n{output}")
                    self.assertIn("FAILED", output, output[-1200:])
                    self.assertNotIn("SyntaxError", output)
                    self.assertNotIn("ImportError", output)


if __name__ == "__main__":
    unittest.main(verbosity=2)
