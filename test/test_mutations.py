#!/usr/bin/env python3
"""Revert-sensitivity (mutation) checks for the audit tests.

Each case copies the repository, reverts one fix, and runs the focused test
that must catch the regression.  The test must fail semantically (FAILED,
not SyntaxError/ImportError), proving the suite is sensitive to the fix.
"""
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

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
        "name": 'auto_silently_succeeds',
        "path": 'main.oxoflow',
        "replacements": [
            ('    auto)\n        echo "ERROR: config.long_contig_mode=\'auto\' is not supported: engine 0.36.1 evaluates when gates once at cluster plan time before a runtime marker can be written (engine issue #1625). Set long_contig_mode=false for references whose contigs are all <= 536870911 bp, or long_contig_mode=true for references with any contig > 536870911 bp." | tee -a "{log}" >&2\n        exit 1\n        ;;\n', '    auto)\n        echo "SHORT" > "{output[0]}"\n        ;;\n'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongModeRuntimeTest.test_runtime_explicit_modes_execute_one_twin_and_auto_fails',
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
            ('(config.long_contig_mode == true)', '(config.long_contig_mode != false)'),
        ],
        "module": 'test_plans.py',
        "selector": 'LongContigModePlanTest.test_auto_and_invalid_never_schedule_twins',
    },

    {
        "name": 'short_gate_allows_auto',
        "path": 'main.oxoflow',
        "replacements": [
            ('(config.long_contig_mode == false)', "(config.long_contig_mode == false || config.long_contig_mode == 'auto')"),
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
            ('(config.long_contig_mode == false)', '(config.long_contig_mode == false || (config.long_contig_mode == \'auto\' && !file_exists(\\"results/reference/.long_contig.flag\\")))'),
            ('(config.long_contig_mode == true)', '(config.long_contig_mode != false && (config.long_contig_mode != \'auto\' || !file_exists(\\"results/reference/.short_contig.flag\\")))'),
            ('    auto)\n        echo "ERROR: config.long_contig_mode=\'auto\' is not supported: engine 0.36.1 evaluates when gates once at cluster plan time before a runtime marker can be written (engine issue #1625). Set long_contig_mode=false for references whose contigs are all <= 536870911 bp, or long_contig_mode=true for references with any contig > 536870911 bp." | tee -a "{log}" >&2\n        exit 1\n        ;;\n', '    auto)\n        echo "SHORT" > "{output[0]}"\n        ;;\n'),
        ],
        "module": 'test_cluster_parity.py',
        "selector": 'ClusterParityTest.test_cluster_auto_fails_fast_no_twins',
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
                    self.assertNotEqual(
                        proc.returncode, 0,
                        f"{case['name']} was not caught by {case['selector']}:\n{output}")
                    self.assertIn("FAILED", output, output[-1200:])
                    self.assertNotIn("SyntaxError", output)
                    self.assertNotIn("ImportError", output)


if __name__ == "__main__":
    unittest.main(verbosity=2)
