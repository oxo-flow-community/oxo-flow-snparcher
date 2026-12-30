#!/usr/bin/env python3
"""Dry-run/plan gate tests against engine 0.36.1 (no workflow execution)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OXO = os.environ.get("OXO", "oxo-flow")

RULE_NAMES = sorted((r["name"] for r in tomllib.loads((ROOT / "main.oxoflow").read_text())["rules"]), key=len, reverse=True)


def rule_base(name):
    for rule in RULE_NAMES:
        if name == rule or name.startswith(rule + "_"):
            return rule
    return name


SAMPLE_BLOCK = '''[[sample_groups]]
name = "cohort"
samples = ["sample1", "sample2", "sample3"]
metadata = { input_type = "fastq" }'''


class PlanCase(unittest.TestCase):
    def setUp(self):
        self.oxo = OXO
        if not (os.path.isfile(self.oxo) or shutil.which(self.oxo)):
            self.skipTest("oxo-flow binary not available (set OXO)")
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        shutil.copy2(ROOT / "main.oxoflow", self.tmp / "main.oxoflow")
        for name in ("envs", "scripts", "test", "raw"):
            (self.tmp / name).symlink_to(ROOT / name)
        # Tiny plan-time fixtures for declared external-BAM/gVCF source inputs
        # (oxo-flow >= 0.38 fails dry-run closed on missing source paths).
        (self.tmp / "input.bam").write_bytes(b"BAM\x01")
        (self.tmp / "input.g.vcf.gz").write_bytes(b"gvcf")

    def tearDown(self):
        self.tmp_obj.cleanup()

    def write(self, rel, content):
        path = self.tmp / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def run_plan(self, overrides=(), workflow="main.oxoflow", samples="first:1",
                 rerun=False, targets=(), expect_ok=True):
        cmd = [self.oxo, "dry-run", "--json", "--workdir", str(self.tmp),
               "--samples", samples]
        for target in targets:
            cmd += ["-t", target]
        if rerun:
            cmd.append("--rerun")
        cmd.append(str(self.tmp / workflow))
        cmd += list(overrides)
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if proc.returncode != 0:
            if expect_ok:
                self.fail(f"dry-run failed: {proc.stderr[-2000:]}\n{proc.stdout[:1000]}")
            return None
        return json.loads(proc.stdout)

    def run_plan_text(self, overrides=(), workflow="main.oxoflow",
                      samples="first:2"):
        cmd = [self.oxo, "dry-run", "--workdir", str(self.tmp),
               "--samples", samples, str(self.tmp / workflow)]
        cmd += list(overrides)
        return subprocess.run(cmd, capture_output=True, text=True, timeout=120)

    @staticmethod
    def status_map(data):
        return {entry["name"]: entry["status"] for entry in data["plan"]}

    def matching(self, data, base):
        return [(e["name"], e["status"], e.get("reason")) for e in data["plan"]
                if rule_base(e["name"]) == base]

    def assert_run(self, data, base):
        hits = self.matching(data, base)
        self.assertTrue(hits, f"rule {base} missing from plan")
        self.assertTrue(any(st == "run" for _, st, _ in hits),
                        f"{base} not scheduled: {hits}")

    def assert_skip(self, data, base):
        hits = self.matching(data, base)
        self.assertTrue(hits, f"rule {base} missing from plan")
        self.assertTrue(all(st == "skip" for _, st, _ in hits),
                        f"{base} unexpectedly scheduled: {hits}")

    def assert_not_run(self, data, base):
        """A gated-off branch may be skipped or pruned from the plan entirely."""
        hits = self.matching(data, base)
        self.assertFalse(any(st == "run" for _, st, _ in hits),
                         f"{base} unexpectedly scheduled: {hits}")

    def make_flag(self):
        self.write("results/reference/.long_contig.flag", "LONG\n")

    def custom_workflow(self, name, replacement_old, replacement_new):
        text = (self.tmp / "main.oxoflow").read_text()
        self.assertIn(replacement_old, text)
        self.write(name, text.replace(replacement_old, replacement_new))
        return name


class PlanGatesTest(PlanCase):
    def test_default_plan_runs_core_and_skips_gated_branches(self):
        data = self.run_plan(samples="first:3")
        for rule in ("prepare_reference", "index_reference",
                     "resolve_long_contig_mode",
                     "fastp", "bwa_mem", "merge_library_bams",
                     "merge_library_level_bams", "index_bam_csi",
                     "gatk_haplotypecaller", "collect_fastp_stats", "bam_stats",
                     "parse_bam_stats", "combine_qc_metrics"):
            self.assert_run(data, rule)
        self.assert_skip(data, "validate_long_contig_mode")
        for rule in ("markdup_library", "merge_dedup_libraries",
                     "index_bam_csi_markdup", "gatk_haplotypecaller_markdup",
                     "joint_genomics_db_import", "joint_genotype_gvcfs",
                     "variant_filtration", "mosdepth", "clam_collect", "genmap_index",
                     "callable_sites_bed", "postprocess_basic_filter",
                     "qc_vcftools_individuals", "qc_subsample_snps",
                     "bcftools_regions", "deepvariant_call", "glnexus_joint",
                     "picard_intervals", "create_gvcf_intervals",
                     "stage_external_bam", "normalize_external_gvcf_for_gatk",
                     "download_sra"):
            self.assert_not_run(data, rule)

    def test_markdup_branch(self):
        data = self.run_plan(["mark_duplicates=true"], samples="first:1")
        for rule in ("markdup_library", "merge_dedup_libraries",
                     "index_bam_csi_markdup", "gatk_haplotypecaller_markdup",
                     "bam_stats_markdup", "mosdepth_markdup"):
            if rule == "mosdepth_markdup":
                self.assert_not_run(data, rule)
            else:
                self.assert_run(data, rule)
        for rule in ("merge_library_level_bams", "index_bam_csi",
                     "gatk_haplotypecaller", "bam_stats"):
            self.assert_not_run(data, rule)

    def test_joint_and_filter_branches(self):
        data = self.run_plan(["joint_genotyping_enabled=true"], samples="first:1")
        for rule in ("create_db_mapfile", "joint_genomics_db_import",
                     "joint_genotype_gvcfs"):
            self.assert_run(data, rule)
        self.assert_skip(data, "variant_filtration")
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "generate_filtered_vcf=true"],
            samples="first:1",
        )
        # default short mode schedules the short twin only
        self.assert_run(data, "variant_filtration")
        self.assert_not_run(data, "variant_filtration_long")
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "generate_filtered_vcf=true",
             "long_contig_mode=true"],
            samples="first:1",
        )
        self.assert_run(data, "variant_filtration_long")
        self.assert_not_run(data, "variant_filtration")
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "generate_filtered_vcf=true",
             "long_contig_mode=false"],
            samples="first:1",
        )
        self.assert_run(data, "variant_filtration")
        self.assert_not_run(data, "variant_filtration_long")

    def test_callable_postprocess_and_qc_branches(self):
        data = self.run_plan(["callable_sites_enabled=true"], samples="first:1")
        for rule in ("mosdepth", "clam_collect", "callable_coverage_thresholds",
                     "clam_loci", "coverage_bed", "genmap_index",
                     "genmap_mappability", "mappability_bed", "callable_sites_bed"):
            self.assert_run(data, rule)
        self.assert_not_run(data, "postprocess_basic_filter")

        data = self.run_plan(
            ["callable_sites_enabled=true", "modules_postprocess_enabled=true",
             "joint_genotyping_enabled=true"],
            samples="first:1",
        )
        for rule in ("postprocess_filter_individuals", "postprocess_basic_filter",
                     "postprocess_update_bed", "postprocess_strict_filter",
                     "postprocess_subset_indels", "postprocess_subset_snps",
                     "postprocess_drop_indel_snps"):
            self.assert_run(data, rule)
        # default short mode excludes the long twins
        for rule in ("postprocess_basic_filter_long", "postprocess_strict_filter_long",
                     "postprocess_subset_indels_long", "postprocess_subset_snps_long",
                     "postprocess_drop_indel_snps_long"):
            self.assert_not_run(data, rule)
        data = self.run_plan(
            ["callable_sites_enabled=true", "modules_postprocess_enabled=true",
             "joint_genotyping_enabled=true", "long_contig_mode=false"],
            samples="first:1",
        )
        self.assert_run(data, "postprocess_basic_filter")
        self.assert_not_run(data, "postprocess_basic_filter_long")

        data = self.run_plan(
            ["joint_genotyping_enabled=true", "modules_qc_enabled=true"],
            samples="first:1",
        )
        for rule in ("qc_contig_map", "qc_vcftools_individuals",
                     "qc_subsample_snps", "qc_prepare_plink_inputs",
                     "qc_copy_qc_report", "qc_plink", "qc_setup_admixture",
                     "qc_admixture", "generate_coords_file", "qc_dashboard"):
            self.assert_run(data, rule)

    def test_caller_and_interval_branches(self):
        data = self.run_plan(["variant_tool=bcftools"], samples="first:1")
        self.assert_run(data, "bcftools_regions")
        self.assert_not_run(data, "gatk_haplotypecaller")

        data = self.run_plan(["variant_tool=deepvariant"], samples="first:1")
        self.assert_run(data, "deepvariant_call")
        self.assert_not_run(data, "gatk_haplotypecaller")
        data = self.run_plan(
            ["variant_tool=deepvariant", "joint_genotyping_enabled=true"],
            samples="first:1",
        )
        self.assert_run(data, "glnexus_joint")
        self.assert_skip(data, "joint_genomics_db_import")
        glnexus = next(e for e in data["plan"] if rule_base(e["name"]) == "glnexus_joint")
        self.assertIn("results/gvcfs/sample1.g.vcf.gz", glnexus["command"])
        self.assertNotIn("sample1.g.vcf.gz.tbi", glnexus["command"])
        data = self.run_plan(
            ["variant_tool=deepvariant", "joint_genotyping_enabled=true",
             "long_contig_mode=true"],
            samples="first:1",
        )
        self.assert_run(data, "glnexus_joint_long")
        glnexus_long = next(e for e in data["plan"]
                            if rule_base(e["name"]) == "glnexus_joint_long")
        self.assertIn("results/gvcfs/sample1.g.vcf.gz", glnexus_long["command"])
        self.assertNotIn("sample1.g.vcf.gz.csi", glnexus_long["command"])

        data = self.run_plan(["intervals_enabled=true"], samples="first:1")
        for rule in ("picard_intervals", "filter_picard_intervals",
                     "create_gvcf_intervals"):
            self.assert_run(data, rule)
        self.assert_not_run(data, "gatk_haplotypecaller")
        data = self.run_plan(
            ["intervals_enabled=true", "joint_genotyping_enabled=true"],
            samples="first:1",
        )
        self.assert_run(data, "create_db_intervals")
        self.assert_run(data, "concat_interval_vcfs")
        self.assert_not_run(data, "joint_genomics_db_import")
        self.assert_not_run(data, "joint_genotype_gvcfs")


class LongContigModePlanTest(PlanCase):
    def _gate_sets(self):
        wf = tomllib.loads((ROOT / "main.oxoflow").read_text())
        rules = {r["name"]: r for r in wf["rules"]}
        long_gated = sorted(
            n for n in rules
            if n.endswith("_long") or n.startswith("archive_") or n.startswith("compress_")
        )
        short_gated = {
            n for n, r in rules.items()
            if any(o.endswith(".gz.tbi") for o in r.get("output", []))
        }
        short_gated |= {
            n[:-5] for n in long_gated if n.endswith("_long") and n[:-5] in rules
        }
        self.assertTrue(short_gated and long_gated)
        for name in short_gated:
            when = rules[name].get("when", "")
            self.assertIn("config.long_contig_mode == false", when,
                          f"{name}: missing static short-mode gate")
        for name in long_gated:
            when = rules[name].get("when", "")
            self.assertIn("config.long_contig_mode == true", when,
                          f"{name}: missing static long-mode gate")
        return sorted(short_gated), long_gated

    def _assert_gate_consistent(self, data, mode):
        short_gated, long_gated = self._gate_sets()
        if mode != "false":
            for name in short_gated:
                self.assert_not_run(data, name)
        if mode != "true":
            for name in long_gated:
                self.assert_not_run(data, name)

    def _custom_mode_workflow(self, name, literal):
        return self.custom_workflow(
            name, 'long_contig_mode = "false"', f"long_contig_mode = {literal}")

    def _assert_validation_planned(self, data, invalid):
        self.assert_run(data, "resolve_long_contig_mode")
        if invalid:
            self.assert_run(data, "validate_long_contig_mode")
        else:
            self.assert_skip(data, "validate_long_contig_mode")

    def test_default_is_false_and_schedules_short_only(self):
        wf = tomllib.loads((ROOT / "main.oxoflow").read_text())
        self.assertIn(wf["config"]["long_contig_mode"], (False, "false"))
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "generate_filtered_vcf=true",
             "callable_sites_enabled=true", "modules_postprocess_enabled=true"],
            samples="first:1",
        )
        self._assert_validation_planned(data, invalid=False)
        self.assert_run(data, "gatk_haplotypecaller")
        self.assert_not_run(data, "gatk_haplotypecaller_long")
        self.assert_not_run(data, "archive_gatk_gvcf")
        self.assert_run(data, "variant_filtration")
        self.assert_not_run(data, "variant_filtration_long")
        self.assert_run(data, "postprocess_basic_filter")
        self.assert_not_run(data, "postprocess_basic_filter_long")
        self._assert_gate_consistent(data, "false")
        # Legacy marker files are ignored by dry-run plans and left untouched.
        self.write("results/reference/.long_contig.flag", "LONG\n")
        self.write("results/reference/.short_contig.flag", "SHORT\n")
        data = self.run_plan(["joint_genotyping_enabled=true"], samples="first:1")
        self.assert_run(data, "gatk_haplotypecaller")
        self.assert_not_run(data, "gatk_haplotypecaller_long")
        self.assertEqual(
            (self.tmp / "results/reference/.long_contig.flag").read_text(), "LONG\n")
        self.assertEqual(
            (self.tmp / "results/reference/.short_contig.flag").read_text(), "SHORT\n")

    def test_explicit_false_bool_and_string_schedules_short_only(self):
        for i, literal in enumerate(("false", '"false"')):
            with self.subTest(literal=literal):
                wf = self._custom_mode_workflow(f"mode_false_{i}.oxoflow", literal)
                data = self.run_plan(
                    ["joint_genotyping_enabled=true",
                     "generate_filtered_vcf=true"],
                    workflow=wf, samples="first:1",
                )
                self._assert_validation_planned(data, invalid=False)
                self.assert_run(data, "gatk_haplotypecaller")
                self.assert_not_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "archive_gatk_gvcf")
                self._assert_gate_consistent(data, "false")

    def test_explicit_true_bool_and_string_schedules_long_only(self):
        for i, literal in enumerate(("true", '"true"')):
            with self.subTest(literal=literal):
                wf = self._custom_mode_workflow(f"mode_true_{i}.oxoflow", literal)
                data = self.run_plan(
                    ["joint_genotyping_enabled=true",
                     "generate_filtered_vcf=true",
                     "callable_sites_enabled=true",
                     "modules_postprocess_enabled=true"],
                    workflow=wf, samples="first:1",
                )
                self._assert_validation_planned(data, invalid=False)
                self.assert_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "gatk_haplotypecaller")
                self.assert_run(data, "archive_gatk_gvcf")
                self.assert_run(data, "variant_filtration_long")
                self.assert_not_run(data, "variant_filtration")
                self.assert_run(data, "postprocess_basic_filter_long")
                self.assert_not_run(data, "postprocess_basic_filter")
                self._assert_gate_consistent(data, "true")

    def test_bool_true_with_stale_short_marker_still_schedules_long(self):
        wf = self._custom_mode_workflow("bool_true_stale.oxoflow", "true")
        self.write("results/reference/.short_contig.flag", "SHORT\n")
        self.write("results/reference/.long_contig.flag", "LONG\n")
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "generate_filtered_vcf=true"],
            workflow=wf, samples="first:1",
        )
        self._assert_validation_planned(data, invalid=False)
        self.assert_run(data, "gatk_haplotypecaller_long")
        self.assert_not_run(data, "gatk_haplotypecaller")
        self.assert_run(data, "archive_gatk_gvcf")
        self.assert_run(data, "variant_filtration_long")
        self.assert_not_run(data, "variant_filtration")

    def test_auto_and_invalid_never_schedule_twins(self):
        for i, literal in enumerate(('"auto"', '"foo"', '"TRUE"', '"True"', '"0"')):
            with self.subTest(literal=literal):
                wf = self._custom_mode_workflow(f"mode_bad_{i}.oxoflow", literal)
                data = self.run_plan(
                    ["joint_genotyping_enabled=true", "generate_filtered_vcf=true",
                     "callable_sites_enabled=true",
                     "modules_postprocess_enabled=true"],
                    workflow=wf, samples="first:1",
                )
                self._assert_validation_planned(data, invalid=True)
                self.assert_not_run(data, "gatk_haplotypecaller")
                self.assert_not_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "archive_gatk_gvcf")
                self.assert_not_run(data, "variant_filtration")
                self.assert_not_run(data, "variant_filtration_long")
                self._assert_gate_consistent(data, str(literal))

    def test_toml_typed_invalid_modes_plan_guard_and_resolve_not_silent(self):
        literals = ["1", "0", "2", "-1", "1.0", "[]", '["true"]', "{x=1}"]
        for i, literal in enumerate(literals):
            with self.subTest(literal=literal):
                wf = self._custom_mode_workflow(f"typed_bad_{i}.oxoflow", literal)
                data = self.run_plan(
                    ["joint_genotyping_enabled=true", "generate_filtered_vcf=true",
                     "callable_sites_enabled=true",
                     "modules_postprocess_enabled=true"],
                    workflow=wf, samples="first:1",
                )
                self._assert_validation_planned(data, invalid=True)
                self.assert_not_run(data, "gatk_haplotypecaller")
                self.assert_not_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "archive_gatk_gvcf")
                self.assert_not_run(data, "variant_filtration")
                self.assert_not_run(data, "variant_filtration_long")
                self._assert_gate_consistent(data, f"typed-{literal}")


class ExternalBamLongGuardPlanTest(PlanCase):
    def _bam_workflow(self, name, literal):
        text = (ROOT / "main.oxoflow").read_text()
        bam = '''[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }'''
        text = text.replace(SAMPLE_BLOCK, bam, 1)
        text = text.replace('long_contig_mode = "false"',
                            f"long_contig_mode = {literal}", 1)
        self.write(name, text)
        return name

    def test_default_and_false_schedule_short_external_only(self):
        for label, literal in (("default", "false"), ("bool_false", "false"),
                               ("str_false", '"false"')):
            with self.subTest(label=label):
                wf = self._bam_workflow(f"bam_{label}.oxoflow", literal)
                data = self.run_plan(workflow=wf, samples="first:1")
                self.assert_run(data, "resolve_long_contig_mode")
                self.assert_skip(data, "validate_long_contig_mode")
                self.assert_run(data, "gatk_haplotypecaller_external")
                self.assert_not_run(data, "gatk_haplotypecaller_external_long")
                self.assert_not_run(data, "archive_gatk_gvcf_external")

    def test_true_schedules_long_and_archive_not_short(self):
        for label, literal in (("bool_true", "true"), ("str_true", '"true"')):
            with self.subTest(label=label):
                wf = self._bam_workflow(f"bam_{label}.oxoflow", literal)
                self.write("results/reference/.short_contig.flag", "SHORT\n")
                data = self.run_plan(workflow=wf, samples="first:1")
                self.assert_run(data, "resolve_long_contig_mode")
                self.assert_skip(data, "validate_long_contig_mode")
                self.assert_run(data, "gatk_haplotypecaller_external_long")
                self.assert_run(data, "archive_gatk_gvcf_external")
                self.assert_not_run(data, "gatk_haplotypecaller_external")

    def test_auto_schedules_none_of_the_three(self):
        wf = self._bam_workflow("bam_auto.oxoflow", '"auto"')
        data = self.run_plan(workflow=wf, samples="first:1")
        self.assert_run(data, "resolve_long_contig_mode")
        self.assert_run(data, "validate_long_contig_mode")
        self.assert_not_run(data, "gatk_haplotypecaller_external")
        self.assert_not_run(data, "gatk_haplotypecaller_external_long")
        self.assert_not_run(data, "archive_gatk_gvcf_external")


class LongModeRuntimeTest(PlanCase):
    def _rule(self, name):
        import tomllib
        rules = {r["name"]: r for r in
                 tomllib.loads((ROOT / "main.oxoflow").read_text())["rules"]}
        return rules[name]

    def _write_runtime_workflow(self, filename, mode_literal, rules, fai_text,
                                sample_metadata, extra_config=()):
        import json
        parts = [
            "[workflow]",
            'name = "runtime_probe"',
            "[config]",
            f"long_contig_mode = {mode_literal}",
            'variant_tool = "gatk"',
            "mark_duplicates = false",
            "intervals_enabled = false",
            'reference_name = "ref"',
        ]
        parts.extend(extra_config)
        parts += [
            "[[sample_groups]]",
            'name = "cohort"',
            'samples = ["s1"]',
            "metadata = { " + sample_metadata + " }",
        ]
        guard = self._rule("validate_long_contig_mode")
        parts += [
            "[[rules]]",
            'name = "validate_long_contig_mode"',
            "input = []",
            "output = []",
            f"when = {json.dumps(guard['when'])}",
            'log = "logs/validate_long_contig_mode.txt"',
            f"shell = {json.dumps(guard['shell'])}",
            "",
        ]
        resolve = self._rule("resolve_long_contig_mode")
        parts += [
            "[[rules]]",
            'name = "resolve_long_contig_mode"',
            "input = []",
            "output = [\"results/reference/ref.contig_mode.txt\"]",
            f"when = {json.dumps(resolve['when'])}",
            "depends_on = " + json.dumps(resolve.get("depends_on") or []),
            'log = "logs/resolve_long_contig_mode.txt"',
            f"shell = {json.dumps(resolve['shell'])}",
            "",
        ]
        for name, out_file, shell in rules:
            rule = self._rule(name)
            deps = rule.get("depends_on") or []
            parts += [
                "[[rules]]",
                f'name = "{name}"',
                "input = []",
                f'output = ["{out_file}"]',
                f"when = {json.dumps(rule['when'])}",
            ]
            if deps:
                parts.append("depends_on = " + json.dumps(deps))
            parts += [f"shell = {json.dumps(shell)}", ""]
        self.write(filename, "\n".join(parts) + "\n")
        self.write("results/reference/ref.fa.gz.fai", fai_text)
        return filename

    def _run(self, wf, *extra):
        return subprocess.run(
            [self.oxo, "run", "--no-color", "--workdir", str(self.tmp),
             str(self.tmp / wf), *extra],
            capture_output=True, text=True, timeout=120,
        )

    def test_runtime_explicit_modes_execute_one_twin_and_auto_fails(self):
        rules = [
            ("gatk_haplotypecaller", "out_short.txt", "echo short > out_short.txt"),
            ("gatk_haplotypecaller_long", "out_long.txt", "echo long > out_long.txt"),
        ]
        cases = [
            ("false", False), ('"false"', False), ("true", True),
            ('"true"', True),
        ]
        for i, (mode, want_long) in enumerate(cases):
            with self.subTest(mode=mode):
                for f in self.tmp.glob("out_*.txt"):
                    f.unlink()
                for rel in ("results/reference/ref.contig_mode.txt",
                            "results/reference/.long_contig.flag",
                            "results/reference/.short_contig.flag",
                            "logs/validate_long_contig_mode.txt"):
                    p = self.tmp / rel
                    if p.exists():
                        p.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                wf = self._write_runtime_workflow(
                    f"rt{i}.oxoflow", mode, rules,
                    "chr1\t1000\t6\t60\t61\n",
                    'input_type = "fastq", mark_duplicates = "false"')
                proc = self._run(wf)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertEqual((self.tmp / "out_long.txt").exists(), want_long,
                                 proc.stdout[-1200:])
                self.assertEqual((self.tmp / "out_short.txt").exists(), not want_long,
                                 proc.stdout[-1200:])
                self.assertEqual(
                    (self.tmp / "results/reference/ref.contig_mode.txt").read_text().strip(),
                    "LONG" if want_long else "SHORT")
        for i, mode in enumerate(('"auto"', '"foo"')):
            with self.subTest(mode=mode):
                for f in self.tmp.glob("out_*.txt"):
                    f.unlink()
                for rel in ("results/reference/ref.contig_mode.txt",
                            "results/reference/.long_contig.flag",
                            "results/reference/.short_contig.flag",
                            "logs/validate_long_contig_mode.txt"):
                    p = self.tmp / rel
                    if p.exists():
                        p.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                wf = self._write_runtime_workflow(
                    f"bad{i}.oxoflow", mode, rules,
                    "chr1\t536870912\t6\t60\t61\n",
                    'input_type = "fastq", mark_duplicates = "false"')
                proc = self._run(wf)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.tmp / "out_short.txt").exists())
                self.assertFalse((self.tmp / "out_long.txt").exists())
                self.assertFalse(
                    (self.tmp / "results/reference/ref.contig_mode.txt").exists())
                guard_log = self.tmp / "logs/validate_long_contig_mode.txt"
                text = proc.stdout + proc.stderr + (
                    guard_log.read_text() if guard_log.exists() else "")
                self.assertIn("long_contig_mode", text)
                self.assertIn("1627", text)
                if mode == '"auto"':
                    self.assertIn("auto", text)

    def test_runtime_toml_typed_invalid_values_fail_fast(self):
        rules = [
            ("gatk_haplotypecaller", "out_short.txt", "echo short > out_short.txt"),
            ("gatk_haplotypecaller_long", "out_long.txt", "echo long > out_long.txt"),
        ]
        for i, literal in enumerate(["1", "0", "2", "-1", "1.0", "[]",
                                     '["true"]', "{x=1}"]):
            with self.subTest(literal=literal):
                for f in self.tmp.glob("out_*.txt"):
                    f.unlink()
                for path in ("results/reference/ref.contig_mode.txt",
                             "results/reference/.long_contig.flag",
                             "results/reference/.short_contig.flag",
                             "logs/validate_long_contig_mode.txt"):
                    p = self.tmp / path
                    if p.exists():
                        p.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                wf = self._write_runtime_workflow(
                    f"typed{i}.oxoflow", literal, rules,
                    "chr1\t1000\t6\t61\t61\n",
                    'input_type = "fastq", mark_duplicates = "false"')
                proc = self._run(wf)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.tmp / "out_short.txt").exists())
                self.assertFalse((self.tmp / "out_long.txt").exists())
                self.assertFalse(
                    (self.tmp / "results/reference/ref.contig_mode.txt").exists())
                guard_log = self.tmp / "logs/validate_long_contig_mode.txt"
                text = proc.stdout + proc.stderr + (
                    guard_log.read_text() if guard_log.exists() else "")
                self.assertIn("long_contig_mode", text)
                self.assertIn("1627", text)
                self.assertIn("TOML boolean", text)
                self.assertIn("lists, tables", text)

    def test_runtime_no_wildcard_shared_output_and_stale_marker(self):
        rules = [
            ("postprocess_subset_snps", "shared_out.txt",
             "echo SHORT >> calls.txt\necho SHORT > shared_out.txt"),
            ("postprocess_subset_snps_long", "shared_out.txt",
             "echo LONG >> calls.txt\necho LONG > shared_out.txt"),
        ]
        extra_config = ("modules_postprocess_enabled = true",
                        "callable_sites_enabled = true")
        for i, (mode, want) in enumerate([
            ("false", "SHORT"), ("true", "LONG"), ('"true"', "LONG"),
        ]):
            with self.subTest(mode=mode):
                for name in ("shared_out.txt", "calls.txt"):
                    f = self.tmp / name
                    if f.exists():
                        f.unlink()
                for rel in ("results/reference/ref.contig_mode.txt",
                            "results/reference/.long_contig.flag",
                            "results/reference/.short_contig.flag",
                            "logs/validate_long_contig_mode.txt"):
                    p = self.tmp / rel
                    if p.exists():
                        p.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                self.write("results/reference/.short_contig.flag", "stale")
                wf = self._write_runtime_workflow(
                    f"shared{i}.oxoflow", mode, rules,
                    "chr1\t1000\t6\t60\t61\n",
                    'input_type = "fastq", mark_duplicates = "false"',
                    extra_config=extra_config)
                proc = self._run(wf)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertEqual((self.tmp / "calls.txt").read_text().strip(), want,
                                 proc.stdout[-1200:])
                self.assertEqual((self.tmp / "shared_out.txt").read_text().strip(), want)
                self.assertFalse(
                    (self.tmp / "results/reference/.short_contig.flag").exists())

    def test_runtime_external_bam_exclusivity(self):
        rules = [
            ("gatk_haplotypecaller_external", "out_ext_short.txt",
             "echo s > out_ext_short.txt"),
            ("gatk_haplotypecaller_external_long", "out_ext_long.txt",
             "echo l > out_ext_long.txt"),
            ("archive_gatk_gvcf_external", "out_ext_archive.txt",
             "echo a > out_ext_archive.txt"),
        ]
        for i, (mode, want_short, want_long) in enumerate([
            ("true", False, True), ('"true"', False, True),
            ("false", True, False), ('"auto"', False, False),
        ]):
            with self.subTest(mode=mode):
                for f in self.tmp.glob("out_ext_*.txt"):
                    f.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                wf = self._write_runtime_workflow(
                    f"ext{i}.oxoflow", mode, rules,
                    "chr1\t1000\t6\t60\t61\n",
                    'input_type = "bam", bam_path = "input.bam", '
                    'mark_duplicates = "false"')
                proc = self._run(wf)
                if mode == '"auto"':
                    self.assertNotEqual(proc.returncode, 0)
                else:
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertEqual((self.tmp / "out_ext_short.txt").exists(), want_short)
                self.assertEqual((self.tmp / "out_ext_long.txt").exists(), want_long)
                self.assertEqual((self.tmp / "out_ext_archive.txt").exists(), want_long)


class ReferenceSourceStalenessPlanTest(PlanCase):
    def test_existing_output_is_up_to_date_until_rerun(self):
        self.write("results/reference/my_organism.fa.gz", "old")
        self.write("alt_reference.fa", ">chr1\nACGT\n")
        data = self.run_plan(samples="first:1")
        hits = self.matching(data, "prepare_reference")
        self.assertEqual(hits[0][1], "skip")
        self.assertEqual(hits[0][2], "outputs up-to-date")
        # Switching reference_source with the same reference_name keeps the
        # existing output fresh (documented engine freshness semantics); the
        # supported remedy is --rerun / a fresh run directory.
        data = self.run_plan(["reference_source=alt_reference.fa"], samples="first:1")
        hits = self.matching(data, "prepare_reference")
        self.assertEqual(hits[0][1], "skip")
        data = self.run_plan(["reference_source=alt_reference.fa"], samples="first:1",
                             rerun=True)
        self.assert_run(data, "prepare_reference")


class MultiLibraryPlanTest(PlanCase):
    def test_multi_library_plan_builds_distinct_rg_lb_labels(self):
        data = self.run_plan(["library_ids=u1,u2"], samples="first:1")
        bwa = [e for e in data["plan"] if e["name"].startswith("bwa_mem_")]
        self.assertEqual(len(bwa), 2)
        commands = [e["command"] for e in bwa]
        self.assertTrue(any("LB:u1" in cmd and "ID:sample1.u1" in cmd for cmd in commands))
        self.assertTrue(any("LB:u2" in cmd and "ID:sample1.u2" in cmd for cmd in commands))
        self.assertTrue(all("LB:sample1" not in cmd for cmd in commands))
        names = {e["name"] for e in data["plan"]}
        self.assertTrue(any("_library_u2_" in name for name in names))

    def test_per_library_fastp_sources_and_single_instance_aggregates(self):
        data = self.run_plan(["library_ids=u1,u2"], samples="first:1")
        fastp = [e for e in data["plan"] if rule_base(e["name"]) == "fastp"]
        self.assertEqual(len(fastp), 2)
        cmd_by_lib = {("u1" if "_u1_" in e["name"] else "u2"): e["command"]
                      for e in fastp}
        self.assertEqual(set(cmd_by_lib), {"u1", "u2"})
        self.assertIn('raw/sample1_u1_1.fastq.gz', cmd_by_lib["u1"])
        self.assertIn('raw/sample1_u2_1.fastq.gz', cmd_by_lib["u2"])
        self.assertIn("library_ids has one entry", cmd_by_lib["u1"])
        for base in ("merge_library_level_bams", "collect_fastp_stats"):
            hits = [e for e in data["plan"] if rule_base(e["name"]) == base]
            self.assertEqual(len(hits), 1, f"{base} should have one per-sample instance: {hits}")
        self.assertEqual([e for e in data["plan"]
                          if rule_base(e["name"]) == "merge_dedup_libraries"], [])
        merge = next(e for e in data["plan"]
                     if rule_base(e["name"]) == "merge_library_level_bams")
        for lib in ("u1", "u2"):
            self.assertIn(f"results/bams/library/sample1/sample1/{lib}.bam",
                          merge["command"])
        collect = next(e for e in data["plan"]
                       if rule_base(e["name"]) == "collect_fastp_stats")
        self.assertIn("results/fastp/sample1/sample1/u1.json", collect["inputs"])
        self.assertIn("results/fastp/sample1/sample1/u2.json", collect["inputs"])

        markdup = self.run_plan(["library_ids=u1,u2", "mark_duplicates=true"],
                                samples="first:1")
        dedup = [e for e in markdup["plan"]
                 if rule_base(e["name"]) == "merge_dedup_libraries"]
        self.assertEqual(len(dedup), 1, dedup)
        for lib in ("u1", "u2"):
            self.assertIn(f"results/bams/library_markdup/sample1/sample1/{lib}.bam",
                          dedup[0]["command"])

        proc = self.run_plan_text(["library_ids=u1,u2"], samples="first:1")
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        for line in (proc.stdout + proc.stderr).splitlines():
            if "SCI-AGG-RACE" in line:
                for base in ("merge_library_level_bams", "merge_dedup_libraries",
                             "collect_fastp_stats", "combine_qc_metrics"):
                    self.assertNotIn(base, line)

    def test_multi_library_srr_uses_one_accession_per_library(self):
        srr = '''[[sample_groups]]
name = "srr"
samples = ["s1"]
metadata = { input_type = "srr", accession = "SRR111,SRR222" }'''
        wf = self.custom_workflow("srr-multi.oxoflow", SAMPLE_BLOCK, srr)
        data = self.run_plan(["library_ids=u1,u2"], workflow=wf, samples="first:1")
        downloads = [e for e in data["plan"] if rule_base(e["name"]) == "download_sra"]
        self.assertEqual(len(downloads), 2)
        commands = [e["command"] for e in downloads]
        self.assertTrue(any('select_library_accession.sh "u1,u2" "SRR111,SRR222" "u1"' in c
                            for c in commands))
        self.assertTrue(any('select_library_accession.sh "u1,u2" "SRR111,SRR222" "u2"' in c
                            for c in commands))
        outs = [o for e in downloads for o in e["outputs"]]
        self.assertIn("results/fastqs/s1/s1/u1/u1_1.fastq.gz", outs)
        self.assertIn("results/fastqs/s1/s1/u2/u2_1.fastq.gz", outs)
        self.assertFalse(any("SRR111,SRR222" in o for o in outs))
        fastp_srr = [e for e in data["plan"] if rule_base(e["name"]) == "fastp_srr"]
        self.assertEqual(len(fastp_srr), 2)
        for lib in ("u1", "u2"):
            matching = [e for e in fastp_srr if f"_library_{lib}_" in e["name"]]
            self.assertEqual(len(matching), 1, fastp_srr)
            cmd = matching[0]["command"]
            self.assertIn(f"results/fastqs/s1/s1/{lib}/{lib}_1.fastq.gz", cmd)
            self.assertIn(f"results/filtered_fastqs/s1/s1/{lib}_1.fastq.gz", cmd)

    def test_multi_library_srr_constraint_mutation_and_unsafe_rejected(self):
        text = (self.tmp / "main.oxoflow").read_text()
        self.assertIn("[wildcard_constraints]", text)
        self.assertIn('accession = "^[A-Za-z0-9._/-]+(,[A-Za-z0-9._/-]+)*$"', text)
        srr = '''[[sample_groups]]
name = "srr"
samples = ["s1"]
metadata = { input_type = "srr", accession = "SRR111,SRR222" }'''
        # mutation: removing the constraint lets 0.38 reject the comma list
        mutated = text.replace('accession = "^[A-Za-z0-9._/-]+(,[A-Za-z0-9._/-]+)*$"\n', "")
        self.assertNotEqual(mutated, text)
        wf_mut = self.write("srr-multi-noconstraint.oxoflow",
                            mutated.replace(SAMPLE_BLOCK, srr))
        proc = self.run_plan_text(["library_ids=u1,u2"],
                                  workflow=wf_mut.name, samples="first:1")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("WILDCARD_INJECTION", proc.stdout + proc.stderr)
        self.assertIn("SRR111,SRR222", proc.stdout + proc.stderr)
        # unsafe characters never reach a rendered shell command: the declared
        # constraint filters the metadata value out of the plan entirely.
        bad = srr.replace("SRR111,SRR222", "SRR111;touch")
        wf_bad = self.custom_workflow("srr-bad.oxoflow", SAMPLE_BLOCK, bad)
        proc = self.run_plan_text(["library_ids=u1"], workflow=wf_bad,
                                  samples="first:1")
        self.assertNotIn("SRR111;touch", proc.stdout)
        if proc.returncode == 0:
            data_bad = self.run_plan(["library_ids=u1"], workflow=wf_bad,
                                     samples="first:1")
            self.assert_not_run(data_bad, "download_sra")
            self.assertFalse(any("SRR111;touch" in (e.get("command") or "")
                                 for e in data_bad["plan"]))


class BcftoolsSelectionPlanTest(PlanCase):
    def test_clean_tree_0_38_schedules_bcftools_final_bam_selected_branch(self):
        """The selected bcftools final-BAM branch must plan on a clean tree."""
        for md in ("false", "true"):
            with self.subTest(mark_duplicates=md):
                data = self.run_plan(["variant_tool=bcftools", f"mark_duplicates={md}"])
                self.assertTrue(data.get("runnable"), data.get("missing_inputs"))
                self.assertEqual(data.get("missing_inputs"), [])
                opt = [x["rule"] for x in data.get("optional_skipped", [])]
                self.assertNotIn("bcftools_final_bam_cohort_sample1", opt)
                hits = [e for e in data["plan"]
                        if rule_base(e["name"]) == "bcftools_final_bam"]
                self.assertEqual(len(hits), 1, hits)
                self.assertEqual(hits[0]["status"], "run", hits[0].get("reason"))
                src = "results/bams/markdup/sample1.bam" if md == "true" else "results/bams/merged/sample1.bam"
                self.assertIn(f'SRC="{src}"', hits[0]["command"])
        bam = '''[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }'''
        wf = self.custom_workflow("srr-ext-bcf.oxoflow", SAMPLE_BLOCK, bam)
        data = self.run_plan(["variant_tool=bcftools"], workflow=wf)
        hits = [e for e in data["plan"]
                if rule_base(e["name"]) == "bcftools_final_bam"]
        self.assertEqual(len(hits), 1, hits)
        self.assertEqual(hits[0]["status"], "run", hits[0].get("reason"))
        self.assertIn('SRC="results/bams/input/b1.bam"', hits[0]["command"])

    def test_bcftools_final_bam_uses_per_sample_metadata_route(self):
        wf = self.custom_workflow(
            "bcftools-meta.oxoflow",
            '[workflow]\nname = "snparcher"',
            '[workflow]\nname = "snparcher"\nmetadata_file = "samples.tsv"',
        )
        self.write("samples.tsv", "sample\tmark_duplicates\nsample1\ttrue\nsample2\tfalse\n")
        data = self.run_plan(["variant_tool=bcftools"], workflow=wf, samples="first:2")
        selects = [e for e in data["plan"]
                   if rule_base(e["name"]) == "bcftools_final_bam"]
        self.assertEqual(len(selects), 2, selects)
        by_sample = {"sample1" if "sample1" in e["name"] else "sample2": e
                     for e in selects}
        self.assertIn('META_MD="true"', by_sample["sample1"]["command"])
        self.assertIn('SRC="results/bams/markdup/sample1.bam"',
                      by_sample["sample1"]["command"])
        self.assertIn('META_MD="false"', by_sample["sample2"]["command"])
        self.assertIn('SRC="results/bams/merged/sample2.bam"',
                      by_sample["sample2"]["command"])


class CallableCohortPlanTest(PlanCase):
    def test_clam_collect_is_one_cohort_instance_over_all_samples(self):
        data = self.run_plan(["callable_sites_enabled=true"], samples="first:3")
        clam = [e for e in data["plan"] if rule_base(e["name"]) == "clam_collect"]
        self.assertEqual([e["name"] for e in clam], ["clam_collect"])
        cmd = clam[0]["command"]
        for sample in ("sample1", "sample2", "sample3"):
            self.assertIn(f"results/callable_sites/depths/{sample}.per-base.d4", cmd)
        self.assertIn("LC_ALL=C sort", cmd)
        self.assertNotIn("depths/{sample}", cmd)
        proc = self.run_plan_text(["callable_sites_enabled=true"], samples="first:3")
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        for line in (proc.stdout + proc.stderr).splitlines():
            if "SCI-AGG-RACE" in line:
                self.assertNotIn("clam_collect", line)


class GlnexusCohortPlanTest(PlanCase):
    def test_glnexus_is_one_instance_with_no_agg_race_warning(self):
        for overrides, rule in (
            (["variant_tool=deepvariant", "joint_genotyping_enabled=true"],
             "glnexus_joint"),
            (["variant_tool=deepvariant", "joint_genotyping_enabled=true",
              "long_contig_mode=true"], "glnexus_joint_long"),
        ):
            with self.subTest(rule=rule):
                data = self.run_plan(overrides, samples="first:2")
                hits = [e for e in data["plan"] if rule_base(e["name"]) == rule]
                self.assertEqual(len(hits), 1, hits)
                cmd = hits[0]["command"]
                for sample in ("sample1", "sample2"):
                    self.assertIn(f"results/gvcfs/{sample}.g.vcf.gz", cmd)
                self.assertNotIn("results/gvcfs/{sample}", cmd)
                proc = self.run_plan_text(overrides, samples="first:2")
                self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
                warnings = [line for line in (proc.stdout + proc.stderr).splitlines()
                            if "SCI-AGG-RACE" in line and rule in line]
                self.assertEqual(warnings, [], "\n".join(warnings))


class InputTypePlanTest(PlanCase):
    def test_srr_bam_and_gvcf_branches(self):
        srr = '''[[sample_groups]]
name = "srr"
samples = ["s1"]
metadata = { input_type = "srr", accession = "SRR1" }'''
        wf = self.custom_workflow("srr.oxoflow", SAMPLE_BLOCK, srr)
        data = self.run_plan(workflow=wf, samples="first:1")
        for rule in ("download_sra", "fastp_srr", "bwa_mem",
                     "gatk_haplotypecaller"):
            self.assert_run(data, rule)
        self.assert_not_run(data, "fastp")

        bam = '''[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }'''
        wf = self.custom_workflow("bam.oxoflow", SAMPLE_BLOCK, bam)
        data = self.run_plan(workflow=wf, samples="first:1")
        for rule in ("stage_external_bam", "index_bam_csi_external",
                     "gatk_haplotypecaller_external", "bam_stats_external",
                     "parse_bam_stats"):
            self.assert_run(data, rule)
        # default short mode excludes the long external/archive twins
        self.assert_not_run(data, "gatk_haplotypecaller_external_long")
        self.assert_not_run(data, "archive_gatk_gvcf_external")
        for rule in ("fastp", "bwa_mem", "download_sra"):
            self.assert_not_run(data, rule)

        mixed = SAMPLE_BLOCK + '''

[[sample_groups]]
name = "gv"
samples = ["g1"]
metadata = { input_type = "gvcf", gvcf_path = "input.g.vcf.gz" }'''
        wf = self.custom_workflow("gvcf.oxoflow", SAMPLE_BLOCK, mixed)
        data = self.run_plan(
            ["joint_genotyping_enabled=true"], workflow=wf, samples="first:4"
        )
        self.assert_run(data, "normalize_external_gvcf_for_gatk")
        self.assert_run(data, "create_db_mapfile")
        self.assert_run(data, "joint_genomics_db_import")
        self.assert_run(data, "joint_genotype_gvcfs")
        gv_norm = [e for e in data["plan"]
                   if e["name"].startswith("normalize_external_gvcf_for_gatk_gv_g1")]
        self.assertEqual(len(gv_norm), 1)
        # default short mode excludes the long normalize twin
        self.assert_not_run(data, "normalize_external_gvcf_for_gatk_long")
        # g1 has no BAM/fastp stage, so its parse_bam_stats instance is skipped
        gv_parse = [e for e in data["plan"]
                    if e["name"] == "parse_bam_stats_gv_g1"]
        if gv_parse:
            self.assertEqual(gv_parse[0]["status"], "skip")


class CohortQcAndCallablePlanTest(PlanCase):
    def _bam_workflow(self):
        bam = '''[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }'''
        return self.custom_workflow("bam-dev5.oxoflow", SAMPLE_BLOCK, bam)

    def _gvcf_workflow(self):
        gv = '''[[sample_groups]]
name = "gv"
samples = ["g1"]
metadata = { input_type = "gvcf", gvcf_path = "input.g.vcf.gz" }'''
        return self.custom_workflow("gvcf-dev5.oxoflow", SAMPLE_BLOCK, gv)

    def test_bam_only_cohort_combines_bam_qc_and_callable_depths(self):
        wf = self._bam_workflow()
        data = self.run_plan(workflow=wf, samples="first:1")
        combine = next(e for e in data["plan"]
                       if rule_base(e["name"]) == "combine_qc_metrics")
        self.assertEqual(combine["status"], "run")
        self.assertEqual(combine["inputs"], ["results/qc_metrics/bam/b1.json"])
        data = self.run_plan(["callable_sites_enabled=true"], workflow=wf,
                             samples="first:1")
        for rule in ("mosdepth_external", "clam_collect"):
            self.assert_run(data, rule)
        clam = next(e for e in data["plan"]
                    if rule_base(e["name"]) == "clam_collect")
        self.assertIn("results/callable_sites/depths/b1.per-base.d4",
                      clam["command"])

    def test_gvcf_only_cohort_fails_at_plan_expand(self):
        wf = self._gvcf_workflow()
        proc = self.run_plan_text(workflow=wf, samples="first:1")
        self.assertNotEqual(proc.returncode, 0)
        text = proc.stdout + proc.stderr
        self.assertIn("zero concrete inputs", text)
        self.assertIn("combine_qc_metrics", text)



class GatedIntervalCombinationPlanTest(PlanCase):
    """Positive gate combinations and short/long or input-route exclusivity.

    The `output_pattern` interval caller/genotype rules are not instantiated
    by the engine's dry-run plan (their wildcard inputs have no concrete
    instantiation at plan time), so their exact `when` strings are also
    exercised in a synthetic workflow that declares every twin explicitly.
    """

    HC_TWINS = (
        "gatk_haplotypecaller_interval",
        "gatk_haplotypecaller_interval_long",
        "gatk_haplotypecaller_interval_markdup",
        "gatk_haplotypecaller_interval_markdup_long",
        "gatk_haplotypecaller_interval_external",
        "gatk_haplotypecaller_interval_external_long",
    )
    JOINT_INTERVAL_FAMILIES = (
        ("gatk_genomics_db_import_interval",
         "gatk_genomics_db_import_interval_long"),
        ("gatk_genotype_gvcfs_interval",
         "gatk_genotype_gvcfs_interval_long"),
        ("concat_interval_vcfs", "concat_interval_vcfs_long"),
        ("create_db_mapfile", "create_db_mapfile_long"),
    )

    @staticmethod
    def _toml_value(value):
        if isinstance(value, bool):
            return "true" if value else "false"
        if isinstance(value, str):
            return json.dumps(value)
        return str(value)

    def _write_gate_workflow(self, filename, names, config, *,
                             sample_metadata='input_type = "fastq"',
                             samples=("s1",), metadata_rows=None):
        rules = {r["name"]: r for r in
                 tomllib.loads((ROOT / "main.oxoflow").read_text())["rules"]}
        parts = ["[workflow]", f'name = "{Path(filename).stem}"']
        if metadata_rows is not None:
            parts.append('metadata_file = "samples.tsv"')
            self.write("samples.tsv", metadata_rows)
        parts += ["[config]"]
        parts += [f"{key} = {self._toml_value(val)}"
                  for key, val in config.items()]
        parts += [
            "[[sample_groups]]",
            'name = "cohort"',
            "samples = " + json.dumps(list(samples)),
            "metadata = { " + sample_metadata + " }",
        ]
        for name in names:
            rule = rules[name]
            parts += [
                "[[rules]]",
                f'name = "{name}"',
                "input = []",
                f'output = ["out/{name}.txt"]',
                f"when = {json.dumps(rule['when'])}",
                f'shell = "echo {name} > out/{name}.txt"',
                "",
            ]
        self.write(filename, "\n".join(parts) + "\n")
        return filename

    @staticmethod
    def _run_names(data):
        return {e["name"] for e in data["plan"] if e["status"] == "run"}

    def _active_bases(self, data, names):
        return {rule_base(n) for n in self._run_names(data)
                if rule_base(n) in set(names)}

    def test_interval_haplotypecaller_twin_matrix_exactly_one_active(self):
        cases = [
            ("base-short", False, "false", False, "fastq",
             "gatk_haplotypecaller_interval"),
            ("base-long", False, "false", True, "fastq",
             "gatk_haplotypecaller_interval_long"),
            ("row-markdup-short", False, "true", False, "fastq",
             "gatk_haplotypecaller_interval_markdup"),
            ("row-markdup-long", False, "true", True, "fastq",
             "gatk_haplotypecaller_interval_markdup_long"),
            ("config-and-row-markdup-short", True, "true", False, "fastq",
             "gatk_haplotypecaller_interval_markdup"),
            ("config-markdup-row-false-short", True, "false", False, "fastq",
             "gatk_haplotypecaller_interval"),
            ("config-markdup-row-false-long", True, "false", True, "fastq",
             "gatk_haplotypecaller_interval_long"),
            ("external-short", False, "false", False, "bam",
             "gatk_haplotypecaller_interval_external"),
            ("external-long", False, "false", True, "bam",
             "gatk_haplotypecaller_interval_external_long"),
        ]
        for label, cfg_md, row_md, long_mode, input_type, expected in cases:
            with self.subTest(case=label):
                sample_meta = 'input_type = "bam", bam_path = "input.bam"' \
                    if input_type == "bam" else 'input_type = "fastq"'
                rows = "sample\tmark_duplicates\ns1\t" + row_md + "\n"
                wf = self._write_gate_workflow(
                    f"hc_{label.replace('-', '_')}.oxoflow", self.HC_TWINS,
                    {
                        "intervals_enabled": True,
                        "variant_tool": "gatk",
                        "mark_duplicates": cfg_md,
                        "long_contig_mode": long_mode,
                    },
                    sample_metadata=sample_meta,
                    metadata_rows=rows)
                data = self.run_plan(workflow=wf, samples="first:1")
                self.assertEqual(
                    self._active_bases(data, self.HC_TWINS), {expected},
                    f"{label}: plan={self.status_map(data)}")

    def test_interval_joint_genotyping_twin_matrix_exactly_one_per_family(self):
        names = [n for pair in self.JOINT_INTERVAL_FAMILIES for n in pair]
        for long_mode in (False, True):
            with self.subTest(long_mode=long_mode):
                rows = "sample\tmark_duplicates\ns1\tfalse\n"
                wf = self._write_gate_workflow(
                    f"joint_iv_{'long' if long_mode else 'short'}.oxoflow",
                    names,
                    {
                        "intervals_enabled": True,
                        "joint_genotyping_enabled": True,
                        "variant_tool": "gatk",
                        "mark_duplicates": False,
                        "long_contig_mode": long_mode,
                    },
                    metadata_rows=rows)
                data = self.run_plan(workflow=wf, samples="first:1")
                runs = self._run_names(data)
                for short, long in self.JOINT_INTERVAL_FAMILIES:
                    expected = long if long_mode else short
                    self.assertIn(expected, runs, f"missing {expected}: {runs}")
                    self.assertNotIn(short if long_mode else long, runs,
                                     f"opposite twin active: {runs}")

    def test_markdup_with_intervals_short_and_long(self):
        short = self.run_plan(
            ["mark_duplicates=true", "intervals_enabled=true"],
            samples="first:1")
        for rule in ("markdup_library", "merge_dedup_libraries",
                     "index_bam_csi_markdup", "picard_intervals",
                     "filter_picard_intervals", "create_gvcf_intervals",
                     "concat_interval_gvcfs"):
            self.assert_run(short, rule)
        for rule in ("merge_library_level_bams", "index_bam_csi",
                     "gatk_haplotypecaller",
                     "gatk_haplotypecaller_markdup",
                     "concat_interval_gvcfs_long",
                     "gatk_haplotypecaller_interval",
                     "gatk_haplotypecaller_interval_long",
                     "gatk_haplotypecaller_interval_markdup",
                     "gatk_haplotypecaller_interval_markdup_long"):
            self.assert_not_run(short, rule)

        long = self.run_plan(
            ["mark_duplicates=true", "intervals_enabled=true",
             "long_contig_mode=true"], samples="first:1")
        for rule in ("markdup_library", "merge_dedup_libraries",
                     "index_bam_csi_markdup", "picard_intervals",
                     "filter_picard_intervals", "create_gvcf_intervals",
                     "concat_interval_gvcfs_long"):
            self.assert_run(long, rule)
        for rule in ("concat_interval_gvcfs", "merge_library_level_bams",
                     "gatk_haplotypecaller",
                     "gatk_haplotypecaller_markdup",
                     "gatk_haplotypecaller_interval",
                     "gatk_haplotypecaller_interval_long",
                     "gatk_haplotypecaller_interval_markdup",
                     "gatk_haplotypecaller_interval_markdup_long"):
            self.assert_not_run(long, rule)

    def test_external_bam_with_intervals_short_and_long(self):
        bam = """[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }"""
        wf = self.custom_workflow("bam-intervals.oxoflow", SAMPLE_BLOCK, bam)
        short = self.run_plan(["intervals_enabled=true"], workflow=wf,
                              samples="first:1")
        for rule in ("stage_external_bam", "index_bam_csi_external",
                     "picard_intervals", "filter_picard_intervals",
                     "create_gvcf_intervals", "concat_interval_gvcfs"):
            self.assert_run(short, rule)
        for rule in ("markdup_library", "gatk_haplotypecaller_external",
                     "gatk_haplotypecaller_external_long",
                     "concat_interval_gvcfs_long",
                     "gatk_haplotypecaller_interval",
                     "gatk_haplotypecaller_interval_long",
                     "gatk_haplotypecaller_interval_external",
                     "gatk_haplotypecaller_interval_external_long"):
            self.assert_not_run(short, rule)

        long = self.run_plan(["intervals_enabled=true",
                              "long_contig_mode=true"], workflow=wf,
                             samples="first:1")
        for rule in ("stage_external_bam", "index_bam_csi_external",
                     "picard_intervals", "filter_picard_intervals",
                     "create_gvcf_intervals", "concat_interval_gvcfs_long",
                     "archive_gatk_gvcf_external"):
            self.assert_run(long, rule)
        for rule in ("concat_interval_gvcfs",
                     "gatk_haplotypecaller_external",
                     "gatk_haplotypecaller_external_long",
                     "gatk_haplotypecaller_interval",
                     "gatk_haplotypecaller_interval_long",
                     "gatk_haplotypecaller_interval_external",
                     "gatk_haplotypecaller_interval_external_long"):
            self.assert_not_run(long, rule)

    def test_intervals_with_joint_genotyping_short_and_long(self):
        short = self.run_plan(
            ["intervals_enabled=true", "joint_genotyping_enabled=true"],
            samples="first:1")
        for rule in ("create_db_intervals", "create_gvcf_intervals",
                     "concat_interval_gvcfs", "concat_interval_vcfs",
                     "create_db_mapfile"):
            self.assert_run(short, rule)
        for rule in ("concat_interval_vcfs_long", "create_db_mapfile_long",
                     "compress_interval_raw_vcf",
                     "joint_genomics_db_import",
                     "joint_genomics_db_import_long",
                     "joint_genotype_gvcfs",
                     "joint_genotype_gvcfs_long",
                     "gatk_genomics_db_import_interval",
                     "gatk_genomics_db_import_interval_long",
                     "gatk_genotype_gvcfs_interval",
                     "gatk_genotype_gvcfs_interval_long"):
            self.assert_not_run(short, rule)

        long = self.run_plan(
            ["intervals_enabled=true", "joint_genotyping_enabled=true",
             "long_contig_mode=true"], samples="first:1")
        for rule in ("create_db_intervals", "create_gvcf_intervals",
                     "concat_interval_gvcfs_long", "concat_interval_vcfs_long",
                     "create_db_mapfile_long", "compress_interval_raw_vcf"):
            self.assert_run(long, rule)
        for rule in ("concat_interval_gvcfs", "concat_interval_vcfs",
                     "create_db_mapfile", "compress_joint_raw_vcf",
                     "joint_genomics_db_import",
                     "joint_genomics_db_import_long",
                     "joint_genotype_gvcfs",
                     "joint_genotype_gvcfs_long",
                     "gatk_genomics_db_import_interval",
                     "gatk_genomics_db_import_interval_long",
                     "gatk_genotype_gvcfs_interval",
                     "gatk_genotype_gvcfs_interval_long"):
            self.assert_not_run(long, rule)

    def test_long_joint_genotyping_without_intervals(self):
        data = self.run_plan(
            ["joint_genotyping_enabled=true", "long_contig_mode=true"],
            samples="first:1")
        for rule in ("gatk_haplotypecaller_long", "archive_gatk_gvcf",
                     "create_db_mapfile_long", "joint_genomics_db_import_long",
                     "joint_genotype_gvcfs_long", "compress_joint_raw_vcf"):
            self.assert_run(data, rule)
        for rule in ("gatk_haplotypecaller", "create_db_mapfile",
                     "joint_genomics_db_import", "joint_genotype_gvcfs",
                     "compress_interval_raw_vcf", "create_db_intervals",
                     "gatk_genotype_gvcfs_interval",
                     "gatk_genotype_gvcfs_interval_long"):
            self.assert_not_run(data, rule)

    def test_bcftools_concat_region_short_and_long_twins(self):
        short = self.run_plan(["variant_tool=bcftools"], samples="first:1")
        for rule in ("bcftools_regions", "bcftools_concat_regions",
                     "bcftools_final_bam"):
            self.assert_run(short, rule)
        for rule in ("bcftools_concat_regions_long", "gatk_haplotypecaller"):
            self.assert_not_run(short, rule)

        long = self.run_plan(
            ["variant_tool=bcftools", "long_contig_mode=true"],
            samples="first:1")
        for rule in ("bcftools_regions", "bcftools_concat_regions_long",
                     "bcftools_final_bam"):
            self.assert_run(long, rule)
        for rule in ("bcftools_concat_regions", "gatk_haplotypecaller_long"):
            self.assert_not_run(long, rule)


if __name__ == "__main__":
    unittest.main(verbosity=2)
