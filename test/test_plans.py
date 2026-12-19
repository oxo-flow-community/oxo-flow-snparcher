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
        for rule in ("prepare_reference", "index_reference", "resolve_long_contig_mode",
                     "fastp", "bwa_mem", "merge_library_bams",
                     "merge_library_level_bams", "index_bam_csi",
                     "gatk_haplotypecaller", "collect_fastp_stats", "bam_stats",
                     "parse_bam_stats", "combine_qc_metrics"):
            self.assert_run(data, rule)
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
        # fresh auto schedules both mode candidates; runtime resolves one
        self.assert_run(data, "variant_filtration")
        self.assert_run(data, "variant_filtration_long")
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
        # fresh auto includes long candidates; runtime picks one branch
        for rule in ("postprocess_basic_filter_long", "postprocess_strict_filter_long",
                     "postprocess_subset_indels_long", "postprocess_subset_snps_long",
                     "postprocess_drop_indel_snps_long"):
            self.assert_run(data, rule)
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
    def _make_markers(self, kind):
        for name in (".long_contig.flag", ".short_contig.flag"):
            p = self.tmp / "results/reference" / name
            if p.exists():
                p.unlink()
        if kind == "long":
            self.write("results/reference/.long_contig.flag", "LONG\n")
        elif kind == "short":
            self.write("results/reference/.short_contig.flag", "SHORT\n")

    def test_fresh_plans_without_flag_true_false_auto(self):
        for mode, expecting_long, expecting_short in (
            ("true", True, False),
            ("false", False, True),
            ("auto", True, True),  # auto cannot resolve FAI at plan time: both candidates scheduled
        ):
            with self.subTest(mode=mode):
                # no marker files pre-created: true fresh run
                data = self.run_plan(
                    [f"long_contig_mode={mode}", "joint_genotyping_enabled=true",
                     "generate_filtered_vcf=true"],
                    samples="first:1",
                )
                self.assert_run(data, "resolve_long_contig_mode") if mode != "false" \
                    else self.assert_skip(data, "resolve_long_contig_mode")
                self.assert_run(data, "gatk_haplotypecaller_long") if expecting_long \
                    else self.assert_not_run(data, "gatk_haplotypecaller_long")
                self.assert_run(data, "gatk_haplotypecaller") if expecting_short \
                    else self.assert_not_run(data, "gatk_haplotypecaller")
                self.assert_run(data, "variant_filtration_long") if expecting_long \
                    else self.assert_not_run(data, "variant_filtration_long")
                self.assert_run(data, "variant_filtration") if expecting_short \
                    else self.assert_not_run(data, "variant_filtration")
                self.assert_run(data, "archive_gatk_gvcf") if expecting_long \
                    else self.assert_not_run(data, "archive_gatk_gvcf")
                self.assertFalse(
                    (self.tmp / "results/reference/.long_contig.flag").exists())

    def test_toml_string_and_bool_forms_gate_fresh_plan(self):
        for literal, expecting_long, expecting_short in (
            ('"false"', False, True),
            ("false", False, True),
            ('"true"', True, False),
            ("true", True, False),
            ('"auto"', True, True),
        ):
            with self.subTest(literal=literal):
                wf = self.custom_workflow(
                    f"mode_{literal.strip(chr(34)).replace(' ', '_')}.oxoflow",
                    'long_contig_mode = "auto"',
                    f"long_contig_mode = {literal}",
                )
                data = self.run_plan(workflow=wf, samples="first:1")
                if literal in ('"false"', "false"):
                    self.assert_skip(data, "resolve_long_contig_mode")
                else:
                    self.assert_run(data, "resolve_long_contig_mode")
                if expecting_long:
                    self.assert_run(data, "gatk_haplotypecaller_long")
                else:
                    self.assert_not_run(data, "gatk_haplotypecaller_long")
                if expecting_short:
                    self.assert_run(data, "gatk_haplotypecaller")
                else:
                    self.assert_not_run(data, "gatk_haplotypecaller")

    def test_flag_present_switches_short_and_long_twins(self):
        for mode in ("auto", "true"):
            with self.subTest(mode=mode):
                self._make_markers("long")
                data = self.run_plan(
                    [f"long_contig_mode={mode}", "joint_genotyping_enabled=true",
                     "generate_filtered_vcf=true"],
                    samples="first:1",
                )
                self.assert_run(data, "resolve_long_contig_mode")
                self.assert_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "gatk_haplotypecaller")
                self.assert_run(data, "variant_filtration_long")
                self.assert_skip(data, "variant_filtration")
        self._make_markers("short")
        data = self.run_plan(
            ["long_contig_mode=auto", "joint_genotyping_enabled=true",
             "generate_filtered_vcf=true"],
            samples="first:1",
        )
        self.assert_run(data, "gatk_haplotypecaller")
        self.assert_not_run(data, "gatk_haplotypecaller_long")
        self.assert_run(data, "variant_filtration")
        self.assert_skip(data, "variant_filtration_long")
        self._make_markers("long")
        data = self.run_plan(["long_contig_mode=false"], samples="first:1")
        self.assert_skip(data, "resolve_long_contig_mode")
        self.assert_run(data, "gatk_haplotypecaller")
        self.assert_not_run(data, "gatk_haplotypecaller_long")

    def test_invalid_mode_runs_resolve_then_fails_in_shell_test(self):
        for mode in ("foo", "TRUE", "True", "0"):
            with self.subTest(mode=mode):
                data = self.run_plan([f"long_contig_mode={mode}"], samples="first:1")
                self.assert_run(data, "resolve_long_contig_mode")


class ExternalBamLongGuardPlanTest(PlanCase):
    def setUp(self):
        super().setUp()
        bam = '''[[sample_groups]]
name = "ext"
samples = ["b1"]
metadata = { input_type = "bam", bam_path = "input.bam" }'''
        self.wf = self.custom_workflow("bam.oxoflow", SAMPLE_BLOCK, bam)

    def _markers(self, kind):
        for name in (".long_contig.flag", ".short_contig.flag"):
            p = self.tmp / "results/reference" / name
            if p.exists():
                p.unlink()
        if kind == "long":
            self.write("results/reference/.long_contig.flag", "LONG\n")
        elif kind == "short":
            self.write("results/reference/.short_contig.flag", "SHORT\n")

    def test_fresh_plan_excludes_short_for_true_and_all_for_false(self):
        data = self.run_plan(["long_contig_mode=true"], workflow=self.wf, samples="first:1")
        self.assert_run(data, "gatk_haplotypecaller_external_long")
        self.assert_run(data, "archive_gatk_gvcf_external")
        self.assert_not_run(data, "gatk_haplotypecaller_external")
        data = self.run_plan(["long_contig_mode=false"], workflow=self.wf, samples="first:1")
        self.assert_run(data, "gatk_haplotypecaller_external")
        self.assert_not_run(data, "gatk_haplotypecaller_external_long")
        self.assert_not_run(data, "archive_gatk_gvcf_external")
        # auto fresh plan schedules both candidates (runtime picks one)
        data = self.run_plan(["long_contig_mode=auto"], workflow=self.wf, samples="first:1")
        self.assert_run(data, "gatk_haplotypecaller_external")
        self.assert_run(data, "gatk_haplotypecaller_external_long")
        self.assert_run(data, "archive_gatk_gvcf_external")

    def test_flag_present_true_and_auto_do_not_schedule_short_external(self):
        for mode in ("true", "auto"):
            with self.subTest(mode=mode):
                self._markers("long")
                data = self.run_plan([f"long_contig_mode={mode}"], workflow=self.wf,
                                     samples="first:1")
                self.assert_run(data, "gatk_haplotypecaller_external_long")
                self.assert_run(data, "archive_gatk_gvcf_external")
                self.assert_not_run(data, "gatk_haplotypecaller_external")
        self._markers("short")
        data = self.run_plan(["long_contig_mode=auto"], workflow=self.wf, samples="first:1")
        self.assert_run(data, "gatk_haplotypecaller_external")
        self.assert_not_run(data, "gatk_haplotypecaller_external_long")
        self.assert_not_run(data, "archive_gatk_gvcf_external")


class LongModeRuntimeTest(PlanCase):
    def _rule(self, name):
        import tomllib
        rules = {r["name"]: r for r in
                 tomllib.loads((ROOT / "main.oxoflow").read_text())["rules"]}
        return rules[name]

    def _write_runtime_workflow(self, filename, mode_literal, rules, fai_text,
                                sample_metadata, columns, extra_config=()):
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
        resolve = self._rule("resolve_long_contig_mode")
        parts += [
            "[[rules]]",
            'name = "resolve_long_contig_mode"',
            "input = [\"results/reference/ref.fa.gz.fai\"]",
            "output = [\"results/reference/ref.contig_mode.txt\"]",
            f"when = {json.dumps(resolve['when'])}",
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

    def test_runtime_selects_exactly_one_short_or_long_twin(self):
        rules = [
            ("gatk_haplotypecaller", "out_short.txt", "echo short > out_short.txt"),
            ("gatk_haplotypecaller_long", "out_long.txt", "echo long > out_long.txt"),
        ]
        cases = [
            ("true", "short", True),
            ('"true"', "short", True),
            ("false", "long", False),
            ('"false"', "long", False),
            ('"auto"', "long", True),
            ('"auto"', "short", False),
        ]
        for i, (mode, fai_kind, want_long) in enumerate(cases):
            with self.subTest(mode=mode, fai=fai_kind):
                for f in self.tmp.glob("out_*.txt"):
                    f.unlink()
                for f in self.tmp.glob("results/reference/.*flag"):
                    f.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                fai = ("chr1\t536870912\t6\t60\t61\n" if fai_kind == "long"
                       else "chr1\t1000\t6\t60\t61\n")
                wf = self._write_runtime_workflow(
                    f"rt{i}.oxoflow", mode, rules, fai,
                    'input_type = "fastq", mark_duplicates = "false"',
                    ["input_type", "mark_duplicates"],
                )
                proc = subprocess.run(
                    [self.oxo, "run", "--no-color", "--workdir", str(self.tmp),
                     str(self.tmp / wf)],
                    capture_output=True, text=True, timeout=120,
                )
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertEqual((self.tmp / "out_long.txt").exists(), want_long,
                                 proc.stdout[-1500:])
                self.assertEqual((self.tmp / "out_short.txt").exists(), not want_long,
                                 proc.stdout[-1500:])

    def test_runtime_external_bam_exclusivity(self):
        rules = [
            ("gatk_haplotypecaller_external", "out_ext_short.txt", "echo s > out_ext_short.txt"),
            ("gatk_haplotypecaller_external_long", "out_ext_long.txt", "echo l > out_ext_long.txt"),
            ("archive_gatk_gvcf_external", "out_ext_archive.txt", "echo a > out_ext_archive.txt"),
        ]
        for i, (mode, fai_kind, want_short, want_long) in enumerate([
            ("true", "short", False, True),
            ('"auto"', "long", False, True),
            ('"auto"', "short", True, False),
            ("false", "long", True, False),
        ]):
            with self.subTest(mode=mode, fai=fai_kind):
                for f in self.tmp.glob("out_ext_*.txt"):
                    f.unlink()
                for f in self.tmp.glob("results/reference/.*flag"):
                    f.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                fai = ("chr1\t536870912\t6\t60\t61\n" if fai_kind == "long"
                       else "chr1\t1000\t6\t60\t61\n")
                wf = self._write_runtime_workflow(
                    f"ext{i}.oxoflow", mode, rules, fai,
                    'input_type = "bam", bam_path = "input.bam", mark_duplicates = "false"',
                    ["input_type", "bam_path", "mark_duplicates"],
                )
                proc = subprocess.run(
                    [self.oxo, "run", "--no-color", "--workdir", str(self.tmp),
                     str(self.tmp / wf)],
                    capture_output=True, text=True, timeout=120,
                )
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertEqual((self.tmp / "out_ext_short.txt").exists(), want_short,
                                 proc.stdout[-1500:])
                self.assertEqual((self.tmp / "out_ext_long.txt").exists(), want_long,
                                 proc.stdout[-1500:])
                self.assertEqual((self.tmp / "out_ext_archive.txt").exists(), want_long,
                                 proc.stdout[-1500:])


    def test_runtime_no_wildcard_twins_share_output_and_rerun_transitions(self):
        rules = [
            ("postprocess_subset_snps", "shared_out.txt",
             "echo SHORT >> calls.txt\necho SHORT > shared_out.txt"),
            ("postprocess_subset_snps_long", "shared_out.txt",
             "echo LONG >> calls.txt\necho LONG > shared_out.txt"),
        ]
        extra_config = ("modules_postprocess_enabled = true",
                        "callable_sites_enabled = true")
        for i, (mode, fai_kind, want) in enumerate([
            ("true", "short", "LONG"), ("false", "long", "SHORT"),
            ('"auto"', "long", "LONG"), ('"auto"', "short", "SHORT"),
        ]):
            with self.subTest(mode=mode, fai=fai_kind):
                for name in ("shared_out.txt", "calls.txt"):
                    f = self.tmp / name
                    if f.exists():
                        f.unlink()
                for f in self.tmp.glob("results/reference/.*flag"):
                    f.unlink()
                import shutil
                if (self.tmp / ".oxo-flow").exists():
                    shutil.rmtree(self.tmp / ".oxo-flow")
                fai = ("chr1\t536870912\t6\t60\t61\n" if fai_kind == "long"
                       else "chr1\t1000\t6\t60\t61\n")
                wf = self._write_runtime_workflow(
                    f"shared{i}.oxoflow", mode, rules, fai,
                    'input_type = "fastq", mark_duplicates = "false"',
                    ["input_type", "mark_duplicates"], extra_config=extra_config,
                )
                proc = subprocess.run(
                    [self.oxo, "run", "--no-color", "--workdir", str(self.tmp),
                     str(self.tmp / wf)],
                    capture_output=True, text=True, timeout=120,
                )
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                # identical shared output path: exactly one twin executed
                self.assertEqual((self.tmp / "calls.txt").read_text().strip(), want,
                                 proc.stdout[-1500:])
                self.assertEqual((self.tmp / "shared_out.txt").read_text().strip(), want)

    def test_runtime_rerun_transition_auto_short_to_long(self):
        rules = [
            ("postprocess_subset_snps", "shared_out.txt",
             "echo SHORT >> calls.txt\necho SHORT > shared_out.txt"),
            ("postprocess_subset_snps_long", "shared_out.txt",
             "echo LONG >> calls.txt\necho LONG > shared_out.txt"),
        ]
        wf = self._write_runtime_workflow(
            "transition.oxoflow", '"auto"', rules,
            "chr1\t1000\t6\t60\t61\n",
            'input_type = "fastq", mark_duplicates = "false"',
            ["input_type", "mark_duplicates"],
            extra_config=("modules_postprocess_enabled = true",
                          "callable_sites_enabled = true"),
        )
        p1 = subprocess.run(
            [self.oxo, "run", "--no-color", "--workdir", str(self.tmp),
             str(self.tmp / wf)], capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
        self.assertEqual((self.tmp / "calls.txt").read_text().strip(), "SHORT")
        self.write("results/reference/ref.fa.gz.fai", "chr1\t536870912\t6\t60\t61\n")
        p2 = subprocess.run(
            [self.oxo, "run", "--no-color", "--rerun", "--workdir", str(self.tmp),
             str(self.tmp / wf)], capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
        # rerun flips the marker and schedules only the long twin
        self.assertEqual((self.tmp / "calls.txt").read_text().strip(),
                         "SHORT\nLONG", p2.stdout[-1500:])
        self.assertEqual((self.tmp / "shared_out.txt").read_text().strip(), "LONG")
        self.assertTrue((self.tmp / "results/reference/.long_contig.flag").exists())
        self.assertFalse((self.tmp / "results/reference/.short_contig.flag").exists())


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
        # fresh auto plan schedules both long/short candidates for runtime pick
        self.assert_run(data, "gatk_haplotypecaller_external_long")
        self.assert_run(data, "archive_gatk_gvcf_external")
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
        # fresh auto schedules the long candidate too (runtime picks one)
        self.assert_run(data, "normalize_external_gvcf_for_gatk_long")
        # g1 has no BAM/fastp stage, so its parse_bam_stats instance is skipped
        gv_parse = [e for e in data["plan"]
                    if e["name"] == "parse_bam_stats_gv_g1"]
        if gv_parse:
            self.assertEqual(gv_parse[0]["status"], "skip")


if __name__ == "__main__":
    unittest.main(verbosity=2)
