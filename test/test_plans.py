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
        self.assert_run(data, "variant_filtration")
        self.assert_skip(data, "variant_filtration_long")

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
        for rule in ("postprocess_basic_filter_long", "postprocess_strict_filter_long",
                     "postprocess_subset_indels_long", "postprocess_subset_snps_long",
                     "postprocess_drop_indel_snps_long"):
            self.assert_not_run(data, rule)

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
    def test_string_and_bool_config_forms_disable_enable_resolve(self):
        for literal, expect_run in (('"false"', False), ("false", False),
                                    ('"true"', True), ("true", True),
                                    ('"auto"', True)):
            with self.subTest(literal=literal):
                wf = self.custom_workflow(
                    "mode.oxoflow", 'long_contig_mode = "auto"',
                    f"long_contig_mode = {literal}",
                )
                data = self.run_plan(workflow=wf, samples="first:1")
                hits = self.matching(data, "resolve_long_contig_mode")
                self.assertEqual(hits[0][1], "run" if expect_run else "skip")
                if expect_run and literal in ('"true"', "true"):
                    cmd = next(e["command"] for e in data["plan"]
                               if e["name"] == "resolve_long_contig_mode")
                    self.assertIn('MODE="true"', cmd)
                    self.assertIn("mode=explicit-true", cmd)

    def test_flag_present_switches_short_and_long_twins(self):
        for mode in ("auto", "true"):
            with self.subTest(mode=mode):
                self.make_flag()
                data = self.run_plan([f"long_contig_mode={mode}"], samples="first:1")
                self.assert_run(data, "resolve_long_contig_mode")
                self.assert_run(data, "gatk_haplotypecaller_long")
                self.assert_not_run(data, "gatk_haplotypecaller")
                data = self.run_plan(
                    ["long_contig_mode=" + mode, "joint_genotyping_enabled=true",
                     "generate_filtered_vcf=true"],
                    samples="first:1",
                )
                self.assert_run(data, "variant_filtration_long")
                self.assert_skip(data, "variant_filtration")
        self.make_flag()
        data = self.run_plan(["long_contig_mode=false"], samples="first:1")
        self.assert_skip(data, "resolve_long_contig_mode")
        self.assert_run(data, "gatk_haplotypecaller")
        self.assert_not_run(data, "gatk_haplotypecaller_long")
        data = self.run_plan(
            ["long_contig_mode=false", "joint_genotyping_enabled=true",
             "generate_filtered_vcf=true"],
            samples="first:1",
        )
        self.assert_run(data, "variant_filtration")
        self.assert_skip(data, "variant_filtration_long")

    def test_invalid_mode_runs_resolve_then_fails_in_shell_test(self):
        for mode in ("foo", "TRUE", "True", "0"):
            with self.subTest(mode=mode):
                data = self.run_plan([f"long_contig_mode={mode}"], samples="first:1")
                self.assert_run(data, "resolve_long_contig_mode")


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
        self.assert_not_run(data, "normalize_external_gvcf_for_gatk_long")
        # g1 has no BAM/fastp stage, so its parse_bam_stats instance is skipped
        gv_parse = [e for e in data["plan"]
                    if e["name"] == "parse_bam_stats_gv_g1"]
        if gv_parse:
            self.assertEqual(gv_parse[0]["status"], "skip")


if __name__ == "__main__":
    unittest.main(verbosity=2)
