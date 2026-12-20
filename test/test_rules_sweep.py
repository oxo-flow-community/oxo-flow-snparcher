#!/usr/bin/env python3
"""Executed boundary-stub tests for the workflow-wide fail-open sweep fixes."""
import gzip
import json
import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402
from test_rules_core import RuleCase  # noqa: E402


class IndexReferenceTest(RuleCase):
    REF = "results/reference/my_organism.fa.gz"

    def run_index(self, extra_env=None, stale=False):
        outputs = [
            "results/reference/my_organism.fa.gz.gzi",
            "results/reference/my_organism.fa.gz.fai",
            "results/reference/my_organism.dict",
            "results/reference/my_organism.fa.gz.sa",
            "results/reference/my_organism.fa.gz.pac",
            "results/reference/my_organism.fa.gz.bwt",
            "results/reference/my_organism.fa.gz.ann",
            "results/reference/my_organism.fa.gz.amb",
        ]
        if stale:
            for rel in outputs:
                p = self.work / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE")
        return self.run_rule("index_reference", files={self.REF: ">chr1\nACGT\n"}, extra_env=extra_env)

    def test_success_creates_all_eight_outputs(self):
        proc, outs, _log, _shell, _env = self.run_index()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(outs), 8)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)

    def test_failure_stops_and_clears_stale(self):
        for fail in ("samtools:faidx", "samtools:dict"):
            with self.subTest(fail=fail):
                proc, _outs, _log, _shell, _env = self.run_index(
                    extra_env={"STUB_FAIL": fail}, stale=True
                )
                self.assertNotEqual(proc.returncode, 0)
                # stale outputs are cleared before the tool runs
                for rel in ("results/reference/my_organism.fa.gz.fai",
                            "results/reference/my_organism.dict",
                            "results/reference/my_organism.fa.gz.bwt"):
                    p = self.work / rel
                    if p.exists():
                        self.assertNotEqual(p.read_text(), "STALE")


class NormalizeGvcfTest(RuleCase):
    def test_short_success_and_failure(self):
        files = {"external.g.vcf.gz": "dummy"}
        proc, outs, _log, _shell, _env = self.run_rule(
            "normalize_external_gvcf_for_gatk", inputs=["external.g.vcf.gz"], files=files
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(outs), 2)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file() and (self.work / rel).stat().st_size > 0)
        for p in outs:
            q = self.work / p
            if q.exists():
                q.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "normalize_external_gvcf_for_gatk", inputs=["external.g.vcf.gz"], files=files,
            extra_env={"STUB_FAIL": "bcftools:view"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())

    def test_long_success_and_failure(self):
        files = {"external.g.vcf.gz": "dummy"}
        proc, outs, _log, _shell, _env = self.run_rule(
            "normalize_external_gvcf_for_gatk_long", inputs=["external.g.vcf.gz"], files=files
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(outs), 4)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        for rel in outs:
            (self.work / rel).write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "normalize_external_gvcf_for_gatk_long", inputs=["external.g.vcf.gz"], files=files,
            extra_env={"STUB_FAIL": "gatk:IndexFeatureFile"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class CreateGvcfIntervalsTest(RuleCase):
    def run_intervals(self, extra_env=None, stale=False):
        files = {
            "results/intervals/filtered.interval_list": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nchr1\t1\t1000\t+\tinterval_1\n",
            "results/reference/my_organism.fa.gz": "dummy",
            "results/reference/my_organism.fa.gz.fai": "chr1\t1000\t6\t60\t61\n",
            "results/reference/my_organism.dict": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
        }
        target = self.work / "results/intervals/gvcf/sample1"
        if stale:
            target.mkdir(parents=True, exist_ok=True)
            (target / "stale.txt").write_text("STALE")
        return self.run_rule(
            "create_gvcf_intervals", files=files, extra_env=extra_env,
            outputs=[], inputs=[
                "results/intervals/filtered.interval_list",
                "results/reference/my_organism.fa.gz",
                "results/reference/my_organism.fa.gz.fai",
                "results/reference/my_organism.dict",
            ],
        )

    def test_success_writes_scattered_lists_and_index(self):
        proc, _outs, _log, _shell, _env = self.run_intervals()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        target = self.work / "results/intervals/gvcf/sample1"
        self.assertTrue((target / "0000-scattered.interval_list").is_file())
        self.assertTrue((target / "intervals.txt").is_file())
        self.assertFalse((target / "stale.txt").exists())

    def test_split_failure_stops_before_ls_and_clears_stale(self):
        proc, _outs, _log, _shell, _env = self.run_intervals(
            extra_env={"STUB_FAIL": "gatk:SplitIntervals"}, stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        target = self.work / "results/intervals/gvcf/sample1"
        self.assertFalse((target / "intervals.txt").exists())


class ConcatIntervalVcfsLongTest(RuleCase):
    def test_success_uses_private_scratch_and_publishes(self):
        files = {
            "results/vcfs/intervals/L0000.vcf": H.make_vcf_text(("sample1",), records=["chr1\t1\t.\tA\tG\t50\t.\t.\tGT\t0/1"]),
            "results/vcfs/intervals/L0001.vcf": H.make_vcf_text(("sample1",), records=["chr1\t2\t.\tA\tT\t50\t.\t.\tGT\t0/1"]),
        }
        proc, outs, _log, _shell, _env = self.run_rule(
            "concat_interval_vcfs_long", files=files,
            inputs=["results/vcfs/intervals/L0000.vcf", "results/vcfs/intervals/L0001.vcf"],
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        # No shared staging shards are left beside the declared outputs.
        leftover = list((self.work / "results/vcfs/work").glob("shard.*"))
        self.assertEqual(leftover, [])

    def test_concat_failure_clears_stale_outputs(self):
        files = {
            "results/vcfs/intervals/L0000.vcf": "dummy",
        }
        for rel in ("results/vcfs/work/raw.vcf", "results/vcfs/work/raw.vcf.idx"):
            p = self.work / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "concat_interval_vcfs_long", files=files,
            inputs=["results/vcfs/intervals/L0000.vcf"],
            extra_env={"STUB_FAIL": "bcftools:concat"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class ConcatIntervalGvcfsLongTest(RuleCase):
    def test_success_private_work_dir_and_failure_cleanup(self):
        files = {
            "results/interval_gvcfs/sample1/0000.g.vcf": H.make_vcf_text(("sample1",)),
            "results/interval_gvcfs/sample1/0001.g.vcf": H.make_vcf_text(("sample1",)),
        }
        proc, outs, _log, _shell, _env = self.run_rule(
            "concat_interval_gvcfs_long", files=files,
            inputs=["results/interval_gvcfs/sample1/0000.g.vcf", "results/interval_gvcfs/sample1/0001.g.vcf"],
            meta={"input_type": "fastq"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        self.assertEqual(list((self.work / "results/gvcfs/work").glob("*.gz")), [])
        for rel in outs:
            p = self.work / rel
            if p.exists():
                p.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "concat_interval_gvcfs_long", files=files,
            inputs=["results/interval_gvcfs/sample1/0000.g.vcf"],
            meta={"input_type": "fastq"},
            extra_env={"STUB_FAIL": "gatk:IndexFeatureFile"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class PostprocessBedTest(RuleCase):
    def run_update(self, callable_text, fai_text, extra_env=None, stale=False):
        files = {
            "results/callable_sites/callable_sites.bed": callable_text,
            "results/reference/my_organism.fa.gz.fai": fai_text,
        }
        if stale:
            for rel in ("results/postprocess/callable_sites_filtered.bed",
                        "results/postprocess/dropped_contigs.bed"):
                p = self.work / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE")
        return self.run_rule(
            "postprocess_update_bed", files=files, extra_env=extra_env,
            config={"postprocess_contig_size": "100", "postprocess_exclude_scaffolds": "chrM"},
        )

    def test_success_drops_short_and_excluded_contigs(self):
        proc, outs, _log, _shell, _env = self.run_update(
            "chr1\t10\t200\nchr2\t10\t40\nchrM\t10\t200\n",
            "chr1\t1000\t0\t60\t61\nchr2\t50\t0\t50\t51\nchrM\t1000\t0\t60\t61\n",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual((self.work / outs[0]).read_text().strip(), "chr1\t10\t200")
        dropped = (self.work / outs[1]).read_text()
        self.assertIn("chr2\t0\t50", dropped)
        self.assertIn("chrM\t0\t1000", dropped)

    def test_empty_result_fails_and_staged_outputs_not_published(self):
        proc, outs, _log, _shell, _env = self.run_update(
            "chr2\t10\t40\n", "chr2\t50\t0\t50\t51\n", stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("No callable sites remain", proc.stderr)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())

    def test_pipeline_failure_fails(self):
        proc, outs, _log, _shell, _env = self.run_update(
            "chr1\t10\t200\n", "chr1\t1000\t0\t60\t61\n",
            extra_env={"STUB_FAIL": "bedtools:merge"}, stale=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class CallableBedPipelinesTest(RuleCase):
    def test_mappability_bed_success_and_pipeline_failure(self):
        files = {"results/callable_sites/mappability.bedgraph": "chr1\t0\t100\t1.0\nchr1\t50\t150\t0.0\n"}
        proc, outs, _log, _shell, _env = self.run_rule(
            "mappability_bed", files=files,
            config={"callable_sites_min_score": "1", "callable_sites_merge_distance": "100"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual((self.work / outs[0]).read_text(), "chr1\t0\t100\n")
        proc, outs, _log, _shell, _env = self.run_rule(
            "mappability_bed", files=files,
            config={"callable_sites_min_score": "1", "callable_sites_merge_distance": "100"},
            extra_env={"STUB_FAIL": "bedtools:sort"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        stale = self.work / outs[0]
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE")
        proc, outs, log, _shell, _env = self.run_rule(
            "mappability_bed", files=files,
            config={"callable_sites_min_score": "1", "callable_sites_merge_distance": "100"},
            extra_env={"STUB_BEDTOOLS_EMPTY": "1"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("empty BED", proc.stderr + (self.work / log).read_text())
        self.assertFalse((self.work / outs[0]).exists())

    def test_callable_sites_bed_success_and_failure(self):
        files = {
            "results/callable_sites/coverage.bed": "chr1\t0\t100\nchr1\t200\t300\n",
            "results/callable_sites/mappability.bed": "chr1\t0\t50\n",
        }
        proc, outs, _log, _shell, _env = self.run_rule("callable_sites_bed", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("chr1\t0\t100", (self.work / outs[0]).read_text())
        proc, outs, _log, _shell, _env = self.run_rule(
            "callable_sites_bed", files=files,
            extra_env={"STUB_FAIL": "bedtools:merge"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        stale = self.work / outs[0]
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE")
        proc, outs, log, _shell, _env = self.run_rule(
            "callable_sites_bed", files=files,
            extra_env={"STUB_BEDTOOLS_EMPTY": "1"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("empty BED", proc.stderr + (self.work / log).read_text())
        self.assertFalse((self.work / outs[0]).exists())


class ClamCollectTest(RuleCase):
    INPUTS = [
        "results/callable_sites/depths/sample2.per-base.d4",
        "results/callable_sites/depths/sample1.per-base.d4",
    ]

    def test_gathers_every_sample_deterministically_and_clears_stale(self):
        files = {p: "d4\n" for p in self.INPUTS}
        out = self.work / "results/callable_sites/depths.zarr"
        out.mkdir(parents=True, exist_ok=True)
        (out / "stale_marker").write_text("STALE")
        proc, outs, _log, shell, _env = self.run_rule(
            "clam_collect", files=files, inputs=self.INPUTS,
            config={"callable_sites_enabled": "true"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        marker = self.work / outs[0] / "stub_zarr_marker"
        self.assertTrue(marker.is_file())
        lines = marker.read_text().splitlines()
        self.assertEqual(lines[0], "sample_name\tfile_path")
        self.assertTrue(lines[1].startswith("sample1\t"))
        self.assertTrue(lines[2].startswith("sample2\t"))
        self.assertIn("results/callable_sites/depths/sample1.per-base.d4", lines[1])
        self.assertIn("results/callable_sites/depths/sample2.per-base.d4", lines[2])
        self.assertFalse((out / "stale_marker").exists())
        self.assertIn("LC_ALL=C sort", shell)

    def test_empty_or_missing_store_fails_closed(self):
        files = {p: "d4\n" for p in self.INPUTS}
        out = self.work / "results/callable_sites/depths.zarr"
        for env in ({"STUB_CLAM_EMPTY": "1"},
                    {"STUB_CLAM_NO_OUTPUT": "1"},
                    {"STUB_CLAM_PARTIAL_FAIL": "1"},
                    {"STUB_FAIL": "clam:collect"}):
            with self.subTest(env=env):
                out.mkdir(parents=True, exist_ok=True)
                (out / "stale_marker").write_text("STALE")
                proc, outs, log, _shell, _env = self.run_rule(
                    "clam_collect", files=files, inputs=self.INPUTS,
                    config={"callable_sites_enabled": "true"}, extra_env=env,
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())
        proc, outs, log, _shell, _env = self.run_rule(
            "clam_collect", files=files, inputs=[],
            config={"callable_sites_enabled": "true"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("no per-sample depth files", proc.stderr + (self.work / log).read_text())
        self.assertFalse((self.work / outs[0]).exists())

    def test_clam_loci_accepts_real_store_and_rejects_empty(self):
        files = {
            "results/callable_sites/depths.zarr/stub_zarr_marker": "stub\n",
            "results/callable_sites/coverage_thresholds.tsv":
                "min_sample_depth\t1\nclam_min_proportion\t0.25\nclam_max_mean_depth\tauto\n",
        }
        inputs = ["results/callable_sites/depths.zarr",
                  "results/callable_sites/coverage_thresholds.tsv"]
        proc, outs, _log, _shell, _env = self.run_rule(
            "clam_loci", files=files, inputs=inputs,
            config={"callable_sites_enabled": "true"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue((self.work / outs[0] / "stub_zarr_marker").is_file())
        for env in ({"STUB_CLAM_EMPTY": "1"},
                    {"STUB_CLAM_PARTIAL_FAIL": "1"}):
            with self.subTest(env=env):
                proc, outs, log, _shell, _env = self.run_rule(
                    "clam_loci", files=files, inputs=inputs,
                    config={"callable_sites_enabled": "true"},
                    extra_env=env,
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())
                if env.get("STUB_CLAM_EMPTY"):
                    self.assertIn("no non-empty Zarr store",
                                  proc.stderr + (self.work / log).read_text())


class GenmapIndexTest(RuleCase):
    REF = "results/reference/my_organism.fa.gz"

    def write_ref(self):
        path = self.work / self.REF
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, "wt") as handle:
            handle.write(">chr1\nACGTACGT\n")

    def test_private_tmpdir_scratch_stale_clear_and_nonempty_index(self):
        self.write_ref()
        out = self.work / "results/callable_sites/genmap_index"
        out.mkdir(parents=True, exist_ok=True)
        (out / "stale_marker").write_text("STALE")
        proc, outs, _log, shell, _env = self.run_rule("genmap_index")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue((self.work / outs[0] / "index_marker").is_file())
        self.assertFalse((out / "stale_marker").exists())
        self.assertIn('${TMPDIR:-/tmp}/genmap_index_XXXXXX', shell)
        self.assertNotIn("results/callable_sites/genmap_index_work", shell)
        self.assertIn('rm -rf "results/callable_sites/genmap_index"', shell)

    def test_failure_empty_and_missing_index_fail_closed(self):
        self.write_ref()
        out = self.work / "results/callable_sites/genmap_index"
        for env in ({"STUB_FAIL": "genmap:index"},
                    {"STUB_GENMAP_EMPTY": "1"},
                    {"STUB_GENMAP_NO_OUTPUT": "1"},
                    {"STUB_GENMAP_PARTIAL_FAIL": "1"}):
            with self.subTest(env=env):
                out.mkdir(parents=True, exist_ok=True)
                (out / "stale_marker").write_text("STALE")
                proc, outs, log, _shell, _env = self.run_rule(
                    "genmap_index", extra_env=env)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())
                if env.get("STUB_GENMAP_EMPTY"):
                    self.assertIn("no non-empty index", proc.stderr + (self.work / log).read_text())


class GenmapMappabilityTest(RuleCase):
    INPUT = "results/callable_sites/genmap_index"

    def run_map(self, extra_env=None, stale=False):
        if stale:
            out = self.work / "results/callable_sites/mappability.bedgraph"
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text("STALE\n")
        return self.run_rule(
            "genmap_mappability", inputs=[self.INPUT],
            files={f"{self.INPUT}/index_marker": "stub\n"},
            config={"callable_sites_enabled": "true"},
            extra_env=extra_env,
        )

    def test_success_invokes_genmap_and_clears_stale(self):
        proc, outs, _log, _shell, _env = self.run_map(stale=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / outs[0]
        self.assertTrue(out.is_file())
        self.assertEqual(out.read_text(), "chr1\t0\t100\t1.0\n")
        calls = H.stub_invocations(self.tmp, "genmap")
        self.assertEqual(len(calls), 1)
        argv = calls[0]["argv"]
        self.assertEqual(argv[0], "map")
        self.assertEqual(argv[argv.index("-K") + 1], "150")
        self.assertEqual(argv[argv.index("-E") + 1], "2")
        self.assertEqual(argv[argv.index("-I") + 1],
                         "results/callable_sites/genmap_index")
        self.assertEqual(argv[argv.index("-O") + 1],
                         "results/callable_sites/mappability")
        self.assertIn("-bg", argv)
        self.assertIn("-T", argv)

    def test_partial_failure_cleans_up_output(self):
        proc, outs, log, _shell, _env = self.run_map(
            extra_env={"STUB_GENMAP_MAP_PARTIAL_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("genmap injected partial map failure",
                      (self.work / log).read_text())
        self.assertFalse((self.work / outs[0]).exists())

    def test_no_output_and_tool_failure_fail_closed_clear_stale(self):
        for env in ({"STUB_GENMAP_MAP_NO_OUTPUT": "1"},
                    {"STUB_FAIL": "genmap:map"}):
            with self.subTest(env=env):
                proc, outs, _log, _shell, _env = self.run_map(
                    extra_env=env, stale=True)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())


class GlnexusJointTest(RuleCase):
    SHORT = "glnexus_joint"
    LONG = "glnexus_joint_long"

    def test_glnexus_receives_only_gvcfs_not_indexes(self):
        short_inputs = [
            "results/gvcfs/sample1.g.vcf.gz",
            "results/gvcfs/sample1.g.vcf.gz.tbi",
            "results/gvcfs/sample2.g.vcf.gz",
            "results/gvcfs/sample2.g.vcf.gz.tbi",
        ]
        proc, outs, log, _shell, _env = self.run_rule(
            self.SHORT, inputs=short_inputs,
            config={"joint_genotyping_enabled": "true", "variant_tool": "deepvariant"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        argv = H.stub_invocations(self.tmp, "glnexus_cli")[-1]["argv"]
        self.assertIn("results/gvcfs/sample1.g.vcf.gz", argv)
        self.assertIn("results/gvcfs/sample2.g.vcf.gz", argv)
        self.assertFalse(any(a.endswith(".tbi") or a.endswith(".csi") for a in argv))
        self.assertIn("ignoring index input", (self.work / log).read_text())
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)

        long_inputs = [
            "results/gvcfs/sample1.g.vcf.gz",
            "results/gvcfs/sample1.g.vcf.gz.csi",
        ]
        proc, outs, log, _shell, _env = self.run_rule(
            self.LONG, inputs=long_inputs,
            config={"joint_genotyping_enabled": "true", "variant_tool": "deepvariant",
                    "long_contig_mode": "true"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        argv = H.stub_invocations(self.tmp, "glnexus_cli")[-1]["argv"]
        self.assertIn("results/gvcfs/sample1.g.vcf.gz", argv)
        self.assertFalse(any(a.endswith(".csi") for a in argv))
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)

    def test_no_gvcfs_and_failure_fail_closed_clear_stale(self):
        for rule in (self.SHORT, self.LONG):
            with self.subTest(rule=rule):
                proc, outs, log, _shell, _env = self.run_rule(
                    rule, inputs=["results/gvcfs/sample1.g.vcf.gz.tbi"],
                    config={"joint_genotyping_enabled": "true", "variant_tool": "deepvariant"},
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("no gVCF inputs", proc.stderr + (self.work / log).read_text())
                for rel in outs:
                    self.assertFalse((self.work / rel).exists())
                for rel in outs:
                    p = self.work / rel
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_text("STALE")
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, inputs=["results/gvcfs/sample1.g.vcf.gz"],
                    config={"joint_genotyping_enabled": "true", "variant_tool": "deepvariant"},
                    extra_env={"STUB_FAIL": "glnexus_cli"},
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists())

    def test_unexpected_non_gvcf_input_fails_closed(self):
        for rule in (self.SHORT, self.LONG):
            with self.subTest(rule=rule):
                stale = ["results/vcfs/raw.vcf.gz",
                         "results/vcfs/raw.vcf.gz.tbi"
                         if rule == self.SHORT else "results/vcfs/raw.vcf.gz.csi"]
                for rel in stale:
                    p = self.work / rel
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_text("STALE")
                proc, outs, log, _shell, _env = self.run_rule(
                    rule,
                    inputs=["results/gvcfs/sample1.g.vcf.gz",
                            "results/gvcfs/sample1.bam"],
                    config={"joint_genotyping_enabled": "true",
                            "variant_tool": "deepvariant",
                            "long_contig_mode": "true" if rule == self.LONG else "false"},
                )
                self.assertNotEqual(proc.returncode, 0)
                text = proc.stderr + (self.work / log).read_text()
                self.assertIn("unexpected non-gVCF input", text)
                self.assertIn("results/gvcfs/sample1.bam", text)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)
                self.assertEqual(H.stub_invocations(self.tmp, "glnexus_cli"), [])


class BcftoolsFinalBamTest(RuleCase):
    def run_select(self, *, config=None, meta=None, input_type="fastq",
                   files=None, extra_env=None):
        return self.run_rule(
            "bcftools_final_bam", config=config, meta=meta,
            input_type=input_type, files=files, extra_env=extra_env,
        )

    def test_config_and_metadata_select_branch_ignoring_stale_files(self):
        bams = {
            "results/bams/merged/sample1.bam": "MERGED\n",
            "results/bams/merged/sample1.bam.csi": "MERGED-IDX\n",
            "results/bams/markdup/sample1.bam": "MARKDUP\n",
            "results/bams/markdup/sample1.bam.csi": "MARKDUP-IDX\n",
            "results/bams/input/sample1.bam": "EXTERNAL\n",
            "results/bams/input/sample1.bam.csi": "EXTERNAL-IDX\n",
        }
        cases = [
            ({"mark_duplicates": "false"}, {}, "fastq", "MERGED"),
            ({"mark_duplicates": "true"}, {}, "fastq", "MARKDUP"),
            ({"mark_duplicates": "false"}, {"mark_duplicates": "true"}, "fastq", "MARKDUP"),
            ({"mark_duplicates": "true"}, {"mark_duplicates": "false"}, "fastq", "MERGED"),
            ({"mark_duplicates": "false"}, {}, "bam", "EXTERNAL"),
        ]
        for config, meta, input_type, expected in cases:
            with self.subTest(config=config, meta=meta, input_type=input_type):
                proc, outs, _log, _shell, _env = self.run_select(
                    config=config, meta=meta, input_type=input_type, files=bams,
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = self.work / outs[0]
                self.assertTrue(out.is_file())
                self.assertEqual(out.read_text(), expected + "\n")
                self.assertEqual((self.work / outs[1]).read_text(), expected + "-IDX\n")

    def test_selected_branch_missing_fails_closed_even_with_stale_other(self):
        files = {
            "results/bams/markdup/sample1.bam": "STALE MARKDUP\n",
            "results/bams/markdup/sample1.bam.csi": "STALE MARKDUP-IDX\n",
        }
        stale = self.work / "results/bcftools/final/sample1.bam"
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE")
        proc, outs, log, _shell, _env = self.run_select(
            config={"mark_duplicates": "false"}, files=files,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("selected missing or empty BAM", proc.stderr + (self.work / log).read_text())
        self.assertFalse((self.work / outs[0]).exists())


class BcftoolsCallBranchesTest(RuleCase):
    BASE = ["results/reference/my_organism.fa.gz.fai", "results/vcfs/regions/L000000.txt"]

    def test_empty_bam_fails_closed_and_stale_outputs_cleared(self):
        files = {self.BASE[0]: "chr1\t1000\t6\t60\t61\n", self.BASE[1]: "chr1\n"}
        for rule in ("bcftools_call", "bcftools_call_long"):
            with self.subTest(rule=rule):
                stale = self.work / "results/vcfs/regions/L000000.vcf.gz"
                stale.parent.mkdir(parents=True, exist_ok=True)
                stale.write_text("STALE")
                proc, outs, log, _shell, _env = self.run_rule(
                    rule, files=files, inputs=self.BASE,
                    config={"samples_list": "sample1"},
                    extra_env={"STUB_BCFTOOLS_QUERY_LINES": "0"},
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("no final BAM found", proc.stderr + (self.work / log).read_text())
                for rel in outs:
                    self.assertFalse((self.work / rel).exists())

    def test_success_uses_selected_final_bam_and_failure_clears(self):
        files = {
            self.BASE[0]: "chr1\t1000\t6\t60\t61\n",
            self.BASE[1]: "chr1\n",
            "results/bcftools/final/sample1.bam": "dummy-bam",
            "results/bcftools/final/sample1.bam.csi": "dummy-csi",
            # A stale markdup BAM must never be picked over the selected link.
            "results/bams/markdup/sample1.bam": "STALE-MARKDUP",
        }
        for rule in ("bcftools_call", "bcftools_call_long"):
            with self.subTest(rule=rule):
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, inputs=self.BASE,
                    config={"samples_list": "sample1"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                calls = H.stub_invocations(self.tmp, "bcftools")
                mpileup = next(c["argv"] for c in calls if c["argv"][0] == "mpileup")
                self.assertIn("results/bcftools/final/sample1.bam", mpileup)
                self.assertNotIn("results/bams/markdup/sample1.bam", mpileup)
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, inputs=self.BASE,
                    config={"samples_list": "sample1"},
                    extra_env={"STUB_FAIL": "bcftools:call"},
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists())

    def test_selected_bam_without_index_fails_closed(self):
        files = {
            self.BASE[0]: "chr1\t1000\t6\t60\t61\n",
            self.BASE[1]: "chr1\n",
            "results/bcftools/final/sample1.bam": "dummy-bam",
        }
        for rule in ("bcftools_call", "bcftools_call_long"):
            with self.subTest(rule=rule):
                proc, outs, log, _shell, _env = self.run_rule(
                    rule, files=files, inputs=self.BASE,
                    config={"samples_list": "sample1"},
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("lacks its .csi index",
                              proc.stderr + (self.work / log).read_text())
                for rel in outs:
                    self.assertFalse((self.work / rel).exists())


class PostprocessVcfTest(RuleCase):
    def test_basic_filter_success_and_failure(self):
        files = {
            "results/vcfs/raw.vcf.gz": "dummy",
            "results/postprocess/include_samples.txt": "sample1\n",
        }
        proc, outs, _log, _shell, _env = self.run_rule("postprocess_basic_filter", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        for rel in outs:
            (self.work / rel).write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "postprocess_basic_filter", files=files,
            extra_env={"STUB_FAIL": "bcftools:+fill-tags"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())

    def test_drop_indel_snps_success_and_stale_rerun(self):
        files = {
            "results/postprocess/clean_snps_prefilter.vcf.gz": "dummy",
            "results/postprocess/clean_snps_prefilter.vcf.gz.tbi": "dummy",
        }
        for rel in ("results/postprocess/keep_snp_positions.txt",
                    "results/postprocess/clean_snps.vcf.gz",
                    "results/postprocess/clean_snps.vcf.gz.tbi"):
            p = self.work / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "postprocess_drop_indel_snps", files=files,
            extra_env={"STUB_QUERY_LINES": "1"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        self.assertTrue((self.work / "results/postprocess/keep_snp_positions.txt").stat().st_size > 0)


class MetricsRulesTest(RuleCase):
    def test_bam_stats_strict_and_parse_numeric(self):
        files = {"results/bams/merged/sample1.bam": "dummy"}
        proc, outs, _log, _shell, _env = self.run_rule("bam_stats", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        cov, flag = (self.work / p for p in outs)
        out_json = self.work / "results/qc_metrics/bam/sample1.json"
        p = subprocess.run(
            [sys.executable, str(H.ROOT / "scripts" / "parse_bam_stats.py"),
             str(cov), str(flag), str(out_json)],
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        data = json.loads(out_json.read_text())
        self.assertEqual(data["total_reads"], 100)
        self.assertEqual(data["num_mapped"], 98)
        self.assertEqual(data["num_duplicates"], 2)
        self.assertEqual(data["percent_duplicates"], 2.0)
        self.assertEqual(data["percent_mapped"], 98.0)
        self.assertEqual(data["percent_properly_paired"], 96.0)
        self.assertEqual(data["mean_depth"], 10.5)
        # unpaired BAM: N/A proper-pair percentage becomes None
        flag.write_text("10\t0\tprimary\n0\t0\tprimary duplicates\n10\t0\tprimary mapped\n"
                        "100.00%\t0\tprimary mapped %\nN/A\t0\tproperly paired %\n")
        p = subprocess.run([sys.executable, str(H.ROOT / "scripts" / "parse_bam_stats.py"),
                            str(cov), str(flag), str(out_json)], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIsNone(json.loads(out_json.read_text())["percent_properly_paired"])

    def test_bam_stats_failure_stops_and_clears_stale(self):
        files = {"results/bams/merged/sample1.bam": "dummy"}
        for rel in ("results/qc_metrics/bam/sample1_coverage.txt",
                    "results/qc_metrics/bam/sample1_flagstat.txt"):
            p = self.work / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "bam_stats", files=files, extra_env={"STUB_FAIL": "samtools:coverage"}
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class JointDbImportTest(RuleCase):
    def test_success_and_failure(self):
        files = {
            "results/genomics_db/mapfile.txt": "sample1\tresults/gvcfs/sample1.g.vcf.gz\n",
            "results/reference/my_organism.fa.gz": "dummy",
            "results/reference/my_organism.fa.gz.fai": "chr1\t1000\t6\t60\t61\n",
            "results/reference/my_organism.dict": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "results/gvcfs/sample1.g.vcf.gz": "dummy",
            "results/gvcfs/sample1.g.vcf.gz.tbi": "dummy",
        }
        proc, outs, _log, _shell, _env = self.run_rule("joint_genomics_db_import", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).exists(), rel)
        for rel in outs:
            p = self.work / rel
            if p.is_dir():
                for child in p.iterdir():
                    child.unlink()
                p.rmdir()
            elif p.exists():
                p.unlink()
        proc, outs, _log, _shell, _env = self.run_rule(
            "joint_genomics_db_import", files=files,
            extra_env={"STUB_FAIL": "gatk:GenomicsDBImport"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[1]).exists())
        self.assertFalse((self.work / outs[0]).exists())


class DeepvariantCallTest(RuleCase):
    INPUTS = [
        "results/bams/merged/sample1.bam",
        "results/bams/merged/sample1.bam.csi",
        "results/reference/my_organism.fa.gz",
        "results/reference/my_organism.fa.gz.fai",
        "results/reference/my_organism.dict",
    ]

    def test_success_and_failures(self):
        files = {p: "dummy" for p in self.INPUTS}
        proc, outs, _log, _shell, _env = self.run_rule("deepvariant_call", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        for rel in outs:
            (self.work / rel).write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "deepvariant_call", files=files, extra_env={"STUB_FAIL": "run_deepvariant"}
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists(), rel)
        proc, outs, _log, _shell, _env = self.run_rule(
            "deepvariant_call", files=files, extra_env={"STUB_DEEPVARIANT_NO_OUTPUT": "1"}
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("did not produce", proc.stderr)


class GatkHcBranchesTest(RuleCase):
    INPUTS = [
        "results/bams/merged/sample1.bam",
        "results/bams/merged/sample1.bam.csi",
        "results/reference/my_organism.fa.gz",
        "results/reference/my_organism.fa.gz.fai",
        "results/reference/my_organism.dict",
    ]

    def test_expected_coverage_and_ploidy_are_passed(self):
        files = {p: "dummy" for p in self.INPUTS}
        for coverage, prune, dangling in (("low", "1", "1"), ("high", "2", "4")):
            with self.subTest(coverage=coverage):
                proc, outs, _log, _shell, _env = self.run_rule(
                    "gatk_haplotypecaller", files=files,
                    config={"expected_coverage": coverage, "ploidy": "1"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                argv = H.stub_invocations(self.tmp, "gatk")[0]["argv"]
                self.assertEqual(argv[argv.index("--min-pruning") + 1], prune)
                self.assertEqual(argv[argv.index("--min-dangling-branch-length") + 1], dangling)
                self.assertEqual(argv[argv.index("-ploidy") + 1], "1")
        # interval caller carries the same thresholds and the -L interval list
        interval_files = {
            **files,
            "results/intervals/gvcf/sample1/0000-scattered.interval_list":
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nchr1\t1\t1000\t+\tinterval_0\n",
        }
        proc, _outs, _log, _shell, _env = self.run_rule(
            "gatk_haplotypecaller_interval", files=interval_files,
            config={"expected_coverage": "high", "ploidy": "2"},
            inputs=self.INPUTS + ["results/intervals/gvcf/sample1/0000-scattered.interval_list"],
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        argv = H.stub_invocations(self.tmp, "gatk")[0]["argv"]
        self.assertEqual(argv[argv.index("--min-pruning") + 1], "2")
        self.assertEqual(argv[argv.index("-ploidy") + 1], "2")
        self.assertEqual(argv[argv.index("-L") + 1],
                         "results/intervals/gvcf/sample1/0000-scattered.interval_list")


class FilterPicardIntervalsTest(RuleCase):
    FIXTURE = (
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:100\n"
        "chr1\t1\t1000\t+\tinterval_1\nchr2\t1\t100\t+\tinterval_2\n"
    )

    def run_filter(self, text=None, min_len="500", stale=False):
        files = {"results/intervals/picard.interval_list":
                 self.FIXTURE if text is None else text}
        out = self.work / "results/intervals/filtered.interval_list"
        if stale:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text("STALE")
        return self.run_rule(
            "filter_picard_intervals", files=files,
            config={"intervals_min_contig_length": min_len},
        )

    def test_success_filters_short_contigs_and_is_a_shell_rule(self):
        proc, outs, log, shell, _env = self.run_filter()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("python3 scripts/interval_list_tools.py filter", shell)
        self.assertNotIn("scripts =", shell)
        text = (self.work / outs[0]).read_text()
        self.assertIn("@SQ\tSN:chr2\tLN:100", text)
        self.assertIn("chr1\t1\t1000", text)
        self.assertNotIn("chr2\t1\t100", text)
        self.assertIn("Retained 1 of 2 interval(s)", (self.work / log).read_text())

    def test_min_length_zero_copies_all(self):
        proc, outs, _log, _shell, _env = self.run_filter(min_len="0")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual((self.work / outs[0]).read_text(), self.FIXTURE)

    def test_removing_all_intervals_and_malformed_input_fail_closed(self):
        proc, outs, log, _shell, _env = self.run_filter(min_len="2000", stale=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        self.assertIn("removed all intervals", (self.work / log).read_text())
        bad = "@HD\tVN:1.6\nchr1\t1\t1000\t+\tinterval_1\n"
        proc, outs, log, _shell, _env = self.run_filter(text=bad, stale=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        self.assertIn("no @SQ LN entry", (self.work / log).read_text())
        (self.work / "results/intervals/picard.interval_list").unlink()
        proc, outs, _log, _shell, _env = self.run_rule(
            "filter_picard_intervals", files={},
            config={"intervals_min_contig_length": "0"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())


class IntervalsGatkBranchTest(RuleCase):
    REF = [
        "results/reference/my_organism.fa.gz",
        "results/reference/my_organism.fa.gz.fai",
        "results/reference/my_organism.dict",
    ]

    def _seed(self):
        return {
            "results/reference/my_organism.fa.gz": "dummy",
            "results/reference/my_organism.fa.gz.fai": "chr1\t1000\t6\t60\t61\n",
            "results/reference/my_organism.dict": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "results/bams/merged/sample1.bam": "dummy",
            "results/bams/merged/sample1.bam.csi": "dummy",
        }

    def test_interval_gatk_chain_end_to_end_success(self):
        self._seed()
        proc, outs, _log, _shell, _env = self.run_rule("picard_intervals")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue((self.work / outs[0]).is_file())
        proc, outs, _log, _shell, _env = self.run_rule(
            "filter_picard_intervals", config={"intervals_min_contig_length": "500"}
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        filtered = (self.work / outs[0]).read_text()
        self.assertIn("chr1\t1\t1000", filtered)
        self.assertNotIn("chr2\t1\t100", filtered)
        proc, _outs, _log, _shell, _env = self.run_rule(
            "create_gvcf_intervals", outputs=[],
            config={"intervals_scatter_count": "1"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        interval_file = self.work / "results/intervals/gvcf/sample1/0000-scattered.interval_list"
        self.assertTrue(interval_file.is_file())
        proc, outs, _log, _shell, _env = self.run_rule(
            "gatk_haplotypecaller_interval",
            inputs=["results/bams/merged/sample1.bam",
                    "results/bams/merged/sample1.bam.csi"] + self.REF
                   + [str(interval_file.relative_to(self.work))],
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        proc, outs, _log, _shell, _env = self.run_rule(
            "concat_interval_gvcfs", inputs=[outs[0]],
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)

    def test_interval_gatk_chain_fails_closed(self):
        self._seed()
        proc, _outs, _log, _shell, _env = self.run_rule("picard_intervals")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        proc, outs, _log, _shell, _env = self.run_rule(
            "filter_picard_intervals", config={"intervals_min_contig_length": "2000"}
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        # restore filtered list then fail the per-interval caller clearly
        self.write("results/intervals/filtered.interval_list",
                   FilterPicardIntervalsTest.FIXTURE)
        proc, _outs, _log, _shell, _env = self.run_rule(
            "create_gvcf_intervals", outputs=[],
            config={"intervals_scatter_count": "1"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in ("results/interval_gvcfs/sample1/0000.g.vcf.gz",
                    "results/interval_gvcfs/sample1/0000.g.vcf.gz.tbi"):
            self.write(rel, "STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "gatk_haplotypecaller_interval",
            inputs=["results/bams/merged/sample1.bam",
                    "results/bams/merged/sample1.bam.csi"] + self.REF
                   + ["results/intervals/gvcf/sample1/0000-scattered.interval_list"],
            extra_env={"STUB_FAIL": "gatk:HaplotypeCaller"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists(), rel)


class LongPathRulesTest(RuleCase):
    REF = [
        "results/reference/my_organism.fa.gz",
        "results/reference/my_organism.fa.gz.fai",
        "results/reference/my_organism.dict",
    ]

    def test_gatk_haplotypecaller_long_family_success_failure(self):
        cases = [
            ("gatk_haplotypecaller_long", "results/bams/merged"),
            ("gatk_haplotypecaller_markdup_long", "results/bams/markdup"),
            ("gatk_haplotypecaller_external_long", "results/bams/input"),
        ]
        for rule, bamdir in cases:
            with self.subTest(rule=rule):
                files = {f"{bamdir}/sample1.bam": "dummy",
                         f"{bamdir}/sample1.bam.csi": "dummy",
                         **{p: "dummy" for p in self.REF}}
                proc, outs, _log, _shell, _env = self.run_rule(rule, files=files)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                for rel in outs:
                    (self.work / rel).write_text("STALE")
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, extra_env={"STUB_FAIL": "gatk:HaplotypeCaller"}
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)

    def test_variant_filtration_long_success_failure(self):
        files = {
            "results/vcfs/work/raw.vcf": "dummy",
            "results/vcfs/work/raw.vcf.idx": "dummy",
            **{p: "dummy" for p in self.REF},
        }
        proc, outs, _log, _shell, _env = self.run_rule("variant_filtration_long", files=files)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        for rel in outs:
            (self.work / rel).write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule(
            "variant_filtration_long", files=files,
            extra_env={"STUB_FAIL": "gatk:VariantFiltration"},
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists(), rel)

    def test_compress_and_archive_rules_success_failure(self):
        cases = {
            "archive_gatk_gvcf": {
                "results/gvcfs/work/sample1.g.vcf": "dummy",
                "results/gvcfs/work/sample1.g.vcf.idx": "dummy",
            },
            "archive_gatk_gvcf_markdup": {
                "results/gvcfs/work/sample1.g.vcf": "dummy",
                "results/gvcfs/work/sample1.g.vcf.idx": "dummy",
            },
            "archive_gatk_gvcf_external": {
                "results/gvcfs/work/sample1.g.vcf": "dummy",
                "results/gvcfs/work/sample1.g.vcf.idx": "dummy",
            },
            "archive_deepvariant_gvcf": {
                "results/deepvariant/sample1.g.vcf": "dummy",
            },
            "compress_joint_raw_vcf": {
                "results/vcfs/work/raw.vcf": "dummy",
                "results/vcfs/work/raw.vcf.idx": "dummy",
            },
            "compress_filtered_vcf": {
                "results/vcfs/work/filtered.vcf": "dummy",
                "results/vcfs/work/filtered.vcf.idx": "dummy",
            },
            "compress_interval_raw_vcf": {
                "results/vcfs/work/raw.vcf": "dummy",
                "results/vcfs/work/raw.vcf.idx": "dummy",
            },
        }
        for rule, files in cases.items():
            with self.subTest(rule=rule):
                proc, outs, _log, _shell, _env = self.run_rule(rule, files=files)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                for rel in outs:
                    (self.work / rel).write_text("STALE")
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, extra_env={"STUB_FAIL": "bcftools:index"}
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)

    def test_postprocess_long_twins_success_failure(self):
        cases = [
            ("postprocess_basic_filter_long",
             {"results/vcfs/raw.vcf.gz": "dummy",
              "results/postprocess/include_samples.txt": "sample1\n"},
             "bcftools:+fill-tags"),
            ("postprocess_strict_filter_long",
             {"results/postprocess/callable_sites_filtered.bed": "chr1\t1\t100\n",
              "results/postprocess/basic.vcf.gz": "dummy",
              "results/postprocess/basic.vcf.gz.csi": "dummy"},
             "bcftools:view"),
            ("postprocess_subset_indels_long",
             {"results/postprocess/filtered.vcf.gz": "dummy",
              "results/postprocess/filtered.vcf.gz.csi": "dummy"},
             "bcftools:view"),
            ("postprocess_subset_snps_long",
             {"results/postprocess/filtered.vcf.gz": "dummy",
              "results/postprocess/filtered.vcf.gz.csi": "dummy"},
             "bcftools:view"),
            ("postprocess_drop_indel_snps_long",
             {"results/postprocess/clean_snps_prefilter.vcf.gz": "dummy",
              "results/postprocess/clean_snps_prefilter.vcf.gz.csi": "dummy"},
             "bcftools:query"),
        ]
        for rule, files, fail in cases:
            with self.subTest(rule=rule):
                extra_env = {"STUB_QUERY_LINES": "1"}
                if rule == "postprocess_drop_indel_snps_long":
                    extra_env = {"STUB_QUERY_LINES": "1"}
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, extra_env=extra_env,
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                for rel in outs:
                    (self.work / rel).write_text("STALE")
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, extra_env={**extra_env, "STUB_FAIL": fail},
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)

    def test_deepvariant_long_rules(self):
        cases = [
            ("deepvariant_call_long", "results/bams/merged"),
            ("deepvariant_call_markdup_long", "results/bams/markdup"),
            ("deepvariant_call_external_long", "results/bams/input"),
        ]
        for rule, bamdir in cases:
            with self.subTest(rule=rule):
                files = {f"{bamdir}/sample1.bam": "dummy",
                         f"{bamdir}/sample1.bam.csi": "dummy",
                         **{p: "dummy" for p in self.REF}}
                proc, outs, _log, _shell, _env = self.run_rule(rule, files=files)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                for rel in outs:
                    (self.work / rel).write_text("STALE")
                proc, outs, _log, _shell, _env = self.run_rule(
                    rule, files=files, extra_env={"STUB_FAIL": "run_deepvariant"}
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)

if __name__ == "__main__":
    unittest.main(verbosity=2)
