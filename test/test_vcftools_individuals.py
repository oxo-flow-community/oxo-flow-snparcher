#!/usr/bin/env python3
"""Executed failure/zero/branch/numeric tests for scripts/vcftools_individuals.py."""
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402

SCRIPT = H.ROOT / "scripts" / "vcftools_individuals.py"


class VcftoolsIndividualsTest(unittest.TestCase):
    def setUp(self):
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        self.work = H.make_workdir(self.tmp)
        self.env = H.make_stub_env(self.tmp)
        self.vcf = self.work / "raw.vcf.gz"
        self.outs = {
            "depth": self.work / "results/qc/individuals.idepth",
            "miss": self.work / "results/qc/individuals.imiss",
            "samps": self.work / "results/qc/individuals.samps.txt",
            "summ": self.work / "results/qc/individuals.FILTER.summary",
            "het": self.work / "results/qc/individuals.het",
        }
        self.log = self.work / "logs/qc/vcftools_individuals.txt"
        for p in list(self.outs.values()) + [self.log]:
            p.parent.mkdir(parents=True, exist_ok=True)
        self.write_vcf()

    def tearDown(self):
        self.tmp_obj.cleanup()

    def write_vcf(self, samples=("sample1", "sample2", "sample3"), formats=("GT", "DP"),
                  records=None, header_only=False, no_samples=False):
        if records is None:
            records = [
                "chr1\t10\t.\tA\tG\t50\t.\t.\tGT:DP\t0/1:10\t0/1:0.5\t0/1:2.0",
                "chr1\t20\t.\tC\tT\t50\t.\t.\tGT:DP\t0/1:30\t0/1:1.5\t0/1:3.0",
            ]
        if no_samples:
            lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=1000>",
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
            text = "\n".join(lines) + "\n"
        elif header_only:
            text = H.make_vcf_text(samples, formats=formats, records=())
        else:
            text = H.make_vcf_text(samples, formats=formats, records=records)
        with gzip.open(self.vcf, "wt") as handle:
            handle.write(text)

    def run_script(self, min_depth="2", extra_env=None):
        env = dict(self.env)
        if extra_env:
            env.update(extra_env)
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.vcf), str(self.work / "results/qc/individuals"),
             str(min_depth), str(self.log), str(self.outs["depth"]), str(self.outs["miss"]),
             str(self.outs["samps"]), str(self.outs["summ"]), str(self.outs["het"])],
            cwd=str(self.work), env=env, capture_output=True, text=True, timeout=60,
        )

    def assert_no_outputs(self):
        for name, path in self.outs.items():
            self.assertFalse(path.exists(), f"stale/partial output remained: {name}")

    def test_dp_success_numeric_filter_and_files(self):
        proc = self.run_script(
            min_depth="2",
            extra_env={"STUB_VCFTOOLS_DEPTHS": '{"sample1": 10.0, "sample2": 0.5, "sample3": 2.0}'},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.outs["samps"].read_text().splitlines(), ["sample1"])
        # 2.0 is not > min_depth 2 (strict threshold, upstream semantics)
        depth = self.outs["depth"].read_text().splitlines()
        self.assertEqual(depth[0], "INDV\tN_SITES\tMEAN_DEPTH")
        by_sample = {l.split("\t")[0]: l.split("\t")[2] for l in depth[1:]}
        self.assertEqual(by_sample["sample1"], "10")
        self.assertEqual(by_sample["sample2"], "0.5")
        self.assertEqual(by_sample["sample3"], "2")
        self.assertIn("INDV", self.outs["miss"].read_text().splitlines()[0])
        self.assertIn("INDV", self.outs["het"].read_text().splitlines()[0])
        self.assertIn("FILTER\tN_VARIANTS", self.outs["summ"].read_text().splitlines()[0])
        self.assertIn("FORMAT/DP found", self.log.read_text())
        flags = [c["flag"] for c in H.stub_invocations(self.tmp, "vcftools")]
        self.assertEqual(flags, ["--FILTER-summary", "--depth", "--het", "--missing-indv"])

    def test_dp_all_samples_filtered_fails_loudly(self):
        proc = self.run_script(
            min_depth="2",
            extra_env={"STUB_VCFTOOLS_DEPTHS": '{"sample1": 1.0, "sample2": 1.0, "sample3": 1.0}'},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("removed all 3 samples", proc.stderr)
        self.assert_no_outputs()

    def test_dp_zero_variants_retains_all_samples_with_na_depths(self):
        self.write_vcf(formats=("GT", "DP"), header_only=True)
        proc = self.run_script(min_depth="2", extra_env={"STUB_VCFTOOLS_DEPTH_NAN": "1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            self.outs["samps"].read_text().splitlines(), ["sample1", "sample2", "sample3"]
        )
        depth = self.outs["depth"].read_text()
        self.assertEqual(depth.count("NA"), 3)
        self.assertIn("No finite per-sample SNP depth values", self.log.read_text())

    def test_ad_path_computes_summed_allele_mean_and_filters(self):
        self.write_vcf(
            formats=("GT", "AD"),
            records=[
                "chr1\t10\t.\tA\tG\t50\t.\t.\tGT:AD\t0/1:2,1\t0/1:1,0\t0/1:.",
                "chr1\t20\t.\tC\tT\t50\t.\t.\tGT:AD\t0/1:4,0\t0/1:1,0\t0/1:.",
            ],
        )
        proc = self.run_script(min_depth="2")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.outs["samps"].read_text().splitlines(), ["sample1"])
        depth = {l.split("\t")[0]: l.split("\t")[2] for l in self.outs["depth"].read_text().splitlines()[1:]}
        self.assertEqual(depth["sample1"], "3.5")
        self.assertEqual(depth["sample2"], "1")
        self.assertEqual(depth["sample3"], "NA")
        log = self.log.read_text()
        self.assertIn("FORMAT/AD found", log)
        self.assertNotIn("No finite per-sample SNP depth", log)
        flags = [c["flag"] for c in H.stub_invocations(self.tmp, "vcftools")]
        self.assertEqual(flags, ["--FILTER-summary", "--het", "--missing-indv"])

    def test_no_dp_or_ad_path_writes_na_and_retains_all(self):
        self.write_vcf(formats=("GT",), records=[
            "chr1\t10\t.\tA\tG\t50\t.\t.\tGT\t0/1\t0/1\t0/1",
        ])
        proc = self.run_script(min_depth="2")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.outs["samps"].read_text().splitlines(),
                         ["sample1", "sample2", "sample3"])
        self.assertEqual(self.outs["depth"].read_text().count("NA"), 3)
        self.assertIn("FORMAT/DP and FORMAT/AD absent", self.log.read_text())

    def test_ad_and_dp_prefers_dp_and_runs_vcftools_depth(self):
        self.write_vcf(
            formats=("GT", "DP", "AD"),
            records=[
                "chr1\t10\t.\tA\tG\t50\t.\t.\tGT:DP:AD\t0/1:4:2,2\t0/1:0:1,0\t0/1:3:1,2",
                "chr1\t20\t.\tC\tT\t50\t.\t.\tGT:DP:AD\t0/1:6:5,1\t0/1:1:1,0\t0/1:5:2,2",
            ],
        )
        proc = self.run_script(
            min_depth="2",
            extra_env={"STUB_VCFTOOLS_DEPTHS": '{"sample1": 5.0, "sample2": 0.5, "sample3": 4.0}'},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        log = self.log.read_text()
        self.assertIn("FORMAT/DP found", log)
        self.assertNotIn("FORMAT/AD found", log)
        flags = [c["flag"] for c in H.stub_invocations(self.tmp, "vcftools")]
        self.assertIn("--depth", flags)
        depth = {l.split("\t")[0]: l.split("\t")[2]
                 for l in self.outs["depth"].read_text().splitlines()[1:]}
        self.assertEqual(depth, {"sample1": "5", "sample2": "0.5", "sample3": "4"})
        self.assertEqual(self.outs["samps"].read_text().splitlines(), ["sample1", "sample3"])

    def test_zero_variant_ad_and_gt_only_vcfs_are_legitimate(self):
        for formats, expected_log in (
            (("GT", "AD"), "FORMAT/AD found"),
            (("GT",), "FORMAT/DP and FORMAT/AD absent"),
        ):
            with self.subTest(formats=formats):
                self.write_vcf(formats=formats, header_only=True)
                proc = self.run_script(min_depth="2")
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(
                    self.outs["samps"].read_text().splitlines(),
                    ["sample1", "sample2", "sample3"],
                )
                self.assertEqual(self.outs["depth"].read_text().count("NA"), 3)
                self.assertIn(expected_log, self.log.read_text())

    def test_zero_sample_vcf_fails_explicitly(self):
        self.write_vcf(no_samples=True)
        proc = self.run_script()
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("zero sample columns", proc.stderr)
        self.assert_no_outputs()
        self.assertEqual(H.stub_invocations(self.tmp, "vcftools"), [])

    def test_each_tool_failure_fails_loudly_without_outputs(self):
        for flag in ("--FILTER-summary", "--depth", "--het", "--missing-indv"):
            with self.subTest(flag=flag):
                for p in self.outs.values():
                    p.write_text("STALE")
                proc = self.run_script(extra_env={"STUB_FAIL": f"vcftools:{flag}"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(flag, proc.stderr)
                self.assertIn("exit status 1", proc.stderr)
                self.assert_no_outputs()
                # remove invocation log for the next subtest
                log = self.tmp / "stub_log" / "vcftools.jsonl"
                if log.exists():
                    log.unlink()

    def test_each_missing_or_empty_tool_output_is_rejected(self):
        cases = [
            ("--FILTER-summary", "STUB_VCFTOOLS_MISSING_OUTPUT", "--FILTER-summary"),
            ("--FILTER-summary", "STUB_VCFTOOLS_EMPTY_OUTPUT", "--FILTER-summary"),
            ("--depth", "STUB_VCFTOOLS_MISSING_OUTPUT", "--depth"),
            ("--depth", "STUB_VCFTOOLS_EMPTY_OUTPUT", "--depth"),
            ("--het", "STUB_VCFTOOLS_MISSING_OUTPUT", "--het"),
            ("--het", "STUB_VCFTOOLS_EMPTY_OUTPUT", "--het"),
            ("--missing-indv", "STUB_VCFTOOLS_MISSING_OUTPUT", "--missing-indv"),
            ("--missing-indv", "STUB_VCFTOOLS_EMPTY_OUTPUT", "--missing-indv"),
        ]
        for flag, var, envflag in cases:
            with self.subTest(flag=flag, var=var):
                for p in self.outs.values():
                    p.write_text("STALE")
                proc = self.run_script(extra_env={var: envflag})
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(flag, proc.stderr)
                self.assertIn("did not produce a non-empty output", proc.stderr)
                self.assert_no_outputs()

    def test_rerun_clears_stale_on_failure_and_replaces_on_success(self):
        for p in self.outs.values():
            p.write_text("STALE")
        bad = self.run_script(extra_env={"STUB_FAIL": "vcftools:--het"})
        self.assertNotEqual(bad.returncode, 0)
        self.assert_no_outputs()
        good = self.run_script(
            extra_env={"STUB_VCFTOOLS_DEPTHS": '{"sample1": 10.0, "sample2": 5.0, "sample3": 3.0}'}
        )
        self.assertEqual(good.returncode, 0, good.stderr)
        self.assertEqual(self.outs["samps"].read_text().splitlines(),
                         ["sample1", "sample2", "sample3"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
