#!/usr/bin/env python3
"""Executed failure/validation/stale tests for scripts/prepare_plink_inputs.py."""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402

ROOT = H.ROOT
SCRIPT = ROOT / "scripts" / "prepare_plink_inputs.py"


class PreparePlinkInputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        self.work = H.make_workdir(self.tmp)
        self.env = H.make_stub_env(self.tmp)
        self.work.mkdir(parents=True, exist_ok=True)
        self.map = self.work / "contig_map.tsv"
        self.map.write_text("original_contig\tplink_contig\tadmixture_id\nchr1\tqcctg1\t1\n")
        self.fai = self.work / "ref.fai"
        self.fai.write_text("chr1\t1000\t6\t60\t61\n")
        self.vcf = self.work / "pruned.vcf.gz"
        text = H.make_vcf_text(("sample1",), records=["chr1\t10\t.\tA\tG\t50\t.\t.\tGT\t0/1"])
        with gzip.open(self.vcf, "wt") as handle:
            handle.write(text)
        self.out_vcf = self.work / "results/qc/plink_input.vcf.gz"
        self.out_idx = self.work / "results/qc/plink_input.vcf.gz.csi"
        self.out_fai = self.work / "results/qc/ref.fai"
        self.log = self.work / "logs/qc/prepare_plink_inputs.txt"
        for p in (self.out_vcf, self.out_idx, self.out_fai, self.log):
            p.parent.mkdir(parents=True, exist_ok=True)

    def tearDown(self):
        self.tmp_obj.cleanup()

    def run_script(self, extra_env=None):
        env = dict(self.env)
        if extra_env:
            env.update(extra_env)
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.vcf), str(self.map), str(self.fai),
             str(self.out_vcf), str(self.out_fai), str(self.log)],
            cwd=str(self.work), env=env, capture_output=True, text=True, timeout=60,
        )

    def test_success_publishes_validated_renamed_outputs(self):
        proc = self.run_script()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.out_vcf.is_file() and self.out_vcf.stat().st_size > 0)
        self.assertTrue(self.out_idx.is_file() and self.out_idx.stat().st_size > 0)
        self.assertTrue(self.out_fai.is_file() and self.out_fai.stat().st_size > 0)
        with gzip.open(self.out_vcf, "rt") as handle:
            payload = handle.read()
        self.assertIn("qcctg1\t10", payload)
        self.assertNotIn("chr1\t10", payload)
        self.assertIn("qcctg1\t1000", self.out_fai.read_text())
        with gzip.open(self.out_idx, "rb") as handle:
            self.assertEqual(handle.read()[:4], b"CSI\x01")
        calls = H.stub_invocations(self.tmp, "bcftools")
        self.assertEqual([c["argv"][0] for c in calls], ["annotate", "index"])
        self.assertIn("-c", calls[1]["argv"])
        self.assertIn("-f", calls[1]["argv"])
        self.assertIn("published outputs", self.log.read_text())

    def test_annotate_failure_fails_clears_stale_and_never_indexes(self):
        for p in (self.out_vcf, self.out_idx, self.out_fai):
            p.write_text("STALE")
        proc = self.run_script({"STUB_FAIL": "bcftools:annotate"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("annotate", proc.stderr)
        self.assertIn("exit status 1", proc.stderr)
        for p in (self.out_vcf, self.out_idx, self.out_fai):
            self.assertFalse(p.exists(), f"stale output survived failure: {p}")
        calls = H.stub_invocations(self.tmp, "bcftools")
        self.assertEqual([c["argv"][0] for c in calls], ["annotate"])
        self.assertIn("ERROR", self.log.read_text())

    def test_index_failure_publishes_nothing(self):
        for p in (self.out_vcf, self.out_idx, self.out_fai):
            p.write_text("STALE")
        proc = self.run_script({"STUB_FAIL": "bcftools:index"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("index", proc.stderr)
        for p in (self.out_vcf, self.out_idx, self.out_fai):
            self.assertFalse(p.exists())
        calls = H.stub_invocations(self.tmp, "bcftools")
        self.assertEqual([c["argv"][0] for c in calls], ["annotate", "index"])

    def test_invalid_annotate_bgzf_fails_validation(self):
        proc = self.run_script({"STUB_BCFTOOLS_INVALID": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("BGZF", proc.stderr)
        self.assertFalse(self.out_vcf.exists())
        self.assertFalse(self.out_idx.exists())
        self.assertFalse(self.out_fai.exists())

    def test_empty_index_fails_csi_validation(self):
        proc = self.run_script({"STUB_BCFTOOLS_INDEX_EMPTY": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("CSI index", proc.stderr)
        self.assertFalse(self.out_vcf.exists())
        self.assertFalse(self.out_idx.exists())

    def test_rerun_replaces_stale_outputs_on_success(self):
        for p in (self.out_vcf, self.out_idx, self.out_fai):
            p.write_text("STALE")
        proc = self.run_script()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with gzip.open(self.out_vcf, "rt") as handle:
            self.assertIn("qcctg1", handle.read())

    def test_missing_contig_map_column_fails(self):
        for header in ("original_contig\tother", "original_contig\tplink_contig"):
            with self.subTest(header=header):
                self.map.write_text(header + "\nchr1\tqcctg1\n")
                proc = self.run_script()
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("admixture_id", proc.stderr)
                self.assertFalse(self.out_vcf.exists())

    def test_malformed_fai_fails(self):
        self.fai.write_text("chr1\t1000\n")
        proc = self.run_script()
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("malformed FAI", proc.stderr)
        self.assertFalse(self.out_vcf.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
