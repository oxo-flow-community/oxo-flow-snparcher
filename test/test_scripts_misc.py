#!/usr/bin/env python3
"""Executed unit tests for the DeepVariant boundary, mapfile and QC metrics scripts."""
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402

ROOT = H.ROOT
DV_TOOLS = ROOT / "envs" / "_tools" / "deepvariant_1_10_0"


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class DeepVariantCliTest(unittest.TestCase):
    def setUp(self):
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        self.cli = load_module(DV_TOOLS / "deepvariant_1_10_0" / "cli.py", "dv_cli_test")

    def tearDown(self):
        self.tmp_obj.cleanup()

    def test_glibc_guard_fail_fast_boundaries(self):
        cli = self.cli
        for libc, ver, expected in (
            ("glibc", "2.28", (2, 28)),
            ("glibc", "2.33", (2, 33)),
            ("glibc", "2.34", (2, 34)),
            ("glibc", "2.35", (2, 35)),
            ("musl", "1.2", None),
            ("libc", "", None),
        ):
            with self.subTest(libc=libc, ver=ver), \
                    mock.patch("platform.libc_ver", return_value=(libc, ver)):
                self.assertEqual(cli._glibc_version(), expected)
                if expected is not None and expected < (2, 34):
                    with self.assertRaises(SystemExit) as ctx:
                        cli._require_glibc234()
                    message = str(ctx.exception)
                    self.assertIn("GLIBC >= 2.34", message)
                    self.assertIn("%d.%d" % expected, message)
                else:
                    cli._require_glibc234()  # must not raise

    def test_extract_zip_rejects_traversal_and_absolute_paths(self):
        for evil in ("../evil.txt", "/tmp/evil.txt", "a/../../evil.txt"):
            with self.subTest(evil=evil):
                zpath = self.tmp / "evil.zip"
                with zipfile.ZipFile(zpath, "w") as zf:
                    zf.writestr(evil, "bad")
                with self.assertRaises(RuntimeError):
                    self.cli._extract_zip(str(zpath), str(self.tmp / "dest"))
                self.assertFalse((self.tmp / "evil.txt").exists())

    def test_extract_zip_preserves_symlinks_and_modes(self):
        zpath = self.tmp / "ok.zip"
        info = zipfile.ZipInfo("pkg/run.sh")
        info.external_attr = (0o755 << 16)
        link = zipfile.ZipInfo("pkg/link")
        link.external_attr = ((0o120777) << 16)
        with zipfile.ZipFile(zpath, "w") as zf:
            zf.writestr(info, "#!/bin/sh\n")
            zf.writestr(link, "run.sh")
        dest = self.tmp / "dest"
        self.cli._extract_zip(str(zpath), str(dest))
        self.assertEqual(os.stat(dest / "pkg/run.sh").st_mode & 0o777, 0o755)
        self.assertTrue(os.path.islink(dest / "pkg/link"))
        self.assertEqual(os.readlink(dest / "pkg/link"), "run.sh")

    def test_run_zipapp_uses_sys_executable_and_runtime_env(self):
        data_bin = self.tmp / "data" / "bin"
        data_bin.mkdir(parents=True)
        out = self.tmp / "observed.json"
        zip_path = data_bin / "make_examples.zip"
        main_code = (
            "import json, os, sys\n"
            "json.dump({'argv': sys.argv, 'env': {k: os.environ.get(k) for k in "
            "('PYTHONPATH','RUNFILES_DIR','PYTHONSAFEPATH','TF_USE_LEGACY_KERAS',"
            "'LD_LIBRARY_PATH')}}, open(os.environ['DV_TEST_OUT'], 'w'))\n"
            "raise SystemExit(7)\n"
        )
        with zipfile.ZipFile(zip_path, "w") as zf:
            zf.writestr("__main__.py", "main_rel_path='pkg/main.py'\npython_imports='pkg'\n")
            zf.writestr("runfiles/pkg/main.py", main_code)
        old_data = self.cli._DATA_DIR
        old_argv = sys.argv
        try:
            self.cli._DATA_DIR = str(self.tmp / "data")
            sys.argv = ["make_examples", "--flag", "value"]
            with mock.patch.dict(os.environ, {"DV_TEST_OUT": str(out)}, clear=False):
                os.environ.pop("TF_USE_LEGACY_KERAS", None)
                with self.assertRaises(SystemExit) as ctx:
                    self.cli._run_zipapp("make_examples")
            self.assertEqual(ctx.exception.code, 7)
        finally:
            self.cli._DATA_DIR = old_data
            sys.argv = old_argv
        observed = json.loads(out.read_text())
        self.assertEqual(observed["argv"][1:], ["--flag", "value"])
        self.assertEqual(observed["env"]["PYTHONSAFEPATH"], "1")
        self.assertEqual(observed["env"]["TF_USE_LEGACY_KERAS"], "1")
        self.assertIn("runfiles", observed["env"]["PYTHONPATH"])
        self.assertTrue(observed["env"]["LD_LIBRARY_PATH"].startswith(os.path.join(sys.prefix, "lib")))

    def test_native_so_triggers_glibc_guard_before_extraction(self):
        data_bin = self.tmp / "data" / "bin"
        data_bin.mkdir(parents=True)
        with zipfile.ZipFile(data_bin / "make_examples.zip", "w") as zf:
            zf.writestr("__main__.py", "main_rel_path='pkg/main.py'\n")
            zf.writestr("pkg/_message.so", b"native")
        old_data = self.cli._DATA_DIR
        try:
            self.cli._DATA_DIR = str(self.tmp / "data")
            with mock.patch("platform.libc_ver", return_value=("glibc", "2.28")):
                with self.assertRaises(SystemExit) as ctx:
                    self.cli._run_zipapp("make_examples")
            self.assertIn("GLIBC >= 2.34", str(ctx.exception))
        finally:
            self.cli._DATA_DIR = old_data

    def test_missing_zip_and_bad_stub_messages(self):
        old_data = self.cli._DATA_DIR
        try:
            self.cli._DATA_DIR = str(self.tmp / "none")
            with self.assertRaises(SystemExit) as ctx:
                self.cli._run_zipapp("make_examples")
            self.assertIn("missing bundled binary", str(ctx.exception))
            data_bin = self.tmp / "bad" / "bin"
            data_bin.mkdir(parents=True)
            with zipfile.ZipFile(data_bin / "make_examples.zip", "w") as zf:
                zf.writestr("__main__.py", "# no main_rel_path\n")
            self.cli._DATA_DIR = str(self.tmp / "bad")
            with self.assertRaises(SystemExit) as ctx:
                self.cli._run_zipapp("make_examples")
            self.assertIn("cannot locate main_rel_path", str(ctx.exception))
        finally:
            self.cli._DATA_DIR = old_data

    def test_artifacts_manifest_is_immutable_and_checksummed(self):
        manifest = json.loads(
            (DV_TOOLS / "deepvariant_1_10_0" / "artifacts.json").read_text()
        )
        self.assertEqual(manifest["version"], "1.10.0")
        paths = set()
        for obj in manifest["objects"]:
            self.assertEqual(obj["url"], obj["url"])
            self.assertIn("generation=" + str(obj["generation"]), obj["url"])
            self.assertIn("storage.googleapis.com/deepvariant/", obj["url"])
            self.assertRegex(obj["md5"], r"^[A-Za-z0-9+/]{22}==$")
            self.assertGreater(obj["size"], 0)
            self.assertNotIn(obj["path"], paths)
            paths.add(obj["path"])
        self.assertIn("bin/make_examples.zip", paths)
        self.assertIn("bin/call_variants.zip", paths)
        self.assertIn("bin/postprocess_variants.zip", paths)
        self.assertTrue(any(p.startswith("models/") and p.endswith("saved_model.pb") for p in paths))


class MapfileAndMetricsScriptsTest(unittest.TestCase):
    def test_write_joint_gvcf_mapfile_prefers_plain_work_vcf(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            out = tmp / "map.txt"
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "write_joint_gvcf_mapfile.py"), str(out),
                 "results/gvcfs/a.g.vcf.gz", "results/gvcfs/a.g.vcf.gz.tbi",
                 "results/gvcfs/work/a.g.vcf", "results/gvcfs/work/a.g.vcf.idx",
                 "results/gvcfs/b.g.vcf.gz", "results/gvcfs/b.g.vcf.gz.csi"],
                capture_output=True, text=True,
            )
            self.assertEqual(p.returncode, 0, p.stderr)
            lines = out.read_text().splitlines()
            self.assertEqual(lines[0], "a\tresults/gvcfs/work/a.g.vcf")
            self.assertEqual(lines[1], "b\tresults/gvcfs/b.g.vcf.gz")

    def test_collect_fastp_and_combine_numeric(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "u1.json").write_text(json.dumps({
                "summary": {"before_filtering": {"total_reads": 100},
                            "after_filtering": {"total_reads": 90}}}))
            (tmp / "u2.json").write_text(json.dumps({
                "summary": {"before_filtering": {"total_reads": 50},
                            "after_filtering": {"total_reads": 40}}}))
            sample_json = tmp / "sample1.json"
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "collect_fastp_stats.py"),
                 str(tmp / "u1.json"), str(tmp / "u2.json"), str(sample_json)],
                capture_output=True, text=True,
            )
            self.assertEqual(p.returncode, 0, p.stderr)
            data = json.loads(sample_json.read_text())
            self.assertEqual(data["summary"]["before_filtering"]["total_reads"], 150)
            self.assertEqual(data["summary"]["after_filtering"]["total_reads"], 130)

            (tmp / "fastp").mkdir()
            (tmp / "bam").mkdir()
            fastp = tmp / "fastp" / "sample1.json"
            fastp.write_text(sample_json.read_text())
            bam1 = tmp / "bam" / "sample1.json"
            bam1.write_text(json.dumps({
                "sample": "sample1", "total_reads": 100, "num_mapped": 98,
                "percent_mapped": 98.0, "num_duplicates": 2, "percent_duplicates": 2.0,
                "percent_properly_paired": 96.0, "mean_depth": 10.5, "covered_bases": 900}))
            bam2 = tmp / "bam" / "sample2.json"
            bam2.write_text(json.dumps({
                "sample": "sample2", "total_reads": 50, "num_mapped": 50,
                "percent_mapped": 100.0, "num_duplicates": 0, "percent_duplicates": 0.0,
                "percent_properly_paired": None, "mean_depth": 5.0, "covered_bases": 500}))
            report = tmp / "qc_report.tsv"
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "combine_qc_metrics.py"),
                 str(tmp / "gvcf" / "gvcf1.json"), str(fastp), str(bam1), str(bam2),
                 str(report)],
                capture_output=True, text=True,
            )
            self.assertEqual(p.returncode, 0, p.stderr)
            rows = report.read_text().splitlines()
            self.assertEqual(rows[0].split("\t")[0], "sample")
            by_sample = {row.split("\t")[0]: row.split("\t") for row in rows[1:]}
            self.assertEqual(by_sample["sample1"][1:4], ["150", "130", "0.8667"])
            self.assertEqual(by_sample["sample1"][4:], ["100", "98.00", "2", "2.00", "96.00", "10.50", "900"])
            self.assertEqual(by_sample["sample2"][1:4], ["NA", "NA", "NA"])
            self.assertEqual(by_sample["sample2"][8], "NA")
            # collect_fastp_stats must reject an empty input list rather than
            # silently emitting a zero-read JSON.
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "collect_fastp_stats.py"),
                 str(sample_json)],
                capture_output=True, text=True,
            )
            self.assertNotEqual(p.returncode, 0)


class LibraryAccessionSelectionTest(unittest.TestCase):
    SCRIPT = ROOT / "scripts" / "select_library_accession.sh"

    def run_select(self, library_ids, accessions, library):
        return subprocess.run(
            ["bash", str(self.SCRIPT), library_ids, accessions, library],
            capture_output=True, text=True,
        )

    def test_selects_per_library_accession_and_rejects_mismatches(self):
        p = self.run_select("u1,u2", "SRR111,SRR222", "u1")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.strip(), "SRR111")
        p = self.run_select("u1,u2", "SRR111,SRR222", "u2")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.strip(), "SRR222")
        p = self.run_select("u1", "SRR111", "u1")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.strip(), "SRR111")
        for args in (("u1,u2", "SRR111", "u1"),
                     ("u1,u2", "SRR111,SRR222", "u3"),
                     ("", "SRR111", "u1")):
            with self.subTest(args=args):
                p = self.run_select(*args)
                self.assertNotEqual(p.returncode, 0)
                self.assertIn("ERROR:", p.stderr)

    def test_rejects_explicit_duplicate_accessions(self):
        for args in (("u1,u2", "SRR111,SRR111", "u1"),
                     ("u1, u2", "SRR111, SRR111", "u2")):
            with self.subTest(args=args):
                p = self.run_select(*args)
                self.assertNotEqual(p.returncode, 0)
                self.assertIn("duplicate accession", p.stderr)
                self.assertIn("SRR111", p.stderr)

    def test_accepts_whitespace_and_toml_array_library_ids(self):
        for libids in ("u1 u2", '["u1", "u2"]'):
            with self.subTest(libids=libids):
                p = self.run_select(libids, "SRR111,SRR222", "u2")
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertEqual(p.stdout.strip(), "SRR222")
                p = self.run_select(libids, "SRR111,SRR222", "u1")
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertEqual(p.stdout.strip(), "SRR111")


class ReadmeDeviationTest(unittest.TestCase):
    def test_deviation_5_reflects_bam_only_and_gvcf_plan_behavior(self):
        text = (ROOT / "README.md").read_text()
        self.assertNotIn("For bam/gvcf cohorts the expands fail at plan time", text)
        self.assertNotIn("results/fastp/{sample}/{sample}/u1.json", text)
        self.assertIn("bam-only groups produce only the BAM JSON", text)
        self.assertIn("bam-only groups from `mosdepth_external`", text)
        self.assertIn("Pure gvcf cohorts have no fastp/BAM-QC or depth producer", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
