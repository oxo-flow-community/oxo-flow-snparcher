#!/usr/bin/env python3
"""Executed boundary-stub tests for the core fixed rule shells."""
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402


class RuleCase(unittest.TestCase):
    def setUp(self):
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        self.work = H.make_workdir(self.tmp)
        self.env = H.make_stub_env(self.tmp)
        scripts = self.work / "scripts"
        if not scripts.exists():
            scripts.symlink_to(H.ROOT / "scripts")

    def tearDown(self):
        self.tmp_obj.cleanup()

    def write(self, rel, content, binary=False):
        path = self.work / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        if binary:
            path.write_bytes(content)
        else:
            path.write_text(content)
        return path

    def run_rule(self, name, *, config=None, files=None, extra_env=None,
                 sample="sample1", library="u1", outputs=None, inputs=None,
                 meta=None, input_type="fastq", accession="SRR000001"):
        log_dir = self.tmp / "stub_log"
        if log_dir.exists():
            for p in log_dir.glob("*.jsonl"):
                p.unlink()
        if files:
            for rel, content in files.items():
                if isinstance(content, bytes):
                    self.write(rel, content, binary=True)
                else:
                    self.write(rel, content)
        shell, ins, outs, log = H.render_rule(
            name, config=config, sample=sample, library=library,
            outputs=outputs, inputs=inputs, meta=meta, input_type=input_type,
            accession=accession,
        )
        H.ensure_parents(self.work, outs + ([log] if log else []))
        env = dict(self.env)
        if extra_env:
            env.update(extra_env)
        proc = H.run_shell(shell, self.work, env)
        return proc, outs, log, shell, env


class PrepareReferenceTest(RuleCase):
    def run_prepare(self, source, extra_env=None, config=None):
        cfg = {"reference_source": source}
        if config:
            cfg.update(config)
        (self.work / "refs").mkdir(parents=True, exist_ok=True)
        files = {"refs/source.fa": ">chr1\nACGTACGT\n"}
        with gzip.open(self.work / "refs/source.fa.gz", "wb") as handle:
            handle.write(b">chr1\nACGTACGT\n")
        return self.run_rule("prepare_reference", config=cfg, files=files,
                             extra_env=extra_env)

    def test_plain_source_success_and_provenance_log(self):
        proc, outs, log, shell, env = self.run_prepare("refs/source.fa")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / outs[0]
        self.assertTrue(out.is_file() and out.stat().st_size > 0)
        with gzip.open(out, "rt") as handle:
            self.assertEqual(handle.read(), ">chr1\nACGTACGT\n")
        text = (self.work / log).read_text()
        self.assertIn("reference_source=refs/source.fa", text)
        calls = H.stub_invocations(self.tmp, "bgzip")
        self.assertEqual([c["argv"][0] for c in calls], ["-c", "-t"])

    def test_gz_source_success(self):
        proc, outs, log, shell, env = self.run_prepare("refs/source.fa.gz")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with gzip.open(self.work / outs[0], "rt") as handle:
            self.assertEqual(handle.read(), ">chr1\nACGTACGT\n")
        self.assertEqual(len(H.stub_invocations(self.tmp, "gunzip")), 1)

    def test_gunzip_failure_is_not_masked_and_clears_stale(self):
        out = self.work / "results/reference/my_organism.fa.gz"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("STALE")
        proc, outs, log, _shell, _env = self.run_prepare(
            "refs/source.fa.gz", extra_env={"STUB_FAIL": "gunzip"}
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        self.assertIn("gunzip failed", proc.stderr + (self.work / log).read_text())

    def test_bgzip_failure_clears_stale(self):
        out = self.work / "results/reference/my_organism.fa.gz"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("STALE")
        proc, _outs, _log, _shell, _env = self.run_prepare(
            "refs/source.fa", extra_env={"STUB_FAIL": "bgzip"}
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_non_fasta_and_header_only_sources_fail(self):
        self.write("refs/bad.fa", "not fasta\n")
        proc, outs, _log, _shell, _env = self.run_prepare("refs/bad.fa")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("not a non-empty FASTA", proc.stderr)
        self.assertFalse((self.work / outs[0]).exists())
        self.write("refs/empty.fa", ">chr1\n")
        proc, outs, _log, _shell, _env = self.run_prepare("refs/empty.fa")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("no sequence data", proc.stderr)
        self.assertFalse((self.work / outs[0]).exists())

    def test_missing_source_fails(self):
        proc, outs, log, _shell, _env = self.run_prepare("refs/missing.fa")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("does not exist", proc.stderr)
        self.assertFalse((self.work / outs[0]).exists())


class ResolveLongContigModeTest(RuleCase):
    FAI = "results/reference/my_organism.fa.gz.fai"

    def run_resolve(self, mode, fai_text="chr1\t1000\t6\t60\t61\n",
                    extra_env=None):
        files = {self.FAI: fai_text} if fai_text is not None else {}
        return self.run_rule(
            "resolve_long_contig_mode",
            config={"long_contig_mode": mode}, files=files, extra_env=extra_env,
        )

    def test_true_and_false_write_long_and_short_and_clear_legacy_flags(self):
        ref = self.work / "results/reference"
        for mode, expected, logmsg in (
            ("true", "LONG", "mode=explicit-true"),
            ("false", "SHORT", "mode=explicit-false"),
        ):
            with self.subTest(mode=mode):
                ref.mkdir(parents=True, exist_ok=True)
                long_flag = ref / ".long_contig.flag"
                short_flag = ref / ".short_contig.flag"
                long_flag.write_text("stale")
                short_flag.write_text("stale")
                out = ref / "my_organism.contig_mode.txt"
                out.write_text("STALE")
                proc, outs, log, _shell, _env = self.run_resolve(mode)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual((self.work / outs[0]).read_text().strip(), expected)
                self.assertIn(logmsg, (self.work / log).read_text())
                self.assertFalse(long_flag.exists())
                self.assertFalse(short_flag.exists())

    def test_auto_and_invalid_fail_fast_with_explicit_guidance(self):
        for mode in ("auto", "foo", "TRUE", "True", "0", ""):
            with self.subTest(mode=mode):
                ref = self.work / "results/reference"
                ref.mkdir(parents=True, exist_ok=True)
                long_flag = ref / ".long_contig.flag"
                short_flag = ref / ".short_contig.flag"
                long_flag.write_text("stale")
                short_flag.write_text("stale")
                out = ref / "my_organism.contig_mode.txt"
                out.write_text("STALE")
                proc, outs, log, _shell, _env = self.run_resolve(mode)
                self.assertNotEqual(proc.returncode, 0)
                text = proc.stderr + (self.work / log).read_text()
                self.assertIn("long_contig_mode", text)
                self.assertIn("1627", text)
                self.assertIn("long_contig_mode=false", text)
                self.assertIn("long_contig_mode=true", text)
                self.assertFalse(out.exists())
                self.assertFalse(long_flag.exists())
                self.assertFalse(short_flag.exists())


class ValidateLongContigModeTest(RuleCase):
    def test_guard_fails_with_explicit_config_type_message(self):
        proc, _outs, log, _shell, _env = self.run_rule("validate_long_contig_mode")
        self.assertNotEqual(proc.returncode, 0)
        text = proc.stderr + (self.work / log).read_text()
        self.assertIn("long_contig_mode", text)
        self.assertIn("auto", text)
        self.assertIn("1627", text)
        self.assertIn("TOML boolean", text)
        self.assertIn("lists, tables", text)
        self.assertIn("long_contig_mode=false", text)
        self.assertIn("long_contig_mode=true", text)


class BwaMemTest(RuleCase):
    INPUTS = [
        "results/filtered_fastqs/sample1/sample1/u1_1.fastq.gz",
        "results/filtered_fastqs/sample1/sample1/u1_2.fastq.gz",
        "results/reference/my_organism.fa.gz",
        "results/reference/my_organism.fa.gz.fai",
        "results/reference/my_organism.dict",
    ]

    def run_bwa(self, *, library="u1", extra_env=None, stale=False):
        files = {p: "dummy" for p in self.INPUTS}
        if library != "u1":
            files = {
                "results/filtered_fastqs/sample1/sample1/{0}_1.fastq.gz".format(library): "dummy",
                "results/filtered_fastqs/sample1/sample1/{0}_2.fastq.gz".format(library): "dummy",
                **{p: "dummy" for p in self.INPUTS[2:]},
            }
        out = self.work / "results/bams/raw/sample1/sample1/{0}.bam".format(library)
        if stale:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text("STALE")
        return self.run_rule("bwa_mem", library=library, files=files, extra_env=extra_env)

    def test_rg_library_label_single_and_multi_library(self):
        for library in ("u1", "u2"):
            with self.subTest(library=library):
                proc, outs, _log, shell, _env = self.run_bwa(library=library)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn(f"LB:{library}", shell)
                self.assertIn(f"ID:sample1.{library}", shell)
                self.assertIn("SM:sample1", shell)
                calls = H.stub_invocations(self.tmp, "bwa")
                rg = next(a for a in calls[-1]["argv"] if a.startswith("@RG"))
                self.assertIn(f"LB:{library}", rg)
                self.assertIn(f"ID:sample1.{library}", rg)
                self.assertIn("SM:sample1", rg)
                out = self.work / outs[0]
                self.assertTrue(out.is_file() and out.stat().st_size > 0)
                self.assertIn("@HD", out.read_text())
                self.assertIn("@SQ", out.read_text())
                self.assertIn("@RG", out.read_text())
                log = self.tmp / "stub_log" / "bwa.jsonl"
                if log.exists():
                    log.unlink()

    def test_bwa_failure_is_not_masked_and_clears_stale(self):
        for extra in ({"STUB_FAIL": "bwa:mem"}, {"STUB_BWA_PARTIAL": "1"}):
            with self.subTest(extra=extra):
                proc, outs, _log, _shell, _env = self.run_bwa(extra_env=extra, stale=True)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())

    def test_bwa_complete_valid_stream_then_failure_needs_pipefail(self):
        # bwa emits a full valid @HD/@SQ/@RG header + read, then exits 1.
        # Only pipefail makes the pipeline fail; without it samtools sort
        # succeeds and every output check would pass.
        proc, outs, _log, shell, _env = self.run_bwa(
            extra_env={"STUB_BWA_FULL_THEN_FAIL": "1"}, stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        bwa_calls = H.stub_invocations(self.tmp, "bwa")
        self.assertEqual(len(bwa_calls), 1)
        self.assertTrue(shell.lstrip().startswith("set -euo pipefail"))

    def test_samtools_failure_and_empty_output_fail_closed(self):
        cases = [
            {"STUB_FAIL": "samtools:sort"},
            {"STUB_SAMTOOLS_SORT_ALWAYS_EMPTY": "1"},
            {"STUB_FAIL": "samtools:quickcheck"},
        ]
        for extra in cases:
            with self.subTest(extra=extra):
                proc, outs, _log, _shell, _env = self.run_bwa(extra_env=extra, stale=True)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse((self.work / outs[0]).exists())


class FastpMultiLibraryTest(RuleCase):
    def write_fastq(self, rel, tag, reads=1):
        lines = []
        for i in range(reads):
            lines += [f"@{tag}.{i}", "ACGT", "+", "IIII"]
        path = self.work / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, "wt") as handle:
            handle.write("\n".join(lines) + "\n")

    def test_multi_library_uses_distinct_per_library_reads(self):
        # Two libraries in one sample: each fastp instance must consume its
        # own raw/<sample>_<library> pair, even when the legacy per-sample
        # files also exist. Distinct read counts propagate to the JSONs.
        self.write_fastq("raw/sample1_u1_1.fastq.gz", "u1-R1", 1)
        self.write_fastq("raw/sample1_u1_2.fastq.gz", "u1-R2", 1)
        self.write_fastq("raw/sample1_u2_1.fastq.gz", "u2-R1", 2)
        self.write_fastq("raw/sample1_u2_2.fastq.gz", "u2-R2", 2)
        self.write_fastq("raw/sample1_1.fastq.gz", "legacy-R1", 9)
        self.write_fastq("raw/sample1_2.fastq.gz", "legacy-R2", 9)
        cfg = {"library_ids": "u1,u2"}
        proc1, outs1, _log1, _shell1, _env1 = self.run_rule(
            "fastp", config=cfg, library="u1")
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        ctx_u1 = self.work / outs1[0]
        argv1 = H.stub_invocations(self.tmp, "fastp")[-1]["argv"]
        self.assertEqual(argv1[argv1.index("--in1") + 1],
                         "raw/sample1_u1_1.fastq.gz")
        proc2, outs2, _log2, _shell2, _env2 = self.run_rule(
            "fastp", config=cfg, library="u2")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        argv2 = H.stub_invocations(self.tmp, "fastp")[-1]["argv"]
        self.assertEqual(argv2[argv2.index("--in1") + 1],
                         "raw/sample1_u2_1.fastq.gz")
        ctx_u2 = self.work / outs2[0]
        with gzip.open(ctx_u1, "rt") as handle:
            text1 = handle.read()
        with gzip.open(ctx_u2, "rt") as handle:
            text2 = handle.read()
        self.assertIn("@u1-R1.0", text1)
        self.assertIn("@u2-R1.0", text2)
        self.assertNotIn("legacy", text1 + text2)
        self.assertEqual(json.loads((self.work / outs1[2]).read_text())
                         ["summary"]["after_filtering"]["total_reads"], 1)
        self.assertEqual(json.loads((self.work / outs2[2]).read_text())
                         ["summary"]["after_filtering"]["total_reads"], 2)

    def test_single_library_legacy_path_still_works(self):
        self.write_fastq("raw/sample1_1.fastq.gz", "legacy-R1", 1)
        self.write_fastq("raw/sample1_2.fastq.gz", "legacy-R2", 1)
        proc, outs, _log, _shell, _env = self.run_rule("fastp")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        argv = H.stub_invocations(self.tmp, "fastp")[-1]["argv"]
        self.assertEqual(argv[argv.index("--in1") + 1], "raw/sample1_1.fastq.gz")
        self.assertTrue((self.work / outs[0]).is_file())

    def test_single_library_partial_per_library_pair_fails_closed_not_legacy(self):
        # A single-library cohort with a partial (or one-empty) per-library
        # pair must fail closed instead of silently falling back to the
        # legacy pair and masking the broken per-library input.
        self.write_fastq("raw/sample1_1.fastq.gz", "legacy-R1", 1)
        self.write_fastq("raw/sample1_2.fastq.gz", "legacy-R2", 1)
        cases = (
            {"raw/sample1_u1_1.fastq.gz": "partial-R1"},
            {"raw/sample1_u1_2.fastq.gz": "partial-R2"},
            {"raw/sample1_u1_1.fastq.gz": "partial-R1",
             "raw/sample1_u1_2.fastq.gz": None},  # present but empty
        )
        for case in cases:
            with self.subTest(case=sorted(case)):
                shutil.rmtree(self.work / "raw", ignore_errors=True)
                self.write_fastq("raw/sample1_1.fastq.gz", "legacy-R1", 1)
                self.write_fastq("raw/sample1_2.fastq.gz", "legacy-R2", 1)
                for rel, tag in case.items():
                    if tag is None:
                        path = self.work / rel
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_bytes(b"")
                    else:
                        self.write_fastq(rel, tag, 1)
                proc, outs, log, _shell, _env = self.run_rule("fastp", library="u1")
                self.assertNotEqual(proc.returncode, 0)
                text = proc.stderr + (self.work / log).read_text()
                self.assertIn("incomplete or empty per-library FASTQ pair", text)
                self.assertIn("refusing to fall back to legacy", text)
                self.assertFalse((self.work / outs[0]).exists())
                self.assertFalse(H.stub_invocations(self.tmp, "fastp"))

    def test_multi_library_legacy_pair_fails_closed_no_duplicate_reads(self):
        self.write_fastq("raw/sample1_1.fastq.gz", "legacy-R1", 1)
        self.write_fastq("raw/sample1_2.fastq.gz", "legacy-R2", 1)
        cfg = {"library_ids": "u1,u2"}
        proc, outs, log, shell, _env = self.run_rule(
            "fastp", config=cfg, library="u2")
        self.assertNotEqual(proc.returncode, 0)
        text = proc.stderr + (self.work / log).read_text()
        self.assertIn("no complete FASTQ pair", text)
        self.assertIn("library_ids has one entry", text)
        self.assertIn("raw/sample1_u2_1.fastq.gz", shell)
        self.assertFalse((self.work / outs[0]).exists())
        self.assertFalse(H.stub_invocations(self.tmp, "fastp"))

    def test_missing_mate_stale_cleanup_and_no_output_fail_closed(self):
        self.write_fastq("raw/sample1_u1_1.fastq.gz", "u1-R1", 1)
        stale = self.work / "results/filtered_fastqs/sample1/sample1/u1_1.fastq.gz"
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE")
        proc, outs, _log, _shell, _env = self.run_rule("fastp", library="u1")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / outs[0]).exists())
        self.assertFalse(stale.exists())
        self.write_fastq("raw/sample1_u1_2.fastq.gz", "u1-R2", 1)
        proc, outs, _log, _shell, _env = self.run_rule(
            "fastp", library="u1", extra_env={"STUB_FASTP_NO_OUTPUT": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("did not produce non-empty output", proc.stderr)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())


class DownloadSraMultiLibraryTest(RuleCase):
    def run_sra(self, library, accession, config=None, extra_env=None):
        env = {"STUB_FAIL": "prefetch"}
        if extra_env:
            env.update(extra_env)
        return self.run_rule(
            "download_sra", library=library, accession=accession,
            config=config or {"library_ids": "u1,u2"}, extra_env=env,
        )

    def run_sra_prefetch(self, library, accession, config=None, extra_env=None):
        return self.run_rule(
            "download_sra", library=library, accession=accession,
            config=config or {"library_ids": "u1,u2"}, extra_env=extra_env,
        )

    def test_each_library_downloads_its_own_accession_and_output_path(self):
        proc1, outs1, log1, _shell1, _env1 = self.run_sra("u1", "SRR111,SRR222")
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        self.assertTrue((self.work / outs1[0]).is_file())
        self.assertTrue((self.work / outs1[1]).is_file())
        self.assertIn("accession=SRR111 library=u1", (self.work / log1).read_text())
        with gzip.open(self.work / outs1[0], "rt") as handle:
            text1 = handle.read()
        self.assertIn("@SRR111_1.fastq.gz", text1)
        calls1 = H.stub_invocations(self.tmp, "ffq")
        self.assertEqual([c["argv"][-1] for c in calls1], ["SRR111"])

        proc2, outs2, log2, _shell2, _env2 = self.run_sra("u2", "SRR111,SRR222")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("accession=SRR222 library=u2", (self.work / log2).read_text())
        with gzip.open(self.work / outs2[0], "rt") as handle:
            text2 = handle.read()
        self.assertIn("@SRR222_1.fastq.gz", text2)
        self.assertNotEqual(outs1[0], outs2[0])
        self.assertNotEqual(text1, text2)
        calls2 = H.stub_invocations(self.tmp, "ffq")
        self.assertEqual([c["argv"][-1] for c in calls2], ["SRR222"])

    def test_accession_count_mismatch_fails_closed_and_clears_stale(self):
        stale = self.work / "results/fastqs/sample1/sample1/u1/u1_1.fastq.gz"
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE")
        proc, outs, log, _shell, _env = self.run_sra("u1", "SRR111")
        self.assertNotEqual(proc.returncode, 0)
        text = proc.stderr + (self.work / log).read_text()
        self.assertIn("could not resolve accession", text)
        self.assertIn("provide one accession per library", text)
        self.assertFalse((self.work / outs[0]).exists())
        self.assertFalse(H.stub_invocations(self.tmp, "ffq"))

    def test_prefetch_fasterq_path_uses_per_library_accession(self):
        for library, accession in (("u1", "SRR111"), ("u2", "SRR222")):
            with self.subTest(library=library):
                proc, outs, log, _shell, _env = self.run_sra_prefetch(
                    library, "SRR111,SRR222")
                self.assertEqual(proc.returncode, 0, proc.stderr)
                prefetch = H.stub_invocations(self.tmp, "prefetch")
                self.assertEqual(len(prefetch), 1, prefetch)
                pargv = prefetch[0]["argv"]
                self.assertEqual(pargv[-1], accession)
                self.assertIn(f"/sra_{accession}_work_", pargv[pargv.index("-O") + 1])
                fasterq = H.stub_invocations(self.tmp, "fasterq-dump")
                self.assertEqual(len(fasterq), 1, fasterq)
                fargv = fasterq[0]["argv"]
                self.assertTrue(fargv[0].endswith(f"/{accession}/{accession}.sra"), fargv)
                self.assertIn(f"/sra_{accession}_work_", fargv[0])
                self.assertEqual(
                    fargv[fargv.index("-O") + 1],
                    f"results/fastqs/sample1/sample1/{library}/{accession}_extract",
                )
                info = H.stub_invocations(self.tmp, "vdb-dump")
                self.assertEqual(len(info), 1, info)
                self.assertTrue(info[0]["argv"][-1].endswith(
                    f"/{accession}/{accession}.sra"))
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                with gzip.open(self.work / outs[0], "rt") as handle:
                    r1 = handle.read()
                with gzip.open(self.work / outs[1], "rt") as handle:
                    r2 = handle.read()
                self.assertIn(f"@{accession}.spot0/1", r1)
                self.assertIn(f"@{accession}.spot1/1", r1)
                self.assertIn(f"@{accession}.spot0/2", r2)
                other = "SRR222" if accession == "SRR111" else "SRR111"
                self.assertNotIn(other, r1 + r2)
                log_text = (self.work / log).read_text()
                self.assertIn(f"accession={accession} library={library}", log_text)
                self.assertIn("emitted: r1=2 r2=2", log_text)
                self.assertIn(
                    "completeness: emitted=4 expected=4 (fasterq-dump reads-written)",
                    log_text,
                )
                self.assertNotIn("Prefetch failed, trying ENA", log_text)

    def test_prefetch_sam_dump_path_uses_per_library_accession(self):
        for library, accession in (("u1", "SRR111"), ("u2", "SRR222")):
            with self.subTest(library=library):
                proc, outs, log, _shell, _env = self.run_sra_prefetch(
                    library, "SRR111,SRR222",
                    extra_env={"STUB_SRA_ALIGNED": "1"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                prefetch = H.stub_invocations(self.tmp, "prefetch")
                self.assertEqual([c["argv"][-1] for c in prefetch], [accession])
                sam = H.stub_invocations(self.tmp, "sam-dump")
                self.assertEqual(len(sam), 1, sam)
                sra_path = sam[0]["argv"][-1]
                self.assertTrue(sra_path.endswith(f"/{accession}/{accession}.sra"), sra_path)
                self.assertIn(f"/sra_{accession}_work_", sra_path)
                vdb = H.stub_invocations(self.tmp, "vdb-dump")
                self.assertEqual(len(vdb), 2, vdb)
                self.assertIn("--info", vdb[0]["argv"])
                self.assertEqual(vdb[1]["argv"][-1], sra_path)
                samtools = H.stub_invocations(self.tmp, "samtools")
                subs = [c["argv"][0] for c in samtools]
                self.assertIn("collate", subs)
                self.assertIn("fastq", subs)
                for rel in outs:
                    self.assertTrue((self.work / rel).is_file(), rel)
                with gzip.open(self.work / outs[0], "rt") as handle:
                    r1 = handle.read()
                with gzip.open(self.work / outs[1], "rt") as handle:
                    r2 = handle.read()
                self.assertIn(f"@{accession}_spot1/1", r1)
                self.assertIn(f"@{accession}_spot1/2", r2)
                other = "SRR222" if accession == "SRR111" else "SRR111"
                self.assertNotIn(other, r1 + r2)
                log_text = (self.work / log).read_text()
                self.assertIn(f"accession={accession} library={library}", log_text)
                self.assertIn("emitted: r1=1 r2=1", log_text)
                self.assertIn(
                    "completeness: emitted=2 expected=2 (archive census)", log_text)
                self.assertIn("discarded: 0 singleton reads", log_text)
                self.assertNotIn("Prefetch failed, trying ENA", log_text)


class MarkdupLibraryTest(RuleCase):
    INPUT = "results/bams/library/sample1/sample1/u1.bam"

    def run_markdup(self, extra_env=None, stale=False):
        out = self.work / "results/bams/library_markdup/sample1/sample1/u1.bam"
        if stale:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text("STALE")
            Path(str(out) + ".bai").write_text("STALE")
        return self.run_rule(
            "markdup_library", files={self.INPUT: "dummy-bam"}, extra_env=extra_env
        )

    def test_success_publishes_bam_only_and_validates_bai(self):
        proc, outs, _log, _shell, _env = self.run_markdup()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / outs[0]
        self.assertTrue(out.is_file() and out.stat().st_size > 0)
        self.assertFalse(Path(str(out) + ".bai").exists())
        self.assertIn("@HD", out.read_text())
        self.assertEqual(len(H.stub_invocations(self.tmp, "sambamba")), 1)
        sam = H.stub_invocations(self.tmp, "samtools")
        subs = [c["argv"][0] for c in sam]
        self.assertIn("quickcheck", subs)
        self.assertIn("idxstats", subs)

    def test_sambamba_failure_clears_stale_bam_and_bai(self):
        proc, outs, _log, _shell, _env = self.run_markdup(
            extra_env={"STUB_FAIL": "sambamba:markdup"}, stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        out = self.work / outs[0]
        self.assertFalse(out.exists())
        self.assertFalse(Path(str(out) + ".bai").exists())

    def test_missing_output_missing_bai_and_corrupt_bai_fail_closed(self):
        cases = [
            {"STUB_SAMBAMBA_NO_OUTPUT": "1"},
            {"STUB_SAMBAMBA_NO_BAI": "1"},
            {"STUB_SAMBAMBA_CORRUPT_BAI": "1"},
            {"STUB_FAIL": "samtools:quickcheck"},
        ]
        for extra in cases:
            with self.subTest(extra=extra):
                proc, outs, _log, _shell, _env = self.run_markdup(extra_env=extra, stale=True)
                self.assertNotEqual(proc.returncode, 0)
                out = self.work / outs[0]
                self.assertFalse(out.exists())
                self.assertFalse(Path(str(out) + ".bai").exists())


class QcSubsampleSnpsTest(RuleCase):
    INPUTS = [
        "results/vcfs/raw.vcf.gz",
        "results/qc/individuals.samps.txt",
        "results/reference/my_organism.fa.gz.fai",
    ]

    def run_subsample(self, *, query_lines="100000", exclude="", extra_env=None,
                      extra_config=None, stale=False):
        files = {p: "dummy" for p in self.INPUTS}
        outputs = [
            "results/qc/filtered.vcf.gz",
            "results/qc/pruned.vcf.gz",
            "results/qc/snpqc.txt",
        ]
        if stale:
            for rel in outputs:
                p = self.work / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE")
        cfg = {"qc_exclude_scaffolds": exclude}
        if extra_config:
            cfg.update(extra_config)
        env = {"STUB_QUERY_LINES": str(query_lines)}
        if extra_env:
            env.update(extra_env)
        return self.run_rule("qc_subsample_snps", config=cfg, files=files,
                             extra_env=env)

    def test_short_branch_uses_copy_and_writes_outputs(self):
        proc, outs, log, _shell, _env = self.run_subsample(query_lines=100000)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file(), rel)
        calls = H.stub_invocations(self.tmp, "bcftools")
        subs = [c["argv"][0] for c in calls]
        self.assertNotIn("+prune", subs)
        self.assertGreaterEqual(subs.count("view"), 3)  # first, filtered, copy
        self.assertEqual(subs.count("query"), 2)

    def test_prune_branch_numeric_window_and_seed(self):
        for sites, want_window in ((200000, "2"), (250007, "2"), (300000, "3")):
            with self.subTest(sites=sites):
                proc, outs, _log, _shell, _env = self.run_subsample(query_lines=sites)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                prune = [c for c in H.stub_invocations(self.tmp, "bcftools")
                         if c["argv"][0] == "+prune"]
                self.assertEqual(len(prune), 1)
                argv = prune[0]["argv"]
                self.assertEqual(argv[argv.index("-w") + 1], want_window)
                self.assertEqual(argv[argv.index("--random-seed") + 1], "42")
                self.assertEqual(argv[argv.index("-N") + 1], "rand")
                log = self.tmp / "stub_log" / "bcftools.jsonl"
                if log.exists():
                    log.unlink()

    def test_boundary_199999_is_copy_200000_is_prune(self):
        for sites, should_prune in ((199999, False), (200000, True)):
            with self.subTest(sites=sites):
                proc, _outs, _log, _shell, _env = self.run_subsample(query_lines=sites)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                subs = [c["argv"][0] for c in H.stub_invocations(self.tmp, "bcftools")]
                self.assertEqual("+prune" in subs, should_prune)
                log = self.tmp / "stub_log" / "bcftools.jsonl"
                if log.exists():
                    log.unlink()

    def test_exclude_scaffold_token_quoting_and_no_eval_injection(self):
        proc, _outs, _log, _shell, _env = self.run_subsample(
            exclude="chrM, chrY,", query_lines=100000
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        views = [c["argv"] for c in H.stub_invocations(self.tmp, "bcftools")
                 if c["argv"][0] == "view"]
        matching = [argv for argv in views if "-t" in argv]
        self.assertEqual(len(matching), 1)
        self.assertEqual(matching[0][matching[0].index("-t") + 1], "^chrM,chrY")
        log = self.tmp / "stub_log" / "bcftools.jsonl"
        log.unlink()
        proc, _outs, _log, _shell, _env = self.run_subsample(
            exclude=";touch pwned", query_lines=100000
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertFalse((self.work / "pwned").exists())
        self.assertFalse((self.tmp / "pwned").exists())
        views = [c["argv"] for c in H.stub_invocations(self.tmp, "bcftools")
                 if c["argv"][0] == "view"]
        self.assertTrue(any("^;touchpwned" in argv for argv in views))
        # the injected text stays one literal argument, never split into tokens
        self.assertFalse(any(arg == ";" for argv in views for arg in argv))

    def test_pipeline_stage_failures_fail_closed_and_clear_stale(self):
        cases = [
            {"STUB_FAIL": "bcftools:+fill-tags"},
            {"STUB_FAIL": "bcftools:-v"},
            {"STUB_FAIL": "bcftools:index"},
            {"STUB_FAIL": "bcftools:query"},
        ]
        for extra in cases:
            with self.subTest(extra=extra):
                proc, outs, _log, _shell, _env = self.run_subsample(
                    query_lines="100000", extra_env=extra, stale=True
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertFalse((self.work / rel).exists(), rel)
                log = self.tmp / "stub_log" / "bcftools.jsonl"
                if log.exists():
                    log.unlink()
        proc, outs, _log, _shell, _env = self.run_subsample(
            query_lines="200000", extra_env={"STUB_FAIL": "bcftools:+prune"}, stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertFalse((self.work / rel).exists())

    def test_rerun_replaces_stale_outputs(self):
        proc, outs, _log, _shell, _env = self.run_subsample(stale=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in outs:
            self.assertTrue((self.work / rel).is_file())
            self.assertNotEqual((self.work / rel).read_bytes(), b"STALE")


class QcPlinkTest(RuleCase):
    INPUTS = ["results/qc/plink_input.vcf.gz", "results/qc/plink_input.vcf.gz.csi"]
    OUTPUTS = [
        "results/qc/plink.bed", "results/qc/plink.bim", "results/qc/plink.fam",
        "results/qc/plink.eigenvec", "results/qc/plink.eigenval",
        "results/qc/plink.dist", "results/qc/plink.dist.id", "results/qc/plink.king",
    ]

    def run_plink(self, *, n="4", config=None, extra_env=None, stale=False):
        files = {p: "dummy" for p in self.INPUTS}
        cfg = {"qc_max_sample_missingness": "0.49", "qc_pca_dims": "10"}
        if config:
            cfg.update(config)
        if stale:
            for rel in self.OUTPUTS:
                p = self.work / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE")
        env = {"STUB_PLINK_SAMPLES": n}
        if extra_env:
            env.update(extra_env)
        return self.run_rule("qc_plink", config=cfg, files=files, extra_env=env)

    def test_numeric_pca_cap_and_grm_maf_floor(self):
        cases = [
            ("4", "10", "3", "0.125001"),
            ("12", "10", "10", "0.072169"),
            ("6", "4", "4", "0.102063"),
        ]
        for n, dims, want_pcs, want_maf in cases:
            with self.subTest(n=n, dims=dims):
                proc, outs, _log, _shell, _env = self.run_plink(
                    n=n, config={"qc_pca_dims": dims}
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for rel in self.OUTPUTS:
                    self.assertTrue((self.work / rel).is_file(), rel)
                calls = H.stub_invocations(self.tmp, "plink2")
                self.assertEqual(len(calls), 2)
                self.assertIn("--mind", calls[0]["argv"])
                self.assertEqual(calls[0]["argv"][calls[0]["argv"].index("--mind") + 1], "0.49")
                pca_argv = calls[1]["argv"]
                self.assertEqual(pca_argv[pca_argv.index("--pca") + 1], want_pcs)
                self.assertEqual(pca_argv[pca_argv.index("--grm-maf") + 1], want_maf)
                log = self.tmp / "stub_log" / "plink2.jsonl"
                if log.exists():
                    log.unlink()

    def test_locale_independent_grm_maf(self):
        proc, _outs, _log, _shell, _env = self.run_plink(
            n="4", extra_env={"LC_ALL": "de_DE.UTF-8", "LANG": "de_DE.UTF-8"}
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        argv = H.stub_invocations(self.tmp, "plink2")[1]["argv"]
        self.assertEqual(argv[argv.index("--grm-maf") + 1], "0.125001")

    def test_three_sample_floor_fails_and_clears_stale(self):
        proc, _outs, log, _shell, _env = self.run_plink(n="2", stale=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("QC needs at least 3 samples", proc.stderr)
        for rel in self.OUTPUTS:
            self.assertFalse((self.work / rel).exists(), rel)

    def test_plink_failures_fail_closed_and_clear_stale(self):
        for extra in ({"STUB_FAIL": "plink2:--make-bed"},
                      {"STUB_FAIL": "plink2:--pca"},
                      {"STUB_FAIL": "plink:--distance"}):
            with self.subTest(extra=extra):
                proc, _outs, _log, _shell, _env = self.run_plink(
                    extra_env=extra, stale=True
                )
                self.assertNotEqual(proc.returncode, 0)
                for rel in self.OUTPUTS:
                    self.assertFalse((self.work / rel).exists(), rel)
                log = self.tmp / "stub_log" / "plink2.jsonl"
                if log.exists():
                    log.unlink()


class QcAdmixtureTest(RuleCase):
    INPUTS = ["results/qc/plink.bed", "results/qc/plink.fam", "results/qc/plink.bim_fixed"]

    def run_admix(self, extra_env=None, stale=False):
        files = {self.INPUTS[0]: "BED", self.INPUTS[1]: "FAM", self.INPUTS[2]: "1\t1\t0\t1\tA\tG\n"}
        if stale:
            for rel in ("results/qc/plink.3.Q", "results/qc/plink.2.Q"):
                p = self.work / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE")
        return self.run_rule("qc_admixture", files=files, extra_env=extra_env)

    def test_success_uses_private_work_dir_and_preserves_inputs(self):
        proc, outs, _log, _shell, _env = self.run_admix()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual((self.work / "results/qc/plink.2.Q").read_text(), "Q2\n")
        self.assertEqual((self.work / "results/qc/plink.3.Q").read_text(), "Q3\n")
        self.assertEqual((self.work / self.INPUTS[0]).read_text(), "BED")
        self.assertEqual((self.work / self.INPUTS[1]).read_text(), "FAM")
        calls = H.stub_invocations(self.tmp, "admixture")
        self.assertEqual(len(calls), 2)
        for call in calls:
            self.assertNotIn("results/qc", call["cwd"])
        self.assertFalse((self.work / "results/qc/plink.2.P").exists())

    def test_failure_at_k3_clears_stale_and_writes_no_outputs(self):
        proc, outs, _log, _shell, _env = self.run_admix(
            extra_env={"STUB_FAIL": "admixture:3"}, stale=True
        )
        self.assertNotEqual(proc.returncode, 0)
        for rel in ("results/qc/plink.2.Q", "results/qc/plink.3.Q"):
            self.assertFalse((self.work / rel).exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
