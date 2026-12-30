#!/usr/bin/env python3
"""Executed cluster-path parity tests using engine v0.36.1 + vendored mock SLURM.

The engine's cluster executor evaluates rule `when` gates once at plan time
before any job runs (issue #1627; related #1625), unlike the local executor's dispatch-time
re-check.  These tests execute the actual rule `when` strings and resolve
shell from main.oxoflow through the real cluster path with a mock SLURM
scheduler, proving short/long/archive twins and interval twins never race.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OXO = os.environ.get("OXO", "oxo-flow")
MOCK = str(ROOT / "test" / "mock_scheduler")
WF = tomllib.loads((ROOT / "main.oxoflow").read_text())
RULES = {r["name"]: r for r in WF["rules"]}
RESOLVE = RULES["resolve_long_contig_mode"]
DEFAULT_MODE = json.dumps(WF["config"]["long_contig_mode"])
FAI_SHORT = "chr1\t1000\t6\t60\t61\n"
FAI_LONG = "chr1\t536870912\t6\t60\t61\n"
PROFILE = '''[cluster]
backend = "slurm"
partition = "compute"
max_submitted = 4
poll_interval = "1s"
'''


class ClusterParityTest(unittest.TestCase):
    def setUp(self):
        if not (os.path.isfile(OXO) or shutil.which(OXO)):
            self.skipTest("oxo-flow binary not available (set OXO)")
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        (self.tmp / "profiles").mkdir()
        (self.tmp / "profiles" / "bench-slurm.toml").write_text(PROFILE)
        self.sched = self.tmp / "sched"
        self.env = dict(os.environ)
        self.env["MOCK_SCHEDULER_DIR"] = str(self.sched)
        self.env["PATH"] = MOCK + ":" + self.env.get("PATH", "")

    def tearDown(self):
        if hasattr(self, "tmp_obj"):
            self.tmp_obj.cleanup()

    def _reset(self):
        for name in ("results", "logs", "out", "calls.txt", ".oxo-flow", "sched",
                     "short_calls.txt", "long_calls.txt", "archive_calls.txt"):
            p = self.tmp / name
            if p.is_dir():
                shutil.rmtree(p)
            elif p.exists():
                p.unlink()

    def _set_fai(self, text):
        p = self.tmp / "results/reference/ref.fa.gz.fai"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)

    def _run(self, wf, rerun=False, extra=()):
        cmd = [OXO, "run", "--no-color", "--workdir", str(self.tmp),
               "--profile", "bench-slurm"]
        if rerun:
            cmd.append("--rerun")
        cmd.append(str(self.tmp / wf))
        cmd += list(extra)
        return subprocess.run(cmd, capture_output=True, text=True,
                              timeout=180, env=self.env)

    def _prelude(self, name, mode_literal, sample_block, extra_config=(),
                 intervals_enabled=False, mark_duplicates=False):
        mode = DEFAULT_MODE if mode_literal is None else mode_literal
        parts = [
            "[workflow]", f'name = "{name}"', "[config]",
            'variant_tool = "gatk"',
            f"mark_duplicates = {'true' if mark_duplicates else 'false'}",
            f"intervals_enabled = {'true' if intervals_enabled else 'false'}",
            'reference_name = "ref"', f"long_contig_mode = {mode}",
        ]
        parts.extend(extra_config)
        guard = RULES["validate_long_contig_mode"]
        parts += [
            "[[sample_groups]]", sample_block,
            "[[rules]]", 'name = "validate_long_contig_mode"',
            "input = []", "output = []",
            f"when = {json.dumps(guard['when'])}",
            'log = "logs/validate_long_contig_mode.txt"',
            f"shell = {json.dumps(guard['shell'])}", "",
            "[[rules]]", 'name = "resolve_long_contig_mode"',
            "input = []",
            'output = ["results/reference/ref.contig_mode.txt"]',
            f"when = {json.dumps(RESOLVE['when'])}",
            "depends_on = " + json.dumps(RESOLVE.get("depends_on") or []),
            'log = "logs/resolve_long_contig_mode.txt"',
            f"shell = {json.dumps(RESOLVE['shell'])}", "",
        ]
        return parts

    def _emit_rule(self, parts, name, inputs, outputs, shell):
        rule = RULES[name]
        parts.extend([
            "[[rules]]", f'name = "{name}"',
            "input = " + json.dumps(inputs),
            "output = " + json.dumps(outputs),
            f"when = {json.dumps(rule['when'])}",
            "depends_on = " + json.dumps(rule.get("depends_on") or []),
            'log = ' + json.dumps("logs/" + name + ".txt"),
            f"shell = {json.dumps(shell)}", "",
        ])

    def _write_standard(self, filename, mode_literal):
        parts = self._prelude(
            "cluster_standard", mode_literal,
            'name = "cohort"\nsamples = ["s1"]\n'
            'metadata = { input_type = "fastq", mark_duplicates = "false" }')
        self._emit_rule(
            parts, "gatk_haplotypecaller", [],
            ["results/gvcfs/s1.g.vcf.gz", "results/gvcfs/s1.g.vcf.gz.tbi"],
            "set -euo pipefail\nrm -f results/gvcfs/s1.g.vcf.gz.csi\n"
            "mkdir -p results/gvcfs\nsleep 0.2\n"
            "echo SHORT >> calls.txt\necho SHORT > results/gvcfs/s1.g.vcf.gz\n"
            "echo short-tbi > results/gvcfs/s1.g.vcf.gz.tbi\n")
        self._emit_rule(
            parts, "gatk_haplotypecaller_long", [],
            ["results/gvcfs/work/s1.g.vcf", "results/gvcfs/work/s1.g.vcf.idx"],
            "set -euo pipefail\nmkdir -p results/gvcfs/work\nsleep 0.2\n"
            "echo LONG >> calls.txt\necho LONG > results/gvcfs/work/s1.g.vcf\n"
            "echo long-idx > results/gvcfs/work/s1.g.vcf.idx\n")
        self._emit_rule(
            parts, "archive_gatk_gvcf",
            ["results/gvcfs/work/s1.g.vcf", "results/gvcfs/work/s1.g.vcf.idx"],
            ["results/gvcfs/s1.g.vcf.gz", "results/gvcfs/s1.g.vcf.gz.csi"],
            "set -euo pipefail\nrm -f results/gvcfs/s1.g.vcf.gz.tbi\n"
            "mkdir -p results/gvcfs\nsleep 0.2\n"
            "echo ARCHIVE >> calls.txt\necho ARCHIVE > results/gvcfs/s1.g.vcf.gz\n"
            "echo long-csi > results/gvcfs/s1.g.vcf.gz.csi\n")
        wf = f"{filename}.oxoflow"
        (self.tmp / wf).write_text("\n".join(parts) + "\n")
        self._set_fai(FAI_SHORT)
        return wf

    def _write_external(self, filename, mode_literal):
        parts = self._prelude(
            "cluster_external", mode_literal,
            'name = "ext"\nsamples = ["b1"]\n'
            'metadata = { input_type = "bam", bam_path = "input.bam", '
            'mark_duplicates = "false" }')
        self._emit_rule(
            parts, "gatk_haplotypecaller_external", [],
            ["results/gvcfs/b1.g.vcf.gz", "results/gvcfs/b1.g.vcf.gz.tbi"],
            "set -euo pipefail\nrm -f results/gvcfs/b1.g.vcf.gz.csi\n"
            "mkdir -p results/gvcfs\nsleep 0.2\n"
            "echo EXT_SHORT >> calls.txt\necho EXT_SHORT > results/gvcfs/b1.g.vcf.gz\n"
            "echo short-ext-tbi > results/gvcfs/b1.g.vcf.gz.tbi\n")
        self._emit_rule(
            parts, "gatk_haplotypecaller_external_long", [],
            ["results/gvcfs/work/b1.g.vcf", "results/gvcfs/work/b1.g.vcf.idx"],
            "set -euo pipefail\nmkdir -p results/gvcfs/work\nsleep 0.2\n"
            "echo EXT_LONG >> calls.txt\necho EXT_LONG > results/gvcfs/work/b1.g.vcf\n"
            "echo ext-long-idx > results/gvcfs/work/b1.g.vcf.idx\n")
        self._emit_rule(
            parts, "archive_gatk_gvcf_external",
            ["results/gvcfs/work/b1.g.vcf", "results/gvcfs/work/b1.g.vcf.idx"],
            ["results/gvcfs/b1.g.vcf.gz", "results/gvcfs/b1.g.vcf.gz.csi"],
            "set -euo pipefail\nrm -f results/gvcfs/b1.g.vcf.gz.tbi\n"
            "mkdir -p results/gvcfs\nsleep 0.2\n"
            "echo EXT_ARCHIVE >> calls.txt\necho EXT_ARCHIVE > results/gvcfs/b1.g.vcf.gz\n"
            "echo ext-long-csi > results/gvcfs/b1.g.vcf.gz.csi\n")
        wf = f"{filename}.oxoflow"
        (self.tmp / wf).write_text("\n".join(parts) + "\n")
        self._set_fai(FAI_SHORT)
        return wf

    def _write_intervals(self, filename, mode_literal):
        parts = self._prelude(
            "cluster_intervals", mode_literal,
            'name = "cohort"\nsamples = ["s1"]\n'
            'metadata = { input_type = "fastq", mark_duplicates = "false" }',
            intervals_enabled=True)
        create = RULES["create_gvcf_intervals"]
        parts.extend([
            "[[rules]]", 'name = "create_gvcf_intervals"',
            "input = []",
            'output_pattern = "results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"',
            f"when = {json.dumps(create['when'])}",
            'log = "logs/create_gvcf_intervals.txt"',
            "shell = " + json.dumps(
                "set -euo pipefail\nmkdir -p results/intervals/gvcf/{sample}\n"
                "for i in 0000 0001; do "
                "echo '{}' > results/intervals/gvcf/{sample}/${i}-scattered.interval_list; "
                "done\n"),
            "",
        ])
        short = RULES["gatk_haplotypecaller_interval"]
        long = RULES["gatk_haplotypecaller_interval_long"]
        self._emit_rule(
            parts, "gatk_haplotypecaller_interval",
            ["results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"],
            short["output"],
            'set -euo pipefail\nrm -f "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz.csi"\n'
            'mkdir -p "results/interval_gvcfs/{sample}"\n'
            'echo SP > "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz"\n'
            'echo STBI > "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz.tbi"\n'
            'echo {interval} >> short_calls.txt\n')
        self._emit_rule(
            parts, "gatk_haplotypecaller_interval_long",
            ["results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"],
            long["output"],
            'set -euo pipefail\nmkdir -p "results/interval_gvcfs/{sample}"\n'
            'echo LP > "results/interval_gvcfs/{sample}/{interval}.g.vcf"\n'
            'echo {interval} >> long_calls.txt\n')
        self._emit_rule(
            parts, "concat_interval_gvcfs",
            ["results/interval_gvcfs/{sample}/*.g.vcf.gz"],
            ["results/gvcfs/{sample}.g.vcf.gz", "results/gvcfs/{sample}.g.vcf.gz.tbi"],
            "set -euo pipefail\nrm -f results/gvcfs/{sample}.g.vcf.gz.csi\n"
            "mkdir -p results/gvcfs\n"
            'echo SHORT_CONCAT > "results/gvcfs/{sample}.g.vcf.gz"\n'
            'echo short-tbi > "results/gvcfs/{sample}.g.vcf.gz.tbi"\n')
        self._emit_rule(
            parts, "concat_interval_gvcfs_long",
            ["results/interval_gvcfs/{sample}/*.g.vcf"],
            ["results/gvcfs/work/{sample}.g.vcf", "results/gvcfs/work/{sample}.g.vcf.idx"],
            "set -euo pipefail\nmkdir -p results/gvcfs/work\n"
            'echo LONG_CONCAT > "results/gvcfs/work/{sample}.g.vcf"\n'
            'echo long-idx > "results/gvcfs/work/{sample}.g.vcf.idx"\n')
        self._emit_rule(
            parts, "archive_gatk_gvcf",
            ["results/gvcfs/work/s1.g.vcf", "results/gvcfs/work/s1.g.vcf.idx"],
            ["results/gvcfs/s1.g.vcf.gz", "results/gvcfs/s1.g.vcf.gz.csi"],
            "set -euo pipefail\nrm -f results/gvcfs/s1.g.vcf.gz.tbi\n"
            "mkdir -p results/gvcfs\n"
            "echo INTERVAL_ARCHIVE >> archive_calls.txt\n"
            "echo INTERVAL_ARCHIVE > results/gvcfs/s1.g.vcf.gz\n"
            "echo long-csi > results/gvcfs/s1.g.vcf.gz.csi\n")
        wf = f"{filename}.oxoflow"
        (self.tmp / wf).write_text("\n".join(parts) + "\n")
        self._set_fai(FAI_SHORT)
        return wf

    def _calls(self, name="calls.txt"):
        p = self.tmp / name
        return p.read_text().splitlines() if p.exists() else []

    def _txt(self, rel):
        return (self.tmp / rel).read_text().strip()

    def _error_text(self, proc):
        text = proc.stdout + proc.stderr
        for rel in ("logs/resolve_long_contig_mode.txt",
                    "logs/validate_long_contig_mode.txt"):
            log = self.tmp / rel
            if log.exists():
                text += log.read_text()
        return text

    def _assert_short_state(self, calls, gz="SHORT", tbi="short-tbi",
                            prefix="results/gvcfs/s1"):
        self.assertEqual(calls, ["SHORT"])
        self.assertEqual(self._txt("results/reference/ref.contig_mode.txt"), "SHORT")
        self.assertEqual(self._txt(prefix + ".g.vcf.gz"), gz)
        self.assertEqual(self._txt(prefix + ".g.vcf.gz.tbi"), tbi)
        self.assertFalse((self.tmp / (prefix + ".g.vcf.gz.csi")).exists())
        self.assertFalse((self.tmp / "results/gvcfs/work/s1.g.vcf").exists())

    def _assert_long_state(self, calls):
        self.assertEqual(calls, ["LONG", "ARCHIVE"])
        self.assertEqual(self._txt("results/reference/ref.contig_mode.txt"), "LONG")
        self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz"), "ARCHIVE")
        self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz.csi"), "long-csi")
        self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.tbi").exists())
        self.assertEqual(self._txt("results/gvcfs/work/s1.g.vcf"), "LONG")
        self.assertEqual(self._txt("results/gvcfs/work/s1.g.vcf.idx"), "long-idx")

    def _assert_auto_failed(self, proc):
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self._calls(), [])
        gvcf_dir = self.tmp / "results/gvcfs"
        if gvcf_dir.exists():
            self.assertEqual([p for p in gvcf_dir.rglob("*") if p.is_file()], [])
        self.assertFalse((self.tmp / "results/reference/ref.contig_mode.txt").exists())
        text = self._error_text(proc)
        self.assertIn("auto", text)
        self.assertIn("1627", text)

    def test_cluster_fresh_default_false_true_auto(self):
        cases = [
            (None, "short"), ("false", "short"), ('"false"', "short"),
            ("true", "long"), ('"true"', "long"), ('"auto"', "auto"),
        ]
        for i, (mode, expected) in enumerate(cases):
            with self.subTest(mode=mode):
                self._reset()
                wf = self._write_standard(f"std{i}", mode)
                proc = self._run(wf)
                if expected == "short":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self._assert_short_state(self._calls())
                    self.assertTrue(any(self.sched.rglob("job.sh")))
                elif expected == "long":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self._assert_long_state(self._calls())
                    self.assertTrue(any(self.sched.rglob("job.sh")))
                else:
                    self._assert_auto_failed(proc)

    def test_cluster_auto_fails_fast_no_twins(self):
        self._reset()
        wf = self._write_standard("auto_only", '\"auto\"')
        proc = self._run(wf)
        self._assert_auto_failed(proc)

    def test_cluster_toml_typed_invalid_modes_fail_fast(self):
        literals = ["1", "0", "2", "-1", "1.0", "[]", '["true"]', "{x=1}"]
        for i, literal in enumerate(literals):
            with self.subTest(literal=literal):
                self._reset()
                wf = self._write_standard(f"typed{i}", literal)
                proc = self._run(wf)
                self.assertNotEqual(proc.returncode, 0)
                self.assertEqual(self._calls(), [])
                gvcf_dir = self.tmp / "results/gvcfs"
                if gvcf_dir.exists():
                    self.assertEqual(
                        [p for p in gvcf_dir.rglob("*") if p.is_file()], [])
                self.assertFalse(
                    (self.tmp / "results/reference/ref.contig_mode.txt").exists())
                self.assertTrue(
                    (self.tmp / "logs/validate_long_contig_mode.txt").is_file())
                text = self._error_text(proc)
                self.assertIn("long_contig_mode", text)
                self.assertIn("1627", text)
                self.assertIn("TOML boolean", text)
                self.assertIn("lists, tables", text)

    def test_cluster_rerun_and_reference_flip_wildcard_twins(self):
        for i, (mode, expected) in enumerate((
            ("false", "short"), ("true", "long"), ('"auto"', "auto"),
        )):
            with self.subTest(mode=mode):
                self._reset()
                wf = self._write_standard(f"flip{i}", mode)
                p1 = self._run(wf)
                if expected == "short":
                    self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
                    self._assert_short_state(self._calls())
                elif expected == "long":
                    self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
                    self._assert_long_state(self._calls())
                else:
                    self._assert_auto_failed(p1)
                self._set_fai(FAI_LONG)
                p2 = self._run(wf, rerun=True)
                if expected == "short":
                    self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
                    self.assertEqual(self._calls(), ["SHORT", "SHORT"])
                    self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.csi").exists())
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz"), "SHORT")
                elif expected == "long":
                    self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
                    self.assertEqual(self._calls(), ["LONG", "ARCHIVE", "LONG", "ARCHIVE"])
                    self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.tbi").exists())
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz.csi"), "long-csi")
                else:
                    self._assert_auto_failed(p2)

    def test_cluster_rerun_true_same_mode(self):
        self._reset()
        wf = self._write_standard("rerun_true", "true")
        p1 = self._run(wf)
        self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
        self._assert_long_state(self._calls())
        p2 = self._run(wf, rerun=True)
        self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
        self.assertEqual(self._calls(), ["LONG", "ARCHIVE", "LONG", "ARCHIVE"])
        self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.tbi").exists())

    def test_cluster_external_bam_trio(self):
        cases = [
            (None, "short"), ("false", "short"),
            ("true", "long"), ('"true"', "long"), ('"auto"', "auto"),
        ]
        for i, (mode, expected) in enumerate(cases):
            with self.subTest(mode=mode):
                self._reset()
                wf = self._write_external(f"ext{i}", mode)
                proc = self._run(wf)
                if expected == "short":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self.assertEqual(self._calls(), ["EXT_SHORT"])
                    self.assertEqual(self._txt("results/gvcfs/b1.g.vcf.gz"), "EXT_SHORT")
                    self.assertEqual(self._txt("results/gvcfs/b1.g.vcf.gz.tbi"),
                                     "short-ext-tbi")
                    self.assertFalse((self.tmp / "results/gvcfs/b1.g.vcf.gz.csi").exists())
                    self.assertFalse((self.tmp / "results/gvcfs/work/b1.g.vcf").exists())
                elif expected == "long":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self.assertEqual(self._calls(), ["EXT_LONG", "EXT_ARCHIVE"])
                    self.assertEqual(self._txt("results/gvcfs/b1.g.vcf.gz"),
                                     "EXT_ARCHIVE")
                    self.assertEqual(self._txt("results/gvcfs/b1.g.vcf.gz.csi"),
                                     "ext-long-csi")
                    self.assertFalse((self.tmp / "results/gvcfs/b1.g.vcf.gz.tbi").exists())
                    self.assertEqual(self._txt("results/gvcfs/work/b1.g.vcf"), "EXT_LONG")
                    self.assertEqual(self._txt("results/gvcfs/work/b1.g.vcf.idx"),
                                     "ext-long-idx")
                else:
                    self._assert_auto_failed(proc)

    def test_cluster_intervals_enabled_parity(self):
        for i, (mode, expected) in enumerate((
            (None, "short"), ("false", "short"), ("true", "long"),
            ('"true"', "long"), ('"auto"', "auto"),
        )):
            with self.subTest(mode=mode):
                self._reset()
                wf = self._write_intervals(f"iv{i}", mode)
                proc = self._run(wf)
                if expected == "short":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self.assertEqual(sorted(self._calls("short_calls.txt")), ["0000", "0001"])
                    self.assertEqual(self._calls("long_calls.txt"), [])
                    self.assertEqual(self._calls("archive_calls.txt"), [])
                    for iv in ("0000", "0001"):
                        self.assertEqual(
                            self._txt(f"results/interval_gvcfs/s1/{iv}.g.vcf.gz"), "SP")
                        self.assertEqual(
                            self._txt(f"results/interval_gvcfs/s1/{iv}.g.vcf.gz.tbi"),
                            "STBI")
                        self.assertFalse((self.tmp / f"results/interval_gvcfs/s1/{iv}.g.vcf").exists())
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz"),
                                     "SHORT_CONCAT")
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz.tbi"),
                                     "short-tbi")
                    self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.csi").exists())
                    self.assertFalse((self.tmp / "results/gvcfs/work/s1.g.vcf").exists())
                elif expected == "long":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    self.assertEqual(self._calls("short_calls.txt"), [])
                    self.assertEqual(sorted(self._calls("long_calls.txt")), ["0000", "0001"])
                    self.assertEqual(self._calls("archive_calls.txt"),
                                     ["INTERVAL_ARCHIVE"])
                    for iv in ("0000", "0001"):
                        self.assertEqual(
                            self._txt(f"results/interval_gvcfs/s1/{iv}.g.vcf"), "LP")
                        self.assertFalse((self.tmp / f"results/interval_gvcfs/s1/{iv}.g.vcf.gz").exists())
                    self.assertEqual(
                        self._txt("results/gvcfs/work/s1.g.vcf"), "LONG_CONCAT")
                    self.assertEqual(
                        self._txt("results/gvcfs/work/s1.g.vcf.idx"), "long-idx")
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz"),
                                     "INTERVAL_ARCHIVE")
                    self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz.csi"),
                                     "long-csi")
                    self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.tbi").exists())
                else:
                    self._assert_auto_failed(proc)

    def test_cluster_rerun_mode_switch_cleans_stale_index(self):
        self._reset()
        wf = self._write_standard("mode_switch", None)
        p1 = self._run(wf)
        self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
        self._assert_short_state(self._calls())
        p2 = self._run(wf, rerun=True, extra=["long_contig_mode=true"])
        self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
        self.assertEqual(self._calls(), ["SHORT", "LONG", "ARCHIVE"])
        self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.tbi").exists())
        self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz"), "ARCHIVE")
        self.assertEqual(self._txt("results/gvcfs/s1.g.vcf.gz.csi"), "long-csi")
        self.assertEqual(self._txt("results/gvcfs/work/s1.g.vcf"), "LONG")

    def _write_interval_caller_twins(self, filename, mode_literal, *,
                                     mark_duplicates=False):
        if mark_duplicates:
            sample_block = (
                'name = "cohort"\nsamples = ["s1"]\n'
                'metadata = { input_type = "fastq", '
                'mark_duplicates = "true" }')
        else:
            sample_block = (
                'name = "ext"\nsamples = ["b1"]\n'
                'metadata = { input_type = "bam", bam_path = "input.bam", '
                'mark_duplicates = "false" }')
        parts = self._prelude(
            "cluster_interval_callers", mode_literal, sample_block,
            intervals_enabled=True, mark_duplicates=mark_duplicates)
        create = RULES["create_gvcf_intervals"]
        parts.extend([
            "[[rules]]", 'name = "create_gvcf_intervals"',
            "input = []",
            'output_pattern = "results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"',
            f"when = {json.dumps(create['when'])}",
            'log = "logs/create_gvcf_intervals.txt"',
            "shell = " + json.dumps(
                "set -euo pipefail\nmkdir -p results/intervals/gvcf/{sample}\n"
                "for i in 0000 0001; do "
                "echo '{}' > results/intervals/gvcf/{sample}/${i}-scattered.interval_list; "
                "done\n"),
            "",
        ])
        short_names = [
            ("gatk_haplotypecaller_interval", "BASE"),
            ("gatk_haplotypecaller_interval_markdup", "MARKDUP"),
            ("gatk_haplotypecaller_interval_external", "EXTERNAL"),
        ]
        long_names = [
            ("gatk_haplotypecaller_interval_long", "BASE"),
            ("gatk_haplotypecaller_interval_markdup_long", "MARKDUP"),
            ("gatk_haplotypecaller_interval_external_long", "EXTERNAL"),
        ]
        for name, tag in short_names:
            self._emit_rule(
                parts, name,
                ["results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"],
                RULES[name]["output"],
                'set -euo pipefail\n'
                'rm -f "results/interval_gvcfs/{sample}/{interval}.g.vcf.gz.csi"\n'
                'mkdir -p "results/interval_gvcfs/{sample}"\n'
                f'echo {tag} > "results/interval_gvcfs/{{sample}}/{{interval}}.g.vcf.gz"\n'
                f'echo {tag}_TBI > "results/interval_gvcfs/{{sample}}/{{interval}}.g.vcf.gz.tbi"\n'
                f'echo {tag} >> short_calls.txt\n')
        for name, tag in long_names:
            self._emit_rule(
                parts, name,
                ["results/intervals/gvcf/{sample}/{interval}-scattered.interval_list"],
                RULES[name]["output"],
                'set -euo pipefail\n'
                'rm -f "results/interval_gvcfs/{sample}/{interval}.g.vcf" '
                '"results/interval_gvcfs/{sample}/{interval}.g.vcf.idx"\n'
                'mkdir -p "results/interval_gvcfs/{sample}"\n'
                f'echo {tag} > "results/interval_gvcfs/{{sample}}/{{interval}}.g.vcf"\n'
                f'echo {tag} >> long_calls.txt\n')
        wf = f"{filename}.oxoflow"
        (self.tmp / wf).write_text("\n".join(parts) + "\n")
        self._set_fai(FAI_SHORT)
        return wf

    def test_cluster_interval_markdup_and_external_twins_exclusive(self):
        cases = [
            ("markdup-short", True, False, "MARKDUP", "short"),
            ("markdup-long", True, True, "MARKDUP", "long"),
            ("external-short", False, False, "EXTERNAL", "short"),
            ("external-long", False, True, "EXTERNAL", "long"),
        ]
        for i, (label, markdup, long_mode, tag, gate) in enumerate(cases):
            with self.subTest(case=label):
                self._reset()
                mode = "true" if long_mode else "false"
                wf = self._write_interval_caller_twins(
                    f"ivcall{i}", mode, mark_duplicates=markdup)
                stale_idx = self.tmp / "results/interval_gvcfs/s1/0000.g.vcf.idx"
                if long_mode:
                    stale_idx.parent.mkdir(parents=True, exist_ok=True)
                    stale_idx.write_text("STALE\n")
                proc = self._run(wf)
                self.assertEqual(proc.returncode, 0,
                                 proc.stdout + proc.stderr)
                sample = "s1" if markdup else "b1"
                if gate == "short":
                    self.assertEqual(sorted(self._calls("short_calls.txt")),
                                     [tag, tag])
                    self.assertEqual(self._calls("long_calls.txt"), [])
                    for iv in ("0000", "0001"):
                        prefix = f"results/interval_gvcfs/{sample}/{iv}"
                        self.assertEqual(self._txt(prefix + ".g.vcf.gz"), tag)
                        self.assertEqual(self._txt(prefix + ".g.vcf.gz.tbi"),
                                         tag + "_TBI")
                        self.assertFalse((self.tmp / (prefix + ".g.vcf.gz.csi")).exists())
                        self.assertFalse((self.tmp / (prefix + ".g.vcf")).exists())
                else:
                    self.assertEqual(self._calls("short_calls.txt"), [])
                    self.assertEqual(sorted(self._calls("long_calls.txt")),
                                     [tag, tag])
                    for iv in ("0000", "0001"):
                        prefix = f"results/interval_gvcfs/{sample}/{iv}"
                        self.assertEqual(self._txt(prefix + ".g.vcf"), tag)
                        self.assertFalse((self.tmp / (prefix + ".g.vcf.gz")).exists())
                        self.assertFalse((self.tmp / (prefix + ".g.vcf.idx")).exists())

    def _write_interval_joint_twins(self, filename, mode_literal):
        parts = self._prelude(
            "cluster_interval_joint", mode_literal,
            'name = "cohort"\nsamples = ["s1"]\n'
            'metadata = { input_type = "fastq", mark_duplicates = "false" }',
            intervals_enabled=True,
            extra_config=("joint_genotyping_enabled = true",))
        short_names = [
            "gatk_genomics_db_import_interval",
            "gatk_genotype_gvcfs_interval",
            "concat_interval_vcfs",
            "create_db_mapfile",
        ]
        long_names = [n + "_long" for n in short_names]
        for name in short_names + long_names:
            out = f"out/{name}.txt"
            self._emit_rule(
                parts, name, [], [out],
                f"set -euo pipefail\nmkdir -p out\necho {name} > {out}\n")
        wf = f"{filename}.oxoflow"
        (self.tmp / wf).write_text("\n".join(parts) + "\n")
        self._set_fai(FAI_SHORT)
        return wf

    def test_cluster_interval_joint_genotyping_twins_exclusive(self):
        short_names = [
            "gatk_genomics_db_import_interval",
            "gatk_genotype_gvcfs_interval",
            "concat_interval_vcfs",
            "create_db_mapfile",
        ]
        long_names = [n + "_long" for n in short_names]
        for i, long_mode in enumerate((False, True)):
            with self.subTest(long_mode=long_mode):
                self._reset()
                wf = self._write_interval_joint_twins(
                    f"ivjoint{i}", "true" if long_mode else "false")
                proc = self._run(wf)
                self.assertEqual(proc.returncode, 0,
                                 proc.stdout + proc.stderr)
                expected = set(long_names if long_mode else short_names)
                produced = {p.stem for p in (self.tmp / "out").glob("*.txt")}
                self.assertEqual(produced, expected)
                for name in expected:
                    self.assertEqual(
                        (self.tmp / "out" / f"{name}.txt").read_text().strip(),
                        name)

    def test_cluster_intervals_rerun_short_same_mode(self):
        self._reset()
        wf = self._write_intervals("iv_rerun", "false")
        p1 = self._run(wf)
        self.assertEqual(p1.returncode, 0, p1.stdout + p1.stderr)
        self.assertEqual(sorted(self._calls("short_calls.txt")), ["0000", "0001"])
        p2 = self._run(wf, rerun=True)
        self.assertEqual(p2.returncode, 0, p2.stdout + p2.stderr)
        self.assertEqual(sorted(self._calls("short_calls.txt")),
                         ["0000", "0000", "0001", "0001"])
        self.assertEqual(self._calls("long_calls.txt"), [])
        self.assertFalse((self.tmp / "results/gvcfs/s1.g.vcf.gz.csi").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
