#!/usr/bin/env python3
"""Executed stale-index cleanup tests for every index-producing short/long twin.

Each test renders and executes the real rule shell from main.oxoflow with a
seeded opposite-flavour index (.tbi or .csi) and deterministic tool stubs,
then asserts that the opposite index was removed and the declared selected
index was published.  This is the behavioral counterpart to the static gate
audit: deleting a cleanup line or a mode gate must fail a focused test.
"""
import io
import sys
import tarfile
import tomllib
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402
from test_rules_core import RuleCase  # noqa: E402

ROOT = H.ROOT
WF = tomllib.loads((ROOT / "main.oxoflow").read_text())
RULES = {r["name"]: r for r in WF["rules"]}


def cleanup_targets():
    long_names = {
        n for n in RULES
        if n.endswith("_long") or n.startswith("archive_") or n.startswith("compress_")
    }
    short_names = {
        n for n, r in RULES.items()
        if any(o.endswith(".gz.tbi") for o in r.get("output", []))
    }
    short_names |= {
        n[:-5] for n in long_names if n.endswith("_long") and n[:-5] in RULES
    }
    targets = []
    for name in sorted(long_names):
        outs = RULES[name].get("output", [])
        if any(o.endswith(".gz.csi") for o in outs):
            targets.append((name, "long"))
    for name in sorted(short_names):
        outs = RULES[name].get("output", [])
        if any(o.endswith(".gz.tbi") for o in outs):
            targets.append((name, "short"))
    return targets


def opposite_indexes(outputs, gate):
    opp = set()
    for out in outputs:
        if gate == "short" and out.endswith(".gz.tbi"):
            opp.add(out[:-4] + ".csi")
        elif gate == "long" and out.endswith(".gz.csi"):
            opp.add(out[:-4] + ".tbi")
    return sorted(opp)


class IndexCleanupTest(RuleCase):
    def _fresh(self):
        if hasattr(self, "tmp_obj"):
            self.tmp_obj.cleanup()
        RuleCase.setUp(self)

    def _tar_bytes(self):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w") as tf:
            data = b"dummy\n"
            for member in ("results/gatk_genomics_db/ready",
                           "results/gatk_genomics_db/L0000/workspace_marker"):
                info = tarfile.TarInfo(member)
                info.size = len(data)
                tf.addfile(info, io.BytesIO(data))
        return buf.getvalue()

    def test_every_index_producing_short_long_twin_clears_opposite_index(self):
        targets = cleanup_targets()
        self.assertEqual(len(targets), 39)
        for name, gate in targets:
            with self.subTest(rule=name, gate=gate):
                self._fresh()
                _shell, inputs, outputs, _log = H.render_rule(
                    name, config={"samples_list": "sample1"})
                opposite = opposite_indexes(outputs, gate)
                self.assertTrue(opposite, f"{name}: no opposite index path")
                files = {p: "STALE" for p in opposite}
                for path in inputs:
                    if "*" in path:
                        files[path.replace("*", "L000000")] = "dummy"
                    elif path.endswith(".tar"):
                        files[path] = self._tar_bytes()
                    elif path.endswith("regions/L000000.txt"):
                        files[path] = "chr1\n"
                    else:
                        files[path] = "dummy"
                files["results/bams/merged/sample1.bam"] = "dummy"
                files["results/bams/merged/sample1.bam.csi"] = "dummy"
                files["results/bcftools/final/sample1.bam"] = "dummy"
                files["results/bcftools/final/sample1.bam.csi"] = "dummy"
                files["results/gvcfs/sample1.g.vcf.gz"] = "dummy"
                files.setdefault("results/reference/my_organism.fa.gz.fai",
                                 "chr1\t1000\t6\t60\t61\n")
                explicit_inputs = None
                if name.startswith("glnexus_joint"):
                    explicit_inputs = ["results/gvcfs/sample1.g.vcf.gz"]
                proc, outs, _log_path, _shell2, _env = self.run_rule(
                    name, files=files, config={"samples_list": "sample1"},
                    inputs=explicit_inputs,
                    extra_env={"STUB_QUERY_LINES": "2",
                               "STUB_BCFTOOLS_QUERY_LINES": "2"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for path in opposite:
                    self.assertFalse((self.work / path).exists(),
                                     f"{name}: stale opposite index survived: {path}")
                selected = [o for o in outs if o.endswith(".tbi") or o.endswith(".csi")]
                self.assertTrue(selected, f"{name}: no selected index output")
                if gate == "short":
                    self.assertTrue(all(o.endswith(".gz.tbi") for o in selected))
                else:
                    self.assertTrue(all(o.endswith(".gz.csi") for o in selected))
                for path in selected:
                    self.assertTrue((self.work / path).is_file(),
                                    f"{name}: selected index missing: {path}")


    def test_gated_long_interval_twins_clear_stale_vcf_idx_companions(self):
        # Long interval caller/genotype rules emit an uncompressed .vcf and
        # GATK's .vcf.idx companion (not .gz.csi), so exercise their stale
        # companion cleanup explicitly in addition to the opposite-index sweep.
        targets = [
            "gatk_haplotypecaller_interval_long",
            "gatk_haplotypecaller_interval_markdup_long",
            "gatk_haplotypecaller_interval_external_long",
            "gatk_genotype_gvcfs_interval_long",
        ]
        for name in targets:
            with self.subTest(rule=name):
                self._fresh()
                _shell, inputs, outputs, _log = H.render_rule(
                    name, config={"samples_list": "sample1"})
                self.assertEqual(len(outputs), 1, outputs)
                files = {}
                for path in inputs:
                    if path.endswith(".tar"):
                        files[path] = self._tar_bytes()
                    elif "*" in path:
                        files[path.replace("*", "L000000")] = "dummy"
                    elif path.endswith(".interval_list"):
                        files[path] = "chr1\n"
                    else:
                        files[path] = "dummy"
                files["results/bams/merged/sample1.bam"] = "dummy"
                files["results/bams/merged/sample1.bam.csi"] = "dummy"
                files["results/reference/my_organism.fa.gz.fai"] = (
                    "chr1\t1000\t6\t60\t61\n")
                stale_idx = outputs[0] + ".idx"
                files[outputs[0]] = "STALE_VCF"
                files[stale_idx] = "STALE_IDX"
                # A failed GATK run must still have removed the stale output
                # and companion before invoking the tool (fail-closed cleanup).
                proc, outs, _log_path, _shell2, _env = self.run_rule(
                    name, files=files, config={"samples_list": "sample1"},
                    extra_env={"STUB_FAIL": "gatk"},
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertEqual(outs, outputs)
                self.assertFalse((self.work / outs[0]).exists(),
                                 f"{name}: stale output survived: {outs[0]}")
                self.assertFalse((self.work / stale_idx).exists(),
                                 f"{name}: stale .idx survived: {stale_idx}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
