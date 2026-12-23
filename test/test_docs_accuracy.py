#!/usr/bin/env python3
"""Guards for user-facing documentation accuracy and the README command recipes.

Static checks cover command flag order, the upstream-default branch recipe,
the QC sample minimum derived from the qc_plink shell, the docs split pointers,
metadata.json scope/formatting, and the metadata engine contract (ports
declare the upstream workflow engine; oxo-flow stays in installation.engine).
The executed checks run the README own-data dry-run commands and a harmless
synthetic workflow against the configured engine (dry-run rejects -j, so the
-j flag-order pair is exercised with a one-rule no-op workflow).
"""
import copy
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OXO = os.environ.get("OXO", "oxo-flow")

COMMAND_RE = re.compile(
    r"(oxo-flow\s+(?:run|dry-run)\s+"
    r"(?:--[A-Za-z0-9-]+(?:\s+<[^>]+>)?\s+)*"
    r"[^\s`]+\.oxoflow[^\n`]*)"
)
OVERRIDE_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")
FORBIDDEN_QC_RE = re.compile(
    r"(?:needs?\s+(?:\*\*)?(?:>=|≥)\s*2\s+samples"
    r"|fewer\s+than\s+2\s+samples"
    r"|plink\s+steps\s+need\s+(?:\*\*)?(?:>=|≥)\s*2\s+samples)",
    re.IGNORECASE,
)


def joined_markdown_lines(text):
    """Yield Markdown lines with backslash continuations joined."""
    buf = ""
    for raw in text.splitlines():
        line = raw.rstrip()
        if buf:
            line = buf + " " + line.lstrip()
            buf = ""
        if line.endswith("\\"):
            buf = line[:-1].rstrip()
            continue
        yield line
    if buf:
        yield buf


def extract_commands(text):
    commands = []
    for line in joined_markdown_lines(text):
        for match in COMMAND_RE.finditer(line):
            commands.append(match.group(1).strip())
    return commands


def flag_order_violations(command):
    """Return flag tokens placed after the first KEY=VALUE override."""
    tokens = shlex.split(command)
    try:
        wf_index = next(i for i, tok in enumerate(tokens) if tok.endswith(".oxoflow"))
    except StopIteration:
        return ["no workflow token: " + command]
    seen_override = False
    violations = []
    for tok in tokens[wf_index + 1:]:
        if tok.startswith("-"):
            if seen_override:
                violations.append(tok)
        elif OVERRIDE_RE.match(tok):
            seen_override = True
    return violations


class ReadmeCommandGuardTest(unittest.TestCase):
    def test_flag_order_checker_detects_known_bad_commands(self):
        # Self-test: the checker must reject the pre-fix README ordering.
        bad_samples = (
            "oxo-flow run main.oxoflow mark_duplicates=true "
            "joint_genotyping_enabled=true generate_filtered_vcf=true "
            "callable_sites_enabled=true --samples first:2"
        )
        bad_jobs = "oxo-flow run main.oxoflow reference_source=x -j 8"
        self.assertEqual(flag_order_violations(bad_samples), ["--samples"])
        self.assertEqual(flag_order_violations(bad_jobs), ["-j"])
        self.assertEqual(
            flag_order_violations(
                "oxo-flow run main.oxoflow --samples first:2 reference_source=x -j 8"
            ),
            ["-j"],
        )

    def test_all_documented_engine_commands_put_flags_first(self):
        paths = [ROOT / "README.md"] + sorted((ROOT / "docs").glob("*.md"))
        checked = 0
        problems = []
        for path in paths:
            commands = extract_commands(path.read_text(encoding="utf-8"))
            for command in commands:
                checked += 1
                bad = flag_order_violations(command)
                if bad:
                    problems.append(
                        f"{path.relative_to(ROOT)}: flags {bad} after KEY=VALUE "
                        f"override in {command!r}"
                    )
        self.assertGreaterEqual(checked, 6)
        self.assertEqual(problems, [], "\n".join(problems))

    def test_readme_own_data_commands_are_copy_pasteable(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        commands = extract_commands(text)
        samples_cmd = next(
            c for c in commands
            if "--samples first:2" in c and "reference_source=/path/to/genome.fa.gz" in c
            and "mark_duplicates" not in c
        )
        self.assertLess(samples_cmd.index("--samples"), samples_cmd.index("reference_source="))
        jobs_cmd = next(c for c in commands if "-j 8" in c)
        self.assertLess(jobs_cmd.index("-j 8"), jobs_cmd.index("reference_source="))


class ReadmeBranchRecipeTest(unittest.TestCase):
    def test_upstream_default_recipe_includes_intervals_enabled(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        marker = "reproduce upstream's\n   full default pipeline"
        flat = text.replace("\r\n", "\n")
        start = flat.find(marker)
        if start < 0:
            start = flat.find("reproduce upstream's full default pipeline")
        self.assertGreaterEqual(start, 0, "README lost the upstream-default recipe intro")
        window = flat[start:start + 900]
        self.assertIn("intervals_enabled=true", window)
        recipe_cmds = extract_commands(window)
        self.assertTrue(recipe_cmds, "no engine command found in the upstream-default recipe")
        recipe = recipe_cmds[0]
        for key in (
            "mark_duplicates=true",
            "joint_genotyping_enabled=true",
            "generate_filtered_vcf=true",
            "callable_sites_enabled=true",
            "intervals_enabled=true",
        ):
            self.assertIn(key, recipe)
        self.assertEqual(flag_order_violations(recipe), [])

    def test_intervals_listed_as_upstream_on_default(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        toggles_start = text.index("### Branch toggles")
        toggles_intro = text[toggles_start:text.index("| Config key", toggles_start)]
        self.assertIn("intervals_enabled", toggles_intro)
        self.assertIn("upstream defaults them on", toggles_intro)
        deviations_start = text.index("Key deviations to know before using it")
        deviations = text[deviations_start:text.index("## Test", deviations_start)]
        self.assertIn("intervals_enabled", deviations)


class QcMinimumDocTest(unittest.TestCase):
    def test_docs_match_qc_plink_three_sample_floor(self):
        workflow = tomllib.loads((ROOT / "main.oxoflow").read_text(encoding="utf-8"))
        rules = {r["name"]: r for r in workflow["rules"]}
        shell = rules["qc_plink"]["shell"]
        self.assertIn("QC needs at least 3 samples", shell)
        match = re.search(r'if \[ "\$N" -lt (\d+) \]; then', shell)
        self.assertIsNotNone(match, "qc_plink N floor check not found")
        floor = int(match.group(1))
        self.assertEqual(floor, 3)

        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        verification = (ROOT / "docs/verification.md").read_text(encoding="utf-8")
        # Whitespace-normalized matching: the claims must be present verbatim
        # in wording, but Markdown line wraps are not part of the contract.
        flat_readme = " ".join(readme.split())
        self.assertIn(f"QC needs >= {floor} samples remaining after the depth and missingness filters", flat_readme)
        self.assertIn(f"`qc_plink` needs >= {floor} samples remaining after the depth and missingness filters", flat_readme)
        self.assertIn(f"`qc_plink` exits 1 with \"QC needs at least {floor} samples", verification)
        self.assertIn(f"**≥ {floor} samples remaining after the depth", verification)

        for label, text in (("README.md", readme), ("docs/verification.md", verification)):
            hits = FORBIDDEN_QC_RE.findall(text)
            self.assertEqual(hits, [], f"{label} still claims QC needs fewer than {floor} samples: {hits}")
        # Self-test the forbidden-claim matcher against the old wording.
        self.assertTrue(FORBIDDEN_QC_RE.search("QC needs >= 2 samples"))
        self.assertTrue(FORBIDDEN_QC_RE.search("plink steps need **≥ 2 samples**"))
        self.assertTrue(FORBIDDEN_QC_RE.search("fails with fewer than 2 samples"))


class DocsSplitTest(unittest.TestCase):
    def test_testing_doc_is_substantive_and_limits_are_honest(self):
        text = (ROOT / "docs/testing.md").read_text(encoding="utf-8")
        self.assertGreaterEqual(len(text.splitlines()), 60, "docs/testing.md looks like a stub")
        for needle in (
            "RUN_ENV_SOLVE=1",
            "test/test_env_pins.py",
            "test/test_plink_inputs.py",
            "test/test_vcftools_individuals.py",
            "test/test_rules_core.py",
            "test/test_rules_sweep.py",
            "test/test_scripts_misc.py",
            "test/test_index_cleanup.py",
            "test/test_plans.py",
            "test/test_cluster_parity.py",
            "test/test_mutations.py",
            "test/test_docs_accuracy.py",
            "54 revert-sensitivity cases",
            "39 index-producing",
            "not a full executed matrix over all 110 rules",
            "DeepVariant branch remains an opt-in glibc >= 2.34 boundary",
        ):
            self.assertIn(needle, text)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("[docs/testing.md](docs/testing.md)", readme)
        self.assertIn("Detailed layers and honest coverage limits", readme)

    def test_verification_has_deepvariant_smoke_notes(self):
        text = (ROOT / "docs/verification.md").read_text(encoding="utf-8")
        for needle in (
            "## DeepVariant environment smoke-test boundary",
            "Python 3.10.14 / TensorFlow 2.16.1 / Keras 3.5.0 / JAX 0.4.30 imports load",
            "`wgs`, `pacbio`, `ont`",
            "(None, 70, 3)",
            "(None, 106, 3)",
            "run_deepvariant --help",
            "runtime_by_region_vis --help",
            "make_examples",
            "call_variants",
            "postprocess_variants",
            "vcf_stats_report",
            "GLIBC >= 2.34",
            "objdump -p",
            "GLIBC_2.34",
            "Rocky Linux 8, glibc 2.28, 2026-12-18",
        ):
            self.assertIn(needle, " ".join(text.split()))
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn(
            "DeepVariant environment smoke-test boundary are in [docs/verification.md](docs/verification.md)",
            " ".join(readme.split()),
        )
        for path in [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))]:
            body = path.read_text(encoding="utf-8")
            for internal in ("bioinfo-wsx", "csu-bioinfo"):
                self.assertNotIn(internal, body, f"internal host name in {path.name}")

    def test_fidelity_doc_lists_exact_deepvariant_pins_and_pointer_is_accurate(self):
        fidelity = (ROOT / "docs/fidelity.md").read_text(encoding="utf-8")
        flat = " ".join(fidelity.split())
        for needle in (
            "envs/deepvariant.yaml",
            "TF 2.16.1",
            "tf-keras 2.16.0",
            "Keras 3.5.0",
            "JAX/jaxlib 0.4.30",
            "ml-dtypes 0.3.2",
            "numpy 1.26.4",
            "scipy 1.14.0",
            "protobuf 4.21.9",
            "absl-py 2.1.0",
            "etils 1.7.0",
            "intervaltree 3.1.0",
            "ml_collections 0.1.1",
            "psutil 5.9.8",
            "pandas 1.3.4",
            "scikit-learn 1.0.2",
            "pysam 0.20.0",
            "Pillow 9.5.0",
            "altair 5.5.0",
            "jsonschema 4.17.3",
            "PyYAML 6.0.2",
            "ipython 8.22.2",
            "crcmod 1.7",
            "setuptools==70.3.0",
            "wheel==0.44.0",
        ):
            self.assertIn(needle, flat)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        flat_readme = " ".join(readme.split())
        self.assertNotIn("Full version pins are in [docs/fidelity.md]", flat_readme)
        self.assertIn("Exact version pins are in the `envs/*.yaml` specs", flat_readme)
        self.assertIn("[docs/fidelity.md](docs/fidelity.md) summarizes the main toolchain and the DeepVariant stack", flat_readme)


def port_engine_contract_errors(meta):
    """metadata.json engine contract (workflow-repo-spec schema table).

    A port must declare the UPSTREAM workflow engine in ``engine``
    (``snakemake`` or ``nextflow``); ``oxo-flow`` is reserved for originals.
    The oxo-flow runtime floor is a separate field and must stay declared in
    ``installation.engine``.
    """
    errors = []
    if meta.get("origin") == "port" and meta.get("engine") not in ("snakemake", "nextflow"):
        errors.append(
            "origin=port must declare the upstream workflow engine "
            "(snakemake|nextflow) in engine, got %r; the oxo-flow runtime "
            "floor belongs in installation.engine" % (meta.get("engine"),))
    if "oxo-flow" not in meta.get("installation", {}).get("engine", ""):
        errors.append("installation.engine must keep declaring the oxo-flow runtime requirement")
    return errors


class MetadataFormatTest(unittest.TestCase):
    def test_metadata_scope_rule_count_and_formatting(self):
        raw = (ROOT / "metadata.json").read_text(encoding="utf-8")
        meta = json.loads(raw)
        workflow = tomllib.loads((ROOT / "main.oxoflow").read_text(encoding="utf-8"))
        rule_names = [r["name"] for r in workflow["rules"]]
        self.assertEqual(meta["rule_count"], len(rule_names))
        self.assertEqual(meta["rule_count"], 110)
        self.assertEqual(len(meta["scope"]), len(set(meta["scope"])))
        self.assertEqual(set(meta["scope"]), set(rule_names))
        self.assertIn("bcftools_final_bam", meta["scope"])
        self.assertIn("qc_dashboard", meta["scope"])
        self.assertNotRegex(raw, r"(?m)^\s*,\s*$", "metadata.json has an orphan comma line")
        self.assertIn('"qc_dashboard",\n    "bcftools_final_bam"', raw)

    def test_metadata_engine_contract(self):
        meta = json.loads((ROOT / "metadata.json").read_text(encoding="utf-8"))
        self.assertEqual(port_engine_contract_errors(meta), [])
        # Mutation self-checks: the historical wrong value (a port claiming
        # engine=oxo-flow) and a dropped oxo-flow runtime floor must both be
        # flagged by the contract helper.
        mutations = [
            (lambda m: m.__setitem__("engine", "oxo-flow"), "engine=oxo-flow"),
            (lambda m: m["installation"].pop("engine"), "missing installation.engine"),
            (lambda m: m.__setitem__("engine", None), "engine=null"),
        ]
        for mutate, label in mutations:
            bad = copy.deepcopy(meta)
            mutate(bad)
            self.assertTrue(port_engine_contract_errors(bad),
                            "engine contract did not catch mutation: %s" % label)


class ExecutedReadmeCommandsTest(unittest.TestCase):
    def setUp(self):
        self.oxo = OXO
        if not (os.path.isfile(self.oxo) or shutil.which(self.oxo)):
            self.skipTest("oxo-flow binary not available (set OXO)")
        self.tmp_obj = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmp_obj.name)
        # Mirror the repository root the README assumes (relative fixtures).
        shutil.copy2(ROOT / "main.oxoflow", self.tmp / "main.oxoflow")
        for name in ("envs", "scripts", "test", "raw"):
            (self.tmp / name).symlink_to(ROOT / name)

    def tearDown(self):
        self.tmp_obj.cleanup()

    def run_dry(self, *args):
        cmd = [self.oxo, "dry-run", "--workdir", str(self.tmp), *args]
        return subprocess.run(
            cmd, cwd=str(self.tmp), capture_output=True, text=True, timeout=120
        )

    def test_readme_own_data_dryruns(self):
        # Step 5 subset: flag before the override, relative fixture reference.
        proc = self.run_dry(
            "main.oxoflow", "--samples", "first:2",
            "reference_source=test/fixtures/ref/genome.fa",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        out = proc.stdout + proc.stderr
        self.assertRegex(out, r"would (execute|run)|Summary:")

        # Step 4: upstream-default recipe including interval scatter.
        proc = self.run_dry(
            "main.oxoflow", "--samples", "first:2",
            "mark_duplicates=true", "joint_genotyping_enabled=true",
            "generate_filtered_vcf=true", "callable_sites_enabled=true",
            "intervals_enabled=true",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        out = proc.stdout + proc.stderr
        self.assertIn("picard_intervals", out)
        self.assertIn("concat_interval_gvcfs", out)

        # Step 5 full cohort (dry-run replaces -j 8; -j is not a dry-run flag).
        proc = self.run_dry(
            "main.oxoflow", "reference_source=test/fixtures/ref/genome.fa"
        )
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])

    def test_engine_enforces_flag_order_on_a_harmless_workflow(self):
        wf = self.tmp / "tiny.oxoflow"
        wf.write_text(
            '[workflow]\nname = "flag_order"\nversion = "1.0"\n\n'
            '[config]\nreference_source = "x"\n\n'
            '[[rules]]\nname = "noop"\ninput = []\noutput = ["out/x"]\n'
            'shell = "mkdir -p out && echo ok > out/x"\n',
            encoding="utf-8",
        )
        good = subprocess.run(
            [self.oxo, "run", "--workdir", str(self.tmp / "good"), str(wf),
             "-j", "8", "reference_source=test"],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(good.returncode, 0, good.stderr[-2000:])
        self.assertTrue((self.tmp / "good/out/x").is_file())

        bad = subprocess.run(
            [self.oxo, "run", "--workdir", str(self.tmp / "bad"), str(wf),
             "reference_source=test", "-j", "8"],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(bad.returncode, 1)
        self.assertIn("command flag, not a config override", bad.stderr + bad.stdout)
        self.assertFalse((self.tmp / "bad/out/x").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
