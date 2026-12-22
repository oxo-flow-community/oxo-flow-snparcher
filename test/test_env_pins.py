#!/usr/bin/env python3
"""Offline env-pin audit, container sweep and workflow hygiene checks.

Static checks always run.  The linux-64 dry-run solve is opt-in via
RUN_ENV_SOLVE=1 (the fixer runs it locally; it needs conda + channel egress).
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENVS = ROOT / "envs"
MAIN = ROOT / "main.oxoflow"

ALLOWED_CHANNELS = {"conda-forge", "bioconda"}
PIN_RE = re.compile(r"^[A-Za-z0-9_.\-]+=[0-9][A-Za-z0-9_.+\-]*(?:=[A-Za-z0-9_.+\-]+)?$")
PIP_EXACT_RE = re.compile(r"^[A-Za-z0-9_.\-\[\]]+==[^\s*<>=!,]+$")
LOCAL_INSTALLER_RE = re.compile(r"^\./_tools/deepvariant_1_10_0$")
ALLOWED_OR_TRUE = {
    # logging only: status of vdb-dump --info is checked before this line
    "echo \"$SRA_INFO\" | grep -E '^(SEQ|REF|PRIM|SEC) ' >> {log} || true",
    # gated count: zero samples is validated separately by the rule
    "NUM_SAMPLES=$(echo \"{config.samples_list}\" | tr ',' '\\n' | grep -c . || true)",
}


def parse_env(path):
    text = path.read_text()
    name = None
    channels, conda, pip = [], [], []
    section = None
    in_pip = False
    for raw in text.splitlines():
        line = raw.split(" #", 1)[0].rstrip()
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if indent == 0:
            if s.startswith("name:"):
                name = s.split(":", 1)[1].strip()
            section = "channels" if s == "channels:" else ("dependencies" if s == "dependencies:" else None)
            in_pip = False
            continue
        if section == "channels" and s.startswith("- "):
            channels.append(s[2:].strip())
        elif section == "dependencies" and s.startswith("- "):
            item = s[2:].strip().strip("'\"")
            if item == "pip:":
                in_pip = True
            elif in_pip:
                pip.append(item)
            else:
                conda.append(item)
    return name, channels, conda, pip, text


class EnvPinAuditTest(unittest.TestCase):
    def test_every_env_spec_exact_pinned_and_referenced(self):
        env_files = sorted(ENVS.glob("*.yaml"))
        self.assertTrue(env_files)
        workflow = tomllib.loads(MAIN.read_text())
        referenced = set()
        for rule in workflow["rules"]:
            env = (rule.get("environment") or {}).get("conda")
            self.assertTrue(env, f"rule {rule['name']} has no conda environment")
            self.assertTrue(env.startswith("envs/") and env.endswith(".yaml"), env)
            referenced.add(env)
        env_set = {f"envs/{p.name}" for p in env_files}
        self.assertEqual(referenced, env_set,
                         f"unused={sorted(env_set - referenced)} missing={sorted(referenced - env_set)}")
        errors = []
        total_conda = 0
        for path in env_files:
            rel = f"envs/{path.name}"
            name, channels, conda, pip, text = parse_env(path)
            if name != path.stem:
                errors.append(f"{rel}: name {name!r} != stem {path.stem!r}")
            if not channels or any(c not in ALLOWED_CHANNELS for c in channels):
                errors.append(f"{rel}: invalid channels {channels}")
            if not conda:
                errors.append(f"{rel}: no conda dependencies")
            for dep in conda:
                total_conda += 1
                if not PIN_RE.match(dep):
                    errors.append(f"{rel}: conda dependency not exact-pinned: {dep!r}")
            if pip:
                if path.name != "deepvariant.yaml":
                    errors.append(f"{rel}: unexpected pip block")
                for req in pip:
                    if not (PIP_EXACT_RE.match(req) or LOCAL_INSTALLER_RE.match(req)):
                        errors.append(f"{rel}: pip requirement not exact/immutable: {req!r}")
            if path.name != "deepvariant.yaml" and "pip:" in text:
                errors.append(f"{rel}: unexpected pip section")
        self.assertEqual(errors, [], "\n".join(errors))
        self.assertGreater(total_conda, 30)

    def test_deepvariant_installer_boundary_and_helper_hash(self):
        text = (ENVS / "deepvariant.yaml").read_text()
        self.assertRegex(text, r"(?m)^# helper-bundle-sha256: [0-9a-f]{64}$")
        self.assertIn("GLIBC >= 2.34", text)
        manifest = json.loads(
            (ROOT / "envs/_tools/deepvariant_1_10_0/deepvariant_1_10_0/artifacts.json").read_text()
        )
        self.assertEqual(manifest["version"], "1.10.0")
        self.assertTrue(all("generation=" in o["url"] and o["md5"] for o in manifest["objects"]))
        # No container runtime or repo-local download at rule runtime.
        workflow = MAIN.read_text()
        self.assertNotIn("/opt/", workflow)
        self.assertNotIn("/usr/local/", workflow)

    def test_no_container_directives_in_workflow_or_envs(self):
        patterns = [
            re.compile(r"(?m)^\s*(?:docker|singularity|container)\s*[:=]"),
            re.compile(r"docker://"),
            re.compile(r"singularity:"),
        ]
        hits = []
        for path in [MAIN] + sorted(ENVS.glob("*.yaml")):
            text = path.read_text()
            for pat in patterns:
                if pat.search(text):
                    hits.append(f"{path.relative_to(ROOT)}: {pat.pattern}")
        self.assertEqual(hits, [])

    def test_shell_hygiene_all_rules_strict_no_masking(self):
        workflow = tomllib.loads(MAIN.read_text())
        problems = []
        for rule in workflow["rules"]:
            shell = rule.get("shell", "")
            if not shell:
                continue
            if "set -euo pipefail" not in shell:
                problems.append(f"{rule['name']}: missing set -euo pipefail")
            if "set +e" in shell:
                problems.append(f"{rule['name']}: set +e")
            for line in shell.splitlines():
                if "|| true" in line and line.strip() not in ALLOWED_OR_TRUE:
                    problems.append(f"{rule['name']}: unapproved || true: {line.strip()}")
            # A trailing rm/touch after a tool command is the mask class fixed
            # in markdup_library; reject a final line that only removes files.
            lines = [l.strip() for l in shell.splitlines() if l.strip() and not l.strip().startswith("#")]
            if lines and (lines[-1].startswith("rm ") or lines[-1].startswith("rm\t")):
                problems.append(f"{rule['name']}: trailing rm masks tool status")
        self.assertEqual(problems, [], "\n".join(problems))

    def test_script_rules_reference_existing_python_files(self):
        """Engine runs `script` as `python <tokens>`; reject explicit
        interpreter prefixes, shell metacharacters and missing files."""
        workflow = tomllib.loads(MAIN.read_text())
        problems = []
        for rule in workflow["rules"]:
            script = rule.get("script")
            if script is None:
                continue
            tokens = script.split()
            if not tokens:
                problems.append(f"{rule['name']}: empty script")
                continue
            first = tokens[0]
            if not (first.startswith("scripts/") and first.endswith(".py")):
                problems.append(
                    f"{rule['name']}: script must start with a relative scripts/*.py path, got {first!r}")
                continue
            if not (ROOT / first).is_file():
                problems.append(f"{rule['name']}: script file not found: {first}")
            for bad in ("&&", "||", ";", "|", ">", "<", "`", "$("):
                if any(bad in t for t in tokens):
                    problems.append(f"{rule['name']}: shell metacharacter {bad!r} in script field")
        self.assertEqual(problems, [], "\n".join(problems))

    def test_python_rules_declare_python_direct_dependency(self):
        """Any rule invoking python (script field or shell) needs an exact
        python pin in its own conda env: engine 0.36.1 runs `script` as
        `python <tokens>`, and shell `python` calls rely on the activated env."""
        workflow = tomllib.loads(MAIN.read_text())
        cache = {}
        problems = []
        for rule in workflow["rules"]:
            shell = rule.get("shell", "")
            uses_python = "script" in rule
            if not uses_python:
                for line in shell.splitlines():
                    stripped = line.strip()
                    if stripped.startswith("#"):
                        continue
                    if re.search(r"(^|[;&|(]\s*|\$\()\s*python3?\s", stripped):
                        uses_python = True
                        break
            if not uses_python:
                continue
            env = (rule.get("environment") or {}).get("conda", "")
            if env not in cache:
                path = ROOT / env
                if not path.is_file():
                    cache[env] = False
                else:
                    _n, _c, deps, _p, _t = parse_env(path)
                    cache[env] = any(d.startswith("python=") for d in deps)
            if not cache[env]:
                problems.append(f"{rule['name']}: env {env!r} has no direct python pin")
        self.assertEqual(problems, [], "\n".join(problems))

    def test_shell_rules_invoke_python3_not_bare_python(self):
        """Every shell interpreter invocation must use the version-suffixed
        `python3`: minimal/stripped PATHs (login-node cron, env -i) commonly
        expose python3 but not the bare `python` name, and a 127 there fails
        the rule after the env solved fine. All rule conda envs pin conda
        `python=3.x`, whose bin always provides both names, so python3 is
        safe everywhere."""
        workflow = tomllib.loads(MAIN.read_text())
        offenders = []
        for rule in workflow["rules"]:
            shell = rule.get("shell", "")
            if not shell:
                continue
            for line in shell.splitlines():
                stripped = line.strip()
                if stripped.startswith("#"):
                    continue
                if re.search(r"(^|[;&|(]\s*|\$\()\s*python\s", stripped):
                    offenders.append(f"{rule['name']}: {stripped[:70]}")
        self.assertEqual(
            offenders, [],
            "bare `python` invocations in rule shells (use python3):\n" + "\n".join(offenders),
        )

    def test_long_contig_gates_are_plan_time_static(self):
        """Cluster execution evaluates when gates once before jobs run, so
        long/short twins must be selected purely from static config — never
        runtime markers — and every expected twin must carry its gate.
        Unsupported TOML types (numbers/lists/tables) and auto are caught by
        the unconditional plan-time guard rule."""
        workflow = tomllib.loads(MAIN.read_text())
        rules = {r["name"]: r for r in workflow["rules"]}
        problems = []
        default = workflow["config"].get("long_contig_mode")
        if default not in (False, "false"):
            problems.append(f"default long_contig_mode must be false, got {default!r}")
        expected_long = {
            n for n in rules
            if n.endswith("_long") or n.startswith("archive_") or n.startswith("compress_")
        }
        expected_short = {
            n for n, r in rules.items()
            if any(o.endswith(".gz.tbi") for o in r.get("output", []))
        }
        expected_short |= {
            n[:-5] for n in expected_long if n.endswith("_long") and n[:-5] in rules
        }
        self.assertGreaterEqual(len(expected_long), 30)
        self.assertGreaterEqual(len(expected_short), 20)
        self.assertIn("postprocess_drop_indel_snps_long", expected_long)
        canonical_guard = (
            "!(config.long_contig_mode == true) && "
            "!(config.long_contig_mode == 'true') && "
            "!(config.long_contig_mode == false) && "
            "!(config.long_contig_mode == 'false')")
        for rule in workflow["rules"]:
            name = rule["name"]
            when = rule.get("when", "")
            shell = rule.get("shell", "")
            if "file_exists(" in when:
                problems.append(f"{name}: file_exists in when is not plan-time safe")
            if "contig.flag" in when:
                problems.append(f"{name}: marker flag gate is not plan-time safe")
            if name == "validate_long_contig_mode":
                if when != canonical_guard:
                    problems.append(f"guard when changed: {when!r}")
                for needle in ("exit 1", "1627", "TOML boolean", "lists, tables",
                               "long_contig_mode=false", "long_contig_mode=true",
                               "auto"):
                    if needle not in shell:
                        problems.append(f"guard shell missing {needle!r}")
                continue
            if name == "resolve_long_contig_mode":
                if when != "true":
                    problems.append(f"resolve must be unconditional (when='true'), got {when!r}")
                if "validate_long_contig_mode" not in (rule.get("depends_on") or []):
                    problems.append("resolve must depend on validate_long_contig_mode")
                if rule.get("input") not in ([], None):
                    problems.append(f"resolve should not require inputs: {rule.get('input')!r}")
                for needle in ("1627", "mode=explicit-true", "mode=explicit-false",
                               'echo "LONG"', 'echo "SHORT"', "exit 1"):
                    if needle not in shell:
                        problems.append(f"resolve shell missing {needle!r}")
                continue
            has_mode = "config.long_contig_mode" in when
            if name in expected_long:
                if "config.long_contig_mode == true" not in when:
                    problems.append(f"{name}: missing static long-mode gate: {when!r}")
                if "config.long_contig_mode == false" in when:
                    problems.append(f"{name}: long rule also has short gate: {when!r}")
            elif name in expected_short:
                if "config.long_contig_mode == false" not in when:
                    problems.append(f"{name}: missing static short-mode gate: {when!r}")
                if "config.long_contig_mode == true" in when:
                    problems.append(f"{name}: short rule also has long gate: {when!r}")
            elif has_mode:
                problems.append(f"{name}: unexpected long_contig_mode reference in when")
            if "config.long_contig_mode != false" in when or "!= 'auto'" in when:
                problems.append(f"{name}: legacy runtime mode expression: {when!r}")
        self.assertEqual(problems, [], "\n".join(problems))

    def test_all_rendered_shells_parse(self):
        sys.path.insert(0, str(ROOT / "test"))
        import rule_harness as H
        rules = tomllib.loads(MAIN.read_text())["rules"]
        errors = []
        for rule in rules:
            if "shell" not in rule:
                continue
            try:
                shell, _ins, _outs, _log = H.render_rule(
                    rule["name"], config={"samples_list": "sample1,sample2",
                                          "qc_google_api_key": ""},
                    outputs=[f"out{i}" for i in range(8)],
                    inputs=[f"in{i}" for i in range(8)],
                )
            except Exception as exc:
                errors.append(f"{rule['name']}: render {exc}")
                continue
            proc = subprocess.run(["/bin/bash", "-n"], input=shell, text=True,
                                  capture_output=True)
            if proc.returncode != 0:
                errors.append(f"{rule['name']}: {proc.stderr.strip()[:200]}")
        self.assertEqual(errors, [], "\n".join(errors))


@unittest.skipUnless(os.environ.get("RUN_ENV_SOLVE") == "1",
                     "set RUN_ENV_SOLVE=1 to run linux-64 dry-run solves")
class EnvSolveTest(unittest.TestCase):
    def test_linux64_dry_run_solve_every_env_spec(self):
        conda = shutil.which("conda")
        self.assertIsNotNone(conda, "conda not on PATH")
        env = dict(os.environ, CONDA_SUBDIR="linux-64", CONDA_OVERRIDE_GLIBC="2.17")
        failures = []
        for path in sorted(ENVS.glob("*.yaml")):
            _name, _channels, conda_deps, _pip, _text = parse_env(path)
            if path.name == "deepvariant.yaml":
                # pip block is the repo-local installer; conda deps are solved.
                conda_deps = [d for d in conda_deps if not d.startswith(".")]
            cmd = [conda, "create", "--dry-run", "--json", "--override-channels",
                   "-c", "conda-forge", "-c", "bioconda", *conda_deps]
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=600)
            try:
                data = json.loads(proc.stdout)
            except json.JSONDecodeError:
                failures.append(f"{path.name}: unparseable output rc={proc.returncode}")
                continue
            if proc.returncode != 0 or not data.get("success"):
                failures.append(f"{path.name}: {str(data.get('error'))[:300]}")
        self.assertEqual(failures, [], "\n".join(failures))


if __name__ == "__main__":
    unittest.main(verbosity=2)
