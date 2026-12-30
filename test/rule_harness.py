#!/usr/bin/env python3
"""Boundary-stub harness for executing oxo-flow rule shells without the engine.

The engine's `run` command is not used by these tests: each test renders a
rule's exact shell body with the real defaults from main.oxoflow, runs it in
a temporary working directory with deterministic stub tools on PATH, and
asserts on exit status, outputs, logs, stale-output cleanup and the argv its
tools received.  Failure injection is controlled by STUB_* environment
variables in test/stubtool.py.
"""
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"
STUBTOOL = ROOT / "test" / "stubtool.py"

TOOLS = [
    "awk_tool_unused", "bcftools", "bwa", "samtools", "sambamba", "fastp",
    "gatk", "bedtools", "bgzip", "gunzip", "glnexus_cli", "tabix", "plink",
    "plink2", "admixture", "Rscript", "clam", "genmap", "mosdepth",
    "run_deepvariant", "vcftools", "picard", "prefetch", "vdb-dump",
    "sam-dump", "fasterq-dump", "ffq", "jq", "curl", "pigz",
]


def load_workflow():
    return tomllib.loads(MAIN.read_text())


def rules_by_name():
    return {rule["name"]: rule for rule in load_workflow()["rules"]}


def config_defaults():
    cfg = {}
    for key, value in load_workflow()["config"].items():
        if isinstance(value, dict):
            continue
        if isinstance(value, bool):
            cfg[key] = "true" if value else "false"
        else:
            cfg[key] = str(value)
    return cfg


def _fmt_bool(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def expand_template(template, cfg, sample="sample1", library="u1", threads=1,
                    accession="SRR000001", bam_path="input.bam",
                    gvcf_path="input.g.vcf.gz", meta=None, region="L000000",
                    db_interval="0000", interval="0000", input_type="fastq"):
    meta = meta or {}

    def repl(match):
        token = match.group(1)
        if token.startswith("config."):
            key = token[len("config."):]
            return _fmt_bool(cfg[key])
        if token.startswith("meta."):
            return str(meta.get(token[len("meta."):], ""))
        if token == "wildcard.input_type":
            return input_type
        return {
            "sample": sample,
            "library": library,
            "threads": str(threads),
            "accession": accession,
            "bam_path": bam_path,
            "gvcf_path": gvcf_path,
            "region": region,
            "db_interval": db_interval,
            "interval": interval,
            "effective_memory_mb": "1024",
        }.get(token, match.group(0))

    return re.sub(r"\{([^{}]+)\}", repl, template)


def render_rule(name, *, config=None, sample="sample1", library="u1",
                threads=1, outputs=None, inputs=None, log=None, meta=None,
                region="L000000", db_interval="0000", interval="0000",
                accession="SRR000001", bam_path="input.bam", gvcf_path="input.g.vcf.gz",
                input_type="fastq"):
    rule = rules_by_name()[name]
    cfg = config_defaults()
    if config:
        cfg.update({k: _fmt_bool(v) for k, v in config.items()})
    meta = dict(meta or {})
    if inputs is None:
        inputs = [
            expand_template(p, cfg, sample, library, threads, accession,
                            bam_path, gvcf_path, meta, region, db_interval, interval,
                            input_type=input_type)
            for p in rule.get("input", [])
        ]
    if outputs is None:
        outputs = [
            expand_template(p, cfg, sample, library, threads, accession,
                            bam_path, gvcf_path, meta, region, db_interval, interval,
                            input_type=input_type)
            for p in rule.get("output", [])
        ]
    if log is None:
        log = expand_template(rule.get("log", ""), cfg, sample, library, threads,
                              accession, bam_path, gvcf_path, meta, region,
                              db_interval, interval, input_type=input_type)
    shell = rule.get("shell", "")
    if log:
        shell = shell.replace("{log}", log)
    shell = shell.replace("{input}", " ".join(inputs))
    shell = shell.replace("{output}", " ".join(outputs))
    shell = re.sub(r"\{input\[(\d+)\]\}", lambda m: inputs[int(m.group(1))], shell)
    shell = re.sub(r"\{output\[(\d+)\]\}", lambda m: outputs[int(m.group(1))], shell)
    shell = expand_template(shell, cfg, sample, library, threads, accession,
                            bam_path, gvcf_path, meta, region, db_interval, interval,
                            input_type=input_type)
    return shell, inputs, outputs, log


def render_script(name, *, config=None, sample="sample1", library="u1",
                  threads=1, outputs=None, inputs=None, meta=None,
                  region="L000000", db_interval="0000", interval="0000",
                  accession="SRR000001", bam_path="input.bam", gvcf_path="input.g.vcf.gz",
                  input_type="fastq"):
    """Render a `script` rule's command line exactly like the engine does."""
    rule = rules_by_name()[name]
    if "script" not in rule:
        raise KeyError(f"{name} has no script field")
    cfg = config_defaults()
    if config:
        cfg.update({k: _fmt_bool(v) for k, v in config.items()})
    meta = dict(meta or {})
    if inputs is None:
        inputs = [
            expand_template(p, cfg, sample, library, threads, accession,
                            bam_path, gvcf_path, meta, region, db_interval, interval,
                            input_type=input_type)
            for p in rule.get("input", [])
        ]
    if outputs is None:
        outputs = [
            expand_template(p, cfg, sample, library, threads, accession,
                            bam_path, gvcf_path, meta, region, db_interval, interval,
                            input_type=input_type)
            for p in rule.get("output", [])
        ]
    log = expand_template(rule.get("log", ""), cfg, sample, library, threads,
                          accession, bam_path, gvcf_path, meta, region,
                          db_interval, interval, input_type=input_type)
    script = rule["script"]
    script = script.replace("{input}", " ".join(inputs))
    script = script.replace("{output}", " ".join(outputs))
    script = re.sub(r"\{input\[(\d+)\]\}", lambda m: inputs[int(m.group(1))], script)
    script = re.sub(r"\{output\[(\d+)\]\}", lambda m: outputs[int(m.group(1))], script)
    script = expand_template(script, cfg, sample, library, threads, accession,
                             bam_path, gvcf_path, meta, region, db_interval, interval,
                             input_type=input_type)
    return script, inputs, outputs, log


def run_script(script, work, env, timeout=60):
    """Execute a rendered `script` rule command (path + args, no shell)."""
    return subprocess.run(
        [sys.executable, *shlex.split(script)], cwd=str(work), env=env,
        capture_output=True, text=True, timeout=timeout,
    )


def make_stub_env(tmp, extra=None):
    tmp = Path(tmp)
    bin_dir = tmp / "stub_bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for tool in TOOLS:
        link = bin_dir / tool
        if not link.exists():
            link.symlink_to(STUBTOOL)
    log_dir = tmp / "stub_log"
    log_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["STUB_LOG_DIR"] = str(log_dir)
    env["TMPDIR"] = str(tmp / "tmp")
    (tmp / "tmp").mkdir(exist_ok=True)
    if extra:
        env.update(extra)
    return env


def make_workdir(tmp, names=()):
    """Create a temp cwd with engine-like output/log parent directories."""
    work = Path(tmp) / "work"
    work.mkdir(parents=True, exist_ok=True)
    for name in names:
        path = work / name
        if name.endswith("/") or "." not in Path(name).name:
            path.mkdir(parents=True, exist_ok=True)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
    return work


def ensure_parents(work, paths):
    for p in paths:
        if not p:
            continue
        path = Path(p)
        if not path.is_absolute():
            path = work / path
        if path.suffix:
            path.parent.mkdir(parents=True, exist_ok=True)
        else:
            path.mkdir(parents=True, exist_ok=True)


def run_shell(shell, work, env, timeout=60):
    ensure_parents(work, [])
    return subprocess.run(
        ["/bin/bash", "-c", shell], cwd=str(work), env=env,
        capture_output=True, text=True, timeout=timeout,
    )


def stub_invocations(tmp, tool):
    path = Path(tmp) / "stub_log" / f"{tool}.jsonl"
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def make_vcf_text(samples, formats=("GT",), records=(), contigs=("chr1",)):
    lines = ["##fileformat=VCFv4.2"]
    for contig in contigs:
        lines.append(f"##contig=<ID={contig},length=1000000>")
    for fmt in formats:
        lines.append(f"##FORMAT=<ID={fmt},Number=1,Type=Float,Description=\"stub\">")
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))
    for rec in records:
        lines.append(rec if isinstance(rec, str) else "\t".join(rec))
    return "\n".join(lines) + "\n"
