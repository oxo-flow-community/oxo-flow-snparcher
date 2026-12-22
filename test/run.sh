#!/usr/bin/env bash
# Acceptance test for the oxo-flow-snparcher port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
export OXO

echo "==> guard: no container directives in tracked *.oxoflow (all rules run on conda/pixi)"
# Scope to tracked workflow files: local checkouts or engine builds under the
# repo root can contain templates with container directives; untracked files
# must not trip this guard. CI uses only the tracked workflow.
workflow_files=$(git ls-files '*.oxoflow')
if [ -z "$workflow_files" ]; then
  echo "guard: no tracked *.oxoflow files found (run from the repository checkout)"
  exit 1
fi
container_hits=$(git ls-files -z '*.oxoflow' | xargs -0 grep -nHE '\b(docker|singularity)[[:space:]]*=' || true)
if [ -n "$container_hits" ]; then
  echo "container directives remain in workflow files:"
  echo "$container_hits"
  exit 1
fi

echo "==> helper bundle hash matches envs/deepvariant.yaml"
python3 - <<'PY'
import hashlib, os, re, sys
root = "envs/_tools/deepvariant_1_10_0"
digest = hashlib.sha256()
files = []
for dirpath, dirnames, filenames in os.walk(root):
    dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
    for name in sorted(filenames):
        if name.endswith(".pyc"):
            continue
        files.append(os.path.join(dirpath, name))
for path in sorted(files):
    rel = os.path.relpath(path, root).replace(os.sep, "/")
    data = open(path, "rb").read()
    digest.update(rel.encode("utf-8") + b"\0")
    digest.update(len(data).to_bytes(8, "big"))
    digest.update(data)
actual = digest.hexdigest()
text = open("envs/deepvariant.yaml", encoding="utf-8").read()
m = re.search(r"(?m)^# helper-bundle-sha256:\s*([0-9a-f]{64})\s*$", text)
if not m:
    sys.exit("envs/deepvariant.yaml must embed '# helper-bundle-sha256: <sha256>'")
if m.group(1) != actual:
    sys.exit("envs/deepvariant.yaml helper-bundle-sha256 is stale (%s != %s); update it after changing %s" % (m.group(1), actual, root))
PY

echo "==> env spec, launcher and container-path static checks"
python3 - <<'PY'
import sys
spec = open("envs/deepvariant.yaml", encoding="utf-8").read()
for needle in (
    "tensorflow==2.16.1", "tf-keras==2.16.0", "keras==3.5.0",
    "jax==0.4.30", "jaxlib==0.4.30", "ml-dtypes==0.3.2",
    "etils==1.7.0", "intervaltree==3.1.0", "ml_collections==0.1.1",
    "psutil==5.9.8", "unzip=6.0", "samtools=1.15.1", "bcftools=1.15.1",
    "parallel=20260922", "setuptools==70.3.0",
):
    if needle not in spec:
        sys.exit("envs/deepvariant.yaml missing required pin %r" % needle)
cli = open("envs/_tools/deepvariant_1_10_0/deepvariant_1_10_0/cli.py", encoding="utf-8").read()
if "sys.executable" not in cli or "/usr/bin/python3" in cli:
    sys.exit("cli.py must run zipapp main with sys.executable, not /usr/bin/python3")
for needle in ("_extract_zip", "os.symlink", "GLIBC >= 2.34"):
    if needle not in cli:
        sys.exit("cli.py missing expected launcher/glibc guard %r" % needle)
setup = open("envs/_tools/deepvariant_1_10_0/setup.py", encoding="utf-8").read()
if "_BUILD_ROOT" not in setup:
    sys.exit("setup.py must keep downloaded/build artifacts out of the repo tree")
pyproject = open("envs/_tools/deepvariant_1_10_0/pyproject.toml", encoding="utf-8").read()
for needle in ("setuptools==70.3.0", "wheel==0.44.0", "setuptools.build_meta"):
    if needle not in pyproject:
        sys.exit("pyproject.toml must pin build backend %r" % needle)
wf = open("main.oxoflow", encoding="utf-8").read()
if "/opt/" in wf or "/usr/local/" in wf:
    sys.exit("main.oxoflow still contains an absolute container path")
PY

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs (CI-fresh clones are unaffected) — start every suite
# from a clean slate.
rm -rf results .oxo-flow logs

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -qE "would (execute|run)" /tmp/oxo-dryrun-$$.txt

echo "==> per-sample mark_duplicates override dry-run (metadata_file)"
md=$(mktemp -d)
# oxo-flow >= 0.38 resolves conda specs, scripts and relative inputs from the
# workflow directory and fails closed when they are missing. Stage the
# repo-relative assets into the temp workflow dir (without copying them).
ln -s "$PWD/envs" "$md/envs"
ln -s "$PWD/scripts" "$md/scripts"
ln -s "$PWD/raw" "$md/raw"
mkdir -p "$md/test"
ln -s "$PWD/test/fixtures" "$md/test/fixtures"
awk '/^author =/{print; print "metadata_file = \"samples.tsv\""; next} {print}' main.oxoflow > "$md/main.oxoflow"
printf 'sample\tmark_duplicates\nsample1\ttrue\nsample2\tfalse\n' > "$md/samples.tsv"
"$OXO" dry-run "$md/main.oxoflow" --samples first:2 mark_duplicates=false > /tmp/oxo-meta-$$.txt 2>&1
grep -q "markdup_library_library_u1_cohort_sample1.*\[run" /tmp/oxo-meta-$$.txt || { echo "per-sample markdup override not applied (sample1)"; exit 1; }
# Engines before 0.17 predate [[values]] values_from wiring: there the merge
# gather instance has no library infix, while 0.17+ (including the pinned
# v0.38.0 CI engine) fans it out as ..._library_u1_.... Accept both eras.
grep -qE "merge_library_level_bams(_library_u1)?_cohort_sample2.*\[run" /tmp/oxo-meta-$$.txt || { echo "per-sample nomarkdup override not applied (sample2)"; exit 1; }
# The row wins BOTH directions: with config mark_duplicates=true, sample2's
# row `false` must still take the no-markdup path (global true overridden).
"$OXO" dry-run "$md/main.oxoflow" --samples first:2 mark_duplicates=true > /tmp/oxo-meta-true-$$.txt 2>&1
grep -q "markdup_library_library_u1_cohort_sample1.*\[run" /tmp/oxo-meta-true-$$.txt || { echo "per-sample markdup override not applied (sample1, config true)"; exit 1; }
grep -qE "merge_library_level_bams(_library_u1)?_cohort_sample2.*\[run" /tmp/oxo-meta-true-$$.txt || { echo "row value must win over global true (sample2)"; exit 1; }
! grep -q "markdup_library_library_u1_cohort_sample2.*\[run" /tmp/oxo-meta-true-$$.txt || { echo "row false must close the markdup gate despite global true (sample2)"; exit 1; }
# Any other value (e.g. "foo") must NOT override: it falls back to the global
# key — with config false, sample2 takes the no-markdup path and the markdup
# gate must NOT also open (no double-run).
printf 'sample\tmark_duplicates\nsample1\ttrue\nsample2\tfoo\n' > "$md/samples.tsv"
"$OXO" dry-run "$md/main.oxoflow" --samples first:2 > /tmp/oxo-meta-foo-$$.txt 2>&1
grep -q "markdup_library_library_u1_cohort_sample1.*\[run" /tmp/oxo-meta-foo-$$.txt || { echo "per-sample markdup override not applied (sample1, non-boolean value case)"; exit 1; }
grep -qE "merge_library_level_bams(_library_u1)?_cohort_sample2.*\[run" /tmp/oxo-meta-foo-$$.txt || { echo "non-boolean value must fall back to global (sample2)"; exit 1; }
! grep -q "markdup_library_library_u1_cohort_sample2.*\[run" /tmp/oxo-meta-foo-$$.txt || { echo "non-boolean value must not open the markdup gate (sample2 double-run)"; exit 1; }
rm -rf "$md"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow 2>&1 | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> qc_plink v2.3.1 shell (--grm-maf floor, PCS cap, 3-sample floor)"
qcdbg=$(mktemp)
"$OXO" debug main.oxoflow -r qc_plink > "$qcdbg" 2>&1
grep -qF -- '--grm-maf $GRM_MAF' "$qcdbg" || { echo "qc_plink does not pass --grm-maf to plink2"; rm -f "$qcdbg"; exit 1; }
grep -qF 'GRM_MAF=$(LC_ALL=C awk -v n="$N"' "$qcdbg" || { echo "qc_plink does not compute a locale-safe GRM_MAF from N"; rm -f "$qcdbg"; exit 1; }
grep -qF 'int(0.25 / sqrt(n) * 1e6 + 1) / 1e6' "$qcdbg" || { echo "GRM_MAF is not the upstream rounded-up 0.25/sqrt(n) floor"; rm -f "$qcdbg"; exit 1; }
grep -qF 'set -euo pipefail' "$qcdbg" || { echo "qc_plink does not fail fast on plink2/awk errors"; rm -f "$qcdbg"; exit 1; }
grep -qF 'PCS=$(( N - 1 < 10 ? N - 1 : 10 ))' "$qcdbg" || { echo "qc_plink PCS is not capped at 10 (qc_pca_dims default)"; rm -f "$qcdbg"; exit 1; }
grep -qF 'QC needs at least 3 samples' "$qcdbg" || { echo "qc_plink lost the upstream 3-sample floor"; rm -f "$qcdbg"; exit 1; }
grep -qF 'modules.qc.min_depth' "$qcdbg" || { echo "qc_plink N<3 message does not name upstream config keys"; rm -f "$qcdbg"; exit 1; }

# Split the expanded shell into the three tool invocations and check the
# flags each one must (and must not) carry.
first_plink2=$(sed -n '/^plink2 --vcf /,/^N=/p' "$qcdbg")
second_plink2=$(sed -n '/^plink2 --bfile /,/^plink --vcf/p' "$qcdbg" | sed '$d')
plink_call=$(sed -n '/^plink --vcf /,/^$/p' "$qcdbg")
grep -qF -- '--mind 0.49' <<<"$first_plink2" || { echo "first plink2 call lost --mind"; rm -f "$qcdbg"; exit 1; }
grep -qF -- '--make-bed' <<<"$first_plink2" || { echo "first plink2 call lost --make-bed"; rm -f "$qcdbg"; exit 1; }
grep -qF -- '--const-fid &> logs/qc/plink.txt' <<<"$first_plink2" || { echo "first plink2 call lost --const-fid"; rm -f "$qcdbg"; exit 1; }
! grep -qF -- '--pca' <<<"$first_plink2" || { echo "first plink2 call must not run --pca"; rm -f "$qcdbg"; exit 1; }
! grep -qF -- '--bad-freqs' <<<"$first_plink2" || { echo "first plink2 call must not pass --bad-freqs"; rm -f "$qcdbg"; exit 1; }
grep -qF -- '--bad-freqs' <<<"$second_plink2" || { echo "second plink2 call lost --bad-freqs"; rm -f "$qcdbg"; exit 1; }
grep -qF -- '--make-king square' <<<"$second_plink2" || { echo "second plink2 call lost --make-king square"; rm -f "$qcdbg"; exit 1; }
grep -qF -- '--distance square' <<<"$plink_call" || { echo "plink call lost --distance square"; rm -f "$qcdbg"; exit 1; }
rm -f "$qcdbg"

echo "==> qc_plink env pins plink2 >=2.0.0b1 and plink exactly"
grep -qE '^[[:space:]]*-[[:space:]]*plink2=2\.0\.0b1\.post4$' envs/qc_plink.yaml || { echo "envs/qc_plink.yaml does not pin plink2=2.0.0b1.post4"; exit 1; }
grep -qE '^[[:space:]]*-[[:space:]]*plink=1\.90$' envs/qc_plink.yaml || { echo "envs/qc_plink.yaml lost exact plink pin"; exit 1; }

echo "==> v2.3.1 temporary markers (temporary=true; fastp JSON protected)"
python3 -I - <<'PY'
"""Assert the v2.3.1 temp markers map to oxo-flow's success-path temporary flag.

Engine 0.35.0's temp_output removes files only when the rule FAILS; temporary
is the success-path sweep (after every dependent completes). A rule-level
temporary deletes all outputs, so fastp's JSON -- which upstream keeps and
collect_fastp_stats rereads -- is declared protected_output.
"""
import sys

try:
    import tomllib
except ModuleNotFoundError:
    sys.exit("test/run.sh needs Python 3.11+ (tomllib) for the temp-marker checks")

with open("main.oxoflow", "rb") as handle:
    rules = {rule["name"]: rule for rule in tomllib.load(handle)["rules"]}


def require(name, condition, message):
    if not condition:
        sys.exit(f"{name}: {message}")


def require_temporary(name):
    rule = rules[name]
    require(name, rule.get("temporary") is True, "expected temporary = true")
    require(
        name,
        "temp_output" not in rule,
        "temp_output is failure-only cleanup in engine 0.35.0; use temporary = true",
    )


for name in ("fastp", "fastp_srr"):
    rule = rules[name]
    require_temporary(name)
    require(
        name,
        "results/fastp/{sample}/{sample}/{library}.json" in rule.get("protected_output", []),
        "fastp JSON must be protected_output: upstream keeps it and collect_fastp_stats rereads it",
    )

require_temporary("genmap_index")
for name in ("joint_genomics_db_import", "joint_genomics_db_import_long"):
    rule = rules[name]
    require_temporary(name)
    require(
        name,
        {"results/gatk_genomics_db", "results/gatk_genomics_db.tar"} <= set(rule["output"]),
        "both the GenomicsDB directory and its tar must be outputs",
    )
for name in ("gatk_genomics_db_import_interval", "gatk_genomics_db_import_interval_long"):
    rule = rules[name]
    require_temporary(name)
    require(
        name,
        "results/gatk_genomics_db/L{db_interval}.tar" in rule["output"],
        "the per-shard GenomicsDB tar must be the output",
    )
PY

echo "==> temp sweep gate: a when-false twin keeps the producer's temporary output"
# README deviation 18: the short/long genotyper twins both depend on the
# GenomicsDB archive, and the skipped twin never completes, so the sweep
# retains the archive. This synthetic workflow pins that engine behaviour;
# if it ever changes, the deviation (and the port's expectations) can change.
twin=$(mktemp -d)
cat > "$twin/twin.oxoflow" <<'EOF'
[workflow]
name = "twin_gate"

[[rules]]
name = "producer"
input = []
output = ["out/archive"]
temporary = true
shell = "mkdir -p out && echo archive > out/archive"

[[rules]]
name = "consumer_short"
input = ["out/archive"]
output = ["out/short.txt"]
when = "true"
shell = "cp out/archive out/short.txt"

[[rules]]
name = "consumer_long"
input = ["out/archive"]
output = ["out/long.txt"]
when = "false"
shell = "cp out/archive out/long.txt"

[[rules]]
name = "pruned_producer"
input = []
output = ["out/pruned"]
temporary = true
shell = "echo pruned > out/pruned"

[[rules]]
name = "pruned_consumer"
input = ["out/pruned"]
output = ["out/pruned.txt"]
shell = "cp out/pruned out/pruned.txt"
EOF
"$OXO" run --no-color --workdir "$twin" "$twin/twin.oxoflow" > "$twin/run.log" 2>&1 || { echo "synthetic twin workflow failed"; rm -rf "$twin"; exit 1; }
test -f "$twin/out/short.txt" || { echo "synthetic twin's active consumer did not run"; rm -rf "$twin"; exit 1; }
test ! -e "$twin/out/long.txt" || { echo "when-false twin consumer ran"; rm -rf "$twin"; exit 1; }
test -f "$twin/out/pruned.txt" || { echo "synthetic sweep control consumer did not run"; rm -rf "$twin"; exit 1; }
test ! -e "$twin/out/pruned" || { echo "temporary sweep is inactive in the synthetic workflow; the twin assertion would be vacuous"; rm -rf "$twin"; exit 1; }
test -f "$twin/out/archive" || { echo "engine now prunes a temporary output with a pending when-false dependent; update README deviation 18"; rm -rf "$twin"; exit 1; }
rm -rf "$twin"

echo "==> env-pin audit, container sweep and workflow hygiene"
python3 -B test/test_env_pins.py

echo "==> executed script failure/stale/branch tests (prepare_plink_inputs, vcftools_individuals)"
python3 -B test/test_plink_inputs.py
python3 -B test/test_vcftools_individuals.py

echo "==> executed boundary-stub rule shell tests (all findings + sweep + branches)"
python3 -B test/test_rules_core.py
python3 -B test/test_rules_sweep.py
python3 -B test/test_scripts_misc.py

echo "==> executed stale-index cleanup on all 39 index-producing short/long rule shells"
python3 -B test/test_index_cleanup.py

echo "==> dry-run plan gates (long-contig modes, library fan-out, flags, input types)"
python3 -B test/test_plans.py

echo "==> cluster-path mock-SLURM parity (long-contig twins, intervals)"
python3 -B test/test_cluster_parity.py

echo "==> documentation accuracy guards (README commands, QC minimum, docs split, metadata)"
python3 -B test/test_docs_accuracy.py

echo "==> mutation sensitivity checks (54 revert cases)"
python3 -B test/test_mutations.py

echo "PASS"
