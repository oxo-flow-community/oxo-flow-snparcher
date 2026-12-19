#!/usr/bin/env python3
"""Compute per-individual depth, missingness, het, and filter summary.

Port of the snpArcher qc module `vcftools_individuals` run block
(workflow/modules/qc/Snakefile): runs vcftools FILTER-summary/het/
missing-indv, computes per-sample SNP depth from FORMAT/DP (vcftools
--depth) or FORMAT/AD (summed AD alleles) or writes NA, then writes the
min_depth sample-include list.  Requires vcftools on PATH (the
qc_vcftools environment).

Every vcftools invocation is checked for a non-zero exit status and for the
declared output it must produce.  Outputs are staged in a job-private
directory and published only after all checks pass; a failure removes any
stale declared outputs instead of silently retaining all samples or leaving
partial results.

Usage:
    vcftools_individuals.py <vcf> <prefix> <min_depth> <log>
        <out.idepth> <out.imiss> <out.samps.txt> <out.summ> <out.het>
"""

import gzip
import math
import os
import shutil
import subprocess
import sys
import tempfile


class ToolError(RuntimeError):
    pass


def _open_vcf_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def _read_vcf_header(path):
    format_ids = set()
    samples = []
    chrom_header_seen = False
    with _open_vcf_text(path) as handle:
        for line in handle:
            if line.startswith("##FORMAT=<ID="):
                format_id = line.split("##FORMAT=<ID=", 1)[1].split(",", 1)[0]
                format_ids.add(format_id)
            elif line.startswith("#CHROM"):
                chrom_header_seen = True
                samples = line.rstrip("\n").split("\t")[9:]
                break
    if not chrom_header_seen:
        raise ValueError(f"VCF has no #CHROM header line: {path}")
    if not samples:
        raise ValueError(
            f"VCF has zero sample columns in its #CHROM header: {path} "
            "(the QC module requires at least one sample)"
        )
    return format_ids, samples


def _finite_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def _normalize_depth_file(path):
    rows = []
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split()
        required = {"INDV", "N_SITES", "MEAN_DEPTH"}
        if not required.issubset(set(header)):
            raise ValueError(f"Depth file is missing required columns: {path}")
        indv_i = header.index("INDV")
        nsites_i = header.index("N_SITES")
        mean_i = header.index("MEAN_DEPTH")
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split()
            mean_depth = _finite_float(fields[mean_i]) if len(fields) > mean_i else None
            rows.append((
                fields[indv_i],
                fields[nsites_i],
                "NA" if mean_depth is None else f"{mean_depth:.6g}",
            ))
    with open(path, "w") as handle:
        handle.write("INDV\tN_SITES\tMEAN_DEPTH\n")
        for indv, nsites, mean_depth in rows:
            handle.write(f"{indv}\t{nsites}\t{mean_depth}\n")


def _ad_depth(ad_value):
    if ad_value in {"", "."}:
        return None
    values = ad_value.split(",")
    if not values:
        return None
    depths = []
    for value in values:
        depth = _finite_float(value)
        if depth is None:
            return None
        depths.append(depth)
    return sum(depths)


def _write_ad_depth(vcf_path, depth_path, samples):
    sums = {sample: 0.0 for sample in samples}
    counts = {sample: 0 for sample in samples}
    with _open_vcf_text(vcf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            format_fields = fields[8].split(":")
            if "AD" not in format_fields:
                continue
            ad_i = format_fields.index("AD")
            for sample, genotype in zip(samples, fields[9:]):
                genotype_fields = genotype.split(":")
                if len(genotype_fields) <= ad_i:
                    continue
                depth = _ad_depth(genotype_fields[ad_i])
                if depth is None:
                    continue
                sums[sample] += depth
                counts[sample] += 1
    with open(depth_path, "w") as handle:
        handle.write("INDV\tN_SITES\tMEAN_DEPTH\n")
        for sample in samples:
            if counts[sample] == 0:
                handle.write(f"{sample}\t0\tNA\n")
            else:
                handle.write(f"{sample}\t{counts[sample]}\t{sums[sample] / counts[sample]:.6g}\n")


def _write_empty_depth(depth_path, samples):
    with open(depth_path, "w") as handle:
        handle.write("INDV\tN_SITES\tMEAN_DEPTH\n")
        for sample in samples:
            handle.write(f"{sample}\t0\tNA\n")


def _write_sample_filter(depth_path, samples, samps_path, min_depth, log_path):
    passing = []
    finite_depths = 0
    threshold = float(min_depth)
    with open(depth_path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if "INDV" not in header or "MEAN_DEPTH" not in header:
            raise ValueError(f"Depth file is missing required columns: {depth_path}")
        indv_i = header.index("INDV")
        mean_i = header.index("MEAN_DEPTH")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= mean_i:
                continue
            depth = _finite_float(fields[mean_i])
            if depth is None:
                continue
            finite_depths += 1
            if depth > threshold:
                passing.append(fields[indv_i])
    if finite_depths == 0:
        passing = list(samples)
        with open(log_path, "a") as handle:
            handle.write(
                "No finite per-sample SNP depth values were available; "
                "skipping min_depth sample filter and retaining all VCF samples.\n"
            )
    elif not passing:
        # v2.3.0: fail loudly instead of writing an empty include list, which
        # downstream rules would only notice as a cryptic empty-cohort error.
        message = (
            f"The QC min_depth filter removed all {finite_depths} samples: none "
            f"has a mean SNP depth above config.qc_min_depth ({min_depth}); "
            f"see {depth_path} for per-sample depths. Lower qc_min_depth for "
            "low-depth or downsampled data, or disable the QC module.\n"
        )
        with open(log_path, "a") as handle:
            handle.write(message)
        raise ValueError(message)
    with open(samps_path, "w") as handle:
        for sample in passing:
            handle.write(f"{sample}\n")


def _log_line(log_path, message):
    with open(log_path, "a") as handle:
        handle.write(message if message.endswith("\n") else message + "\n")


def _shell(args, log_path):
    with open(log_path, "ab") as handle:
        handle.write(("\n$ " + " ".join(args) + "\n").encode())
        handle.flush()
        proc = subprocess.run(args, stdout=handle, stderr=handle, check=False)
    if proc.returncode != 0:
        option = next(
            (arg for arg in args
             if arg in {"--FILTER-summary", "--depth", "--het", "--missing-indv"}),
            "",
        )
        raise ToolError(
            f"vcftools {option} failed with exit status {proc.returncode}; "
            f"see log: {log_path}"
        )


def _require_output(path, option, log_path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise ToolError(
            f"vcftools {option} exited 0 but did not produce a non-empty "
            f"output: {path}; see log: {log_path}"
        )
    with open(path) as handle:
        header = handle.readline().rstrip("\n")
    expected = {
        "--FILTER-summary": "FILTER",
        "--depth": "INDV",
        "--het": "INDV",
        "--missing-indv": "INDV",
    }[option]
    if not header.startswith(expected):
        raise ToolError(
            f"vcftools {option} output has an unexpected header "
            f"({header!r}); see log: {log_path}"
        )


def _remove_paths(paths):
    for path in paths:
        try:
            os.remove(path)
        except FileNotFoundError:
            pass


def main():
    if len(sys.argv) != 10:
        print(__doc__)
        sys.exit(2)
    (vcf, prefix, min_depth, log_path,
     depth_out, miss_out, samps_out, summ_out, het_out) = sys.argv[1:]
    declared = [depth_out, miss_out, samps_out, summ_out, het_out]
    for path in declared + [log_path]:
        parent = os.path.dirname(os.path.abspath(path))
        if parent:
            os.makedirs(parent, exist_ok=True)
    with open(log_path, "w"):
        pass
    _remove_paths(declared)

    try:
        format_ids, samples = _read_vcf_header(vcf)
        _log_line(
            log_path,
            f"vcftools_individuals: vcf={vcf} samples={len(samples)} "
            f"formats={sorted(format_ids)} min_depth={min_depth}",
        )
        with tempfile.TemporaryDirectory(prefix="vcftools_individuals_") as scratch:
            stage_prefix = os.path.join(scratch, "individuals")
            stage_depth_tool = stage_prefix + ".idepth"
            stage_miss = stage_prefix + ".imiss"
            stage_summ = stage_prefix + ".FILTER.summary"
            stage_het = stage_prefix + ".het"
            stage_depth = os.path.join(scratch, "normalized.idepth")
            stage_samps = os.path.join(scratch, "individuals.samps.txt")

            _shell(
                ["vcftools", "--gzvcf", vcf, "--FILTER-summary", "--out", stage_prefix],
                log_path,
            )
            _require_output(stage_summ, "--FILTER-summary", log_path)

            if "DP" in format_ids:
                _log_line(
                    log_path,
                    "FORMAT/DP found; computing per-sample SNP depth with vcftools --depth.",
                )
                _shell(
                    ["vcftools", "--gzvcf", vcf, "--out", stage_prefix, "--depth"],
                    log_path,
                )
                _require_output(stage_depth_tool, "--depth", log_path)
                _normalize_depth_file(stage_depth_tool)
                shutil.copyfile(stage_depth_tool, stage_depth)
            elif "AD" in format_ids:
                _log_line(
                    log_path,
                    "FORMAT/DP absent and FORMAT/AD found; computing per-sample SNP depth from summed AD values.",
                )
                _write_ad_depth(vcf, stage_depth, samples)
            else:
                _log_line(
                    log_path,
                    "FORMAT/DP and FORMAT/AD absent; writing unavailable per-sample SNP depth values.",
                )
                _write_empty_depth(stage_depth, samples)

            _shell(
                ["vcftools", "--gzvcf", vcf, "--out", stage_prefix, "--het"],
                log_path,
            )
            _require_output(stage_het, "--het", log_path)
            _shell(
                ["vcftools", "--gzvcf", vcf, "--out", stage_prefix, "--missing-indv"],
                log_path,
            )
            _require_output(stage_miss, "--missing-indv", log_path)

            _write_sample_filter(stage_depth, samples, stage_samps, min_depth, log_path)
            for path in (stage_depth, stage_miss, stage_samps, stage_summ, stage_het):
                if not os.path.isfile(path) or os.path.getsize(path) == 0:
                    raise ToolError(f"staged output is missing or empty: {path}")

            shutil.copyfile(stage_depth, depth_out)
            shutil.copyfile(stage_miss, miss_out)
            shutil.copyfile(stage_samps, samps_out)
            shutil.copyfile(stage_summ, summ_out)
            shutil.copyfile(stage_het, het_out)
            _log_line(log_path, "vcftools_individuals: published outputs")
    except Exception as exc:
        _remove_paths(declared)
        message = f"ERROR: vcftools_individuals failed: {exc}"
        try:
            _log_line(log_path, message)
        except OSError:
            pass
        print(message, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
