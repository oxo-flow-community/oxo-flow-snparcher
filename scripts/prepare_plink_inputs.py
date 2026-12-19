#!/usr/bin/env python3
"""Normalize QC-local contig labels for PLINK and copy the matching FAI.

Port of the snpArcher qc module `prepare_plink_inputs` run block
(workflow/modules/qc/Snakefile): rewrites the reference FAI with the
QC-local plink_contig names and runs `bcftools annotate --rename-chrs`
on the pruned VCF.  Requires bcftools on PATH (the qc_subsample
environment).

Outputs are staged in a job-private directory and validated before they are
published; a failed bcftools step, a truncated BGZF file, or an invalid CSI
index aborts the rule instead of leaving partial or stale outputs behind.

Usage:
    prepare_plink_inputs.py <vcf> <contig_map.tsv> <ref.fai>
        <out.vcf> <out.fai> <log>
"""

import os
import shutil
import struct
import subprocess
import sys
import tempfile
import zlib

# Standard 28-byte empty BGZF block appended by bgzip/htslib at end of stream.
BGZF_EOF = bytes.fromhex(
    "1f8b08040000000000ff0600424302001b0003000000000000000000"
)


class ToolError(RuntimeError):
    pass


def load_contig_map(map_file):
    rename_map = {}
    with open(map_file) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = {"original_contig", "plink_contig", "admixture_id"}
        if not required.issubset(set(header)):
            raise ValueError(f"Contig map is missing required column(s): {sorted(required)}")
        orig_i = header.index("original_contig")
        plink_i = header.index("plink_contig")
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            rename_map[fields[orig_i]] = fields[plink_i]
    return rename_map


def _remove_paths(paths):
    for path in paths:
        try:
            os.remove(path)
        except FileNotFoundError:
            pass


def _run_tool(cmd, log_path):
    with open(log_path, "ab") as log_handle:
        log_handle.write(("\n$ " + " ".join(cmd) + "\n").encode())
        log_handle.flush()
        proc = subprocess.run(
            cmd, stdout=log_handle, stderr=subprocess.STDOUT, check=False
        )
    if proc.returncode != 0:
        raise ToolError(
            f"{cmd[0]} {cmd[1] if len(cmd) > 1 else ''} failed with exit status "
            f"{proc.returncode}; see log: {log_path}"
        )


def _read_bgzf(path, what):
    """Validate a BGZF member stream and return its decompressed bytes."""
    if not os.path.isfile(path):
        raise ValueError(f"{what} is missing: {path}")
    with open(path, "rb") as handle:
        data = handle.read()
    if not data:
        raise ValueError(f"{what} is empty: {path}")
    pos = 0
    members = 0
    payload = bytearray()
    last_block = None
    while pos < len(data):
        if len(data) - pos < 18:
            raise ValueError(f"{what} is truncated or not BGZF: {path}")
        if data[pos:pos + 2] != b"\x1f\x8b" or data[pos + 2] != 8:
            raise ValueError(f"{what} is not gzip/BGZF: {path}")
        flags = data[pos + 3]
        if not (flags & 0x04) or (flags & 0xE0):
            raise ValueError(f"{what} has no BGZF FEXTRA header: {path}")
        xlen = struct.unpack_from("<H", data, pos + 10)[0]
        header_end = pos + 12 + xlen
        if xlen < 6 or header_end > len(data):
            raise ValueError(f"{what} has a malformed BGZF header: {path}")
        extra = data[pos + 12:header_end]
        bsize = None
        offset = 0
        while offset + 4 <= len(extra):
            si1, si2 = extra[offset], extra[offset + 1]
            slen = struct.unpack_from("<H", extra, offset + 2)[0]
            sub = extra[offset + 4:offset + 4 + slen]
            if (si1, si2) == (66, 67) and slen == 2:
                bsize = struct.unpack_from("<H", sub, 0)[0]
            offset += 4 + slen
        if bsize is None:
            raise ValueError(f"{what} has no BGZF BC subfield: {path}")
        block_len = bsize + 1
        if block_len < header_end - pos + 8 or pos + block_len > len(data):
            raise ValueError(f"{what} has a truncated BGZF block: {path}")
        block = data[pos:pos + block_len]
        crc, isize = struct.unpack_from("<II", block, block_len - 8)
        decompressor = zlib.decompressobj(-15)
        try:
            part = decompressor.decompress(block[header_end - pos:block_len - 8])
            part += decompressor.flush()
        except zlib.error as exc:
            raise ValueError(f"{what} has corrupt BGZF data: {path} ({exc})") from exc
        if decompressor.unused_data:
            raise ValueError(f"{what} has trailing compressed data: {path}")
        if len(part) != isize or (zlib.crc32(part) & 0xFFFFFFFF) != crc:
            raise ValueError(f"{what} failed BGZF CRC/length validation: {path}")
        payload.extend(part)
        members += 1
        last_block = block
        pos += block_len
    if members == 0 or last_block != BGZF_EOF:
        raise ValueError(f"{what} is missing the BGZF EOF marker (truncated): {path}")
    return bytes(payload)


def _validate_vcf_gz(path, what):
    payload = _read_bgzf(path, what)
    lines = payload.splitlines()
    if not lines or not lines[0].startswith(b"##fileformat=VCF"):
        raise ValueError(f"{what} is not a readable VCF: {path}")
    if not any(line.startswith(b"#CHROM\t") for line in lines):
        raise ValueError(f"{what} has no #CHROM header line: {path}")


def _validate_csi(path, what):
    payload = _read_bgzf(path, what)
    if len(payload) < 16 or payload[:4] != b"CSI\x01":
        raise ValueError(f"{what} is not a valid CSI index: {path}")
    min_shift, depth, l_aux = struct.unpack_from("<iii", payload, 4)
    if min_shift < 0 or depth < 0 or l_aux < 0:
        raise ValueError(f"{what} has invalid CSI header fields: {path}")
    if 16 + l_aux + 4 > len(payload):
        raise ValueError(f"{what} has a truncated CSI header: {path}")
    n_ref = struct.unpack_from("<i", payload, 16 + l_aux)[0]
    if n_ref < 0:
        raise ValueError(f"{what} has an invalid CSI reference count: {path}")


def _validate_fai(path, what):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise ValueError(f"{what} is missing or empty: {path}")
    with open(path) as handle:
        for line in handle:
            if line.strip() and len(line.rstrip("\n").split("\t")) < 5:
                raise ValueError(f"{what} has a malformed FAI line: {path}")


def _stage_publish(src, dst):
    parent = os.path.dirname(os.path.abspath(dst))
    os.makedirs(parent, exist_ok=True)
    tmp = f"{dst}.tmp.{os.getpid()}"
    shutil.copyfile(src, tmp)
    return tmp, dst


def main():
    if len(sys.argv) != 7:
        print(__doc__)
        sys.exit(2)
    vcf, map_file, fai, out_vcf, out_fai, log = sys.argv[1:]
    index_path = out_vcf + ".csi"
    declared = [out_vcf, index_path, out_vcf + ".tbi", out_fai]
    log_parent = os.path.dirname(os.path.abspath(log))
    os.makedirs(log_parent, exist_ok=True)
    with open(log, "wb"):
        pass
    _remove_paths(declared)

    tmp_files = []
    try:
        rename_map = load_contig_map(map_file)
        with tempfile.TemporaryDirectory(prefix="prepare_plink_inputs_") as scratch:
            staged_vcf = os.path.join(scratch, "plink_input.vcf.gz")
            staged_index = staged_vcf + ".csi"
            staged_fai = os.path.join(scratch, "ref.fai")
            rename_path = os.path.join(scratch, "contig_rename.tsv")

            with open(rename_path, "w") as handle:
                for original, plink_name in rename_map.items():
                    handle.write(f"{original}\t{plink_name}\n")

            with open(fai) as src, open(staged_fai, "w") as dst:
                for line in src:
                    fields = line.split()
                    if fields:
                        fields[0] = rename_map.get(fields[0], fields[0])
                        dst.write("\t".join(fields) + "\n")

            with open(log, "ab") as handle:
                handle.write(
                    f"prepare_plink_inputs: vcf={vcf} fai={fai} "
                    f"contigs={len(rename_map)}\n".encode()
                )
            _run_tool(
                ["bcftools", "annotate", "--rename-chrs", rename_path, vcf,
                 "-O", "z", "-o", staged_vcf],
                log,
            )
            _validate_vcf_gz(staged_vcf, "bcftools annotate output")
            _run_tool(["bcftools", "index", "-f", "-c", staged_vcf], log)
            _validate_csi(staged_index, "bcftools CSI index")
            _validate_fai(staged_fai, "renamed reference FAI")

            tmp_files = [
                _stage_publish(staged_index, index_path),
                _stage_publish(staged_vcf, out_vcf),
                _stage_publish(staged_fai, out_fai),
            ]
            for tmp, dst in tmp_files:
                os.replace(tmp, dst)
            tmp_files = []
            with open(log, "ab") as handle:
                handle.write(b"prepare_plink_inputs: published outputs\n")
    except Exception as exc:
        _remove_paths(declared)
        for tmp, _dst in tmp_files:
            _remove_paths([tmp])
        message = f"ERROR: prepare_plink_inputs failed: {exc}"
        try:
            with open(log, "ab") as handle:
                handle.write((message + "\n").encode())
        except OSError:
            pass
        print(message, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
