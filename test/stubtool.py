#!/usr/bin/env python3
"""Deterministic boundary stubs for executing oxo-flow rule shells in tests.

Invoked through tool-named symlinks in a temporary PATH directory.  Every
invocation is appended as JSONL to $STUB_LOG_DIR/<tool>.jsonl.  Failure
injection uses STUB_FAIL="tool" or "tool:substring-or-subcommand" tokens;
tool-specific switches (STUB_SAMBAMBA_NO_BAI, STUB_VCFTOOLS_DEPTHS, ...)
control payload edge cases.
"""
import gzip
import json
import os
import shutil
import struct
import sys
import zlib
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from bgzf_util import bgzf_bytes  # noqa: E402

TOOL = os.path.basename(sys.argv[0])
ARGS = sys.argv[1:]


def log(extra=None):
    log_dir = os.environ.get("STUB_LOG_DIR")
    if not log_dir:
        return
    rec = {"tool": TOOL, "argv": ARGS, "cwd": os.getcwd()}
    if extra:
        rec.update(extra)
    with open(os.path.join(log_dir, TOOL + ".jsonl"), "a") as handle:
        handle.write(json.dumps(rec) + "\n")


def should_fail():
    spec = os.environ.get("STUB_FAIL", "")
    for token in [t for t in spec.split(",") if t]:
        if token == TOOL:
            return True
        if token.startswith(TOOL + ":"):
            needle = token.split(":", 1)[1]
            if needle in ARGS or (ARGS and ARGS[0] == needle):
                return True
    return False


def die(message="stub failure"):
    sys.stderr.write(f"{TOOL}: {message}\n")
    sys.exit(1)


def opt(*names, default=None):
    for name in names:
        for i, arg in enumerate(ARGS):
            if arg == name and i + 1 < len(ARGS):
                return ARGS[i + 1]
            if arg.startswith(name + "="):
                return arg.split("=", 1)[1]
    return default


def has(*names):
    return any(name in ARGS for name in names)


def read_text(path):
    if path in (None, "-"):
        return sys.stdin.read()
    path = str(path)
    if path.endswith(".gz"):
        try:
            with gzip.open(path, "rt") as handle:
                return handle.read()
        except OSError:
            try:
                return Path(path).read_text()
            except OSError:
                return ""
    return Path(path).read_text()


def write_output(path, text, compress=False, force_bgzf=False):
    if path in (None, "-"):
        if force_bgzf:
            sys.stdout.buffer.write(bgzf_bytes(text.encode()))
        else:
            sys.stdout.write(text)
        return
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if compress or path.name.endswith(".gz"):
        path.write_bytes(bgzf_bytes(text.encode()))
    else:
        path.write_text(text)


def vcf_text(samples=("sample1",), records=()):
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=1000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    lines.extend(records)
    return "\n".join(lines) + "\n"


def positionals(skip_flags=()):
    skip = set(skip_flags)
    out, i = [], 0
    while i < len(ARGS):
        arg = ARGS[i]
        if arg in skip:
            i += 2
            continue
        if arg.startswith("-"):
            i += 1
            continue
        out.append(arg)
        i += 1
    return out


def fail_if_needed():
    if should_fail():
        die()


def cmd_bcftools():
    fail_if_needed()
    if not ARGS:
        die("missing subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    rest = ARGS
    if sub == "annotate":
        out = opt("-o", "--output")
        rename = opt("--rename-chrs")
        mapping = {}
        if rename:
            for line in Path(rename).read_text().splitlines():
                if line.strip():
                    old, new = line.split("\t")[:2]
                    mapping[old] = new
        inputs = [a for a in positionals({"-o", "--output", "--rename-chrs", "-O"})]
        source = inputs[0] if inputs else "-"
        text = read_text(source)
        if mapping:
            new_lines = []
            for line in text.splitlines():
                if line.startswith("##contig=<ID="):
                    for old, new in mapping.items():
                        line = line.replace(f"ID={old},", f"ID={new},")
                elif line and not line.startswith("#"):
                    fields = line.split("\t")
                    fields[0] = mapping.get(fields[0], fields[0])
                    line = "\t".join(fields)
                new_lines.append(line)
            text = "\n".join(new_lines) + "\n"
        if os.environ.get("STUB_BCFTOOLS_INVALID"):
            Path(out).write_bytes(b"not-bgzf")
        else:
            write_output(out, text, compress=True)
    elif sub == "index":
        inputs = positionals({"-o", "--output"})
        target = inputs[-1]
        if has("-t", "--tbi"):
            idx = target + ".tbi"
            payload = b"TBI\x01" + b"\x00" * 8
        else:
            idx = target + ".csi"
            payload = b"CSI\x01" + struct.pack("<iii", 14, 5, 0) + struct.pack("<i", 1) + b"\x00" * 8
        if not os.environ.get("STUB_BCFTOOLS_INDEX_EMPTY"):
            Path(idx).write_bytes(bgzf_bytes(payload))
    elif sub in ("view", "sort", "concat", "+fill-tags", "+prune"):
        if sub == "+fill-tags":
            data = sys.stdin.read()
            if "-o" in ARGS or "--output" in ARGS:
                write_output(opt("-o", "--output"), data)
            else:
                sys.stdout.write(data)
            return
        out = opt("-o", "--output")
        if sub == "concat":
            lst = opt("-f")
            if lst:
                inputs = [l.strip() for l in Path(lst).read_text().splitlines() if l.strip()]
            else:
                inputs = positionals({"-o", "--output", "-O", "-T", "-f"})
            texts = [read_text(p) for p in inputs]
            merged_lines = []
            for n, text in enumerate(texts):
                for line in text.splitlines():
                    if n == 0 or not line.startswith("#"):
                        merged_lines.append(line)
            data = "\n".join(merged_lines) + "\n"
        elif sub == "+prune":
            inputs = positionals({"-o", "--output", "-O", "-w", "-n", "-N", "--random-seed"})
            data = read_text(inputs[0] if inputs else "-")
        else:
            inputs = positionals({"-o", "--output", "-O", "-S", "-f", "-e",
                                  "-t", "-T", "-m", "-M", "-v", "-i"})
            source = inputs[0] if inputs else "-"
            data = read_text(source)
            if sub == "view" and has("-S") and "#CHROM" in data:
                keep = [l.strip() for l in Path(opt("-S")).read_text().splitlines() if l.strip()]
                lines = []
                for line in data.splitlines():
                    if line.startswith("#CHROM"):
                        fields = line.split("\t")
                        header = fields[:9] + [s for s in fields[9:] if s in keep]
                        lines.append("\t".join(header))
                    elif line.startswith("#"):
                        lines.append(line)
                    else:
                        fields = line.split("\t")
                        samples = data.split("#CHROM", 1)[1].splitlines()[0].split("\t")[9:]
                        values = fields[9:]
                        lines.append("\t".join(fields[:9] + [v for s, v in zip(samples, values) if s in keep]))
                data = "\n".join(lines) + "\n"
        if sub == "view" and has("-h"):
            header = [l for l in data.splitlines() if l.startswith("#")]
            sys.stdout.write("\n".join(header) + "\n")
            return
        if os.environ.get("STUB_BCFTOOLS_EMPTY_OUTPUT") and sub in ("view", "sort", "concat"):
            if sub == "sort" and out is not None:
                Path(out).parent.mkdir(parents=True, exist_ok=True)
                Path(out).write_bytes(b"")
                return
            data = ""
        # -Ou / -O u / raw pipes go to stdout; -Oz / -O z to out
        text_to = out if out else "-"
        compress = has("-Oz", "-z") or (out is not None and out.endswith(".gz"))
        if has("-Ou", "-O", "u") and not compress and out is None:
            sys.stdout.write(data)
        elif out is None and not compress:
            sys.stdout.write(data)
        else:
            write_output(text_to, data, compress=compress)
    elif sub == "query":
        fmt = opt("-f", "--format", default="")
        inputs = positionals({"-f", "--format"})
        source = inputs[-1] if inputs else "-"
        n_override = os.environ.get("STUB_QUERY_LINES")
        if "%CHROM\\t%POS\\n" in fmt or fmt == "%CHROM\\t%POS\\n":
            if n_override is not None:
                count = int(n_override)
            else:
                text = read_text(source)
                count = sum(1 for l in text.splitlines() if l and not l.startswith("#"))
            sys.stdout.write("".join(f"chr1\t{i + 1}\n" for i in range(count)))
        else:
            count = int(os.environ.get("STUB_SNPQC_LINES", "2"))
            for i in range(count):
                sys.stdout.write(f"chr1\t{i + 1}\t.\t0.25\t30\t0.1\t1\t1\t50\t0.2\n")
    elif sub == "mpileup":
        sys.stdout.write(vcf_text(("sample1",)))
    elif sub == "call":
        out = opt("-o", "--output")
        data = sys.stdin.read()
        if not data.strip():
            data = vcf_text(("sample1",))
        write_output(out, data, compress=True)
    else:
        die(f"unsupported subcommand {sub}")


def cmd_samtools():
    fail_if_needed()
    if not ARGS:
        die("missing subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    if sub == "sort":
        out = opt("-o", "--output")
        data = sys.stdin.buffer.read()
        if os.environ.get("STUB_SAMTOOLS_SORT_ALWAYS_EMPTY"):
            data = b""
        Path(out).write_bytes(data)
    elif sub == "quickcheck":
        for path in positionals():
            p = Path(path)
            if not p.exists() or p.stat().st_size == 0:
                die(f"quickcheck: missing/empty {path}")
            data = p.read_bytes()
            if not (data.startswith(b"BAM\x01") or b"@HD" in data):
                die(f"quickcheck: invalid BAM {path}")
    elif sub == "view":
        files = positionals()
        source = files[-1] if files else "-"
        data = read_text(source)
        if has("-H"):
            for line in data.splitlines():
                if line.startswith("@"):
                    sys.stdout.write(line + "\n")
        else:
            sys.stdout.write(data)
    elif sub == "idxstats":
        files = positionals()
        target = files[-1]
        bai = Path(target + ".bai")
        if not bai.exists() or bai.stat().st_size == 0 or not bai.read_bytes().startswith(b"BAI\x01"):
            die(f"idxstats: missing or invalid index for {target}")
        sys.stdout.write("chr1\t1000\t10\t0\n")
    elif sub == "index":
        inputs = positionals()
        target = inputs[0]
        out = inputs[1] if len(inputs) > 1 else target + (".csi" if has("-c") else ".bai")
        payload = b"CSI\x01stub" if has("-c") else b"BAI\x01stub"
        Path(out).write_bytes(payload)
    elif sub == "faidx":
        target = positionals()[0]
        text = read_text(target)
        seq_len = sum(len(l) for l in text.splitlines() if l and not l.startswith(">"))
        Path(target + ".fai").write_text(f"chr1\t{seq_len}\t6\t{seq_len}\t{seq_len + 1}\n")
        Path(target + ".gzi").write_bytes(b"gzi\n")
    elif sub == "dict":
        out = opt("-o", "--output")
        text = read_text(positionals()[0])
        seq_len = sum(len(l) for l in text.splitlines() if l and not l.startswith(">"))
        Path(out).write_text(f"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{seq_len}\n")
    elif sub == "coverage":
        out = opt("-o", "--output")
        Path(out).write_text("#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\n"
                             "chr1\t1\t1000\t10\t900\t90.0\t10.5\n")
    elif sub == "flagstat":
        sys.stdout.write("100\t0\tprimary\n2\t0\tprimary duplicates\n98\t0\tprimary mapped\n"
                         "98.00%\t0\tprimary mapped %\n96.00%\t0\tproperly paired %\n")
    elif sub == "merge":
        out = opt("-f", default=None)
        files = positionals({"-o", "--output"})
        if out is None:
            out = files[0]
            files = files[1:]
        Path(out).write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:stub\tSM:sample1\n")
    elif sub == "collate":
        sys.stdout.buffer.write(sys.stdin.buffer.read())
    elif sub == "fastq":
        out1 = opt("-1")
        out2 = opt("-2")
        out0 = opt("-0")
        singleton_out = opt("-s")
        r1, r2, unpaired, singleton = [], [], [], []
        for line in sys.stdin.read().splitlines():
            if not line or line.startswith("@"):
                continue
            fields = line.split("\t")
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            if flag & 0x900:
                continue
            record = f"@{fields[0]}\n{fields[9]}\n+\n{fields[10]}\n"
            if flag & 0x1:
                if flag & 0x40:
                    r1.append(record)
                elif flag & 0x80:
                    r2.append(record)
                else:
                    singleton.append(record)
            else:
                unpaired.append(record)
        if out1 and r1:
            write_output(out1, "".join(r1), compress=True)
        if out2 and r2:
            write_output(out2, "".join(r2), compress=True)
        if out0 and unpaired:
            write_output(out0, "".join(unpaired), compress=True)
        if singleton_out and singleton:
            write_output(singleton_out, "".join(singleton), compress=True)
    else:
        die(f"unsupported subcommand {sub}")


def cmd_bwa():
    fail_if_needed()
    if ARGS and ARGS[0] == "mem":
        ARGS.pop(0)
        rg = opt("-R", default="@RG\\tID:sample1\\tSM:sample1\\tLB:u1")
        header = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:1000"]
        for item in rg.strip("'\"").split("\\t"):
            header.append(("@" + item) if item.startswith("RG") else item)
        out = "\n".join(header) + "\nread1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
        if os.environ.get("STUB_BWA_FULL_THEN_FAIL"):
            sys.stdout.write(out)
            sys.stdout.flush()
            die("bwa mem failed after writing a complete valid SAM stream")
        if os.environ.get("STUB_BWA_PARTIAL"):
            sys.stdout.write(header[0] + "\n")
            die("bwa mem failed after partial header")
        sys.stdout.write(out)
    elif ARGS and ARGS[0] == "index":
        ARGS.pop(0)
        target = positionals()[0]
        for suffix in (".sa", ".pac", ".bwt", ".ann", ".amb"):
            Path(target + suffix).write_text("bwa-index-" + suffix + "\n")
    else:
        die("unsupported bwa subcommand")


def cmd_sambamba():
    fail_if_needed()
    if not ARGS or ARGS[0] != "markdup":
        die("unsupported sambamba subcommand")
    ARGS.pop(0)
    files = positionals({"-t", "--threads"})
    target = files[-1]
    if os.environ.get("STUB_SAMBAMBA_NO_OUTPUT"):
        return
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    Path(target).write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:x\tSM:sample1\n")
    if not os.environ.get("STUB_SAMBAMBA_NO_BAI"):
        if os.environ.get("STUB_SAMBAMBA_CORRUPT_BAI"):
            Path(target + ".bai").write_bytes(b"corrupt")
        else:
            Path(target + ".bai").write_bytes(b"BAI\x01stub")


def cmd_gatk():
    fail_if_needed()
    if not ARGS:
        die("missing gatk subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    if sub == "HaplotypeCaller":
        out = opt("-O", "--output")
        if os.environ.get("STUB_GATK_NO_OUTPUT"):
            return
        if os.environ.get("STUB_GATK_EMPTY_OUTPUT"):
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_bytes(b"")
            return
        text = vcf_text(("sample1",), ["chr1\t10\t.\tA\tG\t50\t.\t.\tGT:DP\t0/1:10"])
        idx = None
        if out.endswith(".gz"):
            write_output(out, text, compress=True)
            idx = out + ".tbi"
            Path(idx).write_bytes(b"TBI\x01stub")
        else:
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_text(text)
            idx = out + ".idx"
            Path(idx).write_text("idx\n")
    elif sub == "SplitIntervals":
        outdir = Path(opt("-O", "--output"))
        outdir.mkdir(parents=True, exist_ok=True)
        count = int(os.environ.get("STUB_SPLIT_COUNT", opt("--scatter-count", default="1")))
        for i in range(max(1, count)):
            (outdir / f"{i:04d}-scattered.interval_list").write_text(
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nchr1\t1\t1000\t+\tinterval_{}\n".format(i)
            )
    elif sub == "GenomicsDBImport":
        ws = Path(opt("--genomicsdb-workspace-path"))
        ws.mkdir(parents=True, exist_ok=True)
        (ws / "workspace_marker").write_text("stub\n")
    elif sub == "GenotypeGVCFs":
        out = opt("-O", "--output")
        variant = opt("-V", "--variant")
        if variant and variant.startswith("gendb://"):
            db = Path(variant[len("gendb://"):])
            if not db.is_dir():
                die(f"GenotypeGVCFs: missing GenomicsDB workspace {db}")
        if os.environ.get("STUB_GATK_NO_OUTPUT"):
            return
        if os.environ.get("STUB_GATK_EMPTY_OUTPUT"):
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_bytes(b"")
            return
        text = vcf_text(("sample1",), ["chr1\t10\t.\tA\tG\t50\t.\t.\tGT:DP\t0/1:10"])
        if out.endswith(".gz"):
            write_output(out, text, compress=True)
            Path(out + ".tbi").write_bytes(b"TBI\x01stub")
        else:
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_text(text)
            Path(out + ".idx").write_text("idx\n")
    elif sub == "VariantFiltration":
        out = opt("--output", "-O")
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(vcf_text(("sample1",), ["chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"]))
        if opt("--create-output-variant-index", default="true") != "false":
            if out.endswith(".gz"):
                Path(out + ".tbi").write_bytes(b"TBI\x01stub")
            else:
                Path(out + ".idx").write_text("idx\n")
    elif sub == "IndexFeatureFile":
        target = opt("-I", "--input")
        Path(target + ".idx").write_text("idx\n")
    else:
        die(f"unsupported gatk subcommand {sub}")


def cmd_bedtools():
    fail_if_needed()
    if not ARGS:
        die("missing bedtools subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    if os.environ.get("STUB_BEDTOOLS_EMPTY"):
        return
    if sub == "sort":
        src = opt("-i", "--input")
        data = sys.stdin.read() if src in (None, "-", "stdin") else read_text(src)
        sys.stdout.write("".join(sorted(l + "\n" for l in data.splitlines() if l.strip())))
    elif sub == "merge":
        src = opt("-i", "--input")
        data = sys.stdin.read() if src in (None, "-", "stdin") else read_text(src)
        by_chrom = {}
        for line in data.splitlines():
            if not line.strip():
                continue
            f = line.split("\t")
            by_chrom.setdefault(f[0], []).append((int(f[1]), int(f[2])))
        out = []
        for chrom in sorted(by_chrom):
            for start, end in sorted(by_chrom[chrom]):
                if out and out[-1][0] == chrom and start <= out[-1][2]:
                    out[-1] = (chrom, out[-1][1], max(out[-1][2], end))
                else:
                    out.append((chrom, start, end))
        sys.stdout.write("".join(f"{c}\t{s}\t{e}\n" for c, s, e in out))
    elif sub == "subtract":
        a = sys.stdin.read() if opt("-a") in ("-", "stdin") else read_text(opt("-a"))
        b_lines = read_text(opt("-b"))
        intervals = []
        for line in b_lines.splitlines():
            if line.strip():
                f = line.split("\t")
                intervals.append((f[0], int(f[1]), int(f[2])))
        out = []
        for line in a.splitlines():
            if not line.strip():
                continue
            f = line.split("\t")
            chrom, start, end = f[0], int(f[1]), int(f[2])
            pieces = [(start, end)]
            for bc, bs, be in intervals:
                if bc != chrom:
                    continue
                nxt = []
                for s, e in pieces:
                    if be <= s or bs >= e:
                        nxt.append((s, e))
                    else:
                        if s < bs:
                            nxt.append((s, bs))
                        if be < e:
                            nxt.append((be, e))
                pieces = nxt
            for s, e in pieces:
                if e > s:
                    out.append(f"{chrom}\t{s}\t{e}")
        sys.stdout.write("".join(l + "\n" for l in out))
    elif sub == "intersect":
        a = sys.stdin.read() if opt("-a") in ("-", "stdin") else read_text(opt("-a"))
        b = read_text(opt("-b"))
        b_intervals = []
        for line in b.splitlines():
            if not line.strip():
                continue
            f = line.split("\t")
            b_intervals.append((f[0], int(f[1]), int(f[2])))
        out = []
        for line in a.splitlines():
            if not line.strip():
                continue
            f = line.split("\t")
            chrom, start, end = f[0], int(f[1]), int(f[2])
            for bc, bs, be in b_intervals:
                if bc == chrom and start < be and bs < end:
                    out.append(line)
                    break
        sys.stdout.write("".join(l + "\n" for l in out))
    else:
        die(f"unsupported bedtools subcommand {sub}")


def cmd_bgzip():
    fail_if_needed()
    if has("-t", "--test"):
        target = positionals()[-1]
        try:
            with gzip.open(target, "rt") as handle:
                handle.read()
        except Exception as exc:
            die(f"bgzip -t failed: {exc}")
        return
    inputs = positionals({"-b", "--offset", "-l", "--compress-level", "-o", "--output", "-I", "--index-name", "-@"})
    data = Path(inputs[0]).read_bytes() if inputs else sys.stdin.buffer.read()
    if has("-d", "--decompress"):
        sys.stdout.buffer.write(gzip.decompress(data))
    else:
        sys.stdout.buffer.write(bgzf_bytes(data))


def cmd_gunzip():
    fail_if_needed()
    inputs = positionals()
    if has("-t"):
        try:
            with gzip.open(inputs[0], "rb") as handle:
                handle.read()
        except Exception:
            die("gunzip -t failed")
        return
    if os.environ.get("STUB_GUNZIP_EMPTY"):
        return
    data = Path(inputs[0]).read_bytes()
    sys.stdout.buffer.write(gzip.decompress(data))


def cmd_glnexus_cli():
    fail_if_needed()
    db = opt("--dir")
    if db:
        Path(db).mkdir(parents=True, exist_ok=True)
    if not os.environ.get("STUB_GLNEXUS_EMPTY"):
        sys.stdout.write(vcf_text(("sample1",), ["chr1\t10\t.\tA\tG\t50\t.\t.\tGT\t0/1"]))


def cmd_tabix():
    fail_if_needed()
    files = positionals({"-s", "-b", "-e", "-p"})
    target = files[0]
    suffix = ".csi" if has("-C") else ".tbi"
    payload = b"CSI\x01stub" if suffix == ".csi" else b"TBI\x01stub"
    Path(target + suffix).write_bytes(payload)


def cmd_plink2():
    fail_if_needed()
    out = opt("--out")
    if "--vcf" in ARGS or "--bfile" in ARGS:
        if "--make-bed" in ARGS:
            n = int(os.environ.get("STUB_PLINK_SAMPLES", "4"))
            Path(out + ".bed").write_bytes(b"\x6c\x1b\x01")
            Path(out + ".bim").write_text("1\t1\t0\t1\tA\tG\n")
            Path(out + ".fam").write_text("".join(f"sample{i + 1} sample{i + 1} 0 0 0 -9\n" for i in range(n)))
    if "--pca" in ARGS or "--make-king" in ARGS:
        Path(out + ".eigenvec").write_text("0 sample1 0.1 0.2\n")
        Path(out + ".eigenval").write_text("0.5\n0.3\n")
        Path(out + ".king").write_text("sample1 sample2 0.1\n")


def cmd_plink():
    fail_if_needed()
    out = opt("--out")
    Path(out + ".dist").write_text("sample1 sample2 0.1\n")
    Path(out + ".dist.id").write_text("sample1\nsample2\n")


def cmd_admixture():
    fail_if_needed()
    target = positionals()[0]
    k = positionals()[1]
    base = target[:-4] if target.endswith(".bed") else target
    Path(f"{base}.{k}.Q").write_text(f"Q{k}\n")
    Path(f"{base}.{k}.P").write_text(f"P{k}\n")


def cmd_Rscript():
    fail_if_needed()
    out = positionals()[-1]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text("<html>stub dashboard</html>\n")


def cmd_fastp():
    fail_if_needed()
    in1 = opt("--in1")
    in2 = opt("--in2")
    out1 = opt("--out1")
    out2 = opt("--out2")
    json_out = opt("-j", "--json")
    if not in1 or not in2 or not out1 or not out2:
        die("fastp missing required input/output arguments")
    for source in (in1, in2):
        if not Path(source).is_file() or Path(source).stat().st_size == 0:
            die(f"fastp input missing or empty: {source}")
    if os.environ.get("STUB_FASTP_NO_OUTPUT"):
        return
    data1 = read_text(in1)
    data2 = read_text(in2)
    if os.environ.get("STUB_FASTP_EMPTY"):
        data1 = ""
        data2 = ""
    write_output(out1, data1, compress=True)
    write_output(out2, data2, compress=True)
    n_reads = sum(1 for line in data1.splitlines() if line.strip()) // 4
    if json_out:
        write_output(json_out, json.dumps({
            "summary": {
                "before_filtering": {"total_reads": n_reads},
                "after_filtering": {"total_reads": n_reads},
            }
        }) + "\n")


def cmd_clam():
    fail_if_needed()
    if not ARGS:
        die("missing clam subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    out = opt("-o")
    if sub == "collect":
        samples = opt("--samples")
        if samples and not Path(samples).exists():
            die("samples file missing")
        if os.environ.get("STUB_CLAM_NO_OUTPUT"):
            return
        Path(out).mkdir(parents=True, exist_ok=True)
        if os.environ.get("STUB_CLAM_EMPTY"):
            return
        if os.environ.get("STUB_CLAM_PARTIAL_FAIL"):
            (Path(out) / "stub_zarr_marker").write_text("partial\n")
            die("clam injected partial failure")
        marker = Path(samples).read_text() if samples else "stub\n"
        (Path(out) / "stub_zarr_marker").write_text(marker)
    elif sub == "loci":
        for flag in ("-m", "-d", "--max-mean-depth"):
            value = opt(flag)
            if value in (None, ""):
                die(f"missing {flag} threshold")
        if os.environ.get("STUB_CLAM_NO_OUTPUT"):
            return
        Path(out).mkdir(parents=True, exist_ok=True)
        if os.environ.get("STUB_CLAM_EMPTY"):
            return
        if os.environ.get("STUB_CLAM_PARTIAL_FAIL"):
            (Path(out) / "stub_zarr_marker").write_text("partial\n")
            die("clam injected partial failure")
        (Path(out) / "stub_zarr_marker").write_text("stub\n")
    else:
        die(f"unsupported clam subcommand {sub}")


def cmd_genmap():
    fail_if_needed()
    if not ARGS:
        die("missing genmap subcommand")
    sub = ARGS[0]
    ARGS.pop(0)
    if sub == "index":
        out = opt("-I")
        if os.environ.get("STUB_GENMAP_NO_OUTPUT"):
            return
        Path(out).mkdir(parents=True, exist_ok=True)
        if os.environ.get("STUB_GENMAP_EMPTY"):
            return
        if os.environ.get("STUB_GENMAP_PARTIAL_FAIL"):
            (Path(out) / "index_marker").write_text("partial\n")
            die("genmap injected partial failure")
        (Path(out) / "index_marker").write_text("stub\n")
    elif sub == "map":
        prefix = opt("-O")
        if prefix is None:
            die("genmap map missing -O")
        Path(prefix).parent.mkdir(parents=True, exist_ok=True)
        if os.environ.get("STUB_GENMAP_MAP_NO_OUTPUT"):
            return
        if os.environ.get("STUB_GENMAP_MAP_PARTIAL_FAIL"):
            Path(prefix + ".bedgraph").write_text("chr1\t0\t50\t0.5\npartial\n")
            die("genmap injected partial map failure")
        Path(prefix + ".bedgraph").write_text("chr1\t0\t100\t1.0\n")
    else:
        die(f"unsupported genmap subcommand")


def cmd_prefetch():
    fail_if_needed()
    outdir = opt("-O", "--output-directory")
    accessions = positionals({"-O", "--output-directory", "--max-size"})
    if not outdir or not accessions:
        die("prefetch missing -O or accession")
    accession = accessions[-1]
    if os.environ.get("STUB_PREFETCH_NO_SRA"):
        return
    target = Path(outdir) / accession / f"{accession}.sra"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(f"sra-stub {accession}\n")


def cmd_vdb_dump():
    fail_if_needed()
    spots = int(os.environ.get("STUB_SRA_SPOTS", "1"))
    if "--info" in ARGS:
        prim_env = os.environ.get("STUB_SRA_PRIM")
        if prim_env is not None:
            prim = int(prim_env)
        elif os.environ.get("STUB_SRA_ALIGNED"):
            prim = 2 * spots
        else:
            prim = 0
        sys.stdout.write(f"SEQ : {spots}\nPRIM : {prim}\nREF : 0\nSEC : 0\n")
        return
    if "-T" in ARGS:
        for _ in range(spots):
            sys.stdout.write("10, 10\t1, 1\t1, 1\n")
        return
    die("vdb-dump: unsupported stub mode")


def cmd_sam_dump():
    fail_if_needed()
    files = positionals()
    if not files:
        die("sam-dump missing SRA path")
    sra = files[-1]
    if not Path(sra).is_file():
        die(f"sam-dump: missing SRA {sra}")
    acc = Path(sra).stem
    sys.stdout.write(
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        f"{acc}_spot1/1\t99\tchr1\t1\t60\t10M\t=\t21\t10\tACGTACGTAC\tIIIIIIIIII\n"
        f"{acc}_spot1/2\t147\tchr1\t21\t60\t10M\t=\t1\t-10\tTGCATGCATG\tJJJJJJJJJJ\n"
    )


def cmd_fasterq_dump():
    fail_if_needed()
    outdir = opt("-O", "--outdir")
    files = positionals({"-O", "--outdir", "-e", "--threads", "-t", "--tmpdir"})
    if not outdir or not files:
        die("fasterq-dump missing SRA path or -O outdir")
    sra = files[-1]
    if not Path(sra).is_file():
        die(f"fasterq-dump: missing SRA {sra}")
    acc = Path(sra).stem
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    reads = int(os.environ.get("STUB_FASTQ_READS", "2"))
    for mate in (1, 2):
        lines = []
        for i in range(reads):
            lines += [f"@{acc}.spot{i}/{mate}", "ACGTACGTAC", "+", "IIIIIIIIII"]
        (out / f"{acc}_{mate}.fastq").write_text("\n".join(lines) + "\n")
    sys.stderr.write(f"reads written : {2 * reads}\n")


def cmd_ffq():
    fail_if_needed()
    accession = ARGS[-1] if ARGS else ""
    if not accession:
        die("ffq missing accession")
    print(json.dumps([
        {"url": f"https://example.invalid/{accession}_1.fastq.gz", "md5": ""},
        {"url": f"https://example.invalid/{accession}_2.fastq.gz", "md5": ""},
    ]))


def cmd_jq():
    fail_if_needed()
    data = json.load(sys.stdin)
    for item in data:
        if isinstance(item, dict):
            print(f"{item.get('url', '')} {item.get('md5', '')}")
        else:
            print(item)


def cmd_curl():
    fail_if_needed()
    dest = opt("-o", "--output")
    if not dest:
        die("curl missing -o")
    urls = [a for a in ARGS if a.startswith("http")]
    if not urls:
        die("curl missing URL")
    name = os.path.basename(urls[0])
    write_output(dest, f"@{name}\nACGT\n+\nIIII\n", compress=True)


def cmd_pigz():
    fail_if_needed()
    decompress = has("-d", "--decompress", "-dc")
    targets = positionals({"-p", "--processes", "-b", "--blocksize", "-i", "--iterations"})
    if decompress:
        if not targets:
            die("pigz -d missing target")
        data = Path(targets[-1]).read_bytes()
        sys.stdout.buffer.write(gzip.decompress(data))
        return
    if not targets:
        die("pigz missing target")
    for target in targets:
        src = Path(target)
        if not src.is_file():
            die(f"pigz missing input {target}")
        Path(str(src) + ".gz").write_bytes(gzip.compress(src.read_bytes()))
        src.unlink()


def cmd_mosdepth():
    fail_if_needed()
    prefix = positionals({"-t", "--threads"})[0]
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    Path(prefix + ".per-base.d4").write_text("d4\n")
    Path(prefix + ".mosdepth.summary.txt").write_text("chrom\tlength\tbases\tmean\nchr1\t1000\t900\t10\n")


def cmd_picard():
    fail_if_needed()
    if not ARGS or ARGS[0] != "ScatterIntervalsByNs":
        die("unsupported picard subcommand")
    out = None
    for arg in ARGS:
        if arg.startswith("OUTPUT="):
            out = arg.split("=", 1)[1]
    if not out:
        die("missing OUTPUT=")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:100\n"
        "chr1\t1\t1000\t+\tinterval_1\nchr2\t1\t100\t+\tinterval_2\n"
    )


def cmd_run_deepvariant():
    fail_if_needed()
    vcf = opt("--output_vcf")
    gvcf = opt("--output_gvcf")
    text = vcf_text(("sample1",), ["chr1\t10\t.\tA\tG\t50\t.\t.\tGT\t0/1"])
    for target in (vcf, gvcf):
        if target is None:
            continue
        if target.endswith(".gz"):
            write_output(target, text, compress=True)
            Path(target + ".tbi").write_bytes(b"TBI\x01stub")
        else:
            Path(target).parent.mkdir(parents=True, exist_ok=True)
            Path(target).write_text(text)
    if os.environ.get("STUB_DEEPVARIANT_NO_OUTPUT"):
        for target in (vcf, gvcf):
            if target and Path(target).exists():
                Path(target).unlink()


def cmd_vcftools():
    if should_fail():
        die("vcftools failure injected")
    vcf = opt("--gzvcf")
    prefix = opt("--out")
    if not vcf or not prefix:
        die("missing --gzvcf or --out")
    text = read_text(vcf)
    header = next((l for l in text.splitlines() if l.startswith("#CHROM")), None)
    samples = header.split("\t")[9:] if header else []
    flag_map = {
        "--FILTER-summary": ".FILTER.summary",
        "--depth": ".idepth",
        "--het": ".het",
        "--missing-indv": ".imiss",
    }
    flag = next((f for f in flag_map if f in ARGS), None)
    if flag is None:
        die("missing action flag")
    log({"flag": flag})
    empty = set(t for t in os.environ.get("STUB_VCFTOOLS_EMPTY_OUTPUT", "").split(",") if t)
    missing = set(t for t in os.environ.get("STUB_VCFTOOLS_MISSING_OUTPUT", "").split(",") if t)
    out = prefix + flag_map[flag]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    if flag in missing:
        return
    if flag in empty:
        Path(out).write_text("")
        return
    if flag == "--FILTER-summary":
        lines = ["FILTER\tN_VARIANTS\tN_Ts\tN_Tv\tTs/Tv"]
        if any(l and not l.startswith("#") for l in text.splitlines()):
            lines.append("PASS\t2\t1\t1\t1.0")
        Path(out).write_text("\n".join(lines) + "\n")
    elif flag == "--depth":
        if os.environ.get("STUB_VCFTOOLS_DEPTH_NAN"):
            values = {s: "nan" for s in samples}
        else:
            values = json.loads(os.environ.get("STUB_VCFTOOLS_DEPTHS", "{}"))
        lines = ["INDV\tN_SITES\tMEAN_DEPTH"]
        for s in samples:
            lines.append(f"{s}\t10\t{values.get(s, '10.0')}")
        Path(out).write_text("\n".join(lines) + "\n")
    elif flag == "--het":
        lines = ["INDV\tO(HOM)\tE(HOM)\tN_SITES\tF"]
        for s in samples:
            lines.append(f"{s}\t5\t6.0\t10\t0.1")
        Path(out).write_text("\n".join(lines) + "\n")
    elif flag == "--missing-indv":
        lines = ["INDV\tN_DATA\tN_GENOTYPES_FILTERED\tN_MISS\tF_MISS"]
        for s in samples:
            lines.append(f"{s}\t10\t0\t1\t0.1")
        Path(out).write_text("\n".join(lines) + "\n")


DISPATCH = {
    "bcftools": cmd_bcftools,
    "samtools": cmd_samtools,
    "fastp": cmd_fastp,
    "bwa": cmd_bwa,
    "sambamba": cmd_sambamba,
    "gatk": cmd_gatk,
    "bedtools": cmd_bedtools,
    "bgzip": cmd_bgzip,
    "gunzip": cmd_gunzip,
    "glnexus_cli": cmd_glnexus_cli,
    "tabix": cmd_tabix,
    "plink2": cmd_plink2,
    "plink": cmd_plink,
    "admixture": cmd_admixture,
    "Rscript": cmd_Rscript,
    "clam": cmd_clam,
    "genmap": cmd_genmap,
    "mosdepth": cmd_mosdepth,
    "picard": cmd_picard,
    "run_deepvariant": cmd_run_deepvariant,
    "vcftools": cmd_vcftools,
    "prefetch": cmd_prefetch,
    "vdb-dump": cmd_vdb_dump,
    "sam-dump": cmd_sam_dump,
    "fasterq-dump": cmd_fasterq_dump,
    "ffq": cmd_ffq,
    "jq": cmd_jq,
    "curl": cmd_curl,
    "pigz": cmd_pigz,
}


def main():
    handler = DISPATCH.get(TOOL)
    if handler is None:
        die(f"no stub implementation for {TOOL}")
    if TOOL != "vcftools":
        log()
    handler()


if __name__ == "__main__":
    main()
