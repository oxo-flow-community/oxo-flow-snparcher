"""Minimal BGZF writer used by the deterministic test stubs."""
import struct
import zlib

BGZF_EOF = bytes.fromhex(
    "1f8b08040000000000ff0600424302001b0003000000000000000000"
)


def _member(payload):
    compressor = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = compressor.compress(payload) + compressor.flush()
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    isize = len(payload) & 0xFFFFFFFF
    # GZIP header with FEXTRA: XLEN=6, BC subfield with BSIZE.
    block_size = 18 + len(cdata) + 8 - 1  # total block bytes - 1
    header = struct.pack(
        "<BBBBIBBHBBHH",
        0x1F, 0x8B, 8, 4, 0, 0, 0xFF, 6, 0x42, 0x43, 2, block_size,
    )
    # The struct above is 18 bytes; header_end is 18 for XLEN=6 (10+2+6).
    return header + cdata + struct.pack("<II", crc, isize)


def bgzf_bytes(data, chunk_size=60000):
    out = bytearray()
    if not data:
        return BGZF_EOF
    for start in range(0, len(data), chunk_size):
        out.extend(_member(data[start:start + chunk_size]))
    out.extend(BGZF_EOF)
    return bytes(out)
