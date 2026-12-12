#!/usr/bin/env python3
"""Development-only template sampling and RG platform relabeling."""

import gzip
import itertools
import re
import struct
import sys
import zlib


def member(data):
    stream = zlib.compressobj(1, zlib.DEFLATED, -15)
    compressed = stream.compress(data) + stream.flush()
    header = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2,
                         len(compressed) + 25)
    trailer = struct.pack("<II", zlib.crc32(data), len(data))
    return header + compressed + trailer


def integer(raw):
    return struct.unpack("<I", raw)[0]


def write_bam(source, dest, fraction, seed, platform):
    raw_header = source.read(4)
    text = source.read(integer(source.read(4)))
    if platform:
        lines = text.splitlines(keepends=True)
        for j, line in enumerate(lines):
            if line.startswith(b"@RG\t"):
                field = b"" if platform == b"-" else b"\tPL:" + platform
                if re.search(rb"\tPL:[^\r\n\t]*", line):
                    lines[j] = re.sub(rb"\tPL:[^\r\n\t]*", field, line, count=1)
                else:
                    lines[j] = line.rstrip(b"\r\n") + field + b"\n"
                break
        text = b"".join(lines)
    raw_header += struct.pack("<I", len(text)) + text
    contigs = source.read(4)
    raw_header += contigs
    for _ in range(integer(contigs)):
        field_size = source.read(4)
        raw_header += field_size + source.read(integer(field_size) + 4)
    buffer = bytearray(raw_header)
    for raw_size in iter(lambda: source.read(4), b""):
        record = source.read(integer(raw_size))
        name = record[32:32 + record[8] - 1]
        if zlib.crc32(name, seed) < fraction * (1 << 32):
            buffer.extend(raw_size)
            buffer.extend(record)
        for _ in itertools.repeat(None, len(buffer) // 60000):
            dest.write(member(buffer[:60000]))
            del buffer[:60000]
    if buffer:
        dest.write(member(buffer))
    dest.write(member(b""))


if __name__ == "__main__":
    _, source, dest, fraction, seed, *platform = sys.argv
    with gzip.open(source, "rb") as inp, open(dest, "wb") as out:
        write_bam(inp, out, float(fraction), int(seed), platform[0].encode() if platform else None)
