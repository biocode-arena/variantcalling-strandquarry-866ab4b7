"""Stream ordered, independently inflated BGZF batches to the caller."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor
import ctypes
import os
import struct
import sys
import zlib


def compressed_batches(source):
    remainder = b""
    while True:
        block = source.read(512 * 1024)
        if not block:
            if remainder:
                raise ValueError("truncated BGZF member")
            return
        data = remainder + block
        offset = 0
        spans = []
        while offset + 12 <= len(data):
            if data[offset:offset + 3] != b"\x1f\x8b\x08" or not data[offset + 3] & 4:
                raise ValueError("expected a BGZF member")
            extra_end = offset + 12 + struct.unpack_from("<H", data, offset + 10)[0]
            if extra_end > len(data):
                break
            extra = offset + 12
            size = 0
            while extra + 4 <= extra_end:
                tag, length = struct.unpack_from("<2sH", data, extra)
                extra += 4
                if extra + length > extra_end:
                    raise ValueError("invalid BGZF extra field")
                if tag == b"BC" and length == 2:
                    size = struct.unpack_from("<H", data, extra)[0] + 1
                    break
                extra += length
            if size < extra_end - offset + 8:
                raise ValueError("invalid BGZF member size")
            if offset + size > len(data):
                break
            spans.append((offset, offset + size))
            offset += size
        if spans:
            yield data, spans
        remainder = data[offset:]


def inflate(batch):
    data, spans = batch
    view = memoryview(data)
    return b"".join(zlib.decompress(view[begin:end], 31) for begin, end in spans)


def read_bgzf(source, workers):
    batches = compressed_batches(source)
    if not workers:
        yield from map(inflate, batches)
        return
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = deque()
        for batch in batches:
            pending.append(pool.submit(inflate, batch))
            if len(pending) >= workers + 2:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def main(bam, reference, output, thread_text):
    threads = int(thread_text)
    if threads < 1:
        raise ValueError("threads must be positive")
    inflaters = min(3, (threads - 1) // 2)
    callers = threads - 1 - inflaters
    library = ctypes.CDLL(os.path.join(os.path.dirname(__file__), "caller.so"))
    read_type = ctypes.CFUNCTYPE(ctypes.c_ssize_t, ctypes.c_void_p, ctypes.c_size_t)
    library.strandquarry.argtypes = [read_type, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    library.strandquarry.restype = ctypes.c_int
    with open(bam, "rb", buffering=1024 * 1024) as source:
        batches = read_bgzf(source, inflaters)
        remainder = b""
        offset = 0

        @read_type
        def reader(dest, capacity):
            nonlocal remainder, offset
            try:
                while offset == len(remainder):
                    remainder = next(batches, None)
                    offset = 0
                    if remainder is None:
                        remainder = b""
                        return 0
                size = min(capacity, len(remainder) - offset)
                if offset:
                    ctypes.memmove(dest, remainder[offset:offset + size], size)
                else:
                    ctypes.memmove(dest, remainder, size)
                offset += size
                return size
            except Exception as error:
                print(f"StrandQuarry BAM input: {error}", file=sys.stderr)
                return -1

        try:
            return library.strandquarry(reader, os.fsencode(reference), os.fsencode(output), callers)
        finally:
            batches.close()


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
