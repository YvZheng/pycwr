"""Bounded archive reads and parallel bzip2 support for radar volumes."""
import bz2
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import io
from itertools import chain
import os

from .._parallel import worker_count
from .util import _DecodedVolume, _open_compressed, _reader_stream

# Each bzip2 block has its own CRC. Markers may start at any bit offset.
_BLOCK = 0x314159265359
_END = 0x177245385090
_MIN_COMPRESSED = 256 * 1024
_MAX_COMPRESSED = 64 * 1024 * 1024


def _python_offsets(data):
    """Find each bzip2 marker even in a source tree without compiled helpers."""
    offsets = []
    for shift in range(8):
        pattern = (_BLOCK << shift).to_bytes(7, "big")[1:6]
        i = 1
        while (i := data.find(pattern, i)) != -1:
            if int.from_bytes(data[i - 1:i + 6], "big") >> shift & 0xFFFFFFFFFFFF == _BLOCK:
                offsets.append(i * 8 - shift)
                if len(offsets) > 4096:
                    return None
            i += 1
    return sorted(offsets)


try:
    from ._codes import bzip2_block_ends, bzip2_offsets as _scan
except ImportError:
    _scan = _python_offsets
    bzip2_block_ends = None


def _combined_crc(data, offsets, combined=0):
    """Accumulate block checksums in their original order."""
    for start in offsets:
        i, bit = divmod(start, 8)
        crc = int.from_bytes(data[i + 6:i + 11], "big") >> (8 - bit) & 0xFFFFFFFF
        combined = ((combined << 1 | combined >> 31) & 0xFFFFFFFF) ^ crc
    return combined


def _block_offsets(data):
    """Find a single stream's blocks and validate its combined CRC."""
    offsets = _scan(data)
    if not offsets or offsets[0] != 32:
        return None
    combined = _combined_crc(data, offsets)
    tail = int.from_bytes(data[-11:], "big")
    for pad in range(8):
        if tail >> pad & ((1 << 80) - 1) == (_END << 32 | combined):
            offsets.append(len(data) * 8 - 80 - pad)
            if all(80 < b - a <= 8 * 1024 * 1024 for a, b in zip(offsets, offsets[1:])):
                return offsets
    return None


def _decode_block(data, start, end, limit):
    """Byte-align one block and let libbz2 verify and decompress it."""
    size = end - start
    block = int.from_bytes(data[start // 8:(end + 7) // 8], "big") >> (-end % 8)
    if start % 8:
        block &= (1 << size) - 1
    crc = block >> (size - 80) & 0xFFFFFFFF
    stream = (block << 80 | _END << 32 | crc) << (-size % 8)
    decoder = bz2.BZ2Decompressor()
    decoded = decoder.decompress(data[:4] + stream.to_bytes((size + 7) // 8 + 10, "big"),
                                 max_length=limit + 1)
    if len(decoded) > limit:
        raise OverflowError("bzip2 block exceeds the parallel read budget")
    if not decoder.eof or decoder.unused_data:
        raise OSError("Incomplete bzip2 block")
    return decoded


def _parallel_blocks(data, offsets, workers, limit):
    """Deliver blocks in file order with at most one block per worker in flight."""
    workers = min(workers, len(offsets) - 1)
    block_limit = min(8 * 1024 * 1024, limit // workers)
    with ThreadPoolExecutor(workers) as pool:
        pending = deque()
        for start, end in zip(offsets, offsets[1:]):
            pending.append(pool.submit(_decode_block, data, start, end, block_limit))
            if len(pending) == workers:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


class _BlockReader(io.RawIOBase):
    """Stream parallel blocks without accumulating the entire decoded volume."""

    def __init__(self, data, blocks):
        self._data = data
        self._blocks = blocks
        self._chunk = io.BytesIO()
        self._position = 0

    def readable(self):
        return True

    def readinto(self, buffer):
        n = self._chunk.readinto(buffer)
        if not n and self._blocks is not None and len(buffer):
            try:
                self._chunk = io.BytesIO(next(self._blocks, b""))
            except (OverflowError, OSError):
                # A block may exceed the budget or span concatenated streams.
                # Let libbz2 validate the original archive and resume at the
                # exact decoded byte, even in the middle of a radial.
                self._blocks = None
                self._chunk = bz2.BZ2File(io.BytesIO(self._data))
                self._chunk.seek(self._position)
            n = self._chunk.readinto(buffer)
        self._position += n
        return n

    def close(self):
        if self._blocks is not None:
            self._blocks.close()
        self._chunk.close()
        self._data = None
        super().close()


def _parallel_decode(data, workers, limit, *, streaming=False):
    offsets = _block_offsets(data)
    if offsets is None or len(offsets) <= 2:
        return None
    blocks = _parallel_blocks(data, offsets, workers, limit)
    if streaming:
        return io.BufferedReader(_BlockReader(data, blocks))
    output = io.BytesIO()
    with closing(blocks):
        for chunk in blocks:
            if output.tell() + len(chunk) > limit:
                raise OverflowError("bzip2 volume exceeds the parallel read budget")
            output.write(chunk)
    return output.getvalue()


def _read_bounded(stream, limit):
    """Keep the common case to one allocation, including the EOF check."""
    chunk = 64 * 1024 * 1024
    data = stream.read(min(chunk, limit + 1))
    if len(data) > limit:
        return None
    if len(data) < chunk:
        return data
    output = io.BytesIO(data)
    output.seek(0, os.SEEK_END)
    del data
    while True:
        part = stream.read(min(chunk, limit - output.tell() + 1))
        if not part:
            return output.getvalue()
        if output.tell() + len(part) > limit:
            return None
        output.write(part)


def _indexed_reader():
    try:
        import indexed_bzip2
    except (ImportError, OSError):
        return None
    # Older releases may not validate the combined stream checksum.
    try:
        version = tuple(map(int, indexed_bzip2.__version__.split(".")[:2]))
    except (AttributeError, ValueError):
        return None
    return indexed_bzip2.open if (2, 1) <= version < (3,) else None


class _IndexedPrefix:
    """Present the optional decoder's stream errors as ordinary I/O errors."""

    def __init__(self, stream):
        self._stream = stream

    def read(self, size=-1):
        try:
            return self._stream.read(size)
        except RuntimeError as exc:
            raise OSError("Cannot decompress the requested bzip2 data.") from exc

    def __getattr__(self, name):
        return getattr(self._stream, name)


def open_prefix(path):
    """Avoid parallel read-ahead for a single sweep or a small archive."""
    indexed_open = _indexed_reader()
    if indexed_open is None:
        return bz2.BZ2File(path, "rb")
    return _IndexedPrefix(indexed_open(os.fsdecode(path), parallelization=1))


def load_volume(path, limit, *, autodetect=False, streaming=False):
    """Return a bounded volume, a filtered stream or None for serial fallback."""
    borrowed = hasattr(path, "read")
    if borrowed:
        if streaming:
            return None
        # Avoid seeking to the end of an already-decompressed stream.
        raw = path.raw if isinstance(path, io.BufferedReader) else path
        if (not isinstance(raw, (io.BytesIO, io.FileIO)) or isinstance(raw, _DecodedVolume)
                or not path.seekable()):
            return None
    f = path if borrowed else open(path, "rb")
    with _reader_stream(path, f):
        if borrowed:
            size = f.seek(0, os.SEEK_END)
            f.seek(0)
        else:
            size = os.fstat(f.fileno()).st_size
        if size > _MAX_COMPRESSED or (size < _MIN_COMPRESSED and not autodetect):
            return None
        magic = f.read(4)
        decoded = None
        if size >= _MIN_COMPRESSED and magic.startswith(b"BZh"):
            workers = worker_count()
            # A borrowed .name is only metadata. Never reopen it.
            indexed_open = None if borrowed else _indexed_reader()
            try:
                if indexed_open is not None:
                    if streaming:
                        return _IndexedPrefix(indexed_open(os.fsdecode(path), parallelization=workers))
                    with indexed_open(os.fsdecode(path), parallelization=workers) as stream:
                        decoded = _read_bounded(stream, limit)
                    if decoded is None:
                        return None
                elif workers > 1:
                    f.seek(0)
                    if streaming:
                        return _parallel_decode(f.read(size), workers, limit, streaming=True)
                    decoded = _parallel_decode(f.read(size), workers, limit)
            except (OSError, OverflowError, RuntimeError):
                # Let the format-specific reader handle errors and size limits.
                return None
        if decoded is None and autodetect:
            # Detecting fixed-length records requires the decoded size. Reuse
            # the same pass even on one worker or with a single archive member.
            f.seek(0)
            stream = _open_compressed(f, magic)
            if stream is None:
                return None
            with stream:
                decoded = _read_bounded(stream, limit)
    if decoded is None:
        return None
    source = _DecodedVolume(decoded)
    source.name = getattr(path, "name", "") if borrowed else path
    return source


def _raw_blocks(records, level):
    """Split at run boundaries and bound buffering even for very sparse volumes."""
    buffer = bytearray()
    threshold = level * 100000
    for record in chain(records, (None,)):
        if record is not None:
            buffer.extend(record)
            if len(buffer) < threshold:
                continue
        pos = 0
        for end in bzip2_block_ends(buffer, level):
            yield bytes(memoryview(buffer)[pos:end])
            pos = end
        if pos:
            del buffer[:pos]
        # Empty gates can compress to long runs. A short block is legal and
        # avoids accumulating many megabytes of uncompressed data per worker.
        if buffer and (record is None or len(buffer) >= 8 * 1024 * 1024):
            yield bytes(buffer)
            buffer.clear()
        threshold = min(8 * 1024 * 1024, max(level * 100000, 2 * len(buffer)))


def _compressed_blocks(records, level, workers):
    pending = deque()
    with ThreadPoolExecutor(workers) as pool:
        for raw in _raw_blocks(records, level):
            if len(pending) >= workers + 1:
                yield pending.popleft().result()
            pending.append(pool.submit(bz2.compress, raw, level))
        for item in pending:
            yield item.result()


def write_compressed(stream, records, level):
    """Write one bzip2 stream, including for readers that stop at the first EOF."""
    workers = worker_count()
    if workers == 1 or bzip2_block_ends is None:
        with bz2.BZ2File(stream, "wb", compresslevel=level) as writer:
            writer.writelines(records)
        return
    stream.write(b"BZh" + bytes([ord("0") + level]))
    carry = bits = crc = 0
    for data in _compressed_blocks(records, level, workers):
        offsets = _block_offsets(data)
        if offsets is None:
            raise OSError("Invalid bzip2 block produced during compression")
        crc = _combined_crc(data, offsets[:-1], crc)
        # Remove the four-byte header and 80-bit end marker, including its
        # padding. Carry the unfinished byte across consecutive blocks.
        size = offsets[-1] - 32
        payload = (carry << size) | (int.from_bytes(data[4:-10], "big") >> (-size % 8))
        count, bits = divmod(size + bits, 8)
        stream.write((payload >> bits).to_bytes(count, "big"))
        carry = payload & ((1 << bits) - 1)
    trailer = (carry << 80 | _END << 32 | crc) << (-bits % 8)
    stream.write(trailer.to_bytes(10 + bool(bits), "big"))
