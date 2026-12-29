"""NumPy-only access to physical CINRAD sweeps, without PRD alignment or projection."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, nullcontext
import io
import math
import operator
import os

import numpy as np

from .._parallel import worker_count
from .BaseDataProtocol.SABProtocol import record_layout
from .BaseDataProtocol.WSR98DProtocol import dtype_98D
from ._volume import (
    SAB_HEADER as _SAB_HEADER, SAB_FIELDS as _SAB_FIELDS, decode, sab_cut, sab_first_gate, sab_sweep_bounds, wsr_cut,
)
from ._wsr98d import (
    MAX_WSR98D_MOMENTS_PER_RADIAL, MAX_WSR98D_SWEEPS, WSR98D_MAX_DECODED_PAYLOAD_BYTES,
    DOPPLER_FIELDS, _WSR98D_MOMENT_HEADER_STRUCT, _WSR98D_RADIAL_HEADER_STRUCT,
    _unpack_moment, range_geometry,
)
from .util import (
    _DecodedVolume, _byte_moment_table, _prepare_for_read, _read_all, _read_exact, _unpack_from_buf, _validate_count,
    _reader_stream, _validate_max_read_bytes,
)


def read_array(filename, field="dBZ", sweep=0, max_range_km=None, *, dtype="float32"):
    """Read one physical sweep as a (ray, gate) array of calibrated values.

    Supports WSR-98D PPI (including NADPA XAD) and fixed-record SAB files. Sweep numbers
    are zero-based *file* indices. Split reflectivity and velocity sweeps stay
    separate. No alignment, projection or station lookup is performed.
    Missing gates are NaN. Only the prefix through the selected sweep needs
    to be decoded for WSR-98D. This is not a whole-file integrity check.

    See iter_sweeps for range, input and precision conventions.
    """
    sweep = -1 if isinstance(sweep, (bool, np.bool_)) else operator.index(sweep)
    if sweep < 0:
        raise ValueError("sweep must be a non-negative integer")
    if not isinstance(field, str):
        raise TypeError("field must be a single field name")
    with closing(_read(filename, (field,), max_range_km, dtype, sweep)) as stream:
        result = next(stream, None)
    if result is None:
        raise IndexError(f"Physical sweep {sweep} is out of range")
    if field not in result:
        raise KeyError(f"No {field!r} in physical sweep {sweep}")
    return result[field]


def iter_sweeps(filename, fields=None, max_range_km=None, *, dtype="float32"):
    """Yield one dict of NumPy arrays per physical sweep, in acquisition order.

    Pass a path or seekable binary stream. Plain, bzip2, gzip and
    single-member ZIP inputs are accepted. Borrowed streams are restored
    on close.
    fields can be a pycwr field name, iterable of names, or None for all
    known fields. Absent fields are omitted, even if that leaves an empty
    dict. Gate counts may differ by field and sweep. max_range_km limits
    each field to native gate centres at or below the requested distance,
    honoring the WSR-98D and SAB start ranges. dtype accepts float32 or float64.
    For an unfiltered bzip2 volume, the reader may buffer up to 64 MiB of
    decoded records for parallel decompression. Filtered WSR-98D volumes
    are streamed with bounded read-ahead. Use read_array for one sweep.
    Close the iterator if stopping early. Use read_auto for mapped scans.
    """
    if isinstance(fields, str):
        fields = (fields,)
    return _read(filename, fields, max_range_km, dtype, None)


def _read(filename, fields, max_range_km, dtype, sweep):
    dtype = np.dtype(dtype)
    if dtype not in (np.dtype("float32"), np.dtype("float64")):
        raise ValueError("dtype must be float32 or float64")
    limit_cm = None
    if max_range_km is not None:
        km = float(max_range_km)
        if not math.isfinite(km * 100000) or km <= 0:
            raise ValueError("max_range_km must be finite and positive")
        # CINRAD encodes at most two decimal places in metres. Check the
        # rounded boundary in the caller's units before taking the floor.
        limit_cm = round(km * 100000)
        if limit_cm / 100000 > km:
            limit_cm -= 1
    selected = None if fields is None else frozenset(fields)
    if selected is not None and not selected:
        raise ValueError("fields cannot be empty")
    filtered = sweep is not None or selected is not None or limit_cm is not None
    fh = None
    if sweep is None:
        from ._bzip2 import load_volume
        fh = load_volume(filename, min(_validate_max_read_bytes(), 64 * 1024 * 1024), streaming=filtered)
    if fh is None:
        fh = _prepare_for_read(filename, indexed=filtered)
    with _reader_stream(filename, fh):
        prefix = _read_exact(fh, 16, "Radar signature")
        wsr = prefix[:4] == b"RSTM"
        if wsr:
            kind = int.from_bytes(prefix[8:12], "little")
            if kind == 2:
                raise ValueError("CINRAD product file. Expected radar base data.")
            if kind != 1:
                raise ValueError(f"Unsupported RSTM type {kind}. Expected WSR-98D base data.")
            supported = _WSR_FIELDS
        elif prefix[14:16] == b"\x01\x00":
            supported = _SAB_FIELDS
        else:
            raise ValueError("Array readers support WSR-98D and SAB base data only")
        if selected is not None and not selected.issubset(supported):
            raise KeyError(f"Unsupported field(s): {selected.difference(supported)}")
        if wsr:
            yield from _wsr_sweeps(fh, selected, limit_cm, dtype, sweep)
        else:
            yield from _sab_sweeps(fh, selected, limit_cm, dtype, sweep, prefix)


def _sab_gates(limit_cm, cut, name, count):
    if limit_cm is None:
        return count
    group = "Reflectivity" if name == "dBZ" else "Doppler"
    step = cut["GateSizeOf" + group]
    first = sab_first_gate(cut["RangeToFirstGateOf" + group[:3]], step)
    available = limit_cm - first * 100
    return min(count, 1 + available // (step * 100)) if available >= 0 else 0


def _calibrate(raw, offset, scale, first_valid, dtype):
    if raw.ndim == 2 and raw.size and np.isscalar(scale):
        return decode(raw, offset, scale, first_valid, dtype)
    if raw.itemsize == 1 and np.isscalar(scale) and dtype == np.float32:
        table = _byte_moment_table(offset, scale, first_valid)
        # All uint8 indices are valid. Avoid a bounds check and a float mask.
        return np.take(table, raw, mode="clip")
    values = raw.astype(dtype)
    values -= offset
    values /= scale
    values[raw < first_valid] = np.nan
    return values


def _sab_sweeps(fh, selected, limit_cm, dtype, sweep, prefix):
    if isinstance(fh, io.BufferedReader) and isinstance(fh.raw, io.FileIO):
        size = os.fstat(fh.fileno()).st_size
        _validate_count("SAB file size", size, 1, _validate_max_read_bytes())
        data = np.memmap(fh, mode="r", dtype="u1", shape=(size,))
    elif isinstance(fh, _DecodedVolume):
        fh.seek(0)
        data = _read_all(fh, "SAB radial payload")
    else:
        data = _read_all(fh, "SAB radial payload", prefix=prefix)
    width, _ = record_layout(len(data), data)
    headers = np.ndarray((len(data) // width,), _SAB_HEADER, buffer=data, strides=(width,))
    status = headers["RadialStatus"]
    # Most sweeps have ~360 rays. Probe a prefix for early queries and
    # fall back to the entire sequence for scans with more rays per sweep.
    if sweep is not None and (sweep + 1) * 512 < len(status):
        prefix = status[:(sweep + 1) * 512]
        ends = np.flatnonzero((prefix == 2) | (prefix == 4))
        if len(ends) > sweep:
            status = prefix[:ends[sweep] + 1]
    starts, stops = sab_sweep_bounds(status)
    for index, (start, stop) in enumerate(zip(starts, stops)):
        if sweep is not None and index != sweep:
            continue
        block = headers[start:stop]
        remaining = _validate_max_read_bytes()
        fields = {}
        cut, layout = sab_cut(block, width)
        for name, (offsets, counts) in layout.items():
            if selected is not None and name not in selected:
                continue
            gates = _sab_gates(limit_cm, cut, name, int(counts.max()))
            remaining -= len(block) * gates * dtype.itemsize
            if remaining < 0:
                raise ValueError("Decoded SAB sweep exceeds maximum allowed size")
            base = int(start * width)
            if np.all(offsets == offsets[0]) and np.all(counts >= gates):
                raw = np.ndarray((len(block), gates), "u1", buffer=data,
                                 offset=base + int(offsets[0]), strides=(width, 1))
            else:
                raw = np.zeros((len(block), gates), dtype="u1")
                for i, (offset, count) in enumerate(zip(offsets, counts)):
                    n = min(gates, int(count))
                    raw[i, :n] = np.frombuffer(data, "u1", n, base + i * width + int(offset))
            scale = 2
            if name == "V":
                if "ResolutionOfVelocityByRay" in cut:
                    scale = np.where(block["ResolutionOfVelocity"] == 4, 1, 2)[:, None]
                elif cut["ResolutionOfVelocity"] == 4:
                    scale = 1
            fields[name] = _calibrate(raw, 66 if name == "dBZ" else 129, scale, 2, dtype)
        yield fields


_WSR_FIELDS = frozenset(dtype_98D.flag2Product.values()) - {"Flag"}

# NADPA XAD writes the ray length in gates plus header bytes, even though
# each individual moment correctly reports its length in bytes.
_NADPA_TYPES = (1, 2, 3, 4, 7, 9, 10, 11, 16, 14, 23)
_NADPA_GATES = 14400
_NADPA_LENGTH = len(_NADPA_TYPES) * (32 + _NADPA_GATES)


def _wsr_gate_limit(limit_cm, cut, doppler):
    start, step = range_geometry(cut, doppler)
    available = limit_cm - round(start * 100)
    return 1 + available // round(step * 100) if available >= 0 else 0


def _wsr_sweeps(fh, selected, limit_cm, dtype, sweep):
    # The signature consumed the first 16 bytes. Never rewind a bzip2 stream.
    fixed = _read_exact(fh, dtype_98D.CutConfigurationBlockPos - 16, "WSR98D fixed header")
    task, _ = _unpack_from_buf(fixed, dtype_98D.TaskConfigurationBlockPos - 16,
                               dtype_98D.BaseDataHeader["TaskConfigurationBlock"])
    if task["ScanType"] not in (0, 1):
        raise ValueError("WSR98D array access requires PPI data")
    n = _validate_count("WSR98D CutNumber", task["CutNumber"], 1, MAX_WSR98D_SWEEPS)
    if sweep is not None and sweep >= n:
        return
    cuts = np.frombuffer(_read_exact(fh, n * dtype_98D.CutConfigurationBlockSize, "WSR98D cuts"),
                         dtype=dtype_98D.BaseDataHeader["CutConfigurationBlock"])
    header = _WSR98D_RADIAL_HEADER_STRUCT
    total = 0
    max_bytes = _validate_max_read_bytes()
    plain = isinstance(fh, io.BufferedReader) and isinstance(fh.raw, io.FileIO)
    data = None
    start = dtype_98D.CutConfigurationBlockPos + n * dtype_98D.CutConfigurationBlockSize
    if plain:
        size = os.fstat(fh.fileno()).st_size - start
        if 0 < size <= WSR98D_MAX_DECODED_PAYLOAD_BYTES:
            data = np.memmap(fh, mode="r", offset=start, dtype="u1", shape=(size,))
    elif isinstance(fh, _DecodedVolume):
        data = memoryview(fh.getvalue())[start:]
    first = 0
    if data is not None:
        workers = worker_count() if selected is None or len(selected) > 1 else 1
        with ThreadPoolExecutor(workers) if workers > 1 else nullcontext() as pool:
            for index, cut in enumerate(cuts):
                block = wsr_cut(data, total)
                if block is None:
                    # Continue with the general decoder at the first irregular
                    # cut. A memory map may have moved the file cursor to EOF.
                    fh.seek(start + total)
                    first = index
                    break
                rays, fields, total = block
                if index and rays["RadialState"][0] == 3:
                    raise ValueError("Unexpected start of a second WSR98D volume")
                if index + 1 != n and rays["RadialState"][-1] == 4:
                    raise ValueError("WSR98D volume ended before all sweeps were read")
                if len(rays) * int(rays["LengthOfData"][0]) > max_bytes:
                    raise ValueError("WSR98D sweep exceeds maximum allowed size")
                if sweep is None or index == sweep:
                    yield _decode_cut(fields, cut, selected, limit_cm, dtype, max_bytes, pool)
            else:
                if sweep is None and total != len(data):
                    raise ValueError("WSR98D radial payload contains trailing data")
                return
    nadpa = False
    volume_limit = WSR98D_MAX_DECODED_PAYLOAD_BYTES
    for index in range(first, n):
        cut = cuts[index]
        collect = sweep is None or index == sweep
        columns = {}
        gate_limits = {}
        sweep_bytes = 0
        ray = 0
        while True:
            radial = header.unpack(_read_exact(fh, header.size, "WSR98D ray header"))
            state, size, count = radial[0], radial[9], radial[10]
            if (not ray and state not in (0, 3)) or (ray and state not in (1, 2, 4)) or (index and state == 3):
                raise ValueError("Invalid WSR98D sweep boundary")
            _validate_count("WSR98D MomentNumber", count, 0, MAX_WSR98D_MOMENTS_PER_RADIAL)
            _validate_count("WSR98D LengthOfData", size, count * dtype_98D.MomentHeaderBlockSize, max_bytes)
            prefix = b""
            if (not total and fixed[16:24] == b"NADPA\0\0\0" and n <= 12
                    and size == _NADPA_LENGTH and count == len(_NADPA_TYPES)):
                prefix = _read_exact(fh, _WSR98D_MOMENT_HEADER_STRUCT.size, "WSR98D first moment")
                kind, _, _, width, _, length, _ = _WSR98D_MOMENT_HEADER_STRUCT.unpack(prefix)
                nadpa = (kind, width, length) == (_NADPA_TYPES[0], 2, 2 * _NADPA_GATES)
                if nadpa:
                    # Only this bounded streaming layout may exceed the volume limit.
                    volume_limit = n * 400 * (header.size + size + count * _NADPA_GATES)
            if nadpa:
                if ray >= 400 or size != _NADPA_LENGTH or count != len(_NADPA_TYPES):
                    raise ValueError("Invalid NADPA XAD ray layout")
                size += count * _NADPA_GATES
            sweep_bytes += size
            if sweep_bytes > max_bytes:
                raise ValueError("WSR98D sweep exceeds maximum allowed size")
            total += header.size + size
            if total > volume_limit or ray >= 65536:
                raise ValueError("WSR98D radial payload exceeds supported limits")
            payload = prefix + _read_exact(fh, size - len(prefix), "WSR98D ray payload")
            pos = 0
            seen = set()
            for moment in range(count):
                start = pos
                name, scale, offset, width, begin, pos = _unpack_moment(payload, pos)
                if nadpa and (width != 2 or pos - begin != 2 * _NADPA_GATES
                              or int.from_bytes(payload[start:start + 4], "little") != _NADPA_TYPES[moment]):
                    raise ValueError("Invalid NADPA XAD moment layout")
                if name not in _WSR_FIELDS:
                    continue
                if name in seen:
                    raise ValueError(f"Duplicate WSR98D field {name} in one ray")
                seen.add(name)
                if not collect or (selected is not None and name not in selected):
                    continue
                end = pos
                if limit_cm is not None:
                    # A cut has two range grids. Individual rays may be shorter.
                    doppler = name in DOPPLER_FIELDS
                    if doppler not in gate_limits:
                        gate_limits[doppler] = _wsr_gate_limit(limit_cm, cut, doppler)
                    end = min(end, begin + gate_limits[doppler] * width)
                data = payload[begin:end]
                columns.setdefault(name, []).append((ray, scale, offset, width, data))
            if pos != size:
                raise ValueError("WSR98D LengthOfData disagrees with moment lengths")
            ray += 1
            if state in (2, 4):
                if state == 4 and index + 1 != n:
                    raise ValueError("WSR98D volume ended before all sweeps were read")
                break
        if collect:
            yield _decode_columns(columns, ray, dtype)
    if sweep is None and fh.read(1):
        raise ValueError("WSR98D radial payload contains trailing data")


def _decode_cut(fields, cut, selected, limit_cm, dtype, max_bytes, pool):
    """Select and clip raw views before allocating the output for one cut."""
    columns = {}
    gates = 0
    for name, (raw, offset, scale) in fields.items():
        if name not in _WSR_FIELDS or (selected is not None and name not in selected):
            continue
        if limit_cm is not None:
            raw = raw[:, :_wsr_gate_limit(limit_cm, cut, name in DOPPLER_FIELDS)]
        gates += raw.size
        columns[name] = raw, offset, scale
    if gates * dtype.itemsize > max_bytes:
        raise ValueError("Decoded WSR98D sweep exceeds maximum allowed size")

    def unpack(values):
        return decode(*values, 5, dtype)

    if pool is None or len(columns) < 2 or gates < 500_000:
        return {name: unpack(values) for name, values in columns.items()}
    return dict(zip(columns, pool.map(unpack, columns.values())))


def _decode_columns(columns, rays, dtype):
    """Vectorize uniform fields. Preserve sparse rays and individual encodings."""
    remaining = _validate_max_read_bytes()
    result = {}
    for name, rows in columns.items():
        gates = max(len(data) // width for _, _, _, width, data in rows)
        remaining -= rays * gates * dtype.itemsize
        if remaining < 0:
            raise ValueError("Decoded WSR98D sweep exceeds maximum allowed size")
        _, scale, offset, width, _ = rows[0]
        if len(rows) == rays and all(
            row == i and (s, o, w) == (scale, offset, width) and len(data) == gates * width
            for i, (row, s, o, w, data) in enumerate(rows)
        ):
            raw = np.frombuffer(b"".join(row[4] for row in rows),
                                dtype="u1" if width == 1 else "<u2").reshape(rays, gates)
            result[name] = _calibrate(raw, offset, scale, 5, dtype)
        else:
            values = np.full((rays, gates), np.nan, dtype=dtype)
            for row, s, o, w, data in rows:
                raw = np.frombuffer(data, dtype="u1" if w == 1 else "<u2")
                values[row, :raw.size] = _calibrate(raw, o, s, 5, dtype)
            result[name] = values
    return result
