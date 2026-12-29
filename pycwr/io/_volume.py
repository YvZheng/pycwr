"""Validated views of repeated CINRAD records for one-shot volume reads.

Only regular sweeps use this path. Return None for other layouts so the
general readers retain their handling of variable and incomplete records.
"""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import warnings

import numpy as np

from .._parallel import worker_count
from .BaseDataProtocol.SABProtocol import GATE_LIMITS, dtype_sab
from .BaseDataProtocol.WSR98DProtocol import dtype_98D
from ._wsr98d import (
    MAX_WSR98D_MOMENTS_PER_RADIAL, _WSR98D_RADIAL_HEADER_STRUCT, _unpack_moment,
)
from .util import _byte_moment_table, _compact_range

try:
    from ._codes import decode as _decode_codes
except ImportError:
    _decode_codes = None


def _header_dtype(layout):
    return np.dtype([(key, "V" + fmt[:-1] if fmt.endswith("s") else "<" + fmt)
                     for key, fmt in layout])


SAB_HEADER = _header_dtype(dtype_sab.RadialHeader())
SAB_FIELDS = {"dBZ": "Reflectivity", "V": "Velocity", "W": "SpectrumWidth"}
# Bytes 83–88 are replay pointers. The raw public header retains its original reserve2 field.
_SAB_REPLAY = np.dtype([("reserved", "V8")] + [(name, "<u2") for name in SAB_FIELDS])
_WSR_HEADER = _header_dtype(dtype_98D.RadialHeader())


@lru_cache(maxsize=16)
def _lookup(width, offset, scale, first_valid, dtype, prd):
    # The historical PRD bridge promotes decoded float32 observations to
    # float64. Preserve that rounding, including for 16-bit PhiDP.
    precision = np.float32 if prd else dtype
    if width == 1 and precision == np.float32:
        table = _byte_moment_table(offset, scale, first_valid)
    else:
        table = (np.arange(1 << (width * 8), dtype=precision) - offset) / scale
        table[:first_valid] = np.nan
    table = table.astype(dtype, copy=False)
    table.flags.writeable = False
    return table


def packed_gate_flags(raw, codes, present=None):
    """Pack only source codes present in this field, one bit per gate."""
    if present is not None:
        return {code: np.packbits(raw == code, axis=1) for code in codes if present & (1 << code)}
    # Irregular records, resampled fields and the NumPy fallback have no
    # summary from the Cython decoder. Avoid rereading a strided volume.
    raw = np.ascontiguousarray(raw)
    first = raw.min(initial=5)
    flags = {}
    for code in codes:
        if first > code:
            continue
        mask = raw == code
        if first == code or mask.any():
            flags[code] = np.packbits(mask, axis=1)
    return flags


def merge_gate_flags(pending):
    """Combine per-sweep results in scan order after decoding workers finish."""
    flags = {}
    for sweep, entries in enumerate(pending):
        for name, code, masks in entries:
            flags.setdefault(code, {}).setdefault(name, {})[sweep] = masks
    return flags


def _decode_into(raw, table, out, track_flags=False):
    if _decode_codes is None or raw.strides[1] != raw.itemsize:
        out[:] = table[raw]
        return None
    return _decode_codes(raw.view("u1"), table, out, track_flags)


def decode(raw, offset, scale, first_valid, dtype, *, out=None):
    table = _lookup(raw.itemsize, offset, scale, first_valid, dtype, out is not None)
    if out is None:
        if _decode_codes is None or raw.strides[1] != raw.itemsize:
            return table[raw]
        out = np.empty(raw.shape, dtype=dtype)
    _decode_into(raw, table, out)
    return out


def decode_prd(sweeps, first_valid, bins, *, names=None, collect_flags=None):
    """Pack the aligned sweeps without padding every ray to the longest range."""
    counts = [next(iter(fields.values()))[0].shape[0] for fields in sweeps]
    starts = np.cumsum([0] + [rows * int(n) for rows, n in zip(counts, bins)], dtype=np.int64)
    if names is None:
        names = dict.fromkeys(name for fields in sweeps for name in fields)
    buffers = {name: np.empty(starts[-1], dtype=np.float64) for name in names}

    def unpack(index):
        fields = sweeps[index]
        cols = int(bins[index])
        output = {}
        for name, values in buffers.items():
            rows = values[starts[index]:starts[index + 1]].reshape(counts[index], cols)
            output[name] = rows
            if name not in fields:
                rows.fill(np.nan)
                continue
            raw, offset, scale = fields[name]
            n = min(raw.shape[1], cols)
            table = _lookup(raw.itemsize, offset, scale, first_valid, np.float64, True)
            present = _decode_into(raw[:, :n], table, rows[:, :n], collect_flags is not None)
            if collect_flags is not None:
                # A shortened view cannot summarize flags at longer ranges.
                collect_flags(index, name, raw, present if n == raw.shape[1] else None)
            if n < cols:
                rows[:, n:] = np.nan
        return output

    workers = min(worker_count(), len(sweeps))
    if workers <= 1 or starts[-1] * len(names) < 500_000:
        return list(map(unpack, range(len(sweeps))))
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(unpack, range(len(sweeps))))


def native_fields(reader, columns, first_valid, ranges, names):
    """Preserve fields whose original gates differ from the shared PRD grid."""
    extended = {}
    for i, (start, end, bins) in enumerate(zip(
        reader.sweep_start_ray_index, reader.sweep_end_ray_index, reader.bins_per_sweep
    )):
        aligned = reader._ranges[i]
        for name in names[i]:
            if columns is not None:
                raw, offset, scale = columns[i][name]
                width = raw.shape[1]
            else:
                rays = [row["fields"].get(name) for row in reader.radial[start:end + 1]]
                width = max((ray.size for ray in rays if ray is not None), default=0)
            if not width:
                continue
            # Shorter sweeps and coarser sweeps both need a native view.
            # The caller can return the aligned vector itself in the common case.
            native = ranges(width, i, name)
            if native is aligned or (width == bins and np.array_equal(native, aligned)):
                continue
            if columns is not None:
                data = decode(raw, offset, scale, first_valid, np.float32)
            else:
                data = np.full((len(rays), width), np.nan, dtype=np.float32)
                for j, ray in enumerate(rays):
                    if ray is not None:
                        data[j, :ray.size] = ray
            extended.setdefault(name, {})[i] = {
                "data": data,
                "range": _compact_range(native),
                # Preserve the on-disk microsecond precision when comparing
                # to xarray's datetime64 coordinates. Object-vs-ns comparisons
                # otherwise rebuild every native grid during export.
                "time": np.asarray(reader.get_scan_time()[start:end + 1], dtype="datetime64[us]"),
                "azimuth": np.asarray(reader._azimuth[start:end + 1], dtype=np.float32),
                "elevation": np.asarray(reader._elevation[start:end + 1], dtype=np.float32),
                "aligned_bins": int(bins),
            }
    return extended


def sab_sweep_bounds(state):
    """Return validated half-open sweep intervals for fixed-length SAB rays."""
    starts = np.flatnonzero((state == 0) | (state == 3))
    stops = np.flatnonzero((state == 2) | (state == 4)) + 1
    if (not len(starts) or len(starts) != len(stops) or starts[0] != 0 or stops[-1] != len(state)
            or not np.array_equal(starts[1:], stops[:-1]) or np.any(starts >= stops)
            or np.any(state > 4) or np.any(state[1:] == 3) or np.any(state[:-1] == 4)):
        raise ValueError("Invalid or incomplete SAB sweep boundaries")
    return starts, stops


def sab_first_gate(value, default):
    """Legacy files store zero or a signed negative distance, e.g. 65161 (-375 m)."""
    return value if 0 < value < 32768 else default


def sab_cut(block, width):
    """Validate one physical sweep and locate its moment blocks in every ray."""
    if not np.all(block["flag"] == 1):
        raise ValueError("Invalid SAB radial data flag")
    cut = {key: int(block[key][0]) for key in
           ("VcpNumber", "CutSectorNumber", "CalibrationConst", "ResolutionOfVelocity")}
    limits = GATE_LIMITS.get(width)
    for i, group in enumerate(("Reflectivity", "Doppler")):
        count = block["GatesNumberOf" + group]
        step = "GateSizeOf" + group
        first = "RangeToFirstGateOf" + group[:3]
        active = count > 0
        # A split scan, or an individual missing ray, may have zeroed metadata.
        j = active.argmax()
        cut[step], cut[first] = int(block[step][j]), int(block[first][j])
        if not active[j]:
            continue
        if not cut[step] or np.any(active & (block[step] != cut[step])):
            raise ValueError(f"Invalid or inconsistent SAB gate spacing for {group}")
        if np.any(active & (block[first] != cut[first])):
            raise ValueError(f"Inconsistent SAB first gate for {group}")
        if np.any(count != count[0]):
            cut["GatesNumberOf" + group + "ByRay"] = tuple(map(int, count))
        if limits and count.max() > limits[i]:
            warnings.warn(f"SAB {group} exceeds the standard {limits[i]} gates per radial.",
                          UserWarning, stacklevel=2)
        if group == "Doppler":
            resolution = block["ResolutionOfVelocity"]
            unknown = active & (resolution != 0) & (resolution != 2) & (resolution != 4)
            if np.any(unknown):
                raise ValueError(f"Unsupported SAB velocity resolution code {int(resolution[unknown][0])}")
            cut["ResolutionOfVelocity"] = int(resolution[j])
            if np.any(active & (resolution != resolution[j])):
                cut["ResolutionOfVelocityByRay"] = tuple(map(int, resolution))

    layout = {}
    end = width - 4 if limits else width
    for name, pointer in SAB_FIELDS.items():
        counts = block["GatesNumberOfReflectivity" if name == "dBZ" else "GatesNumberOfDoppler"]
        if not counts.any():
            continue
        primary = block["PtrOf" + pointer]
        # A nonzero primary pointer takes precedence, including for validation.
        replay = block["reserve2"].view(_SAB_REPLAY)[name]
        offsets = np.where(primary, primary, replay).astype(np.int32) + dtype_sab.InfSize
        offsets[counts == 0] = dtype_sab.RadialHeaderSize
        if np.any(offsets < dtype_sab.RadialHeaderSize) or np.any(offsets + counts > end):
            raise ValueError(f"SAB {name} points outside the radial payload")
        for prev, (other, sizes) in layout.items():
            if np.any((counts > 0) & (sizes > 0) & (offsets < other + sizes) & (other < offsets + counts)):
                raise ValueError(f"Overlapping SAB {name} and {prev} blocks")
        layout[name] = offsets, counts
    if not layout:
        raise ValueError("SAB sweep contains no gate data.")
    return cut, layout


def sab_records(data, width, starts, cuts, layouts):
    """View regular SAB records with their declared field offsets, including padding."""
    sweeps = []
    for start, cut, layout in zip(starts, cuts, layouts):
        fields = {}
        if "ResolutionOfVelocityByRay" in cut:
            return None
        for name, (offsets, counts) in layout.items():
            if not np.all(counts == counts[0]) or not np.all(offsets == offsets[0]):
                return None
            raw = np.ndarray((len(counts), int(counts[0])), "u1", buffer=data,
                             offset=int(start) * width + int(offsets[0]), strides=(width, 1))
            scale = 1 if name == "V" and cut["ResolutionOfVelocity"] == 4 else 2
            fields[name] = raw, 66 if name == "dBZ" else 129, scale
        sweeps.append(fields)
    return sweeps


def wsr_cut(data, pos):
    """Return the validated header and gate views for one regular WSR-98D cut."""
    if pos + _WSR_HEADER.itemsize > len(data):
        return None
    first = _WSR98D_RADIAL_HEADER_STRUCT.unpack_from(data, pos)
    size, count = first[9:11]
    if first[0] not in (0, 3) or size <= 0 or not 0 < count <= MAX_WSR98D_MOMENTS_PER_RADIAL:
        return None
    stride = _WSR_HEADER.itemsize + size
    available = min((len(data) - pos) // stride, 4096)
    if not available:
        return None
    rays = np.ndarray((available,), _WSR_HEADER, buffer=data, offset=pos, strides=(stride,))
    state = rays["RadialState"]
    # A typical PPI sweep ends within 360 or 720 rays. Avoid faulting
    # pages from later sweeps on a short, memory-mapped request.
    prefix = state[:512]
    ends = np.flatnonzero((prefix == 2) | (prefix == 4))
    if not len(ends) and len(prefix) < len(state):
        ends = np.flatnonzero((state == 2) | (state == 4))
    if not len(ends):
        return None
    n = int(ends[0]) + 1
    rays = rays[:n]
    if (not np.all(state[1:n - 1] == 1) or not np.all(rays["LengthOfData"] == size)
            or not np.all(rays["MomentNumber"] == count)):
        return None
    fields = {}
    cursor = pos + _WSR_HEADER.itemsize
    for _ in range(count):
        start = cursor
        name, scale, offset, width, begin, cursor = _unpack_moment(data, start)
        if cursor > pos + stride or name is None or name in fields or cursor == begin:
            return None
        # Check type, offset, scale, width, flags and byte count on every ray.
        encoding = np.ndarray((n,), "V20", buffer=data, offset=start, strides=(stride,))
        if not np.all(encoding == encoding[0]):
            return None
        raw = np.ndarray((n, (cursor - begin) // width), "u1" if width == 1 else "<u2",
                         buffer=data, offset=begin, strides=(stride, width))
        fields[name] = raw, offset, scale
    if cursor != pos + stride:
        return None
    return rays, fields, pos + stride * n


def wsr_records(data, cuts):
    """Check the stride and all moment headers independently for each cut."""
    pos = 0
    headers, sweeps = [], []
    for _ in range(cuts):
        block = wsr_cut(data, pos)
        if block is None:
            return None
        rays, fields, pos = block
        headers.append(rays)
        sweeps.append(fields)
    if pos != len(data):
        return None
    return np.concatenate(headers), sweeps
