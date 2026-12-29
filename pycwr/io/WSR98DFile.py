# -*- coding: utf-8 -*-
import os
import struct
from collections import OrderedDict

import numpy as np
from .BaseDataProtocol.WSR98DProtocol import dtype_98D
from ._volume import decode_prd, merge_gate_flags, native_fields, packed_gate_flags, wsr_records
from ._wsr98d import (
    MAX_WSR98D_SWEEPS, MAX_WSR98D_MOMENTS_PER_RADIAL, MAX_WSR98D_MOMENT_DATA_BYTES,
    WSR98D_MAX_DECODED_PAYLOAD_BYTES, _WSR98D_RADIAL_HEADER_STRUCT, _WSR98D_RADIAL_HEADER_KEYS,
    DOPPLER_FIELDS, _WSR98D_MOMENT_HEADER_STRUCT, _decode_wsr98d_resolution, _unpack_moment, range_geometry,
)
from ._output import _ensure_output_path, _write_records
from .util import (
    _byte_moment_table,
    _matched_rays,
    _nearest_rays,
    _prepare_for_read,
    _read_all,
    _read_exact,
    _reader_stream,
    _require_site_coordinates,
    _signed_elevation,
    _unpack_from_buf,
    _validate_count,
    _wsr_times,
    julian2date_SEC as julian2date_SEC,
    make_time_unit_str,
    date2num,
)
from ..core.NRadar import PRD
from ..configure.pyart_config import get_metadata, get_fillvalue
from ..configure.default_config import CINRAD_field_mapping
from ..core.PyartRadar import Radar


# Preserve station acquisition and filter settings, excluding reserved bytes
# and the moment masks that must be derived from the fields actually written.
_ACQUISITION_KEYS = tuple(
    name for name, field in dtype_98D.BaseDataHeader["CutConfigurationBlock"].fields.items()
    if field[0].kind != "V" and name not in ("MomentsMask", "MomentsSizeMask")
)

# Order follows the nine floats after CutNumber in the task configuration.
_CALIBRATION_KEYS = (
    "HorizontalNoise", "VerticalNoise", "HorizontalCalibration", "VerticalCalibration",
    "HorizontalNoiseTemperature", "VerticalNoiseTemperature", "ZdrCalibration",
    "PhaseCalibration", "LDRCalibration",
)


WSR98D_WRITE_FIELD_SPECS = OrderedDict(
    [
        ("dBT", {"data_type": 1, "scale": 2, "offset": 66, "bin_length": 1}),
        ("dBZ", {"data_type": 2, "scale": 2, "offset": 66, "bin_length": 1}),
        ("V", {"data_type": 3, "scale": 2, "offset": 129, "bin_length": 1}),
        ("W", {"data_type": 4, "scale": 2, "offset": 129, "bin_length": 1}),
        ("SQI", {"data_type": 5, "scale": 200, "offset": 0, "bin_length": 1}),
        ("CPA", {"data_type": 6, "scale": 2, "offset": 129, "bin_length": 1}),
        ("ZDR", {"data_type": 7, "scale": 16, "offset": 130, "bin_length": 1}),
        ("LDR", {"data_type": 8, "scale": 16, "offset": 130, "bin_length": 1}),
        ("CC", {"data_type": 9, "scale": 200, "offset": 5, "bin_length": 1}),
        ("PhiDP", {"data_type": 10, "scale": 100, "offset": 50, "bin_length": 2}),
        ("KDP", {"data_type": 11, "scale": 10, "offset": 50, "bin_length": 1}),
        ("CP", {"data_type": 12, "scale": 2, "offset": 129, "bin_length": 1}),
        ("HCL", {"data_type": 14, "scale": 1, "offset": 0, "bin_length": 1}),
        ("CF", {"data_type": 15, "scale": 2, "offset": 129, "bin_length": 1}),
        ("SNRH", {"data_type": 16, "scale": 2, "offset": 20, "bin_length": 1}),
        ("SNRV", {"data_type": 17, "scale": 2, "offset": 20, "bin_length": 1}),
        ("Zc", {"data_type": 32, "scale": 2, "offset": 66, "bin_length": 1}),
        ("Vc", {"data_type": 33, "scale": 2, "offset": 129, "bin_length": 1}),
        ("Wc", {"data_type": 34, "scale": 2, "offset": 129, "bin_length": 1}),
        ("ZDRc", {"data_type": 35, "scale": 16, "offset": 130, "bin_length": 1}),
    ]
)


def _recorded_encoding(name, scale, offset, width):
    """Retain non-default moment encodings without holding the input buffer."""
    spec = WSR98D_WRITE_FIELD_SPECS.get(name)
    if (spec is not None and 0 < scale <= 32768 and 0 <= offset <= 32768
            and (scale, offset, width) != (spec["scale"], spec["offset"], spec["bin_length"])):
        return scale, offset, width
    return None


def _encode_wsr98d_resolution(resolution_m):
    """Encode a meter resolution back into the on-disk WSR98D integer representation."""
    resolution_m = float(resolution_m)
    if not 0 < resolution_m <= (2**31 - 1 - 32768) / 100:
        raise ValueError("WSR98D range resolution is outside the supported bounds.")
    if resolution_m.is_integer() and resolution_m < 32768:
        return int(resolution_m)
    encoded = 32768 + round(resolution_m * 100)
    if encoded == 32768 or abs(_decode_wsr98d_resolution(encoded) - resolution_m) > 1e-6:
        raise ValueError("WSR98D range resolution must be representable in centimetres.")
    return encoded


def _ensure_ppi_prd_volume(prd):
    scan_type = str(np.asarray(prd.scan_info["scan_type"].values).item())
    if scan_type != "ppi":
        raise ValueError("WSR98D export only supports ppi PRD volumes.")


def _epoch_parts(times, *, exporting=False):
    """Split a UTC scalar or sweep into signed 32-bit seconds and microseconds."""
    values = np.asarray(times)
    if values.dtype.kind not in ("M", "O"):
        raise TypeError("WSR98D time values must be datetimes.")
    us = values.astype("datetime64[us]", copy=False).view(np.int64)
    seconds, micros = np.divmod(us, 1_000_000)
    # NaT also has a negative integer representation. The standard specifies
    # nonnegative UTC seconds and the wire header uses a signed int32.
    if exporting and (np.any(seconds < 0) or np.any(seconds > 2**31 - 1)):
        raise ValueError("WSR98D time must be valid UTC in 1970-01-01 through 2038-01-19 03:14:07.")
    if not values.ndim:
        return int(seconds), int(micros)
    return seconds, micros


def _normalize_ascii_bytes(value, length, fallback):
    text = (str(value).strip() if value is not None else "") or fallback
    return text.encode("ascii", "ignore")[:length]


def _available_wsr98d_fields(prd, field_names=None, strict=True):
    available = set(prd.available_fields(range_mode=None))
    if field_names is None:
        selected = [name for name in WSR98D_WRITE_FIELD_SPECS if name in available]
    else:
        selected = []
        if isinstance(field_names, str):
            field_names = [field_names]
        for name in dict.fromkeys(field_names):
            if name not in WSR98D_WRITE_FIELD_SPECS:
                if strict:
                    raise ValueError("Field %s is not supported by WSR98D export." % name)
                continue
            if name not in available:
                if strict:
                    raise KeyError(name)
                continue
            selected.append(name)
    if not selected:
        raise ValueError("No exportable WSR98D fields are available.")
    return selected


def _range_geometry(range_values, recorded_resolution=0):
    source = np.asarray(range_values)
    range_values = np.asarray(source, dtype=np.float64)
    if range_values.ndim != 1 or range_values.size == 0:
        raise ValueError("Export range vector must be one-dimensional and non-empty.")
    if not np.all(np.isfinite(range_values)):
        raise ValueError("Export range vector must contain only finite values.")
    # A zero in the header means one gate spacing. It cannot represent a
    # measurement centred on the radar. Recover centimetres from float32
    # native ranges and validate every centre at its stored precision.
    first = round(float(range_values[0]), 2)
    if first <= 0:
        raise ValueError("WSR98D requires a positive first gate distance.")
    if range_values.size > 1:
        spacing = round(float(range_values[-1] - range_values[0]) / (range_values.size - 1), 2)
    else:
        step = _decode_wsr98d_resolution(recorded_resolution)
        spacing = step if step > 0 else first
    if spacing <= 0:
        raise ValueError("Range spacing must be positive.")
    expected = first + spacing * np.arange(range_values.size)
    if source.dtype == np.float32:
        expected = expected.astype(np.float32)
    if not np.allclose(range_values, expected, rtol=0.0, atol=1e-6):
        raise ValueError("Export range vector must have uniform spacing in whole centimetres.")
    return first, spacing


def _export_grids(ranges, sweep, original, alignment):
    """Represent the selected grids using one log and one Doppler spacing."""
    groups = {}
    for name, axis in ranges.items():
        doppler = name in DOPPLER_FIELDS
        previous = groups.get(doppler)
        if previous is None:
            groups[doppler] = axis
            continue
        length = min(len(previous), len(axis))
        if (not np.array_equal(axis[:length], previous[:length])
                and _range_geometry(axis[:length]) != _range_geometry(previous[:length])):
            raise ValueError(
                f"Incompatible WSR98D range grids for {name} in sweep {sweep}. "
                "Export fields separately or specify range_mode='aligned'."
            )
        if len(axis) > len(previous):
            groups[doppler] = axis
    geometry = {
        doppler: _range_geometry(axis, original.get("DopplerResolution" if doppler else "LogResolution", 0))
        for doppler, axis in groups.items()
    }
    first_log, log_step = geometry[False] if False in geometry else geometry[True]
    first_dop, dop_step = geometry.get(True, (first_log, log_step))
    if first_log == log_step and first_dop == dop_step:
        # A zero start keeps each native grid at one spacing, including
        # fractional vendor resolutions which cannot fit an integer origin.
        start = 0
        if log_step != dop_step and alignment == dop_step:
            start = dop_step
        elif log_step == dop_step and original.get("StartRange") != 0 and first_log.is_integer():
            start = first_log
    elif first_log == first_dop and first_dop != dop_step:
        start = first_log
    else:
        raise ValueError(
            f"WSR98D cannot preserve the native start ranges in sweep {sweep}. "
            "Export fields separately or specify range_mode='aligned'."
        )
    if start != int(start) or start > 2**31 - 1:
        raise ValueError(f"WSR98D requires a 32-bit integer start range in sweep {sweep}.")
    return int(start), log_step, dop_step


def _finite_bounds(values):
    """Scan ordinary float fields without copying their finite gates."""
    if not values.size:
        return ()
    low = np.fmin.reduce(values, axis=None)
    if np.isnan(low):
        return ()
    high = np.fmax.reduce(values, axis=None)
    if np.isfinite(low) and np.isfinite(high):
        return float(low), float(high)
    # Infinities are also missing. Keep the common NaN-only path allocation-free.
    finite = values[np.isfinite(values)]
    return (float(finite.min()), float(finite.max())) if finite.size else ()


def _fit_wsr98d_encoding(values, spec):
    """Keep finite values out of reserved codes without losing quantization precision."""
    fitted = dict(spec)
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    if not finite.size:
        return fitted
    with np.errstate(over="ignore", invalid="ignore"):
        quantized = np.rint(finite * float(spec["scale"]))
    if not np.all(np.isfinite(quantized)):
        raise ValueError("Field values exceed the WSR98D encoding range at the requested precision.")
    lowest = float(quantized.min())
    highest = float(quantized.max())
    # Standard table 3-2 bounds the offset. Codes 0 through 4 are reserved.
    lower = max(0, 5 - int(lowest))
    upper = min(32768, 65535 - int(highest))
    if lower > upper:
        raise ValueError("Field values exceed the WSR98D encoding range at the requested precision.")
    offset = max(lower, min(int(spec["offset"]), upper))
    fitted["offset"] = offset
    if highest + offset > 255:
        fitted["bin_length"] = 2
    return fitted


def _fit_recorded_encoding(limits, spec, encoding):
    """Preserve a source quantum which the field default cannot represent."""
    if encoding is not None:
        scale, offset, width = encoding
        if spec["scale"] > scale and spec["scale"] % scale == 0:
            # The normal export grid also represents every coarser source
            # value, unless the larger scale would exceed the 16-bit range.
            try:
                return _fit_wsr98d_encoding(limits, spec)
            except ValueError:
                pass
        spec = dict(spec, scale=scale, offset=offset, bin_length=width)
    return _fit_wsr98d_encoding(limits, spec)


def _mixed_encoding(name, values, encodings):
    """Allow each ray its own scale and offset but one cut-wide size mask."""
    if len(encodings) != len(values):
        raise ValueError(f"Invalid WSR98D per-ray encodings for {name}.")
    spec = WSR98D_WRITE_FIELD_SPECS[name]
    rays = [_fit_recorded_encoding(_finite_bounds(row), spec, encoding)
            for row, encoding in zip(values, encodings)]
    params = np.array([(r["scale"], r["offset"]) for r in rays], dtype=np.int32)
    return dict(spec, bin_length=max(r["bin_length"] for r in rays), by_ray=params)


def _native_counts(name, values, cut, sab):
    """Preserve each ray's last actual gate, including any newly supplied data."""
    counts = cut.get(name + "CountByRay")
    if sab and name in ("dBZ", "V", "W"):
        group = "Reflectivity" if name == "dBZ" else "Doppler"
        counts = sab.get("GatesNumberOf" + group + "ByRay")
    if counts is None:
        return None
    counts = np.asarray(counts)
    if (counts.shape != (len(values),) or counts.dtype.kind not in "iu"
            or counts.min() < 0 or counts.max() != values.shape[1]):
        raise ValueError(f"Invalid WSR98D per-ray gate counts for {name}.")
    counts = counts.astype(np.intp, copy=True)
    for i in np.flatnonzero(counts < values.shape[1]):
        extra = np.flatnonzero(np.isfinite(values[i, counts[i]:]))
        if extra.size:
            counts[i] += extra[-1] + 1
    return counts


def _moment_headers(spec, shape, counts):
    """Reuse one header for a regular field, otherwise describe each ray."""
    rows, gates = shape
    width = spec["bin_length"]

    def pack(scale, offset, n):
        return _WSR98D_MOMENT_HEADER_STRUCT.pack(spec["data_type"], scale, offset, width, 0, n * width, b"")

    if counts is None and "by_ray" not in spec:
        return pack(spec["scale"], spec["offset"], gates)
    if counts is None:
        counts = [gates] * rows
    params = spec.get("by_ray")
    if params is None:
        params = [(spec["scale"], spec["offset"])] * rows
    return [(pack(scale, offset, n), n * width) if n else None
            for (scale, offset), n in zip(params, counts)]


def _variable_ray(encoded, ray, first):
    """Slice batch-encoded data at the measured end of each moment."""
    parts = []
    for header, stride, payload in encoded:
        if isinstance(header, bytes):
            size = stride
        else:
            if header[ray] is None:
                continue
            header, size = header[ray]
        start = (ray - first) * stride
        parts.extend((header, payload[start:start + size]))
    return parts


# WSR-98D reserves 0 (low signal), 1 (range folded), 2 (not scanned),
# 3 (unknown) and 4 (reserved). Code 3 is also the default for PRD padding.
_GATE_CODES = (0, 1, 2, 4)


def _encode_quantized(values, scale, offset, bin_length, missing_code=3, *, flags=(), first=0):
    max_code = 255 if bin_length == 1 else 65535
    # Match the quantization used to choose the volume offset, including ties.
    codes = np.rint(np.asarray(values, dtype=np.float64) * scale) + offset
    missing = ~np.isfinite(values)
    # A finite measurement supplied by the caller always supersedes a
    # stored flag. Unpack only this batch, including non-byte-aligned rays.
    for code, bits in flags:
        rows = bits[first:first + len(values)]
        mask = np.unpackbits(rows, axis=1, count=values.shape[1]).view(bool)
        if np.array_equal(missing, mask):
            # Most fields have just one kind of missing observation.
            missing_code = code
            break
        codes[missing & mask] = code
        missing &= ~mask
    codes[missing] = missing_code
    np.clip(codes, 0, max_code, out=codes)
    if bin_length == 1:
        return codes.astype(np.uint8).tobytes()
    if bin_length == 2:
        return codes.astype("<u2").tobytes()
    raise ValueError("WSR98D bin length must be 1 or 2.")


class WSR98DBaseData(object):
    """Decode standard WSR-98D dual-polarization base data."""

    def __init__(self, filename, station_lon=None, station_lat=None, station_alt=None):
        """
        :param filename:  radar basedata filename
        :param station_lon:  radar station longitude //units: degree east
        :param station_lat:  radar station latitude //units:degree north
        :param station_alt:  radar station altitude //units: meters
        """
        super(WSR98DBaseData, self).__init__()
        self.filename = filename
        self.station_lon = station_lon
        self.station_lat = station_lat
        self.station_alt = station_alt
        self.fid = _prepare_for_read(self.filename)
        with _reader_stream(self.filename, self.fid):
            self._check_standard_basedata()
            self.header = self._parse_BaseDataHeader()
            self.radial, self._status, self._azimuth, self._elevation, self._seconds, self._microseconds = \
                self._parse_radial()
            self._scan_time = None
            self._nyquist_velocity = None
            self._unambiguous_range = None
            self.nrays = len(self.radial)
            self.sweep_start_ray_index, self.sweep_end_ray_index = self._sweep_bounds(self._status)
            self.nsweeps = len(self.sweep_start_ray_index)
            scan = self.get_scan_type()
            if scan in ("ppi", "rhi"):
                starts, ends = self.sweep_start_ray_index, self.sweep_end_ray_index
                max_state = 6 if scan == "rhi" else 4
                if (self.nsweeps != len(self.header["CutConfig"]) or len(ends) != self.nsweeps
                        or starts[0] != 0 or ends[-1] != self.nrays - 1 or np.any(starts >= ends)
                        or not np.array_equal(starts[1:], ends[:-1] + 1)
                        or np.any(self._status[:-1] == 4) or np.any(self._status[1:] == 3)
                        or np.any((self._status < 0) | (self._status > max_state))):
                    raise ValueError("Invalid or incomplete WSR98D sweep boundaries.")

    def _sweep_bounds(self, state):
        """Recognize table 3-1 RHI markers and legacy volume boundaries."""
        starts = (state == 0) | (state == 3)
        ends = (state == 2) | (state == 4)
        if self.get_scan_type() == "rhi":
            starts |= state == 5
            ends |= state == 6
        return np.flatnonzero(starts), np.flatnonzero(ends)

    def _check_standard_basedata(self):
        """
        :param fid: file fid
        :return:
        """
        if _read_exact(self.fid, 4, "WSR98D file signature") != b'RSTM':
            raise ValueError("File is not a standard WSR-98D file.")
        kind = int.from_bytes(_read_exact(self.fid, 8, "WSR98D generic type")[4:], "little")
        if kind == 2:
            raise ValueError("CINRAD product file. Expected WSR-98D radar base data.")
        if kind != 1:
            raise ValueError(f"Unsupported RSTM type {kind}. Expected WSR-98D base data.")
        self.fid.seek(0, 0)
        return

    def _parse_BaseDataHeader(self):
        BaseDataHeader = {}
        fixed_buf = _read_exact(self.fid, dtype_98D.CutConfigurationBlockPos, "WSR98D fixed header")

        BaseDataHeader['GenericHeader'], _ = _unpack_from_buf(fixed_buf, \
                                                              dtype_98D.GenericHeaderBlockPos,
                                                              dtype_98D.BaseDataHeader['GenericHeaderBlock'])
        BaseDataHeader['SiteConfig'], _ = _unpack_from_buf(fixed_buf, \
                                                           dtype_98D.SiteConfigurationBlockPos,
                                                           dtype_98D.BaseDataHeader['SiteConfigurationBlock'])
        BaseDataHeader['TaskConfig'], _ = _unpack_from_buf(fixed_buf,
                                                           dtype_98D.TaskConfigurationBlockPos,
                                                           dtype_98D.BaseDataHeader['TaskConfigurationBlock'])
        cut_count = _validate_count(
            "WSR98D CutNumber",
            BaseDataHeader['TaskConfig']['CutNumber'],
            minimum=1,
            maximum=MAX_WSR98D_SWEEPS,
        )
        cut_buf = _read_exact(
            self.fid,
            dtype_98D.CutConfigurationBlockSize * cut_count,
            "WSR98D cut configuration block",
        )
        BaseDataHeader['CutConfig'] = np.frombuffer(cut_buf, dtype_98D.BaseDataHeader['CutConfigurationBlock'])
        return BaseDataHeader

    def _parse_radial(self):
        buf = _read_all(
            self.fid,
            "WSR98D radial payload",
            max_bytes=WSR98D_MAX_DECODED_PAYLOAD_BYTES,
        )
        return self._parse_records(buf)

    def _parse_records(self, buf):
        radial = []
        azimuth = []
        elevation = []
        status = []
        seconds = []
        microseconds = []
        buffer_view = memoryview(buf)
        pos = 0
        size = len(buf)
        header_size = _WSR98D_RADIAL_HEADER_STRUCT.size
        radial_keys = _WSR98D_RADIAL_HEADER_KEYS
        radial_struct = _WSR98D_RADIAL_HEADER_STRUCT
        while pos + header_size <= size:
            radial_values = radial_struct.unpack_from(buf, pos)
            pos += header_size
            RadialDict = dict(zip(radial_keys, radial_values))
            moment_num = _validate_count(
                "WSR98D MomentNumber",
                RadialDict['MomentNumber'],
                minimum=0,
                maximum=MAX_WSR98D_MOMENTS_PER_RADIAL,
            )
            expected = pos + RadialDict["LengthOfData"]
            RadialDict["gate_codes"] = {}
            RadialDict['fields'], pos = self._parse_radial_single(
                buffer_view, pos, moment_num, RadialDict["gate_codes"], RadialDict
            )
            if pos != expected:
                raise ValueError("WSR98D LengthOfData disagrees with moment lengths.")
            radial.append(RadialDict)
            azimuth.append(RadialDict['Azimuth'])
            elevation.append(RadialDict['Elevation'])
            status.append(RadialDict['RadialState'])
            seconds.append(RadialDict['Seconds'])
            microseconds.append(RadialDict['MicroSeconds'])
        if pos != size:
            raise ValueError("WSR98D radial payload contains trailing truncated data.")
        return radial, np.asarray(status), np.asarray(azimuth), np.asarray(elevation), \
            np.asarray(seconds), np.asarray(microseconds)

    def _parse_radial_single(self, buf, pos, moment_num, gate_codes=None, radial=None):
        radial_var = {}
        for _ in range(moment_num):
            name, scale, offset, width, start, pos = _unpack_moment(buf, pos)
            if name is None:
                continue
            if name != "Flag" and name in radial_var:
                raise ValueError(f"Duplicate WSR98D field {name} in one ray")
            if width == 1:
                raw = np.frombuffer(buf, dtype=np.uint8, offset=start, count=pos - start)
                dat = _byte_moment_table(offset, scale, 5)[raw]
            else:
                raw = np.frombuffer(buf, dtype='<u2', offset=start, count=(pos - start) // 2)
                dat = (raw.astype(np.float32) - offset) / scale
                dat[raw < 5] = np.nan
            if gate_codes is not None:
                gate_codes[name] = raw
            if radial is not None:
                encoding = _recorded_encoding(name, scale, offset, width)
                if encoding is not None:
                    radial.setdefault("encodings", {})[name] = encoding
            radial_var[name] = dat
        return radial_var, pos

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        if self._nyquist_velocity is None:
            self._nyquist_velocity = np.repeat(self.header['CutConfig']['NyquistSpeed'], self.get_rays_per_sweep())
        return self._nyquist_velocity

    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range."""
        if self._unambiguous_range is None:
            self._unambiguous_range = np.repeat(self.header['CutConfig']['MaximumRange'], self.get_rays_per_sweep())
        return self._unambiguous_range

    def get_scan_time(self):
        """Return the acquisition time for each ray."""
        if self._scan_time is None:
            self._scan_time = _wsr_times(self._seconds, self._microseconds)
        return self._scan_time

    def get_sweep_end_ray_index(self):
        """Return the inclusive end index of each sweep."""
        return self.sweep_end_ray_index

    def get_sweep_start_ray_index(self):
        """Return the start index of each sweep."""
        return self.sweep_start_ray_index

    def get_rays_per_sweep(self):
        """Return the number of rays in each sweep."""
        return self.sweep_end_ray_index - self.sweep_start_ray_index + 1

    def get_azimuth(self):
        """Return the azimuth angle for each ray."""
        return self._azimuth

    def get_elevation(self):
        """Return the elevation angle for each ray."""
        return self._elevation

    def get_latitude_longitude_altitude_frequency(self):
        """Return latitude, longitude, altitude, and radar frequency."""
        lat, lon, alt, frequency = self.header['SiteConfig']['Latitude'], self.header['SiteConfig']['Longitude'], \
               self.header['SiteConfig']['Height'], self.header['SiteConfig']['Frequency'] / 1000.
        if self.station_lon is not None:
            lon = self.station_lon
        if self.station_lat is not None:
            lat = self.station_lat
        if self.station_alt is not None:
            alt = self.station_alt
        return lat, lon, alt, frequency

    def get_scan_type(self):
        if self.header['TaskConfig']['ScanType'] in [0, 1]:
            return "ppi"
        elif self.header['TaskConfig']['ScanType'] in [2, 5]:
            return "rhi"
        elif self.header['TaskConfig']['ScanType'] in [3, 4]:
            return "sector"
        else:
            return "other"
    def get_sitename(self):
        return (self.header['SiteConfig']['SiteName']).decode('UTF-8', 'ignore').strip().strip(b'\x00'.decode())


class _Volume(WSR98DBaseData):
    """Collect encoded columns when moment layouts are regular within each cut."""

    def _parse_records(self, buf):
        parsed = wsr_records(buf, len(self.header["CutConfig"]))
        if parsed is None:
            return super()._parse_records(buf)
        headers, self.columns = parsed
        return (headers, headers["RadialState"], headers["Azimuth"].astype(float),
                headers["Elevation"].astype(float), headers["Seconds"], headers["MicroSeconds"])


class WSR98D2NRadar(object):
    """Bridge from raw WSR98D data to an NRadar object."""

    _REFLECTIVITY_LIKE_FIELDS = ("dBZ", "Zc", "dBT")
    _VELOCITY_LIKE_FIELDS = DOPPLER_FIELDS
    _RANGE_REFERENCE_FIELDS = ("V", "Vc", "W", "Wc", "dBZ", "Zc", "dBT")

    def __init__(self, WSR98D):
        self.WSR98D = WSR98D
        self._dbz_index_cache = {}
        keep_mask, columns = self._align_radials()
        self._azimuth = self.WSR98D.get_azimuth()[keep_mask]
        self._elevation = _signed_elevation(self.WSR98D.get_elevation()[keep_mask])
        self._seconds = self.WSR98D._seconds[keep_mask]
        self._microseconds = self.WSR98D._microseconds[keep_mask]
        self._scan_time = None
        self._nyquist_velocity = None
        self._unambiguous_range = None

        status = self.WSR98D._status[keep_mask]
        self.sweep_start_ray_index, self.sweep_end_ray_index = self.WSR98D._sweep_bounds(status)
        self.nsweeps = len(self.sweep_start_ray_index)
        self.nrays = len(self.radial)
        self.scan_type = self.WSR98D.get_scan_type()
        self.latitude, self.longitude, self.altitude, self.frequency = \
            self.WSR98D.get_latitude_longitude_altitude_frequency()
        self.header = self.WSR98D.header.copy()
        cuts = self.header["CutConfig"]
        if self._paired_sweeps:
            cuts = cuts.copy()
            for source, target in self._paired_sweeps:
                # A Doppler-only cut may contain a placeholder log resolution.
                cuts["LogResolution"][target] = cuts["LogResolution"][source]
                log_origin, log_step = range_geometry(cuts[source])
                dop_origin, dop_step = range_geometry(cuts[target], True)
                if log_origin == log_step and dop_origin == dop_step:
                    cuts["StartRange"][target] = 0
                else:
                    cuts["StartRange"][target] = cuts["StartRange"][source]
        self.header["CutConfig"] = np.delete(cuts, self.dBZ_index_alone)
        # A reflectivity-only cut has no velocity grid to align to, even
        # when both resolution entries are populated in the file header.
        self._field_names = [tuple(cut) for cut in columns] if columns is not None else [
            tuple(dict.fromkeys(name for row in self.radial[start:end + 1]
                                for name, values in row["fields"].items() if values.size))
            for start, end in zip(self.sweep_start_ray_index, self.sweep_end_ray_index)
        ]
        self._has_doppler = np.array([any(k in DOPPLER_FIELDS for k in names) for names in self._field_names])
        cuts = self.header["CutConfig"]
        self._resample = self._has_doppler & (cuts["LogResolution"] != cuts["DopplerResolution"])
        self.flag_match = not self._resample.any()
        if columns is None:
            self.bins_per_sweep = self.get_nbins_per_sweep()
        else:
            self.bins_per_sweep = np.array([self._column_bins(fields) for fields in columns], dtype=np.int32)
        if np.any(self.bins_per_sweep <= 0):
            raise ValueError("WSR98D sweep contains no supported gate data.")
        self.max_bins = self.bins_per_sweep.max()
        self.range = self.get_range_per_radial(self.max_bins)
        self._ranges = tuple(self.get_range_per_radial(n, i) for i, n in enumerate(self.bins_per_sweep))
        self.azimuth = self.get_azimuth()
        self.elevation = self.get_elevation()
        self.extended_fields = self._build_extended_fields(columns)
        self._moment_info = [{} for _ in range(self.nsweeps)]
        pending = [[] for _ in range(self.nsweeps)]
        if columns is None:
            self.fields = self._get_fields()
            self._collect_ray_flags(pending)
        else:
            self.fields = self._decode_columns(columns, pending)
        self.gate_flags = merge_gate_flags(pending)
        self.sitename = self.WSR98D.get_sitename()

    def _align_radials(self):
        columns = getattr(self.WSR98D, "columns", None)
        self._sweep_descriptors = self._describe_raw_sweeps(columns)
        self._paired_sweeps = self._pair_split_sweeps()
        self.dBZ_index_alone = np.array([source for source, _ in self._paired_sweeps], dtype=np.int32)
        self.v_index_alone = np.array([target for _, target in self._paired_sweeps], dtype=np.int32)
        keep = np.ones(self.WSR98D.nrays, dtype=bool)
        keep[self.get_remove_radial_indices()] = False

        if columns is not None:
            for src, dst in self._paired_sweeps:
                match = _nearest_rays(self.WSR98D, src, dst)
                mapped = {k: (codes[match], offset, scale) for k, (codes, offset, scale) in columns[src].items()}
                columns[dst] = {**mapped, **columns[dst]}
            self.radial = self.WSR98D.radial[keep]
            removed = set(self.dBZ_index_alone)
            return keep, [fields for i, fields in enumerate(columns) if i not in removed]

        # The public radial decoder stays editable. Preserve the raw volume.
        radial = list(self.WSR98D.radial)
        for src, dst in self._paired_sweeps:
            for source, target in _matched_rays(self.WSR98D, src, dst):
                fields = {**radial[source]["fields"], **radial[target]["fields"]}
                codes = {**radial[source].get("gate_codes", {}), **radial[target].get("gate_codes", {})}
                encodings = {k: v for k, v in radial[source].get("encodings", {}).items()
                             if k not in radial[target]["fields"]}
                encodings.update(radial[target].get("encodings", {}))
                radial[target] = dict(radial[target], fields=fields, gate_codes=codes, encodings=encodings)
        self.radial = [iray for iray, retain in zip(radial, keep) if retain]
        return keep, None

    def _column_bins(self, fields):
        for name in self._RANGE_REFERENCE_FIELDS:
            if name in fields:
                return fields[name][0].shape[1]
        return max(raw.shape[1] for raw, _, _ in fields.values())

    def _gate_masks(self, sweep, name, raw, aligned=None, present=None):
        """Keep source flags separate from both physical values and padding."""
        bins = self.bins_per_sweep[sweep]
        for code, bits in packed_gate_flags(raw, _GATE_CODES, present).items():
            masks = {"native": bits}
            if aligned is not None:
                masks["aligned"] = np.packbits(aligned == code, axis=1)
            elif raw.shape[1] != bins:
                # A differently sized field on the same grid is clipped
                # or padded at the far end, never filled with code zero.
                mask = np.zeros((len(raw), bins), dtype=bool)
                n = min(raw.shape[1], bins)
                np.equal(raw[:, :n], code, out=mask[:, :n])
                masks["aligned"] = np.packbits(mask, axis=1)
            yield name, code, masks

    def _collect_ray_flags(self, pending):
        """Handle irregular rays and hand-edited legacy radial dictionaries."""
        for i, (start, end) in enumerate(zip(self.sweep_start_ray_index, self.sweep_end_ray_index)):
            rays = self.radial[start:end + 1]
            bins = self.bins_per_sweep[i]
            for name in self._field_names[i]:
                native = self.extended_fields.get(name, {}).get(i)
                width = native["data"].shape[1] if native is not None else bins
                codes = np.full((len(rays), width), 3, dtype=np.uint8)
                aligned = None
                if self._resample[i] and name not in DOPPLER_FIELDS:
                    aligned = np.full((len(rays), bins), 3, dtype=np.uint8)
                counts, encodings = [], []
                for row, ray in enumerate(rays):
                    original = ray.get("gate_codes", {}).get(name)
                    values = ray["fields"].get(name)
                    counts.append(values.size if values is not None else 0)
                    encodings.append(ray.get("encodings", {}).get(name))
                    if (original is None or values is None or not original.size
                            or original.size != values.size):
                        continue
                    n = original.size
                    # Saturate before casting so a 16-bit code cannot wrap
                    # around to a special value. Ignore edited finite gates.
                    codes[row, :n] = np.minimum(original, 5)
                    codes[row, :n][np.isfinite(values)] = 5
                    if aligned is not None:
                        valid, nearest = self._get_dbz_resample_index(n, i)
                        aligned[row, valid] = codes[row, nearest[valid]]
                if min(counts) != max(counts):
                    self._moment_info[i][name + "CountByRay"] = tuple(counts)
                if any(encodings):
                    choices = {e for e, n in zip(encodings, counts) if n}
                    if len(choices) == 1:
                        self._moment_info[i][name + "Encoding"] = choices.pop()
                    else:
                        self._moment_info[i][name + "EncodingByRay"] = tuple(encodings)
                pending[i].extend(self._gate_masks(i, name, codes, aligned))

    def _decode_columns(self, columns, pending):
        for i, fields in enumerate(columns):
            for name, (raw, offset, scale) in fields.items():
                encoding = _recorded_encoding(name, scale, offset, raw.itemsize)
                if encoding is not None:
                    self._moment_info[i][name + "Encoding"] = encoding
                if not self._resample[i] or name in DOPPLER_FIELDS:
                    continue
                valid, nearest = self._get_dbz_resample_index(raw.shape[1], i)
                mapped = np.take(raw, nearest, axis=1, mode="clip")
                mapped[:, ~valid] = 3
                fields[name] = mapped, offset, scale
                pending[i].extend(self._gate_masks(i, name, raw, mapped))

        def collect(sweep, name, raw, present):
            if not self._resample[sweep] or name in DOPPLER_FIELDS:
                pending[sweep].extend(self._gate_masks(sweep, name, raw, present=present))

        return decode_prd(columns, 5, self.bins_per_sweep, collect_flags=collect)

    def _describe_raw_sweeps(self, columns=None):
        """Classify raw sweeps as reflectivity-only, Doppler-only, or combined."""
        descriptors = []
        elevations = _signed_elevation(self.WSR98D.header["CutConfig"]["Elevation"])
        for sweep_index, start_idx in enumerate(self.WSR98D.sweep_start_ray_index):
            if columns is not None:
                fields = tuple(columns[sweep_index])
            else:
                stop = self.WSR98D.sweep_end_ray_index[sweep_index] + 1
                fields = tuple(dict.fromkeys(
                    name for ray in self.WSR98D.radial[start_idx:stop]
                    for name, data in ray["fields"].items() if data.size
                ))
            field_names = set(fields)
            has_reflectivity = any(name in field_names for name in self._REFLECTIVITY_LIKE_FIELDS)
            has_doppler = any(name in field_names for name in self._VELOCITY_LIKE_FIELDS)
            descriptors.append(
                {
                    "index": sweep_index,
                    "fields": fields,
                    "elevation": float(elevations[sweep_index]),
                    "reflectivity_only": has_reflectivity and not has_doppler,
                    "doppler_only": has_doppler and not has_reflectivity,
                    "combined": has_reflectivity and has_doppler,
                }
            )
        return descriptors

    def _pair_split_sweeps(self, elevation_tolerance=0.5):
        """Pair reflectivity-only sweeps with the closest compatible Doppler-only sweeps."""
        if self.WSR98D.get_scan_type() == "rhi":
            # RHI cuts have fixed azimuth and variable elevation. A PPI
            # azimuth match would copy one ray across the entire vertical scan.
            return []
        pending_reflectivity = []
        paired = []
        for descriptor in self._sweep_descriptors:
            sweep_index = descriptor["index"]
            if descriptor["reflectivity_only"]:
                pending_reflectivity.append(sweep_index)
                continue
            if not descriptor["doppler_only"]:
                continue
            match = None
            for candidate in reversed(pending_reflectivity):
                candidate_descriptor = self._sweep_descriptors[candidate]
                cuts = self.WSR98D.header["CutConfig"]
                log_origin, log_step = range_geometry(cuts[candidate])
                dop_origin, dop_step = range_geometry(cuts[sweep_index], True)
                # A shared origin at the Doppler spacing is reserved for
                # SAB-style alignment. Merging here would shift log gates.
                if not ((log_origin == log_step and dop_origin == dop_step)
                        or (log_origin == dop_origin and dop_origin != dop_step)):
                    continue
                if abs(candidate_descriptor["elevation"] - descriptor["elevation"]) <= float(elevation_tolerance):
                    match = candidate
                    break
            if match is None:
                continue
            pending_reflectivity.remove(match)
            paired.append((match, sweep_index))
        return paired

    def get_remove_radial_indices(self):
        """Return the radial indices removed after sweep alignment."""
        dBZ_alone = self.dBZ_index_alone
        index_romove = []
        for isweep in dBZ_alone:
            index_romove.extend(range(self.WSR98D.sweep_start_ray_index[isweep], \
                                      self.WSR98D.sweep_end_ray_index[isweep] + 1))
        return index_romove

    def get_reomve_radial_num(self):
        """Backward-compatible alias for ``get_remove_radial_indices``."""
        return self.get_remove_radial_indices()

    def get_v_idx(self):
        """Return sweep indices that contain Doppler moments without reflectivity."""
        return np.array(
            [descriptor["index"] for descriptor in self._sweep_descriptors if descriptor["doppler_only"]],
            dtype=np.int32,
        )

    def get_dbz_idx(self):
        """Return sweep indices that contain reflectivity without Doppler moments."""
        return np.array(
            [descriptor["index"] for descriptor in self._sweep_descriptors if descriptor["reflectivity_only"]],
            dtype=np.int32,
        )

    def interp_VCP26(self, dBZ_sweep_index, V_sweep_index):
        """
        Handle the VCP26/VCP27 case where reflectivity and velocity sweeps do not align.
        :param dBZ_sweep_index: reflectivity-only sweep indices.
        :param V_sweep_index: Doppler-only sweep indices.
        """
        same_sweeps = min(len(dBZ_sweep_index), len(V_sweep_index))
        for isweep in range(same_sweeps):
            self.interp_dBZ(dBZ_sweep_index[isweep], V_sweep_index[isweep])

    def interp_dBZ(self, field_with_dBZ_num, field_without_dBZ_num):
        """
        Copy reflectivity rays onto the matching Doppler-only sweep by azimuth.
        :param field_with_dBZ_num: source sweep index, 0-based.
        :param field_without_dBZ_num: target sweep index, 0-based.
        """
        for source, target in _matched_rays(self.WSR98D, field_with_dBZ_num, field_without_dBZ_num):
            self.WSR98D.radial[target]["fields"].update(self.WSR98D.radial[source]["fields"])
            self.WSR98D.radial[target].setdefault("gate_codes", {}).update(
                self.WSR98D.radial[source].get("gate_codes", {})
            )

    def get_azimuth(self):
        """Return the azimuth angle for each retained ray."""
        return self._azimuth

    def get_elevation(self):
        """Return the elevation angle for each retained ray."""
        return self._elevation

    def get_rays_per_sweep(self):
        """Return the number of rays in each retained sweep."""
        return self.sweep_end_ray_index - self.sweep_start_ray_index + 1

    def get_scan_time(self):
        """Return the acquisition time for each retained ray."""
        if self._scan_time is None:
            self._scan_time = _wsr_times(self._seconds, self._microseconds)
        return self._scan_time

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        if self._nyquist_velocity is None:
            self._nyquist_velocity = np.repeat(self.header['CutConfig']['NyquistSpeed'], self.get_rays_per_sweep())
        return self._nyquist_velocity

    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range."""
        if self._unambiguous_range is None:
            self._unambiguous_range = np.repeat(self.header['CutConfig']['MaximumRange'], self.get_rays_per_sweep())
        return self._unambiguous_range

    def get_sweep_end_ray_index(self):
        """Return the inclusive end index of each retained sweep."""
        return self.sweep_end_ray_index

    def get_sweep_start_ray_index(self):
        """Return the start index of each retained sweep."""
        return self.sweep_start_ray_index

    def get_nbins_per_sweep(self):
        """Return the Doppler gate count for each retained sweep."""
        bins = []
        for start, end in zip(self.sweep_start_ray_index, self.sweep_end_ray_index):
            widths = {}
            for ray in self.radial[start:end + 1]:
                for name, data in ray["fields"].items():
                    widths[name] = max(widths.get(name, 0), data.size)
            for key in self._RANGE_REFERENCE_FIELDS:
                if widths.get(key):
                    bins.append(widths[key])
                    break
            else:
                bins.append(max(widths.values(), default=0))
        return np.asarray(bins, dtype=np.int32)

    def _ranges_for(self, length, sweep, doppler):
        start, step = range_geometry(self.header["CutConfig"][sweep], doppler)
        return np.linspace(start, start + step * (length - 1), length)

    def get_range_per_radial(self, length, sweep=0):
        """Return aligned gate-center ranges for a radial of ``length`` bins."""
        return self._ranges_for(length, sweep, self._has_doppler[sweep])

    def get_dbz_range_per_radial(self, length, sweep=0):
        """Return log gate-center ranges for a radial of ``length`` bins."""
        return self._ranges_for(length, sweep, False)

    def _get_fields(self):
        """Assemble the retained fields into dense 2-D arrays."""
        field_keys = []
        seen = set()
        for radial in self.radial:
            for key in radial["fields"].keys():
                if key not in seen:
                    seen.add(key)
                    field_keys.append(key)
        field_keys = tuple(field_keys)
        fields = {ikey: np.full((self.nrays, self.max_bins), np.nan, dtype=np.float64) for ikey in field_keys}
        for sweep_idx, (start, end) in enumerate(zip(self.sweep_start_ray_index, self.sweep_end_ray_index)):
            for iray in range(start, end + 1):
                radial_fields = self.radial[iray]['fields']
                for ikey in field_keys:
                    fields[ikey][iray, :] = self._add_or_del_field(
                        radial_fields.get(ikey),
                        ikey,
                        not self._resample[sweep_idx],
                        sweep_idx=sweep_idx,
                    )
        return fields

    def _build_extended_fields(self, columns=None):
        def native_range(n, i, name):
            doppler = name in DOPPLER_FIELDS
            if n == self.bins_per_sweep[i] and (doppler or not self._resample[i]):
                return self._ranges[i]
            return self._ranges_for(n, i, doppler)

        fields = native_fields(self, columns, 5, native_range, self._field_names)
        for name, sweeps in fields.items():
            if name not in DOPPLER_FIELDS:
                for sweep, item in sweeps.items():
                    item["alignment_start_m"] = self._alignment_start(sweep)
        return fields

    def _alignment_start(self, sweep):
        cut = self.header["CutConfig"][sweep]
        start = int(cut["StartRange"])
        return float(start) if start > 0 else range_geometry(cut)[0]

    def _get_dbz_resample_index(self, source_length, sweep_idx=0):
        cache_key = (int(sweep_idx), int(source_length))
        cached = self._dbz_index_cache.get(cache_key)
        if cached is not None:
            return cached

        source = self.get_dbz_range_per_radial(source_length, sweep=sweep_idx)
        source += self._alignment_start(sweep_idx) - source[0]
        target = self._ranges[sweep_idx]
        right = np.searchsorted(source, target, side="left")
        left = np.clip(right - 1, 0, source_length - 1)
        right = np.clip(right, 0, source_length - 1)
        choose_right = np.abs(source[right] - target) < np.abs(target - source[left])
        nearest = np.where(choose_right, right, left)
        valid = (target >= source[0]) & (target <= source[-1])
        self._dbz_index_cache[cache_key] = (valid, nearest)
        return valid, nearest

    def _add_or_del_field(self, dat_ray, key, flag_match=True, sweep_idx=0):
        """
        Normalize a radial field to the common Doppler-aligned range grid.
        :param dat_ray: radial field data.
        :param key: field name.
        :param flag_match: whether Doppler and reflectivity resolutions match.
        """
        length = self.max_bins
        if dat_ray is None or dat_ray.size == 0:
            return np.full((length,), np.nan)

        if not flag_match and key not in DOPPLER_FIELDS:
            valid, nearest = self._get_dbz_resample_index(dat_ray.size, sweep_idx=sweep_idx)
            out = np.full((length,), np.nan)
            out[np.flatnonzero(valid)] = dat_ray[nearest[valid]]
            return out

        assert dat_ray.ndim == 1, "check dat_ray"
        if dat_ray.size >= length:
            return dat_ray[:length]
        else:
            out = np.full((length,), np.nan)
            out[:dat_ray.size] = dat_ray
            return out

    def get_nradar_nyquist_speed(self):
        """array shape (nsweeps)"""
        return self.header['CutConfig']['NyquistSpeed']

    def get_NRadar_nyquist_speed(self):
        """Backward-compatible alias for ``get_nradar_nyquist_speed``."""
        return self.get_nradar_nyquist_speed()

    def get_nradar_unambiguous_range(self):
        """array shape (nsweeps)"""
        return self.header['CutConfig']['MaximumRange']

    def get_NRadar_unambiguous_range(self):
        """Backward-compatible alias for ``get_nradar_unambiguous_range``."""
        return self.get_nradar_unambiguous_range()

    def get_fixed_angle(self):
        if self.scan_type == "rhi":
            return self.header['CutConfig']['Azimuth']
        else:
            return _signed_elevation(self.header['CutConfig']['Elevation'])

    def to_prd(self, effective_earth_radius=None):
        """Build an ``NRadar.PRD`` object from the decoded WSR-98D volume."""
        return PRD(**self._prd_kwargs(effective_earth_radius))

    def _prd_kwargs(self, effective_earth_radius):
        """Detach PRD inputs so one-shot readers can release raw rays before projection."""
        site = self.header["SiteConfig"]
        task = self.header["TaskConfig"]
        times = self.get_scan_time()
        blank = (self.radial["SpotBlank"] if isinstance(self.radial, np.ndarray)
                 else np.fromiter((ray["SpotBlank"] for ray in self.radial), np.int32, self.nrays))
        return dict(fields=self.fields, scan_type=self.scan_type, time=times, \
                          range=self._ranges, azimuth=self.azimuth, elevation=self.elevation, latitude=self.latitude, \
                          longitude=self.longitude, altitude=self.altitude,
                          sweep_start_ray_index=self.sweep_start_ray_index, \
                          sweep_end_ray_index=self.sweep_end_ray_index, fixed_angle=self.get_fixed_angle(), \
                          bins_per_sweep=self.bins_per_sweep, nyquist_velocity=self.get_nradar_nyquist_speed(), \
                          frequency=self.frequency, unambiguous_range=self.get_nradar_unambiguous_range(), \
                          nrays=self.nrays, nsweeps=self.nsweeps, sitename = self.sitename,
                          pyart_radar=None, effective_earth_radius=effective_earth_radius,
                          extended_fields=self.extended_fields, gate_flags=self.gate_flags,
                          spot_blank=blank.copy() if np.any(blank) else None,
                          metadata={
                              "original_container": "WSR98D",
                              "sweep_fields": tuple(self._field_names),
                              "wsr98d_cuts": tuple(
                                  {**{key: cut[key].item() for key in _ACQUISITION_KEYS}, **info}
                                  for cut, info in zip(self.header["CutConfig"], self._moment_info)
                              ),
                              "wsr98d_first_ray": _epoch_parts(times[0]),
                              "wsr98d_task": {
                                  key: task[key]
                                  for key in ("ScanType", "VolumeStartTime", *_CALIBRATION_KEYS)
                              },
                              "task_description": task["TaskDescription"].rstrip(b"\0").decode(
                                  "utf-8", "surrogateescape"
                              ),
                              "beam_width_h": site["BeamWidthHori"],
                              "beam_width_v": site["BeamWidthVert"],
                              "radar_name": "WSR98D",
                              "site_code": site["SiteCode"].decode("ascii", "ignore").strip("\x00 "),
                              "task_name": task["TaskName"].decode("ascii", "ignore").strip("\x00 "),
                              "polarization_type": task["PolarizationType"],
                              "pulse_width_ns": task["PulseWidth"],
                              "rda_version": site["RDAVersion"],
                              "radar_type": site["RadarType"],
                              "ground_height": site["Ground"],
                          })

    def ToPRD(self, effective_earth_radius=None):
        """Backward-compatible alias for ``to_prd``."""
        return self.to_prd(effective_earth_radius=effective_earth_radius)

    def to_pyart_radar(self, effective_earth_radius=None, **kwargs):
        """Export the decoded WSR-98D volume through the PRD Py-ART adapter."""
        return self.to_prd(effective_earth_radius=effective_earth_radius).to_pyart_radar(**kwargs)

    def ToPyartRadar(self, effective_earth_radius=None, **kwargs):
        """Backward-compatible alias for ``to_pyart_radar``."""
        return self.to_pyart_radar(effective_earth_radius=effective_earth_radius, **kwargs)

    def _get_instrument_parameters(self):
        """ Return a dictionary containing instrument parameters. """

        # pulse width
        pulse_width = get_metadata('pulse_width')
        pulse_width['data'] = np.array([self.header["TaskConfig"]['PulseWidth']/10**9,], dtype='float32')  # nanosec->sec
        # assume that the parameters in the first ray represent the beam widths,
        # bandwidth and frequency in the entire volume
        wavelength_hz = self.frequency * 10 ** 9
        # radar_beam_width_h
        radar_beam_width_h = get_metadata('radar_beam_width_h')
        radar_beam_width_h['data'] = np.array([self.header['SiteConfig']['BeamWidthHori'], ], dtype='float32')
        # radar_beam_width_v
        radar_beam_width_v = get_metadata('radar_beam_width_v')
        radar_beam_width_v['data'] = np.array([self.header['SiteConfig']['BeamWidthVert'], ], dtype='float32')
        # frequency
        frequency = get_metadata('frequency')
        frequency['data'] = np.array([wavelength_hz], dtype='float32')
        instrument_parameters = {
            'pulse_width': pulse_width,
            'radar_beam_width_h': radar_beam_width_h,
            'radar_beam_width_v': radar_beam_width_v,
            'frequency': frequency, }

        # nyquist velocity if defined
        nyquist_velocity = get_metadata('nyquist_velocity')
        nyquist_velocity['data'] = self.get_nyquist_velocity()
        instrument_parameters['nyquist_velocity'] = nyquist_velocity
        return instrument_parameters


def write_wsr98d(
    prd,
    filename,
    field_names=None,
    strict=True,
    overwrite=False,
    site_code=None,
    site_name=None,
    task_name=None,
    frequency=None,
    rda_version=None,
    radar_type=None,
    *,
    compression=None,
    compresslevel=9,
    range_mode="native",
):
    """Write WSR-98D, using bzip2 for .bz2 paths or compression="bz2".

    compresslevel is the bzip2 block size setting (1 to 9). Other paths
    remain uncompressed by default. Both outputs contain the same records.
    Native fields retain their recorded grids and individual ray lengths.
    Finer on-disk measurement scales survive both modes. Choose
    range_mode="aligned" to export the sweep's shared PRD grid.
    """
    if range_mode not in ("native", "aligned"):
        raise ValueError("range_mode must be 'native' or 'aligned'.")
    if compression not in (None, "bz2"):
        raise ValueError("compression must be None or 'bz2'.")
    compressed = compression == "bz2" or os.fsdecode(filename).lower().endswith(".bz2")
    if compressed and (not isinstance(compresslevel, int) or not 1 <= compresslevel <= 9):
        raise ValueError("compresslevel must be an integer from 1 to 9.")
    _ensure_ppi_prd_volume(prd)
    _require_site_coordinates(prd)
    path = _ensure_output_path(filename, overwrite=overwrite)
    selected_fields = _available_wsr98d_fields(prd, field_names=field_names, strict=strict)
    metadata = getattr(prd, "metadata", {})
    original_cuts = metadata.get("wsr98d_cuts", ())
    sab_cuts = metadata.get("sab_cuts", ())
    original_fields = metadata.get("sweep_fields", ())
    sweep_fields, grids = [], []
    sweep_specs, sweep_counts = [], []
    bounds = {name: [] for name in selected_fields}
    for sweep, dataset in enumerate(prd.fields):
        original = original_cuts[sweep] if sweep < len(original_cuts) else {}
        sab = sab_cuts[sweep] if sweep < len(sab_cuts) else {}
        if sab and not original:
            # Single gates have a first centre but no inferable spacing.
            original = {"LogResolution": sab["GateSizeOfReflectivity"],
                        "DopplerResolution": sab["GateSizeOfDoppler"]}
        recorded = original_fields[sweep] if sweep < len(original_fields) else None
        fields, ranges = {}, {}
        specs, counts = {}, {}
        alignment = None
        for name in selected_fields:
            if name not in dataset:
                continue
            native = prd.extended_fields.get(name, {}).get(sweep) if range_mode == "native" else None
            if native is None:
                field = dataset[name]
                values, axis = field.values, field.range.values
            elif "time" in dataset.dims and np.array_equal(dataset.time.values, native["time"]):
                # The data are already in acquisition order. Writing a file
                # does not require computing native geographic coordinates.
                values, axis = native["data"], native["range"]
            else:
                field = prd.get_sweep_field(sweep, name, range_mode=range_mode)
                values, axis = field.values, field.range.values
            limits = _finite_bounds(values)
            if not limits and recorded is not None and name not in recorded:
                # The dense PRD contains NaN padding for structurally absent
                # moments. Do not manufacture an observation in the output.
                continue
            if name + "EncodingByRay" in original:
                specs[name] = _mixed_encoding(name, values, original[name + "EncodingByRay"])
            elif name + "Encoding" in original:
                specs[name] = _fit_recorded_encoding(limits, WSR98D_WRITE_FIELD_SPECS[name],
                                                     original[name + "Encoding"])
            else:
                bounds[name].extend(limits)
            if range_mode == "native":
                lengths = _native_counts(name, values, original, sab)
                if lengths is not None:
                    counts[name] = lengths
            if native is not None and "alignment_start_m" in native:
                alignment = native["alignment_start_m"]
            fields[name], ranges[name] = values, axis
        if not fields:
            raise ValueError(f"No selected WSR98D fields in sweep {sweep}.")
        if len(counts) == len(fields):
            # A subset may contain a ray without any selected moment. The
            # standard requires at least one block, so retain its time and
            # direction with one explicitly unknown (code 3) row.
            empty = ~np.logical_or.reduce(list(counts.values()))
            name = next(iter(fields))
            counts[name][empty] = fields[name].shape[1]
        # A single aligned gate has no neighbour from which to infer the
        # spacing. The common grid follows the Doppler cut when present,
        # including when the caller exports just the aligned reflectivity.
        if (range_mode == "aligned" and recorded and dataset.sizes["range"] == 1
                and any(name in DOPPLER_FIELDS for name in recorded)):
            original = dict(original, LogResolution=original.get("DopplerResolution", 0))
        sweep_fields.append(fields)
        sweep_specs.append(specs)
        sweep_counts.append(counts)
        grids.append(_export_grids(ranges, sweep, original, alignment))
    defaults = {name: _fit_wsr98d_encoding(limits, WSR98D_WRITE_FIELD_SPECS[name])
                for name, limits in bounds.items()}
    for specs in sweep_specs:
        for name, spec in defaults.items():
            specs.setdefault(name, spec)

    latitude = float(prd.scan_info["latitude"].values)
    longitude = float(prd.scan_info["longitude"].values)
    altitude = float(prd.scan_info["altitude"].values)
    frequency_ghz = float(frequency) if frequency is not None else float(prd.scan_info["frequency"].values)
    if not np.isfinite(frequency_ghz) or frequency_ghz <= 0:
        raise ValueError("Missing radar frequency. Supply frequency in GHz for WSR98D export.")
    beam_width = np.asarray(prd.scan_info["beam_width"].values, dtype=np.float64)
    fixed_angle = np.asarray(prd.scan_info["fixed_angle"].values, dtype=np.float64)
    rays_per_sweep = np.asarray(prd.scan_info["rays_per_sweep"].values, dtype=np.int32)
    # A radial has only one state flag, so a one-ray sweep cannot
    # represent both the start and the end of the sweep.
    if np.any(rays_per_sweep < 2):
        raise ValueError("WSR98D export requires at least two rays per sweep.")
    nyquist_velocity = np.asarray(prd.scan_info["nyquist_velocity"].values, dtype=np.float64)
    unambiguous_range = np.asarray(prd.scan_info["unambiguous_range"].values, dtype=np.float64)
    task = metadata.get("wsr98d_task", {})
    start = _epoch_parts(prd.scan_info["start_time"].values, exporting=True)
    volume_start = start[0]
    if metadata.get("wsr98d_first_ray") == start:
        # The task may start before the first ray. Retain this distinction
        # only while the caller has changed neither start nor ray times.
        times = prd.fields[0]["time"]
        first = times.values[0] if "time" in times.dims else times.values.min()
        current = _epoch_parts(first, exporting=True)
        volume_start = task.get("VolumeStartTime", start[0]) if current == start else current[0]
    default_width = float(np.nanmean(beam_width)) if beam_width.size else 1.0

    site_code_bytes = _normalize_ascii_bytes(site_code, 8, metadata.get("site_code") or "Z0000")
    site_name_bytes = _normalize_ascii_bytes(site_name, 32, getattr(prd, "sitename", "pycwr"))
    task_name_bytes = _normalize_ascii_bytes(task_name, 32, metadata.get("task_name") or ("" if task else "PYCWR"))

    fmt_generic_header = "<" + "".join(item[1] for item in dtype_98D.BaseDataHeader["GenericHeaderBlock"])
    fmt_site_configuration = "<" + "".join(item[1] for item in dtype_98D.BaseDataHeader["SiteConfigurationBlock"])
    fmt_task_configuration = "<" + "".join(item[1] for item in dtype_98D.BaseDataHeader["TaskConfigurationBlock"])

    generic_header = struct.pack(fmt_generic_header, 1297371986, 2, 0, 1, 0, b"")
    site_configuration = struct.pack(
        fmt_site_configuration,
        site_code_bytes,
        site_name_bytes,
        latitude,
        longitude,
        int(round(altitude)),
        int(metadata.get("ground_height", round(altitude))),
        frequency_ghz * 1000.0,
        metadata.get("beam_width_h", default_width),
        metadata.get("beam_width_v", default_width),
        int(metadata.get("rda_version", 722951) if rda_version is None else rda_version),
        int(metadata.get("radar_type", 1) if radar_type is None else radar_type),
        b"",
    )
    task_configuration = struct.pack(
        fmt_task_configuration,
        task_name_bytes,
        metadata.get("task_description", "").encode("utf-8", "surrogateescape"),
        metadata.get("polarization_type", -1),
        task.get("ScanType", 0),
        metadata.get("pulse_width_ns", -1),
        volume_start,
        int(prd.nsweeps),
        *(task.get(key, -1.0) for key in _CALIBRATION_KEYS),
        b"",
    )

    cut_config = np.zeros(int(prd.nsweeps), dtype=dtype_98D.BaseDataHeader["CutConfigurationBlock"])
    for sweep in range(int(prd.nsweeps)):
        start, log_resolution, dop_resolution = grids[sweep]
        cut_config["ProcessMode"][sweep] = 1
        cut_config["EndAngle"][sweep] = 360.0
        cut_config["AngleResolution"][sweep] = float(beam_width[sweep]) if beam_width.size > sweep else 1.0
        if sweep < len(original_cuts):
            for key in _ACQUISITION_KEYS:
                if key in original_cuts[sweep]:
                    cut_config[key][sweep] = original_cuts[sweep][key]
        cut_config["Elevation"][sweep] = fixed_angle[sweep]
        cut_config["LogResolution"][sweep] = _encode_wsr98d_resolution(log_resolution)
        cut_config["DopplerResolution"][sweep] = _encode_wsr98d_resolution(dop_resolution)
        if unambiguous_range.size > sweep:
            cut_config["MaximumRange"][sweep] = int(round(unambiguous_range[sweep]))
        cut_config["StartRange"][sweep] = start
        cut_config["NyquistSpeed"][sweep] = float(nyquist_velocity[sweep]) if nyquist_velocity.size > sweep else 0.0
        # Standard table 2-6 uses the data type itself as the bit index.
        for name, values in sweep_fields[sweep].items():
            spec = sweep_specs[sweep][name]
            if values.ndim != 2 or values.shape[0] != rays_per_sweep[sweep]:
                raise ValueError(f"Invalid WSR98D ray count for {name} in sweep {sweep}.")
            bit = 1 << spec["data_type"]
            cut_config["MomentsMask"][sweep] |= bit
            if spec["bin_length"] == 2:
                cut_config["MomentsSizeMask"][sweep] |= bit

    def records():
        yield generic_header + site_configuration + task_configuration + cut_config.tobytes()
        sequence_number = 1
        for sweep, fields in enumerate(sweep_fields):
            dataset = prd.fields[sweep]
            rays = int(rays_per_sweep[sweep])
            azimuths = dataset["azimuth"].values
            elevations = dataset["elevation"].values
            seconds, micros = _epoch_parts(dataset["time"].values, exporting=True)
            blank = dataset.variables.get("spot_blank")
            if blank is not None:
                blank = blank.values
                if blank.shape != (rays,) or np.any((blank != 0) & (blank != 1)):
                    raise ValueError("WSR98D spot_blank must contain one 0 or 1 per ray.")
            moments = []
            length_of_data = 0
            variable = False
            for name, values in fields.items():
                spec = sweep_specs[sweep][name]
                width = values.shape[1] * spec["bin_length"]
                header = _moment_headers(spec, values.shape, sweep_counts[sweep].get(name))
                variable |= not isinstance(header, bytes)
                flags = []
                for code, by_field in getattr(prd, "gate_flags", {}).items():
                    masks = by_field.get(name, {}).get(sweep)
                    if masks and code in _GATE_CODES:
                        bits = masks.get(range_mode, masks.get("native"))
                        if bits is not None:
                            flags.append((code, bits))
                moments.append((header, width, values, spec, flags))
                length_of_data += _WSR98D_MOMENT_HEADER_STRUCT.size + width

            # Bound temporary memory and avoid a compressor call for every gate array.
            for first in range(0, rays, 64):
                stop = min(first + 64, rays)
                encoded = []
                for header, width, values, spec, flags in moments:
                    scale, offset = spec["scale"], spec["offset"]
                    if "by_ray" in spec:
                        scale, offset = spec["by_ray"][first:stop].T[:, :, None]
                    data = _encode_quantized(
                        values[first:stop], scale, offset, spec["bin_length"],
                        flags=flags, first=first,
                    )
                    encoded.append((header, width, memoryview(data)))
                block = bytearray()
                for iray in range(first, stop):
                    if iray == 0:
                        state = 3 if sweep == 0 else 0
                    elif iray == rays - 1:
                        state = 4 if sweep == len(sweep_fields) - 1 else 2
                    else:
                        state = 1
                    count = len(encoded)
                    if variable:
                        parts = _variable_ray(encoded, iray, first)
                        length_of_data = sum(map(len, parts))
                        count = len(parts) // 2
                    block.extend(_WSR98D_RADIAL_HEADER_STRUCT.pack(
                        state, 0 if blank is None else int(blank[iray]), sequence_number, iray + 1, sweep + 1,
                        azimuths[iray], elevations[iray], seconds[iray], micros[iray],
                        length_of_data, count, b"",
                    ))
                    if variable:
                        block.extend(b"".join(parts))
                    else:
                        for header, width, payload in encoded:
                            offset = (iray - first) * width
                            block.extend(header)
                            block.extend(payload[offset:offset + width])
                    sequence_number += 1
                yield block

    return _write_records(path, records(), overwrite, compressed, compresslevel)
