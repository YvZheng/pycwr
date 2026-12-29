"""Fixed-record CINRAD SA/SB and CB base-data export."""
import os
import warnings

import numpy as np

from ._output import _ensure_output_path, _write_records
from ._volume import SAB_FIELDS, SAB_HEADER
from .BaseDataProtocol.SABProtocol import GATE_LIMITS, dtype_sab
from .util import _station_code


# Record length and the two native gate spacings in metres.
_LAYOUTS = {"SAB": (2432, 1000, 250), "CB": (4132, 500, 125)}


def _selected_fields(prd, field_names):
    available = set(prd.available_fields(range_mode="native"))
    if field_names is None:
        selected = available
    else:
        selected = {field_names} if isinstance(field_names, str) else set(field_names)
        if selected - available:
            raise KeyError(sorted(selected - available)[0])
    if selected - SAB_FIELDS.keys():
        raise ValueError("SAB supports only dBZ, V and W. Use field_names to select the fields to export.")
    if not selected or ("V" in selected) != ("W" in selected):
        raise ValueError("Select dBZ, the V and W pair, or all three SAB fields.")
    return selected


def _native_fields(prd, i, selected, recorded):
    """Use native log gates without projecting their geographic coordinates."""
    dataset = prd.fields[i]
    variables = dataset.variables
    flags = getattr(prd, "gate_flags", {})
    fields = {}
    for name in SAB_FIELDS:
        if name not in selected or name not in dataset:
            continue
        native = prd.extended_fields.get(name, {}).get(i)
        if native is None:
            values, axis = variables[name].values, variables["range"].values
        elif "time" in dataset.dims and np.array_equal(variables["time"].values, native["time"]):
            values, axis = native["data"], native["range"]
        else:
            field = prd.get_native_sweep_field(i, name)
            values, axis = field.values, field.range.values
        # PRD may pad a structurally absent moment with a whole sweep of NaN.
        if recorded is not None and name not in recorded and np.isnan(values).all():
            continue
        for code in (2, 4):
            if (i in flags.get(code, {}).get(name, {})
                    and prd.get_gate_mask(i, name, code, range_mode="native").any()):
                raise ValueError(f"Cannot represent gate flag {code} for {name} in SAB sweep {i}.")
        fields[name] = values, axis
    if not fields:
        raise ValueError(f"No selected SAB fields in sweep {i}.")
    if ("V" in fields) != ("W" in fields) or (
        "V" in fields and not np.array_equal(fields["V"][1], fields["W"][1])
    ):
        raise ValueError(f"SAB requires V and W on the same grid in sweep {i}.")
    return fields


def _grid(axis, step, capacity, original, name):
    """Require all native gate centres to be representable without resampling."""
    axis = np.asarray(axis)
    if axis.ndim != 1 or not 1 <= axis.size <= capacity:
        raise ValueError(f"SAB {name} must have between 1 and {capacity} gates.")
    first = float(axis[0])
    if not first.is_integer() or not 1 <= first <= 32767:
        raise ValueError(f"Invalid SAB first gate for {name}, expected 1 to 32767 whole metres.")
    if not np.array_equal(axis, first + np.arange(axis.size) * step):
        raise ValueError(f"SAB {name} requires a native gate spacing of {step} m.")
    # Operational files may use zero or a signed negative start. The reader
    # reports one spacing in that case and uses a distinct alignment origin.
    if first == step and (original == 0 or 32767 < original <= 65535):
        return original
    return int(first)


def _encode(values, target, name, scale):
    """Reject reserved codes, out-of-range values and lossy quantization."""
    if values.shape != target.shape or values.dtype.kind not in "fiu":
        raise ValueError(f"Invalid SAB {name} array.")
    offset = 66 if name == "dBZ" else 129
    codes = np.multiply(values, scale, dtype=np.result_type(values.dtype, np.float32))
    if (np.fmin.reduce(codes, axis=None, initial=0) < 2 - offset
            or np.fmax.reduce(codes, axis=None, initial=0) > 255 - offset):
        raise ValueError(f"SAB {name} contains values outside the encodable range.")
    np.fmax(codes, -offset, out=codes)  # NaN maps to code 0 (below threshold).
    if not np.array_equal(codes, np.rint(codes)):
        raise ValueError(f"SAB {name} cannot be encoded exactly at the selected resolution.")
    codes += offset
    target[:] = codes


def _unsigned(value, name, maximum=65535):
    if not 0 <= value <= maximum or int(value) != value:
        raise ValueError(f"Invalid SAB {name}.")
    return int(value)


def _gate_counts(cut, group, count, rays):
    """Omit padding after a shorter ray without truncating valid observations."""
    key = "GatesNumberOf" + group + "ByRay"
    if key not in cut:
        return count
    sizes = np.asarray(cut[key])
    if (sizes.shape != (rays,) or sizes.dtype.kind not in "iu"
            or sizes.min() < 0 or sizes.max() != count):
        raise ValueError(f"Invalid SAB {key}.")
    return sizes


def _ray_headers(headers, prd, i, cut, vcp_number):
    variables, scan = prd.fields[i].variables, prd.scan_info.variables
    times = np.asarray(variables["time"].values, dtype="datetime64[ms]")
    days, millis = np.divmod(times.astype(np.int64), 86_400_000)
    if np.any((days < 0) | (days >= 65535)):
        raise ValueError("SAB dates must be between days 1 and 65535 starting 1970-01-01.")
    headers["flag"] = 1
    headers["JulianDate"], headers["mSends"] = days + 1, millis
    for name, coord, lower, upper in (("AZ", "azimuth", 0, 360), ("El", "elevation", -90, 90)):
        degrees = np.asarray(variables[coord].values, dtype=np.float64)
        if not np.all((degrees >= lower) & (degrees <= upper)):
            raise ValueError(f"Invalid SAB {coord} in sweep {i}.")
        headers[name] = np.rint(degrees * (32768 / 180)) % 65536
    headers["RadialNumber"] = np.arange(1, len(headers) + 1)
    headers["ElNumber"] = i + 1
    state = headers["RadialStatus"]
    state[:] = 1
    state[0], state[-1] = (3 if i == 0 else 0), (4 if i == len(prd.fields) - 1 else 2)
    for name, attr, scale in (("URange", "unambiguous_range", 0.01), ("Nyquist", "nyquist_velocity", 100)):
        value = float(scan[attr].values[i]) * scale
        if not 0 <= value <= 65535:
            raise ValueError(f"Invalid SAB {attr} in sweep {i}.")
        headers[name] = round(value)
    vcp = cut.get("VcpNumber", 0) if vcp_number is None else vcp_number
    headers["VcpNumber"] = _unsigned(vcp, "VcpNumber")
    headers["CutSectorNumber"] = _unsigned(cut.get("CutSectorNumber", 0), "CutSectorNumber")
    headers["CalibrationConst"] = _unsigned(cut.get("CalibrationConst", 0), "CalibrationConst", 2**32 - 1)


def _records(prd, layout, selected, resolution, vcp_number):
    width, ref_step, dop_step = layout
    ref_limit, dop_limit = GATE_LIMITS[width]
    cuts = prd.metadata.get("sab_cuts", ())
    recorded = prd.metadata.get("sweep_fields", ())
    masks = getattr(prd, "range_folded", {})
    for i, dataset in enumerate(prd.fields):
        n = dataset.variables["time"].size
        if not 2 <= n <= 65535:
            raise ValueError("Each SAB sweep must have 2 to 65535 rays.")
        cut = cuts[i] if i < len(cuts) else {}
        fields = _native_fields(prd, i, selected, recorded[i] if i < len(recorded) else None)
        rows = np.zeros((n, width), dtype=np.uint8)
        headers = np.ndarray((n,), SAB_HEADER, buffer=rows, strides=(width,))
        _ray_headers(headers, prd, i, cut, vcp_number)
        codes = np.asarray(resolution or cut.get("ResolutionOfVelocityByRay", cut.get("ResolutionOfVelocity", 2)))
        if codes.shape not in ((), (n,)) or not np.all((codes == 0) | (codes == 2) | (codes == 4)):
            raise ValueError("Set velocity_resolution to 0.5 or 1 m/s for SAB export.")
        codes = np.where(codes == 0, 2, codes)  # Legacy unspecified resolution is 0.5 m/s.
        headers["ResolutionOfVelocity"] = codes
        scale = np.where(codes[:, None] == 4, 1, 2) if codes.ndim else 4 // int(codes)
        headers["GateSizeOfReflectivity"] = ref_step
        headers["GateSizeOfDoppler"] = dop_step
        offset = SAB_HEADER.itemsize
        for name, (values, axis) in fields.items():
            count = len(axis)
            if name != "W":
                group, suffix, step, limit = (
                    ("Reflectivity", "Ref", ref_step, ref_limit) if name == "dBZ"
                    else ("Doppler", "Dop", dop_step, dop_limit)
                )
                first = "RangeToFirstGateOf" + suffix
                headers[first] = _grid(axis, step, limit, cut.get(first, step), name)
                sizes = _gate_counts(cut, group, count, n)
                headers["GatesNumberOf" + group] = sizes
            pointer = headers["PtrOf" + SAB_FIELDS[name]]
            pointer[:] = offset - dtype_sab.InfSize
            target = rows[:, offset:offset + count]
            _encode(values, target, name, scale if name == "V" else 2)
            if i in masks.get(name, {}):
                # A gate replaced with a finite observation supersedes its old flag.
                folded = prd.get_range_folded(i, name, range_mode="native")
                target[folded & (target == 0)] = 1
            if isinstance(sizes, np.ndarray):
                # W shares the V counts. A zero count has no data pointer.
                pointer[sizes == 0] = 0
                if np.any((np.arange(count) >= sizes[:, None]) & (target != 0)):
                    raise ValueError(f"SAB {name} extends beyond the recorded ray length.")
            offset += count
        rows[:, 82:88] = rows[:, 64:70]  # Playback pointers duplicate the primary triplet.
        yield memoryview(rows).cast("B")


def write_sab(prd, filename, *, radar_type=None, field_names=None, velocity_resolution=None,
              vcp_number=None, overwrite=False, compression=None, compresslevel=9):
    """Write a PPI volume as paired CINRAD SA/SB or CB base-data records.

    Specify radar_type="SA", "SB" or "CB" for volumes without SAB metadata.
    Export requires native gates and exactly representable moments. Select
    field_names explicitly to exclude other moments. Velocity resolution is
    0.5 or 1 m/s, defaulting to the recorded resolution or 0.5 m/s. Spectrum
    width always has 0.5 m/s resolution. The VCP is preserved or zero if unknown.
    NaN gates use code 0 (low signal), except for explicitly flagged range
    folding (code 1). WSR-98D flags 2 and 4 cannot be stored in SAB.

    Use a .bz2 path or compression="bz2" for bzip2. SAB records do not contain
    site coordinates. Keep the station code in the filename for site lookup.
    A conflicting station code in the destination filename triggers a warning.
    Returns the absolute output path.
    """
    if prd.scan_info.scan_type.item() != "ppi" or not 1 <= len(prd.fields) <= 65535:
        raise ValueError("SAB export requires a non-empty PPI volume.")
    if np.any(np.diff(prd.scan_info.fixed_angle.values) < 0):
        raise ValueError("SAB sweeps must be in ascending elevation order.")
    family = str(prd.metadata.get("sab_type") if radar_type is None else radar_type).upper()
    if family in ("SA", "SB"):
        family = "SAB"
    if family not in _LAYOUTS:
        raise ValueError("Specify radar_type='SA', 'SB', 'SAB' or 'CB' for SAB export.")
    if velocity_resolution not in (None, 0.5, 1):
        raise ValueError("velocity_resolution must be 0.5 or 1 m/s.")
    resolution = None if velocity_resolution is None else int(4 * velocity_resolution)
    selected = _selected_fields(prd, field_names)
    if compression not in (None, "bz2"):
        raise ValueError("compression must be None or 'bz2'.")
    compressed = compression == "bz2" or os.fsdecode(filename).lower().endswith(".bz2")
    if compressed and (not isinstance(compresslevel, int) or not 1 <= compresslevel <= 9):
        raise ValueError("compresslevel must be an integer from 1 to 9.")
    path = _ensure_output_path(filename, overwrite)
    source_code = _station_code(prd.metadata.get("site_code"), allow_numeric=True)
    target_code = _station_code(path, allow_numeric=True)
    if source_code and source_code != "Z0000" and target_code and target_code != source_code:
        warnings.warn(
            f"SAB filename specifies {target_code}, but the source station is {source_code}. "
            "SAB stores no coordinates. Readers may locate this volume at the wrong site.",
            UserWarning, stacklevel=2,
        )
    records = _records(prd, _LAYOUTS[family], selected, resolution, vcp_number)
    return _write_records(path, records, overwrite, compressed, compresslevel)
