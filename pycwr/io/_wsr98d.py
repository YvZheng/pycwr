"""Shared WSR-98D binary layouts and validation, independent of the PRD model."""
import struct

from .BaseDataProtocol.WSR98DProtocol import dtype_98D

MAX_WSR98D_SWEEPS = 512
MAX_WSR98D_MOMENTS_PER_RADIAL = 64
MAX_WSR98D_MOMENT_DATA_BYTES = 32 * 1024 * 1024
WSR98D_MAX_DECODED_PAYLOAD_BYTES = 1024 * 1024 * 1024

_WSR98D_RADIAL_HEADER = dtype_98D.RadialHeader()
_WSR98D_RADIAL_HEADER_KEYS = tuple(field_name for field_name, _ in _WSR98D_RADIAL_HEADER)
_WSR98D_RADIAL_HEADER_STRUCT = struct.Struct("<" + "".join(field_type for _, field_type in _WSR98D_RADIAL_HEADER))
_WSR98D_MOMENT_HEADER = dtype_98D.RadialData()
_WSR98D_MOMENT_HEADER_STRUCT = struct.Struct("<" + "".join(field_type for _, field_type in _WSR98D_MOMENT_HEADER))


def _decode_wsr98d_resolution(raw_value):
    """Decode meter resolution fields, including the vendor 62.5 m fixed-point encoding."""
    raw_value = int(raw_value)
    if raw_value >= 32768:
        return (raw_value - 32768) / 100.0
    return float(raw_value)


DOPPLER_FIELDS = ("V", "Vc", "W", "Wc")
_DOPPLER_MASK = sum(1 << code for code, name in dtype_98D.flag2Product.items() if name in DOPPLER_FIELDS)


def range_geometry(cut, doppler=False):
    """Return the first gate and spacing in metres for a WSR-98D moment."""
    key = "DopplerResolution" if doppler else "LogResolution"
    step = _decode_wsr98d_resolution(cut[key])
    if step <= 0:
        raise ValueError(f"Invalid WSR98D {key} for a recorded field.")
    start = int(cut["StartRange"])
    # A zero start uses the historical one-gate origin. A mixed-resolution
    # volume can also declare the first Doppler gate as the alignment origin
    # while storing native log gates one log spacing apart (SAB conversion).
    if start <= 0 or (not doppler and int(cut["MomentsMask"]) & _DOPPLER_MASK
                      and start == _decode_wsr98d_resolution(cut["DopplerResolution"])):
        start = step
    return float(start), step


def _unpack_moment(buf, pos):
    """Return the field encoding and checked payload bounds without copying."""
    header = _WSR98D_MOMENT_HEADER_STRUCT
    if pos + header.size > len(buf):
        raise ValueError("WSR98D moment header is truncated or malformed.")
    kind, scale, offset, width, _, size, _ = header.unpack_from(buf, pos)
    pos += header.size
    if not 0 <= size <= MAX_WSR98D_MOMENT_DATA_BYTES:
        raise ValueError("WSR98D moment length is outside the supported bounds.")
    if pos + size > len(buf):
        raise ValueError("WSR98D moment payload extends beyond the available buffer.")
    if width not in (1, 2):
        raise ValueError("WSR98D moment bin length must be 1 or 2 bytes.")
    if size % width:
        raise ValueError("WSR98D moment payload length does not match the bin length.")
    if scale == 0:
        raise ValueError("WSR98D moment scale cannot be zero.")
    return dtype_98D.flag2Product.get(kind), scale, offset, width, pos, pos + size
