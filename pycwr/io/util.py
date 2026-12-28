import re
import struct
import bz2
import gzip
import zipfile
import datetime
import os
from functools import lru_cache
import numpy as np
from ..configure.location_config import radar_info


DEFAULT_MAX_READ_BYTES = int(os.environ.get("PYCWR_MAX_READ_BYTES", str(256 * 1024 * 1024)))
DEFAULT_CHUNK_SIZE = 1024 * 1024


@lru_cache(maxsize=64)
def _byte_moment_table(offset, scale, first_valid):
    """Decode all one-byte codes once per encoding, including missing codes."""
    values = (np.arange(256, dtype=np.float32) - offset) / scale
    values[:first_valid] = np.nan
    values.flags.writeable = False
    return values


def _matched_rays(raw, source_sweep, target_sweep):
    """Match split sweeps by circular distance, including rays across north."""
    start, end = raw.sweep_start_ray_index, raw.sweep_end_ray_index
    azimuth = raw.get_azimuth()
    source = azimuth[start[source_sweep]:end[source_sweep] + 1] % 360
    target = azimuth[start[target_sweep]:end[target_sweep] + 1] % 360
    delta = np.abs(source[:, None] - target[None, :])
    np.minimum(delta, 360 - delta, out=delta)
    return zip(start[source_sweep] + delta.argmin(axis=0), range(start[target_sweep], end[target_sweep] + 1))


def _validate_max_read_bytes(max_bytes=None):
    limit = DEFAULT_MAX_READ_BYTES if max_bytes is None else int(max_bytes)
    if limit <= 0:
        raise ValueError("Maximum read size must be positive.")
    return limit


def _raise_truncated(context, expected=None, actual=None):
    if expected is None or actual is None:
        raise ValueError("%s is truncated or malformed." % context)
    raise ValueError("%s is truncated or malformed: expected %s bytes, got %s." % (context, expected, actual))


@lru_cache(maxsize=64)
def _binary_layout(structure):
    """Compile fixed headers once instead of rebuilding them for each ray."""
    names, formats = zip(*structure)
    return names, struct.Struct("<" + "".join(formats))


def _structure_size(structure):
    return _binary_layout(tuple(structure))[1].size


def _unpack_from_buf(buf, pos, structure):
    """Unpack a header at the given byte offset without copying the buffer."""
    names, layout = _binary_layout(tuple(structure))
    if pos < 0:
        raise ValueError("Buffer offset must be non-negative.")
    if len(buf) < pos + layout.size:
        _raise_truncated("Binary structure", expected=layout.size, actual=max(len(buf) - pos, 0))
    return dict(zip(names, layout.unpack_from(buf, pos))), layout.size


def _unpack_structure(string, structure):
    expected = _structure_size(structure)
    if len(string) != expected:
        _raise_truncated("Binary structure", expected=expected, actual=len(string))
    return _unpack_from_buf(string, 0, structure)[0]


class _ArchiveMemberFile:
    """Wrap an archive member stream and keep the parent archive open."""

    def __init__(self, archive, stream):
        self._archive = archive
        self._stream = stream

    def read(self, *args, **kwargs):
        return self._stream.read(*args, **kwargs)

    def seek(self, *args, **kwargs):
        return self._stream.seek(*args, **kwargs)

    def tell(self):
        return self._stream.tell()

    def close(self):
        try:
            self._stream.close()
        finally:
            self._archive.close()

    @property
    def closed(self):
        return self._stream.closed

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def __iter__(self):
        return iter(self._stream)

    def __getattr__(self, item):
        return getattr(self._stream, item)


def _open_single_member_zip(filename):
    """Open a single-file zip archive as a readable binary stream."""
    archive = zipfile.ZipFile(filename, "r")
    try:
        members = [member for member in archive.infolist() if not member.is_dir()]
        if len(members) != 1:
            raise ValueError("Zip radar archive must contain exactly one file member.")
        return _ArchiveMemberFile(archive, archive.open(members[0], "r"))
    except Exception:
        archive.close()
        raise

def _prepare_for_read(filename):
    """
    Return a file like object read for reading.
    Open a file for reading in binary mode with transparent decompression of
    Gzip, BZip2, and single-file Zip archives.  The resulting file-like
    object should be closed.
    Parameters
    ----------
    filename : str or file-like object
        Filename or file-like object which will be opened.  File-like objects
        will not be examined for compressed data.
    Returns
    -------
    file_like : file-like object
        File like object from which data can be read.
    """
    # if a file-like object was provided, return
    if hasattr(filename, 'read'):  # file-like object
        return filename
    # look for compressed data by examining the first few bytes
    fh = open(filename, 'rb')
    magic = fh.read(4)
    fh.close()
    if magic.startswith(b'\x1f\x8b'):
        f = gzip.GzipFile(filename, 'rb')
    elif magic.startswith(b'BZh'):
        f = bz2.BZ2File(filename, 'rb')
    elif magic.startswith(b'PK'):
        try:
            f = _open_single_member_zip(filename)
        except zipfile.BadZipFile:
            f = open(filename, 'rb')
    else:
        f = open(filename, 'rb')
    return f


def _read_exact(file_obj, size, context):
    size = int(size)
    if size < 0:
        raise ValueError("%s requested a negative read size." % context)
    data = file_obj.read(size)
    if len(data) != size:
        _raise_truncated(context, expected=size, actual=len(data))
    return data


def _read_all(file_obj, context, max_bytes=None):
    max_bytes = _validate_max_read_bytes(max_bytes)
    chunks = []
    total = 0
    while True:
        chunk = file_obj.read(DEFAULT_CHUNK_SIZE)
        if not chunk:
            break
        total += len(chunk)
        if total > max_bytes:
            raise ValueError(
                "%s exceeds the maximum allowed decoded size of %s bytes." % (context, max_bytes)
            )
        chunks.append(chunk)
    return b"".join(chunks)


def _validate_count(name, value, minimum=0, maximum=None):
    value = int(value)
    if value < minimum:
        raise ValueError("%s must be >= %s." % (name, minimum))
    if maximum is not None and value > maximum:
        raise ValueError("%s exceeds the maximum allowed value of %s." % (name, maximum))
    return value


def _validate_offset_length(buffer_size, offset, length, context):
    offset = int(offset)
    length = int(length)
    if offset < 0 or length < 0:
        raise ValueError("%s uses a negative offset or length." % context)
    if offset > buffer_size or length > (buffer_size - offset):
        raise ValueError("%s points outside the available buffer." % context)
    return offset, length

def julian2date(JulianDate, Msec):
    """
    faster than num2date in netcdf4
    :param JulianDate: Julian Date
    :param Msec: msec from 00:00
    :return:
    """
    deltday = datetime.timedelta(days=int(JulianDate))
    deltsec = datetime.timedelta(milliseconds=int(Msec))
    scantime = datetime.datetime(1969, 12, 31) + deltday + deltsec
    return scantime

def julian2date_SEC(Sec, Msec):
    """
    faster than num2date in netcdf4
    :param Sec: seconds
    :param Msec: microseconds
    :return:
    """
    deltSec = datetime.timedelta(seconds=int(Sec))
    deltMSec = datetime.timedelta(microseconds=int(Msec))
    scantime = datetime.datetime(1970, 1, 1) + deltSec + deltMSec
    return scantime

def _source_basename(filename):
    """Return a filename for paths or named streams, without requiring either."""
    source = getattr(filename, "name", "") if hasattr(filename, "read") else filename
    if not isinstance(source, (str, bytes, os.PathLike)):
        return ""
    return os.path.basename(os.fsdecode(source))


def _station_id(filename):
    """Prefer an explicit site code to date prefixes in archive filenames."""
    name = _source_basename(filename)
    match = re.search(r"Z([0-9]{4})(?![0-9])", name, re.IGNORECASE)
    if match is None:
        match = re.search(r"(?<![0-9])([0-9]{4})(?![0-9])", name)
    return int(match[1]) if match else None


class UnknownStationError(ValueError):
    """The filename cannot be matched to the station table."""


def _require_site_coordinates(prd):
    """Reject incomplete site metadata before opening a geolocated output file."""
    for name in ("latitude", "longitude", "altitude"):
        if not np.isfinite(float(prd.scan_info[name].values)):
            raise ValueError(f"Missing radar {name}. Read the file with station_lon, "
                             "station_lat and station_alt before exporting.")


def get_radar_info(filename):
    """
    Look up radar site metadata from the station identifier embedded in the filename.
    :param filename:
    :return:(lat(deg), lon(deg), elev(m), frequency(GHZ))
    """
    station_id = _station_id(filename)
    if station_id not in radar_info.index:
        source = _source_basename(filename) or "<unnamed stream>"
        reason = "no station ID" if station_id is None else f"unknown station Z{station_id:04d}"
        raise UnknownStationError(f"Cannot locate radar for {source!r} ({reason}).")
    return radar_info.loc[station_id, "Latitude"], radar_info.loc[station_id, "Longitude"],\
           radar_info.loc[station_id, "Elevation"], radar_info.loc[station_id, "Frequency"]

def get_radar_sitename(filename):
    station_id = _station_id(filename)
    if station_id not in radar_info.index:
        return "Unknown"
    return radar_info.loc[station_id, "Name"]

def _get_radar_type(filename):
    """
    Infer the radar family from the station identifier embedded in the filename.
    :param filename:
    :return:
    """
    station_id = _station_id(filename)
    if station_id is None:
        return None
    if station_id not in radar_info.index:
        return None
    Datatype = radar_info.loc[station_id, "Datatype"]
    if Datatype in ["SA", "SB", "CB", "SC", "CD"]:
        return "SAB"
    elif Datatype in ["CC", "CCJ"]:
        return "CC"
    else:
        return None

def radar_format(filename):
    borrowed = hasattr(filename, 'read')
    fh = _prepare_for_read(filename)
    position = fh.tell() if borrowed else None
    try:
        fh.seek(0)
        flag = fh.read(28)
        if flag[:4] == b'AR2V':
            return "NEXRAD_LEVEL2"
        # PA files share the RSTM prefix with WSR98D, but carry a distinct
        # generic type marker at bytes 8:12.
        if flag[:4] == b'RSTM' and flag[8:12] == b'\x10\x00\x00\x00':
            return "PA"
        if flag[:4] == b'RSTM':
            return "WSR98D"
        if flag[14:16] == b'\x01\x00':
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            if size >= 2432 and ((size % 2432 == 0) or (size % 4132 == 0) or (size % 3132 == 0)):
                return "SAB"
            fh.seek(28, 0)

        fh.seek(100, 0)
        sc_flag = fh.read(9)
        fh.seek(116, 0)
        cc_flag = fh.read(9)

        if cc_flag == b"CINRAD/CC" or sc_flag in (b"CINRAD/SC", b"CINRAD/CD"):
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            if (size - 1024) % 3000 == 0 and cc_flag == b"CINRAD/CC":
                return "CC"
            if (size - 1024) % 4000 == 0 and sc_flag in (b"CINRAD/SC", b"CINRAD/CD"):
                return "SC"
        source_name = getattr(filename, 'name', '') if borrowed else filename
        return _get_radar_type(source_name) if isinstance(source_name, (str, bytes, os.PathLike)) else None
    finally:
        if borrowed:
            fh.seek(position)
        else:
            fh.close()

def make_time_unit_str(dtobj):
    """ Return a time unit string from a datetime object. """
    return "seconds since " + dtobj.strftime("%Y-%m-%dT%H:%M:%SZ")

def date2num(dates, units):
    """Convert datetime scalars or arrays to numeric seconds, preserving shape."""
    prefix = "seconds since "
    if not isinstance(units, str) or not units.startswith(prefix):
        raise ValueError("only second-based time units are supported")
    base_time = datetime.datetime.strptime(units[len(prefix):], "%Y-%m-%dT%H:%M:%SZ")
    values = np.asarray(dates)
    if np.issubdtype(values.dtype, np.datetime64):
        seconds = (values - np.datetime64(base_time)) / np.timedelta64(1, "s")
    else:
        seconds = np.array(
            [(date - base_time).total_seconds() for date in values.reshape(-1)],
            dtype=np.float64,
        ).reshape(values.shape)
    return float(seconds) if values.ndim == 0 else np.asarray(seconds, dtype=np.float64)
