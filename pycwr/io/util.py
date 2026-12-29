import re
import struct
import bz2
import gzip
import zipfile
import datetime
import ntpath
import os
from contextlib import closing, contextmanager
from functools import lru_cache
from io import BufferedReader, BytesIO, FileIO
import numpy as np


def __getattr__(name):
    # Keep the historical util.radar_info attribute without loading pandas
    # for raw arrays or header-only access.
    if name == "radar_info":
        from ..configure.location_config import radar_info
        return radar_info
    raise AttributeError(name)


DEFAULT_MAX_READ_BYTES = int(os.environ.get("PYCWR_MAX_READ_BYTES", str(256 * 1024 * 1024)))
DEFAULT_CHUNK_SIZE = 1024 * 1024


@lru_cache(maxsize=64)
def _byte_moment_table(offset, scale, first_valid):
    """Decode all one-byte codes once per encoding, including missing codes."""
    values = (np.arange(256, dtype=np.float32) - offset) / scale
    values[:first_valid] = np.nan
    values.flags.writeable = False
    return values


def _nearest_rays(raw, source_sweep, target_sweep):
    """Local source indices matched by circular distance, including across north."""
    start, end = raw.sweep_start_ray_index, raw.sweep_end_ray_index
    azimuth = raw.get_azimuth()
    source = azimuth[start[source_sweep]:end[source_sweep] + 1] % 360
    target = azimuth[start[target_sweep]:end[target_sweep] + 1] % 360
    if not np.all(np.isfinite(source)) or not np.all(np.isfinite(target)):
        raise ValueError("Cannot match split sweeps with non-finite azimuths.")
    # Bracket each target on the circle without a source-by-target matrix.
    # Ties, including duplicate azimuths, keep the first ray in file order.
    angles, indices = np.unique(source, return_index=True)
    pos = np.searchsorted(angles, target)
    left, right = indices[pos - 1], indices[pos % len(indices)]

    def distance(index):
        delta = np.abs(source[index] - target)
        return np.minimum(delta, 360 - delta)

    dl, dr = distance(left), distance(right)
    return np.where((dl < dr) | ((dl == dr) & (left < right)), left, right)


def _matched_rays(raw, source_sweep, target_sweep):
    start, end = raw.sweep_start_ray_index, raw.sweep_end_ray_index
    source = start[source_sweep] + _nearest_rays(raw, source_sweep, target_sweep)
    return zip(source, range(start[target_sweep], end[target_sweep] + 1))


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


class _DecodedVolume(BytesIO):
    """Share a completed decode with the format probe and reader, without copying."""

    def remaining(self, limit, context):
        pos = self.tell()
        data = self.getvalue()
        if len(data) - pos > limit:
            raise ValueError(f"{context} exceeds the maximum allowed decoded size of {limit} bytes.")
        self.seek(0, os.SEEK_END)
        return memoryview(data)[pos:] if pos else data


class _ManagedStream:
    """Close a decoder, then release its archive or restore the caller's cursor."""

    def __init__(self, stream, cleanup):
        self._stream = stream
        self._cleanup = cleanup

    def read(self, *args, **kwargs):
        return self._stream.read(*args, **kwargs)

    def seek(self, *args, **kwargs):
        return self._stream.seek(*args, **kwargs)

    def tell(self):
        return self._stream.tell()

    def close(self):
        cleanup, self._cleanup = self._cleanup, None
        if cleanup is not None:
            try:
                self._stream.close()
            finally:
                cleanup()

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
        return _ManagedStream(archive.open(members[0], "r"), archive.close)
    except Exception:
        archive.close()
        raise


_DECODED_STREAMS = (_DecodedVolume, _ManagedStream, gzip.GzipFile, bz2.BZ2File, zipfile.ZipExtFile)


def _open_compressed(source, magic, *, indexed=False):
    if magic.startswith(b'\x1f\x8b'):
        if hasattr(source, "read"):
            return gzip.GzipFile(fileobj=source, mode="rb")
        return gzip.GzipFile(source, "rb")
    if magic.startswith(b'BZh'):
        if indexed:
            from ._bzip2 import open_prefix
            return open_prefix(source)
        return bz2.BZ2File(source, "rb")
    if magic.startswith(b'PK'):
        try:
            return _open_single_member_zip(source)
        except zipfile.BadZipFile as exc:
            if magic in (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08"):
                raise ValueError("Invalid or truncated ZIP radar archive.") from exc
            # A legacy record may also start with the two letters PK.
    return None


def _prepare_for_read(filename, *, indexed=False):
    """Open a binary path or borrowed seekable stream with transparent decompression."""
    if not hasattr(filename, "read"):
        with open(filename, "rb") as fh:
            magic = fh.read(4)
        return _open_compressed(filename, magic, indexed=indexed) or open(filename, "rb")

    if (isinstance(filename, _DECODED_STREAMS) or not hasattr(filename, "seek")
            or not getattr(filename, "seekable", lambda: True)()):
        return filename
    position = filename.tell()
    decoder = managed = None
    try:
        filename.seek(0)
        magic = filename.read(4)
        filename.seek(0)
        # Filename-based indexed readers cannot open arbitrary streams.
        decoder = _open_compressed(filename, magic)
        if decoder is None:
            return filename
        managed = _ManagedStream(decoder, lambda: filename.seek(position))
        return managed
    finally:
        if managed is None:
            try:
                if decoder is not None:
                    decoder.close()
            finally:
                filename.seek(position)


@contextmanager
def _reader_stream(source, stream):
    """Close files opened here and restore a caller's seekable stream."""
    if stream is not source:
        with closing(stream):
            yield
    elif not hasattr(stream, "seek") or not getattr(stream, "seekable", lambda: True)():
        # A forward-only stream can still be read by a sequential decoder.
        yield
    else:
        position = stream.tell()
        try:
            stream.seek(0)
            yield
        finally:
            stream.seek(position)


def _read_exact(file_obj, size, context):
    size = int(size)
    if size < 0:
        raise ValueError("%s requested a negative read size." % context)
    data = file_obj.read(size)
    if len(data) != size:
        _raise_truncated(context, expected=size, actual=len(data))
    return data


def _read_all(file_obj, context, max_bytes=None, *, prefix=b""):
    max_bytes = _validate_max_read_bytes(max_bytes)
    if not prefix and isinstance(file_obj, _DecodedVolume):
        return file_obj.remaining(max_bytes, context)
    chunks = [prefix] if prefix else []
    total = len(prefix)
    if total > max_bytes:
        raise ValueError(f"{context} exceeds the maximum allowed decoded size of {max_bytes} bytes.")
    if not prefix and isinstance(file_obj, BufferedReader) and isinstance(file_obj.raw, FileIO):
        # Regular files have a known size. Avoid materializing a second copy
        # from a list of chunks. Keep handling short reads and growing files.
        remaining = os.fstat(file_obj.fileno()).st_size - file_obj.tell()
        if remaining > max_bytes:
            raise ValueError(f"{context} exceeds the maximum allowed decoded size of {max_bytes} bytes.")
        if remaining > 0:
            first = file_obj.read(remaining)
            chunks.append(first)
            total = len(first)
    while True:
        chunk = file_obj.read(min(DEFAULT_CHUNK_SIZE, max_bytes - total + 1))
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


def _sab_times(days, milliseconds):
    """Batch SAB timestamps, retaining the public array of Python datetime objects."""
    times = (np.datetime64("1969-12-31") + days.astype("timedelta64[D]")
             + milliseconds.astype("timedelta64[ms]"))
    return times.astype(object)


def _wsr_times(seconds, microseconds):
    """Batch WSR-98D timestamps at the on-disk microsecond precision."""
    times = (np.datetime64("1970-01-01") + seconds.astype("timedelta64[s]")
             + microseconds.astype("timedelta64[us]"))
    return times.astype(object)


def _signed_elevation(angles):
    """Interpret wrapped negative elevations without changing raw headers or azimuths."""
    return np.where(angles > 180, angles - 360, angles)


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
    # A stream can carry a Windows path on POSIX. Never use a parent as a site.
    return ntpath.basename(os.fsdecode(source))


def _station_code(filename, *, allow_numeric=False):
    """Return a unique station token from the basename, including its Z prefix."""
    name = _source_basename(filename).upper()
    # Inspect the whole token: an invalid explicit code must not cause a
    # fallback to an unrelated four-digit number elsewhere in the filename.
    codes = set(re.findall(r"(?<![A-Z0-9])Z[A-Z]*[0-9][A-Z0-9]*", name))
    if not codes and allow_numeric:
        codes = {"Z" + n for n in re.findall(r"(?<![A-Z0-9])[0-9]{4}(?![A-Z0-9])", name)}
    if len(codes) != 1:
        return None
    code = codes.pop()
    return code if re.fullmatch(r"Z[A-Z]?[0-9]{3,4}", code) else None


def _station_id(filename):
    """Only four-digit station identifiers can address the numeric site table."""
    code = _station_code(filename, allow_numeric=True)
    return int(code[1:]) if code and len(code) == 5 and code[1:].isdigit() else None


class UnknownStationError(ValueError):
    """The filename cannot be matched to the station table."""


def _require_site_coordinates(prd):
    """Require finite site metadata for geographic products and exports."""
    for name in ("latitude", "longitude", "altitude"):
        if not np.isfinite(float(prd.scan_info[name].values)):
            raise ValueError(f"Missing radar {name}. Read the file with station_lon, "
                             "station_lat and station_alt for georeferenced data.")


def get_radar_info(filename):
    """
    Look up radar site metadata from the station identifier embedded in the filename.
    :param filename:
    :return:(lat(deg), lon(deg), elev(m), frequency(GHZ))
    """
    from ..configure.location_config import radar_info

    station_id = _station_id(filename)
    if station_id not in radar_info.index:
        source = _source_basename(filename) or "<unnamed stream>"
        reason = "no station ID" if station_id is None else f"unknown station Z{station_id:04d}"
        raise UnknownStationError(f"Cannot locate radar for {source!r} ({reason}).")
    return radar_info.loc[station_id, "Latitude"], radar_info.loc[station_id, "Longitude"],\
           radar_info.loc[station_id, "Elevation"], radar_info.loc[station_id, "Frequency"]

def get_radar_sitename(filename):
    from ..configure.location_config import radar_info

    station_id = _station_id(filename)
    if station_id not in radar_info.index:
        return "Unknown"
    name = radar_info.loc[station_id, "Name"]
    return name if isinstance(name, str) and name.strip() else f"Z{station_id:04d}"

def _get_radar_type(filename):
    """
    Infer the radar family from the station identifier embedded in the filename.
    :param filename:
    :return:
    """
    from ..configure.location_config import radar_info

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

def _radar_size(stream):
    """Bound the decompression needed to identify fixed-length radar records."""
    if not isinstance(stream, _DECODED_STREAMS) or isinstance(stream, _DecodedVolume):
        stream.seek(0, os.SEEK_END)
        return stream.tell()
    limit = _validate_max_read_bytes()
    size = stream.tell()
    while size <= limit:
        block = stream.read(min(DEFAULT_CHUNK_SIZE, limit - size + 1))
        if not block:
            return size
        size += len(block)
    raise ValueError(f"Radar file exceeds the maximum allowed decoded size of {limit} bytes.")


def _compact_range(values):
    """Keep a float32 range axis only when every gate centre is represented exactly."""
    compact = values.astype(np.float32, copy=False)
    return compact if np.array_equal(values, compact) else values


def _is_cc_model(field):
    """Recognize the 20-byte CC model field at offset 116."""
    model = field.partition(b"\0")[0].rstrip()
    return model.startswith(b"CINRAD/CC") or model == b"CINRAD-CC-D"


def radar_format(filename):
    borrowed = hasattr(filename, 'read')
    fh = _prepare_for_read(filename)
    with _reader_stream(filename, fh):
        flag = fh.read(28)
        if flag.startswith((b'AR2V', b'ARCHIVE2')):
            return "NEXRAD_LEVEL2"
        # PA files share the RSTM prefix with WSR98D, but carry a distinct
        # generic type marker at bytes 8:12.
        if flag[:4] == b'RSTM' and flag[8:12] == b'\x10\x00\x00\x00':
            return "PA"
        if flag[:4] == b'RSTM':
            return "WSR98D"
        if flag[14:16] == b'\x01\x00':
            size = _radar_size(fh)
            if size >= 2432 and ((size % 2432 == 0) or (size % 4132 == 0) or (size % 3132 == 0)):
                return "SAB"
            fh.seek(28, 0)

        fh.seek(100, 0)
        header = fh.read(36)
        is_sc = header[:9] in (b"CINRAD/SC", b"CINRAD/CD")
        is_cc = _is_cc_model(header[16:])
        if is_cc or is_sc:
            size = _radar_size(fh)
            if is_cc and (size - 1024) % 3000 == 0:
                return "CC"
            if is_sc and (size - 1024) % 4000 == 0:
                return "SC"
        source_name = getattr(filename, 'name', '') if borrowed else filename
        return _get_radar_type(source_name) if isinstance(source_name, (str, bytes, os.PathLike)) else None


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
