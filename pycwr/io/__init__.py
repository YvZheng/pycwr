from importlib import import_module
import math

from .util import radar_format
from .arrays import iter_sweeps, read_array

_READER_MODULES = {"CCFile", "SCFile", "WSR98DFile", "SABFile", "PAFile", "NEXRADLevel2File"}

__all__ = [
    "read_auto",
    "read_array",
    "iter_sweeps",
    "read_CC",
    "read_SC",
    "read_WSR98D",
    "read_SAB",
    "read_PA",
    "write_wsr98d",
    "write_sab",
    "write_nexrad_level2_msg31",
    "write_nexrad_level2_msg1",
    *sorted(_READER_MODULES),
]

def __getattr__(name):
    if name in _READER_MODULES:
        module = import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

def read_auto(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    return _read_volume(filename, (station_lon, station_lat, station_alt), effective_earth_radius)


def _validate_station(lon, lat, alt):
    if lon is not None and not -180 <= lon <= 180:
        raise ValueError("station_lon must be between -180 and 180 degrees.")
    if lat is not None and not -90 <= lat <= 90:
        raise ValueError("station_lat must be between -90 and 90 degrees.")
    if alt is not None and not math.isfinite(alt):
        raise ValueError("station_alt must be finite, in metres.")


def _read_volume(filename, station, radius, family=None):
    from ._bzip2 import load_volume
    from .util import _validate_max_read_bytes

    _validate_station(*station)
    source = load_volume(filename, _validate_max_read_bytes(), autodetect=family is None)
    try:
        path = source if source is not None else filename
        family = family or radar_format(path)
        if family == "SAB":
            module = __getattr__("SABFile")
            bridge = module.SAB2NRadar
        elif family == "WSR98D":
            module = __getattr__("WSR98DFile")
            bridge = module.WSR98D2NRadar
        elif family == "NEXRAD_LEVEL2":
            raise TypeError("unsupported radar type: NEXRAD Level II archive import is not implemented.")
        else:
            reader = {"CC": read_CC, "SC": read_SC, "PA": read_PA}.get(family)
            if reader is None:
                raise TypeError("unsupported radar type!")
            return reader(path, *station, effective_earth_radius=radius)
        inputs = bridge(module._Volume(path, *station))._prd_kwargs(radius)
    finally:
        if source is not None:
            source.close()
    return module.PRD(**inputs)


def read_SAB(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    return _read_volume(filename, (station_lon, station_lat, station_alt), effective_earth_radius, "SAB")


def read_CC(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    _validate_station(station_lon, station_lat, station_alt)
    CCFile = __getattr__("CCFile")
    return CCFile.CC2NRadar(
        CCFile.CCBaseData(filename, station_lon, station_lat, station_alt)
    ).ToPRD(effective_earth_radius=effective_earth_radius)

def read_SC(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    _validate_station(station_lon, station_lat, station_alt)
    SCFile = __getattr__("SCFile")
    return SCFile.SC2NRadar(
        SCFile.SCBaseData(filename, station_lon, station_lat, station_alt)
    ).ToPRD(effective_earth_radius=effective_earth_radius)

def read_WSR98D(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    return _read_volume(filename, (station_lon, station_lat, station_alt), effective_earth_radius, "WSR98D")


def read_PA(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None):
    """
    :param filename:  radar basedata filename
    :param station_lon:  radar station longitude //units: degree east
    :param station_lat:  radar station latitude //units:degree north
    :param station_alt:  radar station altitude //units: meters
    """
    _validate_station(station_lon, station_lat, station_alt)
    PAFile = __getattr__("PAFile")
    return PAFile.PA2NRadar(
        PAFile.PABaseData(filename, station_lon, station_lat, station_alt)
    ).ToPRD(effective_earth_radius=effective_earth_radius)


def write_sab(prd, filename, **kwargs):
    """Write an SA/SB (2432-byte) or CB (4132-byte) base-data volume."""
    from .SABWrite import write_sab as write

    return write(prd, filename, **kwargs)


def write_wsr98d(prd, filename, **kwargs):
    WSR98DFile = __getattr__("WSR98DFile")
    return WSR98DFile.write_wsr98d(prd, filename, **kwargs)


def write_nexrad_level2_msg31(prd, filename, **kwargs):
    NEXRADLevel2File = __getattr__("NEXRADLevel2File")
    return NEXRADLevel2File.write_nexrad_level2_msg31(prd, filename, **kwargs)


def write_nexrad_level2_msg1(prd, filename, **kwargs):
    NEXRADLevel2File = __getattr__("NEXRADLevel2File")
    return NEXRADLevel2File.write_nexrad_level2_msg1(prd, filename, **kwargs)
