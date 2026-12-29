# -*- coding: utf-8 -*-
"""
The PRD object adapts to Chinese radar volumes where sweep ranges differ
between elevation angles and low-elevation Doppler and reflectivity scans
may be collected separately.
"""
import json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import xarray as xr
import pyproj
from .._parallel import worker_count
from ..configure.default_config import DEFAULT_METADATA, CINRAD_field_mapping, _moment_metadata
from ..core.RadarProduct import PRODUCT_REFERENCE_NOTES, derive_et, derive_vil
from ..core.transforms import  antenna_to_cartesian_cwr, cartesian_to_geographic_aeqd,\
    antenna_vectors_to_cartesian_cwr, antenna_vectors_to_cartesian_rhi, cartesian_to_antenna_cwr,\
    antenna_vectors_to_cartesian_vcs, geographic_to_cartesian_aeqd, resolve_effective_earth_radius
from .interop import _encode_datetime, _field_selection, build_xradar_sweep_datasets, export_pyart_radar, export_xradar_tree
from .RadarGridC import get_CR_xy, get_CAPPI_xy, get_CAPPI_3d, get_mosaic_CAPPI_3d


def _sweep_coordinates(args):
    ranges, azimuth, elevation, height, longitude, latitude, radius = args
    x, y, z = antenna_vectors_to_cartesian_cwr(
        ranges, azimuth, elevation, height, effective_earth_radius=radius
    )
    lon, lat = cartesian_to_geographic_aeqd(x, y, longitude, latitude)
    return x, y, z, lon, lat


def _volume_coordinates(sweeps):
    """Build independent gate arrays in acquisition order before returning PRD."""
    cells = sum(len(ranges) * len(azimuth) for ranges, azimuth, *_ in sweeps)
    workers = min(len(sweeps), worker_count()) if cells >= 250_000 else 1
    if workers <= 1:
        return map(_sweep_coordinates, sweeps)
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(_sweep_coordinates, sweeps))


def _legacy_section_values(section, requested):
    # An unlabelled tuple cannot communicate a fallback from corrected to raw.
    actual = section.attrs["field_name"]
    if requested != actual and CINRAD_field_mapping.get(actual) != requested:
        raise KeyError("field %s not found in section" % requested)
    return np.asarray(section[actual].values, dtype=np.float64)


class PRD(object):
    """
    Polarimetry Radar Data (PRD)
    A class for storing antenna coordinate radar data.
    Attributes
    ----------
    fields : dict
        Moment fields. with different variables
    scan_type : str
        Type of scan, one of 'ppi', 'rhi', 'sector' or 'other'. If the scan
        volume contains multiple sweep modes this should be 'other'.
    time : datetime object
        Time at the center of each ray.
    range : numpy array //m
        Range to the center of each gate (bin).
    latitude : scalar//units:degree
        Latitude of the instrument.
    longitude: scalar//units:degree
        Longitude of the instrument.
    altitude : scalar//units:m
        Altitude of the instrument, above sea level.
    fixed_angle : (nsweeps) units:degree
        Target angle for thr sweep. Azimuth angle in RHI modes, elevation
        angle in all other modes.
    azimuth : (nrays) units :degree
        Azimuth of antenna, relative to true North. Azimuth angles are
        recommended to be expressed in the range of [0, 360], but other
        representations are not forbidden.
    elevation : (nrays) units :degree
        Elevation of antenna, relative to the horizontal plane. Elevation
        angles are recommended to be expressed in the range of [-180, 180],
        but other representations are not forbidden.
    sweep_start_ray_index : numpy array(nsweeps)
        Index of the first ray in each sweep relative to the start of the
        volume, 0-based.
    sweep_end_ray_index : numpy array(nsweeps)
        Index of the last ray in each sweep relative to the start of the
        volume, 0-based.
    rays_per_sweep : numpy array (nsweeps)
        Number of rays in each sweep. The data key of this attribute is
        create upon first access from the data in the sweep_start_ray_index and
        sweep_end_ray_index attributes. If the sweep locations needs to be
        modified, do this prior to accessing this attribute or use
        :py:func:`init_rays_per_sweep` to reset the attribute.
    bins_per_sweep : numpy array (nsweeps)    !!!##added
        Number of bins in each sweep. The data key of this attribute is
        create upon first access from the data in the sweep_start_ray_index and
        sweep_end_ray_index attributes. If the sweep locations needs to be
        modified, do this prior to accessing this attribute or use
        :py:func:`init_rays_per_sweep` to reset the attribute.
    nyquist_velocity: numpy array (nsweeps) (m/s)
    unambiguous_range:numpy array (nsweeps) (m)
    frequency: constant (GHZ)
    extended_fields : dict
        Optional sidecar storage for native-range fields that are longer than
        the aligned sweep range kept in ``fields``.
    gate_flags : dict, optional
        Sparse packed masks for special CINRAD gate codes. Use get_gate_mask
        to access them on the requested grid.
    spot_blank : array, optional
        WSR-98D radial blanking indicators aligned with time. Observations
        within these rays retain their original values and gate codes.
    nrays : int
        Number of rays in the volume.
    nsweeps : int
        Number of sweep in the volume.

    """

    FIELD_ALIASES = {
        "dBZ": ("dBZ", "Zc"),
        "Zc": ("Zc", "dBZ"),
        "V": ("V", "Vc"),
        "Vc": ("Vc", "V"),
        "W": ("W", "Wc"),
        "Wc": ("Wc", "W"),
        "ZDR": ("ZDR", "ZDRc"),
        "ZDRc": ("ZDRc", "ZDR"),
        "KDP": ("KDP", "KDPc"),
        "KDPc": ("KDPc", "KDP"),
    }

    def __init__(self, fields,  scan_type, time, range, azimuth, elevation,latitude,
                 longitude, altitude, sweep_start_ray_index, sweep_end_ray_index,
                 fixed_angle, bins_per_sweep, nyquist_velocity, frequency, unambiguous_range,
                 nrays, nsweeps, sitename, pyart_radar=None, effective_earth_radius=None,
                 extended_fields=None, metadata=None, gate_flags=None, spot_blank=None):
        super(PRD, self).__init__()
        self.effective_earth_radius = resolve_effective_earth_radius(effective_earth_radius)
        # The raw bridge may build multiple volumes. Own the mutable
        # indexes so sorting or QC in one PRD cannot corrupt another.
        self.extended_fields = {key: dict(sweeps) for key, sweeps in (extended_fields or {}).items()}
        self.gate_flags = {
            code: {key: {i: dict(modes) for i, modes in sweeps.items()} for key, sweeps in fields_by_name.items()}
            for code, fields_by_name in (gate_flags or {}).items()
        }
        scan_type_value = str(np.asarray(scan_type).item()) if np.asarray(scan_type).shape == () else str(scan_type)
        if scan_type_value == "ppi":
            sweep_mode = np.full(nsweeps, "azimuth_surveillance", dtype=object)
        elif scan_type_value == "rhi":
            sweep_mode = np.full(nsweeps, "rhi", dtype=object)
        else:
            sweep_mode = np.full(nsweeps, "sector", dtype=object)
        follow_mode = np.full(nsweeps, "none", dtype=object)
        prt_mode = np.full(nsweeps, "fixed", dtype=object)
        sweep_group_name = np.array(["sweep_%d" % i for i in np.arange(nsweeps, dtype=int)], dtype=object)
        time_values = np.asarray(time)
        if np.issubdtype(time_values.dtype, np.datetime64):
            time_ns = time_values.astype("datetime64[ns]", copy=False)
            ray_times_increase = "true" if np.all(np.diff(time_ns.astype(np.int64)) >= 0) else "false"
            if np.array_equal(time_ns.astype(time_values.dtype, copy=False), time_values):
                time = time_ns
        else:
            ray_times_increase = "true"
        metadata_defaults = {
            "Conventions": "Cf/Radial",
            "version": "Cf/Radial2.1",
            "title": "%s radar volume" % sitename,
            "instrument_name": sitename,
            "institution": "unknown",
            "references": "xradar Cf/Radial2.1 compatible export from pycwr",
            "source": "pycwr.PRD",
            "history": "created by pycwr",
            "comment": "",
            "platform_is_mobile": "false",
            "site_name": sitename,
            "scan_name": scan_type_value,
            "scan_id": 0,
            "ray_times_increase": ray_times_increase,
            "simulated": "false",
            "platform_type": "fixed",
            "instrument_type": "radar",
            "primary_axis": "axis_z",
            "volume_number": 0,
        }
        if metadata is not None:
            metadata_defaults.update(metadata)
        for key in ("sab_cuts", "wsr98d_cuts"):
            if key in metadata_defaults:
                metadata_defaults[key] = tuple(dict(cut) for cut in metadata_defaults[key])
        self.metadata = metadata_defaults
        # Bulk readers supply already aligned 2-D arrays per sweep. The
        # public constructor still accepts the historical padded matrices.
        per_sweep = isinstance(fields, list)
        field_attrs = {}
        for name in (fields[0] if per_sweep else fields):
            mapped = CINRAD_field_mapping.get(name, name)
            field_attrs[name] = _moment_metadata(name) or {
                "units": "unknown", "standard_name": mapped, "long_name": mapped,
                "coordinates": "elevation azimuth range",
            }
        self.fields = []
        sections = [(slice(start, stop + 1), bins_per_sweep[idx])
                    for idx, (start, stop) in enumerate(zip(sweep_start_ray_index, sweep_end_ray_index))]
        # Readers may supply one distance vector per sweep. Other PRD callers
        # continue to pass a single vector shared across the volume.
        by_sweep = isinstance(range, tuple) and len(range) and np.ndim(range[0]) == 1
        vectors = [((range[idx] if by_sweep else range)[:bins], azimuth[section], elevation[section],
                    altitude, longitude, latitude, self.effective_earth_radius)
                   for idx, (section, bins) in enumerate(sections)]
        dims = ("time", "range")
        for idx, ((section, bins), coords) in enumerate(zip(sections, _volume_coordinates(vectors))):
            x, y, z, lon, lat = coords
            if per_sweep:
                values = fields[idx]
            else:
                values = {name: field[section, :bins] for name, field in fields.items()}
            moments = {name: (dims, field, field_attrs[name]) for name, field in values.items()}
            self.fields.append(xr.Dataset(data_vars=moments, coords={
                **({"spot_blank": ("time", spot_blank[section])} if spot_blank is not None else {}),
                "azimuth": ("time", azimuth[section], DEFAULT_METADATA["azimuth"]),
                "elevation": ("time", elevation[section], DEFAULT_METADATA["elevation"]),
                "x": (dims, x, DEFAULT_METADATA["x"]),
                "y": (dims, y, DEFAULT_METADATA["y"]),
                "z": (dims, z, DEFAULT_METADATA["z"]),
                "lat": (dims, lat, DEFAULT_METADATA["lat"]),
                "lon": (dims, lon, DEFAULT_METADATA["lon"]),
                "range": ("range", vectors[idx][0], DEFAULT_METADATA["range"]),
                "time": ("time", time[section], DEFAULT_METADATA["time"]),
            }))
            _encode_datetime(self.fields[-1].variables["time"])
        self.scan_info = xr.Dataset(data_vars={"latitude":latitude,"longitude":longitude,
                        "altitude":altitude,"scan_type":scan_type,  "frequency":frequency,
                        "start_time":time[0], "end_time":time[-1],
                        "volume_number": np.int32(self.metadata["volume_number"]),
                        "effective_earth_radius": self.effective_earth_radius,
                         "nyquist_velocity":(['sweep',], nyquist_velocity[:nsweeps]),
                        "unambiguous_range":(['sweep',], unambiguous_range[:nsweeps]),
                        "rays_per_sweep": (['sweep',], (sweep_end_ray_index-sweep_start_ray_index+1)[:nsweeps]),
                        "fixed_angle": (["sweep",], fixed_angle[:nsweeps]),
                        "beam_width":(["sweep",], 360./(sweep_end_ray_index-sweep_start_ray_index+1)[:nsweeps]),
                        "sweep_mode": (["sweep"], sweep_mode),
                        "follow_mode": (["sweep"], follow_mode),
                        "prt_mode": (["sweep"], prt_mode),
                        "sweep_group_name": (["sweep"], sweep_group_name)},
                        coords={"sweep": np.arange(nsweeps, dtype=int)})
        self.scan_info['latitude'].attrs = DEFAULT_METADATA['latitude']
        self.scan_info['longitude'].attrs = DEFAULT_METADATA['longitude']
        self.scan_info['altitude'].attrs = DEFAULT_METADATA['altitude']
        self.scan_info['scan_type'].attrs = DEFAULT_METADATA['scan_type']
        self.scan_info['frequency'].attrs = DEFAULT_METADATA['frequency']
        self.scan_info['effective_earth_radius'].attrs = {
            'units': 'meters',
            'standard_name': 'effective_earth_radius',
            'long_name': 'effective earth radius used by beam geometry',
        }
        self.scan_info['volume_number'].attrs = {'long_name': 'volume number'}
        self.scan_info['nyquist_velocity'].attrs = DEFAULT_METADATA['nyquist_velocity']
        self.scan_info['unambiguous_range'].attrs = DEFAULT_METADATA['unambiguous_range']
        self.scan_info['rays_per_sweep'].attrs = DEFAULT_METADATA['rays_per_sweep']
        self.scan_info['fixed_angle'].attrs = DEFAULT_METADATA['fixed_angle']
        for name in ("start_time", "end_time"):
            variable = self.scan_info.variables[name]
            variable.attrs = DEFAULT_METADATA[name].copy()
            _encode_datetime(variable)
        self.scan_info['beam_width'].attrs = DEFAULT_METADATA['beam_width']
        self.scan_info['sweep_mode'].attrs = {'long_name': 'sweep mode'}
        self.scan_info['follow_mode'].attrs = {'long_name': 'follow mode'}
        self.scan_info['prt_mode'].attrs = {'long_name': 'PRT mode'}
        self.scan_info['sweep_group_name'].attrs = {'long_name': 'sweep group name'}
        self.nsweeps = nsweeps
        self.nrays = nrays
        self.sitename = sitename
        self._fixed_angle_sort_index = self.scan_info["fixed_angle"].argsort().values
        self._ordered_az_cache = None
        self._vol_cache = {}
        self._pyart_cache = {}
        self._xradar_cache = {}
        self._native_field_cache = {}
        self._sweep_field_cache = {}
        self._sorted_sweep_cache = {}
        self._summary_cache = None
        self._site_projection = None
        self.vol = None
        if self.fields and "dBZ" in self.fields[0]:
            self.get_vol_data()
        self.product = xr.Dataset()
        self.PyartRadar = pyart_radar

    @staticmethod
    def _field_prefers_native_range(field_name):
        """Return whether a field should default to the native reflectivity range."""
        return str(field_name) in {"dBZ", "Zc"}

    @classmethod
    def field_alias_candidates(cls, field_name):
        """Return the preferred aliases for one logical radar field name."""
        name = str(field_name)
        candidates = list(cls.FIELD_ALIASES.get(name, (name,)))
        for field_key, metadata_name in CINRAD_field_mapping.items():
            if metadata_name == name:
                candidates.extend(cls.FIELD_ALIASES.get(field_key, (field_key,)))
        return tuple(dict.fromkeys(candidates))

    def resolve_field_name(self, field_name, sweep=None, range_mode=None, required=True):
        """Resolve a logical field name to an available field on one sweep or volume."""
        if sweep is None:
            available = set(self.available_fields(range_mode=range_mode))
        else:
            available = set(self.available_fields(sweep=int(sweep), range_mode=range_mode))
        for candidate in self.field_alias_candidates(field_name):
            if candidate in available:
                return candidate
        if required:
            raise KeyError(field_name)
        return None

    def _resolve_field_range_mode(self, field_name, range_mode=None):
        """Resolve the effective range mode for a single field request."""
        if range_mode is None:
            return "native" if self._field_prefers_native_range(field_name) else "aligned"
        self._validate_range_mode(range_mode)
        return range_mode

    def _resolve_export_range_mode(self, field_names=None, range_mode=None):
        """Resolve the effective range mode for mixed-field export requests."""
        if range_mode is not None:
            self._validate_range_mode(range_mode)
            return range_mode
        if field_names:
            normalized = [str(name) for name in field_names]
            if normalized and all(self._field_prefers_native_range(name) for name in normalized):
                return "native"
        return "aligned"

    def _prepare_export(self, field_names, range_mode, force_rebuild):
        if force_rebuild:
            self._invalidate_cached_views()
        field_names = _field_selection(self, field_names)
        return field_names, self._resolve_export_range_mode(field_names, range_mode)

    def to_pyart_radar(
        self,
        range_mode=None,
        field_names=None,
        use_external=None,
        strict=False,
        force_rebuild=False,
    ):
        """Export the PRD volume as a Py-ART Radar object."""
        field_names, range_mode = self._prepare_export(field_names, range_mode, force_rebuild)
        cache_key = (
            range_mode,
            field_names,
            use_external,
            bool(strict),
        )
        if cache_key in self._pyart_cache:
            return self._pyart_cache[cache_key]
        radar = export_pyart_radar(
            self,
            existing_radar=self.PyartRadar,
            range_mode=range_mode,
            field_names=field_names,
            use_external=use_external,
            strict=strict,
        )
        self._pyart_cache[cache_key] = radar
        if range_mode == "aligned" and field_names is None and use_external in (None, False):
            self.PyartRadar = radar
        return radar

    def ToPyartRadar(self, **kwargs):
        """Backward-compatible alias for ``to_pyart_radar``."""
        return self.to_pyart_radar(**kwargs)

    def to_sab(self, filename, **kwargs):
        """Write an SA/SB or CB base-data volume, optionally compressed."""
        from ..io import write_sab

        return write_sab(self, filename, **kwargs)

    def to_wsr98d(self, filename, **kwargs):
        """Write the current PRD volume to WSR-98D base-data format."""
        from ..io import write_wsr98d

        return write_wsr98d(self, filename, **kwargs)

    def to_nexrad_level2_msg31(self, filename, **kwargs):
        """Write the current PRD volume to NEXRAD Level II MSG31 format."""
        from ..io import write_nexrad_level2_msg31

        return write_nexrad_level2_msg31(self, filename, **kwargs)

    def to_nexrad_level2_msg1(self, filename, **kwargs):
        """Write the current PRD volume to NEXRAD Level II MSG1 format."""
        from ..io import write_nexrad_level2_msg1

        return write_nexrad_level2_msg1(self, filename, **kwargs)

    def apply_dualpol_qc(
        self,
        sweeps=None,
        inplace=False,
        band="C",
        use_existing_kdp=True,
        clear_air_mode="label",
        clear_air_max_ref=15.0,
        clear_air_max_rhohv=0.97,
        clear_air_max_phidp_texture=10.0,
        clear_air_max_snr=20.0,
    ):
        """
        Apply dual-polarization quality control to this PRD volume.
        """
        from ..qc.pipeline import apply_dualpol_qc

        return apply_dualpol_qc(
            self,
            sweeps=sweeps,
            inplace=inplace,
            band=band,
            use_existing_kdp=use_existing_kdp,
            clear_air_mode=clear_air_mode,
            clear_air_max_ref=clear_air_max_ref,
            clear_air_max_rhohv=clear_air_max_rhohv,
            clear_air_max_phidp_texture=clear_air_max_phidp_texture,
            clear_air_max_snr=clear_air_max_snr,
        )

    def retrieve_vad(self, sweeps=None, field_name=None, range_mode="aligned", **kwargs):
        """
        Retrieve horizontal wind ring-by-ring from one or more PPI sweeps.
        """
        from ..retrieve.WindField import retrieve_vad

        return retrieve_vad(
            self,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )

    def retrieve_vvp(self, sweep, field_name=None, range_mode="aligned", **kwargs):
        """
        Retrieve a local horizontal wind field from one PPI sweep.
        """
        from ..retrieve.WindField import retrieve_vvp

        return retrieve_vvp(
            self,
            sweep=sweep,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )

    def retrieve_vwp(self, sweeps=None, field_name=None, range_mode="aligned", **kwargs):
        """
        Retrieve a robust vertical wind profile aggregated from VAD retrievals.
        """
        from ..retrieve.WindField import retrieve_vwp

        return retrieve_vwp(
            self,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )

    def retrieve_wind_volume_xy(self, XRange, YRange, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs):
        """
        Retrieve a gridded 3-D horizontal wind volume on a Cartesian grid.
        """
        from ..retrieve.WindField import retrieve_wind_volume_xy

        return retrieve_wind_volume_xy(
            self,
            XRange=XRange,
            YRange=YRange,
            level_heights=level_heights,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )

    def retrieve_wind_volume_lonlat(self, XLon, YLat, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs):
        """
        Retrieve a gridded 3-D horizontal wind volume on a lon/lat grid.
        """
        from ..retrieve.WindField import retrieve_wind_volume_lonlat

        return retrieve_wind_volume_lonlat(
            self,
            XLon=XLon,
            YLat=YLat,
            level_heights=level_heights,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )

    def classify_hydrometeors(self, sweeps=None, inplace=False, **kwargs):
        """
        Add hydrometeor classification fields to selected sweeps.
        """
        from ..retrieve import apply_hydrometeor_classification

        return apply_hydrometeor_classification(
            self,
            sweeps=sweeps,
            inplace=inplace,
            **kwargs
        )

    def add_hydrometeor_classification(self, sweeps=None, **kwargs):
        """
        In-place convenience wrapper for ``classify_hydrometeors``.
        """
        return self.classify_hydrometeors(sweeps=sweeps, inplace=True, **kwargs)

    def to_xradar_sweeps(self, range_mode=None, field_names=None, force_rebuild=False):
        """Export the PRD volume as sweep-level xarray datasets."""
        field_names, range_mode = self._prepare_export(field_names, range_mode, force_rebuild)
        cache_key = ("datasets", range_mode, field_names)
        if cache_key in self._xradar_cache:
            return self._xradar_cache[cache_key]
        datasets = build_xradar_sweep_datasets(self, range_mode=range_mode, field_names=field_names)
        self._xradar_cache[cache_key] = datasets
        return datasets

    def to_xradar(self, range_mode=None, field_names=None, strict=True, force_rebuild=False):
        """Export the PRD volume as a DataTree for xradar-style workflows."""
        field_names, range_mode = self._prepare_export(field_names, range_mode, force_rebuild)
        cache_key = ("tree", range_mode, field_names, bool(strict))
        if cache_key in self._xradar_cache:
            return self._xradar_cache[cache_key]
        tree = export_xradar_tree(self, range_mode=range_mode, field_names=field_names, strict=strict)
        self._xradar_cache[cache_key] = tree
        return tree

    def _sweep_index(self, sweep):
        """Match list indexing when accessing sweep-indexed caches and sidecars."""
        sweep = int(sweep)
        if sweep < 0:
            sweep += len(self.fields)
            if sweep < 0:
                raise IndexError("sweep index out of range")
        return sweep

    def has_extended_field(self, sweep, field_name):
        """Return whether a sweep exposes native-range sidecar data for a field."""
        return self._sweep_index(sweep) in self.extended_fields.get(field_name, {})

    def available_fields(self, sweep=None, range_mode=None):
        """Return the available field names for one sweep or the full volume."""
        range_mode = self._resolve_export_range_mode(range_mode=range_mode)
        if sweep is None:
            names = []
            seen = set()
            for sweep_index in range(int(self.nsweeps)):
                for name in self.available_fields(sweep=sweep_index, range_mode=range_mode):
                    if name not in seen:
                        seen.add(name)
                        names.append(name)
            return names
        sweep = self._sweep_index(sweep)
        names = list(self.fields[sweep].data_vars)
        if range_mode == "native":
            for field_name, sweep_map in self.extended_fields.items():
                if sweep in sweep_map and field_name not in names:
                    names.append(field_name)
        return names

    def sweep_summary(self):
        """Return per-sweep summary records for quick inspection and docs."""
        rows = []
        fixed_angles = np.asarray(self.scan_info["fixed_angle"].values, dtype=np.float64)
        rays_per_sweep = np.asarray(self.scan_info["rays_per_sweep"].values, dtype=np.int32)
        for sweep in range(int(self.nsweeps)):
            aligned_fields = list(self.fields[sweep].data_vars)
            native_fields = [
                field_name
                for field_name, sweep_map in self.extended_fields.items()
                if sweep in sweep_map
            ]
            range_values = np.asarray(self.fields[sweep]["range"].values, dtype=np.float64)
            rows.append(
                {
                    "sweep": sweep,
                    "fixed_angle": float(fixed_angles[sweep]),
                    "rays": int(rays_per_sweep[sweep]),
                    "aligned_fields": aligned_fields,
                    "native_fields": native_fields,
                    "aligned_max_range_m": float(range_values[-1]) if range_values.size else 0.0,
                    "native_max_range_m_by_field": {
                        field_name: float(np.asarray(sweep_map[sweep]["range"], dtype=np.float64)[-1])
                        for field_name, sweep_map in self.extended_fields.items()
                        if sweep in sweep_map and np.asarray(sweep_map[sweep]["range"]).size
                    },
                }
            )
        return rows

    def summary(self):
        """Return a lightweight volume summary for users and tests."""
        if self._summary_cache is None:
            self._summary_cache = {
                "sitename": self.sitename,
                "scan_type": str(np.asarray(self.scan_info["scan_type"].values).item()),
                "nsweeps": int(self.nsweeps),
                "nrays": int(self.nrays),
                "fields": self.available_fields(),
                "sweeps": self.sweep_summary(),
                "site": {
                    "longitude": float(np.asarray(self.scan_info["longitude"].values)),
                    "latitude": float(np.asarray(self.scan_info["latitude"].values)),
                    "altitude": float(np.asarray(self.scan_info["altitude"].values)),
                },
            }
        return self._summary_cache

    def _site_longitude(self):
        return float(np.asarray(self.scan_info["longitude"].values))

    def _site_latitude(self):
        return float(np.asarray(self.scan_info["latitude"].values))

    def _site_altitude(self):
        return float(np.asarray(self.scan_info["altitude"].values))

    def _get_local_projection(self):
        from ..io.util import _require_site_coordinates

        _require_site_coordinates(self)
        if self._site_projection is None:
            self._site_projection = pyproj.Proj(
                {"proj": "aeqd", "lon_0": self._site_longitude(), "lat_0": self._site_latitude()}
            )
        return self._site_projection

    @staticmethod
    def _validate_range_mode(range_mode):
        if range_mode not in ("aligned", "native"):
            raise ValueError("range_mode must be 'aligned' or 'native'")

    def get_native_sweep_field(self, sweep, field_name):
        """
        Return a sweep field on its native range grid when sidecar data exists.

        The current ``self.fields`` datasets remain aligned to the Doppler grid.
        This helper exposes the longer native reflectivity range without
        changing those existing arrays.
        """
        sweep = self._sweep_index(sweep)
        sweep_dataset = self.fields[sweep]
        if field_name not in sweep_dataset:
            raise KeyError(field_name)

        native_field = self.extended_fields.get(field_name, {}).get(sweep)
        if native_field is None:
            return sweep_dataset[field_name]
        cache_key = (sweep, field_name)
        cached = self._native_field_cache.get(cache_key)
        if cached is not None:
            return cached

        attrs = dict(sweep_dataset[field_name].attrs)
        radar_altitude = self._site_altitude()
        radar_lon = self._site_longitude()
        radar_lat = self._site_latitude()
        x, y, z = antenna_vectors_to_cartesian_cwr(
            native_field["range"],
            native_field["azimuth"],
            native_field["elevation"],
            radar_altitude,
            effective_earth_radius=self.effective_earth_radius,
        )
        lon, lat = cartesian_to_geographic_aeqd(x, y, radar_lon, radar_lat)
        # Match the sweep time precision before constructing the native view.
        # Older xarray otherwise emits a conversion warning on every export.
        times = np.asarray(native_field["time"])
        if "time" in sweep_dataset.coords and np.issubdtype(times.dtype, np.datetime64):
            current = sweep_dataset.time.values
            if np.array_equal(times, current):
                times = current
            elif times.dtype != current.dtype and np.issubdtype(current.dtype, np.datetime64):
                # ordered_az changed row order. Cast precision without
                # replacing the original timestamps or allowing overflow.
                converted = times.astype(current.dtype)
                if np.array_equal(converted.astype(times.dtype), times):
                    times = converted
        data = xr.DataArray(
            native_field["data"],
            dims=("time", "range"),
            coords={
                "time": times,
                "azimuth": ("time", native_field["azimuth"]),
                "elevation": ("time", native_field["elevation"]),
                "x": (("time", "range"), x),
                "y": (("time", "range"), y),
                "z": (("time", "range"), z),
                "lon": (("time", "range"), lon),
                "lat": (("time", "range"), lat),
                "range": native_field["range"],
            },
            name=field_name,
            attrs=attrs,
        )
        if "time" in sweep_dataset[field_name].dims:
            current_time = np.asarray(sweep_dataset["time"].values)
            if np.array_equal(current_time, data.time.values):
                self._native_field_cache[cache_key] = data
                return data
            data = data.sel(time=current_time)
            self._native_field_cache[cache_key] = data
            return data
        if "azimuth" in sweep_dataset[field_name].dims:
            current_azimuth = np.asarray(sweep_dataset["azimuth"].values)
            # Distinct rays can share an azimuth. Use the same stable order
            # as ordered_az, avoiding label selection on a non-unique index.
            ordered = self._sort_field_by_azimuth(data)
            if np.array_equal(ordered.azimuth.values, current_azimuth):
                data = ordered
            else:
                data = data.swap_dims({"time": "azimuth"}).sel(azimuth=current_azimuth)
        self._native_field_cache[cache_key] = data
        return data

    def get_sweep_field(self, sweep, field_name, range_mode=None, sort_by_azimuth=False):
        """Return a sweep field in aligned or native-range mode."""
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        sweep = self._sweep_index(sweep)
        cache_key = (sweep, field_name, range_mode, bool(sort_by_azimuth))
        cached = self._sweep_field_cache.get(cache_key)
        if cached is not None:
            return cached
        if range_mode == "native":
            field = self.get_native_sweep_field(sweep, field_name)
        else:
            field = self.fields[sweep][field_name]
        if sort_by_azimuth:
            field = self._sort_field_by_azimuth(field)
            self._sweep_field_cache[cache_key] = field
            return field
        self._sweep_field_cache[cache_key] = field
        return field

    @property
    def range_folded(self):
        """Packed range folding flags by field and sweep."""
        return getattr(self, "gate_flags", {}).get(1, {})

    @property
    def below_threshold(self):
        """Packed low-signal flags by field and sweep."""
        return getattr(self, "gate_flags", {}).get(0, {})

    def get_range_folded(self, sweep, field_name, range_mode=None, sort_by_azimuth=False):
        """Return a boolean mask of gates marked as range folded."""
        return self.get_gate_mask(sweep, field_name, 1, range_mode, sort_by_azimuth)

    def get_below_threshold(self, sweep, field_name, range_mode=None, sort_by_azimuth=False):
        """Return a boolean mask of gates marked below the signal threshold."""
        return self.get_gate_mask(sweep, field_name, 0, range_mode, sort_by_azimuth)

    def get_gate_mask(self, sweep, field_name, code, range_mode=None, sort_by_azimuth=False):
        """Return a boolean source flag mask on the get_sweep_field grid.

        Code 0 denotes low signal and 1 denotes range folding. WSR-98D also
        retains 2 (not scanned) and 4 (reserved). General missing data and
        padding have no flag. Fields without the requested flag return all
        False. Physical values at flagged gates are NaN.
        """
        if code not in (0, 1, 2, 4):
            raise ValueError("gate code must be 0, 1, 2 or 4")
        sweep = self._sweep_index(sweep)
        mode = self._resolve_field_range_mode(field_name, range_mode)
        native = self.extended_fields.get(field_name, {}).get(sweep) if mode == "native" else None
        shape = native["data"].shape if native is not None else self.fields[sweep][field_name].shape
        masks = getattr(self, "gate_flags", {}).get(code, {}).get(field_name, {}).get(sweep)
        if not masks:
            return np.zeros(shape, dtype=bool)
        bits = masks.get(mode, masks.get("native"))
        if bits is None:
            return np.zeros(shape, dtype=bool)
        if sort_by_azimuth:
            order = np.argsort(self.fields[sweep].azimuth.values, kind="stable")
            bits = bits[order]
        return np.unpackbits(bits, axis=1, count=shape[1]).view(bool)

    @staticmethod
    def _product_name(base_name, range_mode):
        return base_name if range_mode == "aligned" else "%s_native" % base_name

    @staticmethod
    def _clip_range_window(ranges, values, max_range_km):
        """Clip range/value arrays to the requested maximum range."""
        if max_range_km is None:
            return ranges, values
        max_range_m = float(max_range_km) * 1000.0
        range_mask = ranges <= max_range_m
        if not np.any(range_mask):
            return ranges[:1], values[:, :1]
        return ranges[range_mask], values[:, range_mask]

    def _extract_sweep_volume(self, sweep, field_name, range_mode=None, max_range_km=None):
        """Return sweep azimuth/range/value arrays for Cartesian gridding."""
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        sweep = self._sweep_index(sweep)
        sweep_dataset = self.fields[sweep]
        if field_name not in sweep_dataset:
            raise KeyError(field_name)

        if range_mode == "native":
            native_field = self.extended_fields.get(field_name, {}).get(sweep)
            if native_field is not None:
                azimuth = np.asarray(native_field["azimuth"], dtype=np.float64)
                ranges = np.asarray(native_field["range"], dtype=np.float64)
                values = np.asarray(native_field["data"], dtype=np.float64)
                sort_index = np.argsort(azimuth, kind="stable")
                azimuth = azimuth[sort_index]
                values = values[sort_index, :]
                ranges, values = self._clip_range_window(ranges, values, max_range_km)
                return azimuth, ranges, values

        # A derived field such as Zc may only exist on the aligned grid.
        # Its own coordinates and missing gates must survive gridding intact.
        azimuth = np.asarray(sweep_dataset["azimuth"].values, dtype=np.float64)
        values = np.asarray(sweep_dataset[field_name].values, dtype=np.float64)
        if values.ndim != 2:
            raise ValueError("Sweep field %s must be 2-D for Cartesian gridding." % field_name)
        sort_index = np.argsort(azimuth, kind="stable")
        azimuth = azimuth[sort_index]
        values = values[sort_index, :]
        ranges = np.asarray(sweep_dataset["range"].values, dtype=np.float64)
        ranges, values = self._clip_range_window(ranges, values, max_range_km)
        return azimuth, ranges, values

    def _invalidate_cached_views(self, *, sweep=None, replaced_fields=()):
        """Discard overwritten native observations and views of previous data."""
        if sweep is not None:
            sweep = self._sweep_index(sweep)
            for name in replaced_fields:
                cuts = self.metadata.get("wsr98d_cuts", ())
                if sweep < len(cuts):
                    for suffix in ("CountByRay", "Encoding", "EncodingByRay"):
                        cuts[sweep].pop(name + suffix, None)
                cuts = self.metadata.get("sab_cuts", ())
                if name == "dBZ" and sweep < len(cuts):
                    cuts[sweep].pop("GatesNumberOfReflectivityByRay", None)
                for sidecar in (self.extended_fields, *getattr(self, "gate_flags", {}).values()):
                    if name in sidecar:
                        sidecar[name].pop(sweep, None)
                        if not sidecar[name]:
                            del sidecar[name]
        self._ordered_az_cache = None
        self._vol_cache.clear()
        self._pyart_cache.clear()
        self.PyartRadar = None
        self._xradar_cache.clear()
        self._native_field_cache.clear()
        self._sweep_field_cache.clear()
        self._sorted_sweep_cache.clear()
        self._summary_cache = None

    @staticmethod
    def _sort_field_by_azimuth(field):
        """Return a field ordered by azimuth using a stable NumPy indexer."""
        if "time" in field.dims:
            azimuth = np.asarray(field["azimuth"].values, dtype=np.float64)
            order = np.argsort(azimuth, kind="mergesort")
            if order.size and not np.array_equal(order, np.arange(order.size, dtype=order.dtype)):
                field = field.isel(time=order)
            return field.swap_dims({"time": "azimuth"})
        if "azimuth" in field.dims:
            azimuth = np.asarray(field["azimuth"].values, dtype=np.float64)
            order = np.argsort(azimuth, kind="mergesort")
            if order.size and not np.array_equal(order, np.arange(order.size, dtype=order.dtype)):
                field = field.isel(azimuth=order)
        return field

    def _get_sorted_sweep_dataset(self, sweep):
        """Return a cached azimuth-sorted sweep dataset."""
        sweep = self._sweep_index(sweep)
        cached = self._sorted_sweep_cache.get(sweep)
        if cached is not None:
            return cached
        sorted_dataset = self._sort_field_by_azimuth(self.fields[sweep])
        self._sorted_sweep_cache[sweep] = sorted_dataset
        return sorted_dataset

    def _sort_sweep_by_azimuth(self, sweep_dataset, sweep_index=None):
        """Return a sweep dataset ordered by azimuth without mutating the input."""
        if sweep_index is not None:
            return self._get_sorted_sweep_dataset(sweep_index)
        return self._sort_field_by_azimuth(sweep_dataset)

    def _build_azimuth_sorted_fields(self):
        """Build azimuth-sorted sweep datasets for the full volume."""
        return [self._get_sorted_sweep_dataset(isweep) for isweep in self.scan_info.sweep.values]

    def ordered_az(self, inplace=False):
        """Sort by azimuth, returning an aligned view unless sorting in place."""
        if not inplace and self._ordered_az_cache is not None:
            return self._ordered_az_cache
        sorted_fields = self._build_azimuth_sorted_fields()
        # Masks and per-ray metadata must follow the same stable permutation.
        # A detached view needs only the aligned bitmap, never the native grid.
        metadata = self.metadata if inplace else self.metadata.copy()
        cut_key = "sab_cuts" if metadata.get("sab_cuts") else "wsr98d_cuts"
        cuts = metadata.get(cut_key, ())
        if cuts and not inplace:
            cuts = metadata[cut_key] = [cut.copy() for cut in cuts]
        flags = getattr(self, "gate_flags", {})
        aligned = {}
        for i, dataset in enumerate(self.fields):
            masks = [(code, name, by_sweep[i]) for code, fields in flags.items()
                     for name, by_sweep in fields.items() if i in by_sweep]
            cut = cuts[i] if i < len(cuts) else {}
            per_ray = [name for name in cut if name.endswith("ByRay")]
            if not masks and not per_ray:
                continue
            order = np.argsort(dataset.azimuth.values, kind="stable")
            for code, name, mask in masks:
                if inplace:
                    for mode, bits in mask.items():
                        mask[mode] = bits[order]
                else:
                    bits = mask.get("aligned", mask.get("native"))
                    if bits is not None:
                        aligned.setdefault(code, {}).setdefault(name, {})[i] = {"aligned": bits[order]}
            for name in per_ray:
                cut[name] = tuple(cut[name][j] for j in order)
        if inplace:
            self.fields = sorted_fields
            self._invalidate_cached_views()
            return None
        self._ordered_az_cache = AzimuthSortedPRD(
            scan_info=self.scan_info, fields=sorted_fields, effective_earth_radius=self.effective_earth_radius,
            metadata=metadata, gate_flags=aligned,
        )
        return self._ordered_az_cache

    def _resolve_section_sample_spacing(self, field_name, range_mode, sample_spacing):
        """Resolve section sampling spacing in meters."""
        if sample_spacing is not None:
            spacing = float(sample_spacing)
            if spacing <= 0.0:
                raise ValueError("sample_spacing must be positive")
            return spacing
        reference_field = self.get_sweep_field(int(self.scan_info.sweep.values[0]), field_name, range_mode=range_mode)
        reference_range = np.asarray(reference_field.range.values, dtype=np.float64)
        if reference_range.size < 2:
            raise ValueError("section extraction requires at least two range gates.")
        spacing = float(reference_range[1] - reference_range[0])
        if spacing <= 0.0:
            raise ValueError("range spacing must be positive to extract sections.")
        return spacing

    @staticmethod
    def _build_section_line(start_point, end_point, sample_spacing):
        """Build Cartesian sample points along a requested section line."""
        start_point = np.asarray(start_point, dtype=np.float64)
        end_point = np.asarray(end_point, dtype=np.float64)
        if start_point.shape != (2,) or end_point.shape != (2,):
            raise ValueError("start_point and end_point must be 2-element coordinates.")
        line_length = float(np.hypot(*(end_point - start_point)))
        if line_length == 0.0:
            raise ValueError("start_point and end_point must not be identical.")
        npoints = max(2, int(np.ceil(line_length / float(sample_spacing))) + 1)
        distance = np.linspace(0.0, line_length, npoints, dtype=np.float64)
        fraction = distance / line_length
        x_line = start_point[0] + fraction * (end_point[0] - start_point[0])
        y_line = start_point[1] + fraction * (end_point[1] - start_point[1])
        return x_line, y_line, distance

    @staticmethod
    def _pad_section_rows(rows, fill_value=np.nan):
        """Pad a list of 1-D rows to a common distance length."""
        row_arrays = [np.asarray(row, dtype=np.float64).reshape(-1) for row in rows]
        max_len = max(row.size for row in row_arrays)
        padded = np.full((len(row_arrays), max_len), fill_value, dtype=np.float64)
        for idx, row in enumerate(row_arrays):
            padded[idx, : row.size] = row
        return padded

    @classmethod
    def _interpolate_ppi_strip_arrays(cls, azimuth, ranges, values, target_azimuth, target_range):
        """Linearly interpolate a sweep from NumPy azimuth/range/value arrays."""
        return cls._sample_ppi_strip(azimuth, ranges, values, target_azimuth, target_range)[0]

    @classmethod
    def _sample_ppi_strip(cls, azimuth, ranges, values, target_azimuth, target_range,
                          *, nearest=False, masks=None):
        """Sample a PPI strip without sorting or duplicating the full field."""
        azimuth = np.asarray(azimuth, dtype=np.float64)
        ranges = np.asarray(ranges, dtype=np.float64)
        values = np.asarray(values)
        target_azimuth = np.mod(np.asarray(target_azimuth, dtype=np.float64), 360.0)
        target_range = np.asarray(target_range, dtype=np.float64)
        target_azimuth, target_range = np.broadcast_arrays(target_azimuth, target_range)
        out = np.full(target_range.shape, np.nan, dtype=np.float64)
        if values.ndim != 2 or not azimuth.size or not ranges.size:
            return out, None
        valid = np.isfinite(target_azimuth) & np.isfinite(target_range)
        valid &= (target_range >= ranges[0]) & (target_range <= ranges[-1])
        if not valid.any():
            return out, None

        # Keep the first observation for duplicate angles. Sorting just ray
        # indices also preserves the association with the source bitmaps.
        if np.any((azimuth < 0) | (azimuth >= 360)):
            order = np.argsort(azimuth, kind="stable")
            azimuth, index = np.unique(azimuth[order] % 360.0, return_index=True)
            order = order[index]
        else:
            azimuth, order = np.unique(azimuth, return_index=True)
        az_hi = np.searchsorted(azimuth, target_azimuth, side="right")
        azimuth_ext = np.concatenate(([azimuth[-1] - 360.0], azimuth, [azimuth[0] + 360.0]))
        az_0, az_1 = azimuth_ext[az_hi], azimuth_ext[az_hi + 1]
        left, right = order[az_hi - 1], order[az_hi % order.size]
        end = np.searchsorted(ranges, target_range, side="right")
        high = np.minimum(np.maximum(end, 1), ranges.size - 1)
        low = np.maximum(high - 1, 0)
        r_0, r_1 = ranges[low], ranges[high]

        if not nearest:
            # Exact observations, including missing gates, take precedence
            # over the interpolation fallback to neighbouring gates.
            exact = valid & (target_azimuth == az_0) & (target_range == ranges[end - 1])
            out[exact] = values[left[exact], end[exact] - 1]
            if azimuth.size > 1 and ranges.size > 1 and np.any(valid & ~exact):
                cls._linear_ppi_values(out, valid & ~exact, values, left, right, low, high,
                                       az_0, az_1, r_0, r_1, target_azimuth, target_range)
            if not masks or not np.isnan(out).any():
                return out, None

        # Do not infer a class or status across gaps wider than 1.5 typical
        # beam spacings. Omit the largest gap for partial-sector scans.
        gaps = np.diff(azimuth_ext[1:])
        step = np.median(np.delete(gaps, gaps.argmax())) if gaps.size > 1 else 0.0
        if nearest:
            # Ties prefer the preceding ray and the shorter range.
            before, after = target_azimuth - az_0, az_1 - target_azimuth
            valid &= np.minimum(before, after) <= 0.75 * step
            left = right = np.where(before <= after, left, right)
            low = high = np.where(target_range - r_0 <= r_1 - target_range, low, high)
            if ranges.size > 1:
                valid &= np.abs(target_range - ranges[low]) <= 0.75 * np.median(np.diff(ranges))
            out[valid] = values[left[valid], low[valid]]
        else:
            # Exact ray or range matches have no contribution from the
            # opposite corners. Mixed flags stay ordinary missing data.
            right = np.where(target_azimuth == az_0, left, right)
            high = np.where(target_range == r_0, low, high)
            low = np.where(target_range == r_1, high, low)
            valid &= (left == right) | (az_1 - az_0 <= 1.5 * step)
        if not masks:
            return out, None
        return out, cls._section_codes(masks, out, valid, left, right, low, high)

    @staticmethod
    def _linear_ppi_values(out, valid, values, left, right, low, high,
                           az_0, az_1, r_0, r_1, target_azimuth, target_range):
        """Interpolate non-node samples with the established missing-neighbour fallback."""
        valid &= (az_1 > az_0) & (r_1 > r_0)
        mat_00 = np.asarray(values[left, low], dtype=np.float64)
        mat_01 = np.asarray(values[left, high], dtype=np.float64)
        mat_10 = np.asarray(values[right, low], dtype=np.float64)
        mat_11 = np.asarray(values[right, high], dtype=np.float64)

        with np.errstate(invalid="ignore", divide="ignore"):
            all_four = valid & np.isfinite(mat_00) & np.isfinite(mat_01) & np.isfinite(mat_10) & np.isfinite(mat_11)
            out[all_four] = (
                mat_00[all_four] * (az_1[all_four] - target_azimuth[all_four]) * (r_1[all_four] - target_range[all_four])
                + mat_10[all_four] * (target_azimuth[all_four] - az_0[all_four]) * (r_1[all_four] - target_range[all_four])
                + mat_01[all_four] * (az_1[all_four] - target_azimuth[all_four]) * (target_range[all_four] - r_0[all_four])
                + mat_11[all_four] * (target_azimuth[all_four] - az_0[all_four]) * (target_range[all_four] - r_0[all_four])
            ) / ((az_1[all_four] - az_0[all_four]) * (r_1[all_four] - r_0[all_four]))

            range_low = valid & np.isnan(out) & np.isfinite(mat_00) & np.isfinite(mat_01)
            out[range_low] = (
                mat_00[range_low] * (r_1[range_low] - target_range[range_low])
                + mat_01[range_low] * (target_range[range_low] - r_0[range_low])
            ) / (r_1[range_low] - r_0[range_low])

            range_high = valid & np.isnan(out) & np.isfinite(mat_10) & np.isfinite(mat_11)
            out[range_high] = (
                mat_10[range_high] * (r_1[range_high] - target_range[range_high])
                + mat_11[range_high] * (target_range[range_high] - r_0[range_high])
            ) / (r_1[range_high] - r_0[range_high])

            az_low = valid & np.isnan(out) & np.isfinite(mat_00) & np.isfinite(mat_10)
            out[az_low] = (
                mat_00[az_low] * (az_1[az_low] - target_azimuth[az_low])
                + mat_10[az_low] * (target_azimuth[az_low] - az_0[az_low])
            ) / (az_1[az_low] - az_0[az_low])

            az_high = valid & np.isnan(out) & np.isfinite(mat_01) & np.isfinite(mat_11)
            out[az_high] = (
                mat_01[az_high] * (az_1[az_high] - target_azimuth[az_high])
                + mat_11[az_high] * (target_azimuth[az_high] - az_0[az_high])
            ) / (az_1[az_high] - az_0[az_high])

    @classmethod
    def _interpolate_ppi_strip(cls, field, target_azimuth, target_range):
        """Linearly interpolate a sweep along arbitrary azimuth/range targets."""
        return cls._interpolate_ppi_strip_arrays(
            np.asarray(field.azimuth.values, dtype=np.float64),
            np.asarray(field.range.values, dtype=np.float64),
            np.asarray(field.values, dtype=np.float64),
            target_azimuth,
            target_range,
        )

    def _section_interpolation(self, field_name, interpolation="linear"):
        """Use nearest neighbours for classes, bit fields and logical masks."""
        field = self.fields[0][field_name]
        name = field_name.upper()
        categorical = (
            name in ("HCL", "HYDRO_CLASS", "FLAG", "CF") or name.endswith("_MASK")
            or "flag_values" in field.attrs or "flag_masks" in field.attrs or field.dtype.kind == "b"
        )
        if categorical and interpolation in ("linear", "nearest"):
            return "nearest"
        if interpolation != "linear":
            raise ValueError("Only linear interpolation is supported for continuous fields.")
        return "linear"

    def _section_masks(self, sweep, field_name, range_mode):
        """Return packed flags on the grid used for the section."""
        result = {}
        for code, fields in getattr(self, "gate_flags", {}).items():
            modes = fields.get(field_name, {}).get(sweep)
            if modes:
                bits = modes.get(range_mode, modes.get("native"))
                if bits is not None:
                    result[code] = bits
        return result

    @staticmethod
    def _section_codes(masks, row, valid, left, right, low, high):
        """Decode only bits at contributing gates of missing section samples."""
        idx = np.flatnonzero(valid & np.isnan(row))
        if not idx.size:
            return None
        left, right = left[idx], right[idx]
        low, high = low[idx], high[idx]
        codes = None
        # Collapse coincident corners, as on a constant-azimuth RHI.
        rows = (left,) if np.array_equal(left, right) else (left, right)
        cols = (low,) if np.array_equal(low, high) else (low, high)
        offsets = [(gate // 8, (128 >> (gate % 8)).astype(np.uint8)) for gate in cols]
        for code, bits in masks.items():
            matches = np.ones(idx.size, dtype=bool)
            for ray in rows:
                for byte, bit in offsets:
                    matches &= (bits[ray, byte] & bit) != 0
            if matches.any():
                if codes is None:
                    codes = np.where(np.isfinite(row), 5, 3).astype(np.int8)
                codes[idx[matches]] = code
        return codes

    def _section_grid(self, sweep, field_name, range_mode):
        """Return source arrays in bitmap order without building a full native grid."""
        if range_mode == "native":
            native = self.extended_fields.get(field_name, {}).get(sweep)
            if native is not None and "azimuth" not in self.fields[sweep].dims:
                return native["azimuth"], native["range"], native["data"]
            if native is not None:
                field = self.get_native_sweep_field(sweep, field_name)
                return field.azimuth.values, field.range.values, field.values
        dataset = self.fields[sweep]
        return dataset.azimuth.values, dataset.range.values, dataset[field_name].values

    def _build_section_dataset(
        self,
        field_name,
        distance,
        field_values,
        x_coords,
        y_coords,
        z_coords,
        lon_coords,
        lat_coords,
        azimuth,
        ranges,
        elevation,
        source_sweep,
        section_type,
        range_mode,
        interpolation,
        extra_attrs=None,
        gate_codes=None,
    ):
        """Create a standardized xarray dataset for section extraction."""
        distance = np.asarray(distance, dtype=np.float64).reshape(-1)
        field_values = np.asarray(field_values, dtype=np.float64)
        x_coords = np.asarray(x_coords, dtype=np.float64)
        y_coords = np.asarray(y_coords, dtype=np.float64)
        z_coords = np.asarray(z_coords, dtype=np.float64)
        lon_coords = np.asarray(lon_coords, dtype=np.float64)
        lat_coords = np.asarray(lat_coords, dtype=np.float64)
        azimuth = np.asarray(azimuth, dtype=np.float64)
        ranges = np.asarray(ranges, dtype=np.float64)
        elevation = np.asarray(elevation, dtype=np.float64)
        source_sweep = np.asarray(source_sweep, dtype=np.int32)
        if field_values.ndim != 2:
            raise ValueError("field_values must be a 2-D section array.")
        if distance.size != field_values.shape[1]:
            raise ValueError("distance coordinate must match the section distance dimension.")
        distance_ground = np.hypot(x_coords, y_coords)

        coords = {"sweep": np.arange(field_values.shape[0], dtype=np.int32), "distance": distance}
        if gate_codes:
            codes = np.where(np.isfinite(field_values), 5, 3).astype(np.int8)
            for sweep, row in gate_codes.items():
                codes[source_sweep == sweep, :row.shape[-1]] = row
            coords["gate_code"] = (("sweep", "distance"), codes, {
                "long_name": "gate status in the extracted section",
                "flag_values": np.arange(6, dtype=np.int8),
                "flag_meanings": "below_threshold range_folded not_scanned missing reserved valid",
            })
        section = xr.Dataset(
            data_vars={
                field_name: (("sweep", "distance"), field_values),
                "x": (("sweep", "distance"), x_coords),
                "y": (("sweep", "distance"), y_coords),
                "z": (("sweep", "distance"), z_coords),
                "lon": (("sweep", "distance"), lon_coords),
                "lat": (("sweep", "distance"), lat_coords),
                "azimuth": (("sweep", "distance"), azimuth),
                "range": (("sweep", "distance"), ranges),
                "elevation": (("sweep", "distance"), elevation),
                "distance_ground": (("sweep", "distance"), distance_ground),
                "source_sweep": (("sweep",), source_sweep),
            },
            coords=coords,
            attrs={
                "field_name": field_name,
                "section_type": section_type,
                "scan_type": str(np.asarray(self.scan_info.scan_type).item()),
                "range_mode": range_mode,
                "interpolation": interpolation,
            },
        )
        if self.metadata.get("original_container"):
            section.attrs["original_container"] = str(self.metadata["original_container"])
        if extra_attrs:
            section.attrs.update(extra_attrs)
        variables = section.variables
        variables["distance"].attrs = {
            "units": "meters",
            "standard_name": "distance_along_section",
            "long_name": "distance along the extracted section",
        }
        variables["distance_ground"].attrs = {
            "units": "meters",
            "standard_name": "ground_distance_from_radar",
            "long_name": "ground distance used on the vertical-section x axis",
        }
        variables["source_sweep"].attrs = {"long_name": "source sweep index in the original PRD volume"}
        for coord_name in ("x", "y", "z", "lon", "lat", "azimuth", "range", "elevation"):
            variables[coord_name].attrs = dict(DEFAULT_METADATA[coord_name])
        source = int(source_sweep[0]) if interpolation == "native" else 0
        if field_name in self.fields[source]:
            variables[field_name].attrs = dict(self.fields[source][field_name].attrs)
        return section

    def extract_section(
        self,
        start,
        end,
        field_name="dBZ",
        point_units="km",
        interpolation="linear",
        range_mode=None,
        sample_spacing=None,
    ):
        """Extract a Cartesian section from PPI scans.

        Continuous fields use linear interpolation. Classes and masks use
        the nearest gate, preferring the preceding ray and shorter range on
        ties. The optional gate_code coordinate identifies special gate states.
        """
        self._require_altitude()
        field_name = self.resolve_field_name(field_name, range_mode=range_mode)
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        interpolation = self._section_interpolation(field_name, interpolation)
        scan_type = str(np.asarray(self.scan_info.scan_type).item())
        if scan_type != "ppi":
            raise ValueError("extract_section is only supported for ppi scans.")
        if point_units not in ("km", "m"):
            raise ValueError("point_units must be 'km' or 'm'.")
        scale = 1000.0 if point_units == "km" else 1.0
        start_xy = np.asarray(start, dtype=np.float64) * scale
        end_xy = np.asarray(end, dtype=np.float64) * scale
        spacing = self._resolve_section_sample_spacing(field_name, range_mode, sample_spacing)
        x_line, y_line, distance = self._build_section_line(start_xy, end_xy, spacing)
        radar_altitude = self._site_altitude()
        radar_lon = self._site_longitude()
        radar_lat = self._site_latitude()
        lon_line, lat_line = cartesian_to_geographic_aeqd(x_line, y_line, radar_lon, radar_lat)

        field_rows = []
        gate_codes = {}
        x_rows = []
        y_rows = []
        z_rows = []
        lon_rows = []
        lat_rows = []
        az_rows = []
        range_rows = []
        elevation_rows = []
        source_sweeps = []
        for sweep in np.asarray(self._fixed_angle_sort_index, dtype=np.int32):
            sweep_elevation = float(self.scan_info.fixed_angle.values[sweep])
            sweep_azimuth, sweep_ranges_native, sweep_values = self._section_grid(
                sweep,
                field_name,
                range_mode=range_mode,
            )
            azimuth, ranges, height = cartesian_to_antenna_cwr(
                x_line,
                y_line,
                sweep_elevation,
                radar_altitude,
                effective_earth_radius=self.effective_earth_radius,
            )
            row, codes = self._sample_ppi_strip(
                sweep_azimuth, sweep_ranges_native, sweep_values, azimuth, ranges,
                nearest=interpolation == "nearest", masks=self._section_masks(sweep, field_name, range_mode),
            )
            field_rows.append(row)
            if codes is not None:
                gate_codes[sweep] = codes
            x_rows.append(x_line)
            y_rows.append(y_line)
            z_rows.append(height)
            lon_rows.append(lon_line)
            lat_rows.append(lat_line)
            az_rows.append(azimuth)
            range_rows.append(ranges)
            elevation_rows.append(np.full(distance.shape, sweep_elevation, dtype=np.float64))
            source_sweeps.append(sweep)
        return self._build_section_dataset(
            field_name=field_name,
            distance=distance,
            field_values=np.stack(field_rows, axis=0),
            x_coords=np.stack(x_rows, axis=0),
            y_coords=np.stack(y_rows, axis=0),
            z_coords=np.stack(z_rows, axis=0),
            lon_coords=np.stack(lon_rows, axis=0),
            lat_coords=np.stack(lat_rows, axis=0),
            azimuth=np.stack(az_rows, axis=0),
            ranges=np.stack(range_rows, axis=0),
            elevation=np.stack(elevation_rows, axis=0),
            source_sweep=np.asarray(source_sweeps, dtype=np.int32),
            section_type="section",
            gate_codes=gate_codes,
            range_mode=range_mode,
            interpolation=interpolation,
            extra_attrs={
                "start_point": tuple(float(v) for v in start_xy),
                "end_point": tuple(float(v) for v in end_xy),
                "point_units": "meters",
            },
        )

    def extract_section_lonlat(
        self,
        start_lonlat,
        end_lonlat,
        field_name="dBZ",
        interpolation="linear",
        range_mode=None,
        sample_spacing=None,
    ):
        """Extract a vertical section from geographic endpoints."""
        radar_lon = self._site_longitude()
        radar_lat = self._site_latitude()
        start_x, start_y = geographic_to_cartesian_aeqd(start_lonlat[0], start_lonlat[1], radar_lon, radar_lat)
        end_x, end_y = geographic_to_cartesian_aeqd(end_lonlat[0], end_lonlat[1], radar_lon, radar_lat)
        section = self.extract_section(
            (float(np.asarray(start_x).reshape(-1)[0]), float(np.asarray(start_y).reshape(-1)[0])),
            (float(np.asarray(end_x).reshape(-1)[0]), float(np.asarray(end_y).reshape(-1)[0])),
            field_name=field_name,
            point_units="m",
            interpolation=interpolation,
            range_mode=range_mode,
            sample_spacing=sample_spacing,
        )
        section.attrs["start_lonlat"] = tuple(float(v) for v in start_lonlat)
        section.attrs["end_lonlat"] = tuple(float(v) for v in end_lonlat)
        return section

    def _extract_ppi_rhi(self, azimuth, field_name="dBZ", range_mode=None):
        """Extract an RHI-style azimuth cut from a PPI volume."""
        if azimuth is None:
            raise ValueError("azimuth is required when extracting an RHI from a ppi volume.")
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        radar_altitude = self._site_altitude()
        radar_lon = self._site_longitude()
        radar_lat = self._site_latitude()
        target_azimuth = float(azimuth)
        interpolation = self._section_interpolation(field_name)

        field_rows = []
        gate_codes = {}
        x_rows = []
        y_rows = []
        z_rows = []
        lon_rows = []
        lat_rows = []
        az_rows = []
        range_rows = []
        elevation_rows = []
        source_sweeps = []
        for sweep in np.asarray(self._fixed_angle_sort_index, dtype=np.int32):
            sweep_azimuth, sweep_ranges, sweep_values = self._section_grid(
                sweep,
                field_name,
                range_mode=range_mode,
            )
            sweep_elevation = float(self.scan_info.fixed_angle.values[sweep])
            azimuth_row = np.full(sweep_ranges.shape, target_azimuth, dtype=np.float64)
            elevation_row = np.full(sweep_ranges.shape, sweep_elevation, dtype=np.float64)
            row, codes = self._sample_ppi_strip(
                sweep_azimuth, sweep_ranges, sweep_values, azimuth_row, sweep_ranges,
                nearest=interpolation == "nearest", masks=self._section_masks(sweep, field_name, range_mode),
            )
            field_rows.append(row)
            if codes is not None:
                gate_codes[sweep] = codes
            x_coords, y_coords, z_coords = antenna_to_cartesian_cwr(
                sweep_ranges,
                target_azimuth,
                sweep_elevation,
                radar_altitude,
                effective_earth_radius=self.effective_earth_radius,
            )
            lon_coords, lat_coords = cartesian_to_geographic_aeqd(x_coords, y_coords, radar_lon, radar_lat)
            x_rows.append(x_coords)
            y_rows.append(y_coords)
            z_rows.append(z_coords)
            lon_rows.append(lon_coords)
            lat_rows.append(lat_coords)
            az_rows.append(azimuth_row)
            range_rows.append(sweep_ranges)
            elevation_rows.append(elevation_row)
            source_sweeps.append(sweep)
        longest = int(np.argmax([row.size for row in x_rows]))
        return self._build_section_dataset(
            field_name=field_name,
            distance=np.hypot(x_rows[longest], y_rows[longest]),
            field_values=self._pad_section_rows(field_rows),
            x_coords=self._pad_section_rows(x_rows),
            y_coords=self._pad_section_rows(y_rows),
            z_coords=self._pad_section_rows(z_rows),
            lon_coords=self._pad_section_rows(lon_rows),
            lat_coords=self._pad_section_rows(lat_rows),
            azimuth=self._pad_section_rows(az_rows),
            ranges=self._pad_section_rows(range_rows),
            elevation=self._pad_section_rows(elevation_rows),
            source_sweep=np.asarray(source_sweeps, dtype=np.int32),
            section_type="rhi",
            gate_codes=gate_codes,
            range_mode=range_mode,
            interpolation=interpolation,
            extra_attrs={
                "target_azimuth": target_azimuth,
                "radar_altitude_m": float(radar_altitude),
                "effective_earth_radius_m": float(self.effective_earth_radius),
            },
        )

    def _native_rhi_sweeps(self, azimuth):
        """Select one observed RHI, allowing contiguous fragments of a beam scan."""
        angles = np.asarray(self.scan_info.fixed_angle.values, dtype=np.float64)
        first = 0
        if azimuth is not None:
            delta = np.abs((angles - float(azimuth) + 180.0) % 360.0 - 180.0)
            if not np.isfinite(delta).any():
                raise ValueError("A finite azimuth is required to select an RHI.")
            first = int(np.nanargmin(delta))
        selected = [first]
        for sweep in range(first + 1, len(angles)):
            if (angles[sweep] - angles[first]) % 360.0 != 0:
                break
            previous, current = self.fields[sweep - 1], self.fields[sweep]
            steps = np.diff(np.concatenate((previous.elevation.values, current.elevation.values)))
            if not (np.all(steps > 0) or np.all(steps < 0)):
                break  # Repeated elevations or a reversal start another scan.
            dt = np.diff(np.concatenate((previous.time.values, current.time.values)))
            if dt.dtype.kind == "m":
                dt = dt / np.timedelta64(1, "s")
            join = previous.time.size - 1
            cadence = np.delete(dt, join)
            cadence = cadence[cadence > 0]
            # Do not bridge a time gap between separate acquisitions.
            max_gap = 3 * np.median(cadence) if cadence.size else 0
            if not np.all(dt >= 0) or dt[join] > max_gap:
                break
            selected.append(sweep)
        return selected

    def _extract_native_rhi(self, field_name="dBZ", range_mode=None, azimuth=None):
        """Extract one observed vertical scan at its actual azimuth."""
        selected = self._native_rhi_sweeps(azimuth)
        field_name = self.resolve_field_name(field_name, sweep=selected[0], range_mode=range_mode)
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        field_rows = []
        gate_codes = {}
        x_rows = []
        y_rows = []
        z_rows = []
        lon_rows = []
        lat_rows = []
        az_rows = []
        range_rows = []
        elevation_rows = []
        source_sweeps = []
        nominal_distance = None
        for sweep in selected:
            if field_name not in self.fields[sweep]:
                break
            sweep_field = self.get_sweep_field(sweep, field_name, range_mode=range_mode)
            field_values = np.asarray(sweep_field.values, dtype=np.float64)
            x_coords = np.asarray(sweep_field.x.values, dtype=np.float64)
            y_coords = np.asarray(sweep_field.y.values, dtype=np.float64)
            z_coords = np.asarray(sweep_field.z.values, dtype=np.float64)
            lon_coords = np.asarray(sweep_field.lon.values, dtype=np.float64)
            lat_coords = np.asarray(sweep_field.lat.values, dtype=np.float64)
            azimuth = np.broadcast_to(np.asarray(sweep_field.azimuth.values, dtype=np.float64)[:, None], field_values.shape)
            elevation = np.broadcast_to(np.asarray(sweep_field.elevation.values, dtype=np.float64)[:, None], field_values.shape)
            ranges = np.broadcast_to(np.asarray(sweep_field.range.values, dtype=np.float64)[None, :], field_values.shape)
            field_rows.append(field_values)
            for code, bits in self._section_masks(sweep, field_name, range_mode).items():
                mask = np.unpackbits(bits, axis=1, count=field_values.shape[1]).view(bool)
                mask &= np.isnan(field_values)
                if mask.any():
                    if sweep not in gate_codes:
                        gate_codes[sweep] = np.where(np.isfinite(field_values), 5, 3).astype(np.int8)
                    gate_codes[sweep][mask] = code
            x_rows.append(x_coords)
            y_rows.append(y_coords)
            z_rows.append(z_coords)
            lon_rows.append(lon_coords)
            lat_rows.append(lat_coords)
            az_rows.append(azimuth)
            range_rows.append(ranges)
            elevation_rows.append(elevation)
            source_sweeps.append(np.full(field_values.shape[0], sweep, dtype=np.int32))
            if nominal_distance is None or field_values.shape[1] > nominal_distance.size:
                nominal_distance = np.hypot(x_coords[0], y_coords[0])

        def combine(groups):
            if all(group.shape[1] == nominal_distance.size for group in groups):
                return np.concatenate(groups, axis=0)
            return self._pad_section_rows(row for group in groups for row in group)

        return self._build_section_dataset(
            field_name=field_name,
            distance=np.asarray(nominal_distance, dtype=np.float64),
            field_values=combine(field_rows),
            x_coords=combine(x_rows),
            y_coords=combine(y_rows),
            z_coords=combine(z_rows),
            lon_coords=combine(lon_rows),
            lat_coords=combine(lat_rows),
            azimuth=combine(az_rows),
            ranges=combine(range_rows),
            elevation=combine(elevation_rows),
            source_sweep=np.concatenate(source_sweeps, axis=0),
            section_type="rhi",
            gate_codes=gate_codes,
            range_mode=range_mode,
            interpolation="native",
            extra_attrs={
                "target_azimuth": float(self.scan_info.fixed_angle.values[selected[0]]),
                "radar_altitude_m": self._site_altitude(),
                "effective_earth_radius_m": float(self.effective_earth_radius),
            },
        )

    def extract_rhi(self, azimuth=None, field_name="dBZ", range_mode=None):
        """Extract an RHI from PPI sweeps or select a native vertical scan.

        Native RHI selects the closest observed azimuth, using the first
        sweep for omitted azimuths and ties. Its target_azimuth attribute
        records the observed direction. Repeated scans remain separate.
        """
        self._require_altitude()
        scan_type = str(np.asarray(self.scan_info.scan_type).item())
        if scan_type == "ppi":
            field_name = self.resolve_field_name(field_name, range_mode=range_mode)
            return self._extract_ppi_rhi(azimuth, field_name=field_name, range_mode=range_mode)
        if scan_type == "rhi":
            return self._extract_native_rhi(field_name=field_name, range_mode=range_mode, azimuth=azimuth)
        raise ValueError("extract_rhi only supports ppi and rhi scans.")

    def _require_altitude(self):
        if not np.isfinite(self._site_altitude()):
            raise ValueError("Missing radar altitude. Supply station_alt in metres before computing gate positions.")

    def _grid_reflectivity_volume_xy(self, XRange, YRange, level_heights, range_mode=None, blind_method="mask"):
        fillvalue = -999.0
        self._require_altitude()
        GridX, GridY = np.meshgrid(XRange, YRange, indexing="ij")
        level_heights = np.asarray(level_heights, dtype=np.float64)
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=fillvalue, range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, _, _ = self.vol
        GridV = get_CAPPI_3d(
            vol_azimuth,
            vol_range,
            fix_elevation,
            vol_value,
            radar_height,
            GridX.astype(np.float64),
            GridY.astype(np.float64),
            level_heights,
            fillvalue,
            self.effective_earth_radius,
            blind_method,
        )
        return range_mode, fillvalue, level_heights, GridV

    def _grid_reflectivity_volume_lonlat(self, XLon, YLat, level_heights, range_mode=None, blind_method="mask"):
        fillvalue = -999.0
        GridLon, GridLat = np.meshgrid(XLon, YLat, indexing="ij")
        proj = self._get_local_projection()
        GridX, GridY = proj(GridLon, GridLat, inverse=False)
        level_heights = np.asarray(level_heights, dtype=np.float64)
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=fillvalue, range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, _, _ = self.vol
        GridV = get_CAPPI_3d(
            vol_azimuth,
            vol_range,
            fix_elevation,
            vol_value,
            radar_height,
            GridX.astype(np.float64),
            GridY.astype(np.float64),
            level_heights,
            fillvalue,
            self.effective_earth_radius,
            blind_method,
        )
        return range_mode, fillvalue, level_heights, GridV

    def _set_product_axes(self, coordinates, *replaced):
        """Check every shared axis before changing any product coordinates."""
        resized = []
        for axis, values in coordinates.items():
            if axis not in self.product.coords or np.array_equal(self.product.coords[axis].values, values):
                continue
            for name, field in self.product.variables.items():
                if name != axis and name not in replaced and axis in field.dims:
                    raise ValueError(f"Cannot change {axis} shared with {name}. Use the same grid.")
            if len(values) != self.product.sizes[axis]:
                resized.append(axis)
        if resized:
            # Only the products being recomputed depend on these dimensions.
            self.product = self.product.drop_dims(resized).assign_coords(coordinates)
            return
        for axis, values in coordinates.items():
            self.product.coords[axis] = values

    def add_product_CR_xy(self, XRange, YRange, range_mode=None):
        """
        Compute composite reflectivity on a Cartesian grid.
        :param XRange: np.ndarray, 1d, units:meters
        :param YRange: np.ndarray, 1d, units:meters
        :return:
        """
        self._require_altitude()
        GridX, GridY = np.meshgrid(XRange, YRange, indexing="ij")
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=-999., range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height,\
        radar_lon_0, radar_lat_0 = self.vol
        fillvalue = -999.
        GridV = get_CR_xy(vol_azimuth, vol_range, fix_elevation, vol_value,\
                          radar_height, GridX.astype(np.float64), GridY.astype(np.float64), -999.,
                          self.effective_earth_radius)
        product_name = self._product_name("CR", range_mode)
        self._set_product_axes({"x_cr": XRange, "y_cr": YRange}, product_name)
        self.product[product_name] = (('x_cr', 'y_cr'), np.where(GridV==fillvalue, np.nan, GridV))
        self.product.coords["x_cr"].attrs = {'units': 'meters',
                                            'standard_name': 'CR_product_x_axis ',
                                            'long_name': 'east_distance_from_radar',
                                            'axis': 'xy_coordinate',
                                            'comment': 'Distance from radar in east'}
        self.product.coords["y_cr"].attrs = {'units': 'meters',
                                             'standard_name': 'CR_product_y_axis ',
                                             'long_name': 'north_distance_from_radar',
                                             'axis': 'xy_coordinate',
                                             'comment': 'Distance from radar in north'}
        self.product[product_name].attrs = {'units': 'dBZ',
                                    'standard_name': 'Composite_reflectivity_factor',
                                    'long_name': 'Composite_reflectivity_factor',
                                    'axis': 'xy_coordinate',
                                    'comment': 'Maximum reflectance of all level',}

    def add_product_CAPPI_xy(self, XRange, YRange, level_height, range_mode=None):
        """
        Compute a CAPPI product on a Cartesian grid.
        :param XRange: np.ndarray, 1d, units:meters
        :param YRange: np.ndarray, 1d, units:meters
        :param level_height: target height, units: meters
        :return:
        """
        self._require_altitude()
        GridX, GridY = np.meshgrid(XRange, YRange, indexing="ij")
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=-999., range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, \
        radar_lon_0, radar_lat_0 = self.vol
        fillvalue = -999.
        GridV = get_CAPPI_xy(vol_azimuth, vol_range, fix_elevation, vol_value, radar_height,
                             GridX.astype(np.float64), GridY.astype(np.float64), level_height, fillvalue,
                             self.effective_earth_radius)
        product_name = self._product_name("CAPPI_%d" % level_height, range_mode)
        self._set_product_axes({"x_cappi_%d"%level_height: XRange, "y_cappi_%d"%level_height: YRange}, product_name)
        self.product[product_name] = (("x_cappi_%d"%level_height, "y_cappi_%d"%level_height),
                                      np.where(GridV==fillvalue, np.nan, GridV))
        self.product.coords["x_cappi_%d"%level_height].attrs = {'units': 'meters',
                                             'standard_name': 'CAPPI_product_x_axis ',
                                             'long_name': 'east_distance_from_radar',
                                             'axis': 'xy_coordinate',
                                             'comment': 'Distance from radar in east'}
        self.product.coords["y_cappi_%d"%level_height].attrs = {'units': 'meters',
                                             'standard_name': 'CAPPI_product_y_axis ',
                                             'long_name': 'north_distance_from_radar',
                                             'axis': 'xy_coordinate',
                                             'comment': 'Distance from radar in north'}
        self.product[product_name].attrs = {'units': 'dBZ',
                                'standard_name': 'Constant_altitude_plan_position_indicator',
                                'long_name': 'Constant_altitude_plan_position_indicator',
                                'axis': 'xy_coordinate',
                                'comment': 'CAPPI of level %d m.'%level_height, }

    def add_product_CAPPI_3d_xy(self, XRange, YRange, level_heights, range_mode=None):
        """
        Compute a 3D CAPPI volume on a Cartesian grid.
        :param XRange: np.ndarray, 1d, units:meters
        :param YRange: np.ndarray, 1d, units:meters
        :param level_heights: np.ndarray, 1d, units:meters
        :return:
        """
        self._require_altitude()
        GridX, GridY = np.meshgrid(XRange, YRange, indexing="ij")
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=-999., range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, \
        radar_lon_0, radar_lat_0 = self.vol
        fillvalue = -999.
        level_heights = np.asarray(level_heights, dtype=np.float64)
        GridV = get_CAPPI_3d(
            vol_azimuth,
            vol_range,
            fix_elevation,
            vol_value,
            radar_height,
            GridX.astype(np.float64),
            GridY.astype(np.float64),
            level_heights,
            fillvalue,
            self.effective_earth_radius,
        )
        product_name = self._product_name("CAPPI_3D", range_mode)
        self._set_product_axes({"z_cappi": level_heights, "x_cappi_3d": XRange, "y_cappi_3d": YRange}, product_name)
        self.product[product_name] = (
            ("z_cappi", "x_cappi_3d", "y_cappi_3d"),
            np.where(GridV == fillvalue, np.nan, GridV),
        )
        self.product.coords["z_cappi"].attrs = {
            'units': 'meters',
            'standard_name': 'CAPPI_product_z_axis ',
            'long_name': 'height_above_mean_sea_level',
            'axis': 'z_coordinate',
        }
        self.product.coords["x_cappi_3d"].attrs = {
            'units': 'meters',
            'standard_name': 'CAPPI_product_x_axis ',
            'long_name': 'east_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in east',
        }
        self.product.coords["y_cappi_3d"].attrs = {
            'units': 'meters',
            'standard_name': 'CAPPI_product_y_axis ',
            'long_name': 'north_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in north',
        }
        self.product[product_name].attrs = {
            'units': 'dBZ',
            'standard_name': 'Constant_altitude_plan_position_indicator',
            'long_name': '3D_constant_altitude_plan_position_indicator',
            'axis': 'xyz_coordinate',
            'comment': '3D CAPPI volume for the current radar',
        }

    def add_product_VIL_xy(
        self,
        XRange,
        YRange,
        level_heights,
        range_mode=None,
        blind_method="mask",
        min_dbz=18.0,
        max_dbz_cap=56.0,
    ):
        """Compute single-radar VIL on a Cartesian grid."""
        range_mode, fillvalue, level_heights, GridV = self._grid_reflectivity_volume_xy(
            XRange,
            YRange,
            level_heights,
            range_mode=range_mode,
            blind_method=blind_method,
        )
        product_name = self._product_name("VIL", range_mode)
        self._set_product_axes({"x_vil": XRange, "y_vil": YRange}, product_name)
        self.product[product_name] = (
            ("x_vil", "y_vil"),
            derive_vil(GridV, level_heights, fillvalue=fillvalue, min_dbz=min_dbz, max_dbz_cap=max_dbz_cap),
        )
        self.product.coords["x_vil"].attrs = {
            'units': 'meters',
            'standard_name': 'VIL_product_x_axis ',
            'long_name': 'east_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in east',
        }
        self.product.coords["y_vil"].attrs = {
            'units': 'meters',
            'standard_name': 'VIL_product_y_axis ',
            'long_name': 'north_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in north',
        }
        self.product[product_name].attrs = {
            'units': 'kg m-2',
            'standard_name': 'Vertically_integrated_liquid_water',
            'long_name': 'Vertically_integrated_liquid_water',
            'axis': 'xy_coordinate',
            'source_levels': json.dumps(level_heights.tolist()),
            'min_dbz': float(min_dbz),
            'max_dbz_cap': float(max_dbz_cap),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["VIL"], ensure_ascii=False),
        }

    def add_product_ET_xy(
        self,
        XRange,
        YRange,
        level_heights,
        range_mode=None,
        blind_method="mask",
        threshold_dbz=18.0,
    ):
        """Compute single-radar echo-top height on a Cartesian grid."""
        range_mode, fillvalue, level_heights, GridV = self._grid_reflectivity_volume_xy(
            XRange,
            YRange,
            level_heights,
            range_mode=range_mode,
            blind_method=blind_method,
        )
        et_value, et_topped = derive_et(
            GridV,
            level_heights,
            fillvalue=fillvalue,
            threshold_dbz=threshold_dbz,
            return_topped=True,
        )
        product_name = self._product_name("ET", range_mode)
        topped_name = self._product_name("ET_TOPPED", range_mode)
        self._set_product_axes({"x_et": XRange, "y_et": YRange}, product_name, topped_name)
        self.product[product_name] = (("x_et", "y_et"), et_value)
        self.product[topped_name] = (("x_et", "y_et"), np.asarray(et_topped, dtype=np.uint8))
        self.product.coords["x_et"].attrs = {
            'units': 'meters',
            'standard_name': 'ET_product_x_axis ',
            'long_name': 'east_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in east',
        }
        self.product.coords["y_et"].attrs = {
            'units': 'meters',
            'standard_name': 'ET_product_y_axis ',
            'long_name': 'north_distance_from_radar',
            'axis': 'xy_coordinate',
            'comment': 'Distance from radar in north',
        }
        self.product[product_name].attrs = {
            'units': 'meters',
            'standard_name': 'Echo_top_height',
            'long_name': 'Echo_top_height',
            'axis': 'xy_coordinate',
            'source_levels': json.dumps(level_heights.tolist()),
            'threshold_dbz': float(threshold_dbz),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["ET"], ensure_ascii=False),
        }
        self.product[topped_name].attrs = {
            'units': '1',
            'standard_name': 'Echo_top_topped_flag',
            'long_name': 'Echo_top_topped_flag',
            'axis': 'xy_coordinate',
            'flag_values': np.array([0, 1], dtype=np.uint8),
            'flag_meanings': 'resolved topped_at_highest_sampled_level',
            'source_levels': json.dumps(level_heights.tolist()),
            'threshold_dbz': float(threshold_dbz),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["ET"], ensure_ascii=False),
        }

    def add_product_VWP(self, sweeps=None, field_name=None, range_mode="aligned", **kwargs):
        """
        Compute and store a vertical wind profile product derived from VAD.
        """
        profile = self.retrieve_vwp(
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )
        self.product.coords["z_vwp"] = np.asarray(profile["height"].values, dtype=np.float64)
        self.product["VWP_u"] = (("z_vwp",), np.asarray(profile["u"].values, dtype=np.float64))
        self.product["VWP_v"] = (("z_vwp",), np.asarray(profile["v"].values, dtype=np.float64))
        self.product["VWP_speed"] = (("z_vwp",), np.asarray(profile["wind_speed"].values, dtype=np.float64))
        self.product["VWP_direction"] = (("z_vwp",), np.asarray(profile["wind_direction"].values, dtype=np.float64))
        self.product["VWP_sample_count"] = (("z_vwp",), np.asarray(profile["sample_count"].values, dtype=np.int32))
        self.product["VWP_fit_rmse"] = (("z_vwp",), np.asarray(profile["fit_rmse"].values, dtype=np.float64))
        self.product.coords["z_vwp"].attrs = dict(profile["height"].attrs)
        self.product["VWP_u"].attrs = dict(profile["u"].attrs)
        self.product["VWP_v"].attrs = dict(profile["v"].attrs)
        self.product["VWP_speed"].attrs = dict(profile["wind_speed"].attrs)
        self.product["VWP_direction"].attrs = dict(profile["wind_direction"].attrs)
        self.product["VWP_sample_count"].attrs = dict(profile["sample_count"].attrs)
        self.product["VWP_fit_rmse"].attrs = dict(profile["fit_rmse"].attrs)
        for variable in ("VWP_u", "VWP_v", "VWP_speed", "VWP_direction", "VWP_sample_count", "VWP_fit_rmse"):
            self.product[variable].attrs["source_profile"] = "VWP"
            self.product[variable].attrs["references"] = profile.attrs.get("references", "[]")
        self.product.attrs["VWP_config"] = json.dumps(
            {
                "method": "VWP",
                "range_mode": range_mode,
                "velocity_field_used_by_sweep": profile.attrs.get("velocity_field_used_by_sweep", "{}"),
            },
            ensure_ascii=False,
            sort_keys=True,
        )
        return profile

    def add_product_WIND_VOLUME_xy(
        self,
        XRange,
        YRange,
        level_heights,
        sweeps=None,
        field_name=None,
        range_mode="aligned",
        **kwargs
    ):
        """
        Compute and store a gridded 3-D horizontal wind volume on a Cartesian grid.
        """
        volume = self.retrieve_wind_volume_xy(
            XRange=XRange,
            YRange=YRange,
            level_heights=level_heights,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )
        return self._store_wind_volume(volume, range_mode, "xy")

    def add_product_WIND_VOLUME_lonlat(
        self,
        XLon,
        YLat,
        level_heights,
        sweeps=None,
        field_name=None,
        range_mode="aligned",
        **kwargs
    ):
        """
        Compute and store a gridded 3-D horizontal wind volume on a lon/lat grid.
        """
        volume = self.retrieve_wind_volume_lonlat(
            XLon=XLon,
            YLat=YLat,
            level_heights=level_heights,
            sweeps=sweeps,
            field_name=field_name,
            range_mode=range_mode,
            **kwargs
        )
        return self._store_wind_volume(volume, range_mode, "lonlat")

    def _store_wind_volume(self, volume, range_mode, grid):
        """Validate all shared axes before updating any wind product."""
        prefix = "WIND_VOLUME" if grid == "xy" else "WIND_VOLUME_geo"
        axes = volume["u"].dims
        sources = (
            "u", "v", "wind_speed", "wind_direction", "fit_rmse", "valid_count",
            "source_sweep_count", "neighbor_count", "effective_vertical_support",
            "sweep_spread_m", "quality_score", "quality_flag",
        )
        variable_map = {
            self._product_name(prefix + "_" + name.removeprefix("wind_"), range_mode): name
            for name in sources
        }
        self._set_product_axes(
            {axis: np.asarray(volume[axis].values, dtype=np.float64) for axis in axes}, *variable_map
        )
        for target_name, source_name in variable_map.items():
            self.product[target_name] = (axes, np.asarray(volume[source_name].values))
            self.product[target_name].attrs = dict(volume[source_name].attrs)
            self.product[target_name].attrs["source_volume"] = prefix
            self.product[target_name].attrs["range_mode"] = range_mode
            self.product[target_name].attrs["references"] = volume.attrs.get("references", "[]")
        for axis in axes:
            self.product.coords[axis].attrs = dict(volume[axis].attrs)
        self.product.attrs[prefix + "_config"] = json.dumps(
            {
                "method": volume.attrs.get("method", "single_radar_horizontal_wind_volume"),
                "source_method": volume.attrs.get("source_method", "VVP"),
                "range_mode": range_mode,
                "grid_definition": grid,
                "selection_mode": volume.attrs.get("selection_mode", "auto"),
                "selected_sweeps": volume.attrs.get("selected_sweeps", "[]"),
                "workers_used": volume.attrs.get("workers_used", 1),
                "parallel_mode": volume.attrs.get("parallel_mode", "serial"),
                "velocity_field_used_by_sweep": volume.attrs.get("velocity_field_used_by_sweep", "{}"),
            },
            ensure_ascii=False,
            sort_keys=True,
        )
        return volume

    def add_product_CR_lonlat(self, XLon, YLat, range_mode=None):
        """
        Compute composite reflectivity on a longitude/latitude grid.
        :param XLon:np.ndarray, 1d, units:degree
        :param YLat:np.ndarray, 1d, units:degree
        :return:
        """
        fillvalue = -999.
        GridLon, GridLat = np.meshgrid(XLon, YLat, indexing="ij")
        proj = self._get_local_projection()
        GridX, GridY = proj(GridLon, GridLat, inverse=False)
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=fillvalue, range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, \
        radar_lon_0, radar_lat_0 = self.vol
        GridV = get_CR_xy(vol_azimuth, vol_range, fix_elevation, vol_value, \
                          radar_height, GridX.astype(np.float64), GridY.astype(np.float64), -999.,
                          self.effective_earth_radius)
        product_name = self._product_name("CR_geo", range_mode)
        self._set_product_axes({"lon_cr": XLon, "lat_cr": YLat}, product_name)
        self.product[product_name] = (('lon_cr', 'lat_cr'), np.where(GridV == fillvalue, np.nan, GridV))
        self.product.coords["lon_cr"].attrs = {'units': 'degrees',
                                             'standard_name': 'CR_product_lon_axis ',
                                             'long_name': 'longitude_cr',
                                             'axis': 'lonlat_coordinate'}
        self.product.coords["lat_cr"].attrs = {'units': 'degrees',
                                             'standard_name': 'CR_product_lat_axis ',
                                             'long_name': 'latitude_cr',
                                             'axis': 'lonlat_coordinate'}
        self.product[product_name].attrs = {'units': 'dBZ',
                                    'standard_name': 'Composite_reflectivity_factor_lonlat_grid',
                                    'long_name': 'Composite_reflectivity_factor',
                                    'axis': 'lonlat_coordinate',
                                    'comment': 'Maximum reflectance of all level', }

    def add_product_CAPPI_lonlat(self, XLon, YLat, level_height, range_mode=None):
        """
        Compute CAPPI on a longitude/latitude grid.
        :param XLon:np.ndarray, 1d, units:degrees
        :param YLat:np.ndarray, 1d, units:degrees
        :param level_height: target height, units: meters
        :return:
        """
        fillvalue = -999.
        GridLon, GridLat = np.meshgrid(XLon, YLat, indexing="ij")
        proj = self._get_local_projection()
        GridX, GridY = proj(GridLon, GridLat, inverse=False)
        range_mode = self._resolve_field_range_mode("dBZ", range_mode=range_mode)
        self.get_vol_data(field_name="dBZ", fillvalue=fillvalue, range_mode=range_mode)
        vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, \
        radar_lon_0, radar_lat_0 = self.vol
        GridV = get_CAPPI_xy(vol_azimuth, vol_range, fix_elevation, vol_value, radar_height,
                             GridX.astype(np.float64), GridY.astype(np.float64), level_height, fillvalue,
                             self.effective_earth_radius)
        product_name = self._product_name("CAPPI_geo_%d" % level_height, range_mode)
        self._set_product_axes({"lon_cappi_%d" % level_height: XLon, "lat_cappi_%d" % level_height: YLat}, product_name)
        self.product[product_name] = (("lon_cappi_%d" % level_height, "lat_cappi_%d" % level_height),
                                      np.where(GridV == fillvalue, np.nan, GridV))
        self.product.coords["lon_cappi_%d" % level_height].attrs = {'units': 'degrees',
                                                                  'standard_name': 'CAPPI_product_lon_axis ',
                                                                  'long_name': 'longitude_CAPPI',
                                                                  'axis': 'lonlat_coordinate',}
        self.product.coords["lat_cappi_%d" % level_height].attrs = {'units': 'degrees',
                                                                  'standard_name': 'CAPPI_product_lat_axis ',
                                                                  'long_name': 'latitude_CAPPI',
                                                                  'axis': 'lonlat_coordinate',}
        self.product[product_name].attrs = {'units': 'dBZ',
                                            'standard_name': 'Constant_altitude_plan_position_indicator',
                                            'long_name': 'Constant_altitude_plan_position_indicator',
                                            'axis': 'lonlat_coordinate',
                                            'comment': 'CAPPI of level %d m' % level_height, }

    def add_product_VIL_lonlat(
        self,
        XLon,
        YLat,
        level_heights,
        range_mode=None,
        blind_method="mask",
        min_dbz=18.0,
        max_dbz_cap=56.0,
    ):
        """Compute single-radar VIL on a longitude/latitude grid."""
        range_mode, fillvalue, level_heights, GridV = self._grid_reflectivity_volume_lonlat(
            XLon,
            YLat,
            level_heights,
            range_mode=range_mode,
            blind_method=blind_method,
        )
        product_name = self._product_name("VIL_geo", range_mode)
        self._set_product_axes({"lon_vil": XLon, "lat_vil": YLat}, product_name)
        self.product[product_name] = (
            ("lon_vil", "lat_vil"),
            derive_vil(GridV, level_heights, fillvalue=fillvalue, min_dbz=min_dbz, max_dbz_cap=max_dbz_cap),
        )
        self.product.coords["lon_vil"].attrs = {
            'units': 'degrees',
            'standard_name': 'VIL_product_lon_axis ',
            'long_name': 'longitude_vil',
            'axis': 'lonlat_coordinate',
        }
        self.product.coords["lat_vil"].attrs = {
            'units': 'degrees',
            'standard_name': 'VIL_product_lat_axis ',
            'long_name': 'latitude_vil',
            'axis': 'lonlat_coordinate',
        }
        self.product[product_name].attrs = {
            'units': 'kg m-2',
            'standard_name': 'Vertically_integrated_liquid_water_lonlat_grid',
            'long_name': 'Vertically_integrated_liquid_water',
            'axis': 'lonlat_coordinate',
            'source_levels': json.dumps(level_heights.tolist()),
            'min_dbz': float(min_dbz),
            'max_dbz_cap': float(max_dbz_cap),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["VIL"], ensure_ascii=False),
        }

    def add_product_ET_lonlat(
        self,
        XLon,
        YLat,
        level_heights,
        range_mode=None,
        blind_method="mask",
        threshold_dbz=18.0,
    ):
        """Compute single-radar echo-top height on a longitude/latitude grid."""
        range_mode, fillvalue, level_heights, GridV = self._grid_reflectivity_volume_lonlat(
            XLon,
            YLat,
            level_heights,
            range_mode=range_mode,
            blind_method=blind_method,
        )
        et_value, et_topped = derive_et(
            GridV,
            level_heights,
            fillvalue=fillvalue,
            threshold_dbz=threshold_dbz,
            return_topped=True,
        )
        product_name = self._product_name("ET_geo", range_mode)
        topped_name = self._product_name("ET_TOPPED_geo", range_mode)
        self._set_product_axes({"lon_et": XLon, "lat_et": YLat}, product_name, topped_name)
        self.product[product_name] = (("lon_et", "lat_et"), et_value)
        self.product[topped_name] = (("lon_et", "lat_et"), np.asarray(et_topped, dtype=np.uint8))
        self.product.coords["lon_et"].attrs = {
            'units': 'degrees',
            'standard_name': 'ET_product_lon_axis ',
            'long_name': 'longitude_et',
            'axis': 'lonlat_coordinate',
        }
        self.product.coords["lat_et"].attrs = {
            'units': 'degrees',
            'standard_name': 'ET_product_lat_axis ',
            'long_name': 'latitude_et',
            'axis': 'lonlat_coordinate',
        }
        self.product[product_name].attrs = {
            'units': 'meters',
            'standard_name': 'Echo_top_height_lonlat_grid',
            'long_name': 'Echo_top_height',
            'axis': 'lonlat_coordinate',
            'source_levels': json.dumps(level_heights.tolist()),
            'threshold_dbz': float(threshold_dbz),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["ET"], ensure_ascii=False),
        }
        self.product[topped_name].attrs = {
            'units': '1',
            'standard_name': 'Echo_top_topped_flag_lonlat_grid',
            'long_name': 'Echo_top_topped_flag',
            'axis': 'lonlat_coordinate',
            'flag_values': np.array([0, 1], dtype=np.uint8),
            'flag_meanings': 'resolved topped_at_highest_sampled_level',
            'source_levels': json.dumps(level_heights.tolist()),
            'threshold_dbz': float(threshold_dbz),
            'references': json.dumps(PRODUCT_REFERENCE_NOTES["ET"], ensure_ascii=False),
        }

    def get_vol_data(self, field_name="dBZ", fillvalue=-999., range_mode=None, max_range_km=None):
        """
        Prepare azimuth-sorted volume data used by Cartesian products.
        :return:
        """
        range_mode = self._resolve_field_range_mode(field_name, range_mode=range_mode)
        max_range_km = None if max_range_km is None else float(max_range_km)
        cache_key = (field_name, float(fillvalue), range_mode, max_range_km)
        if cache_key in self._vol_cache:
            self.vol = self._vol_cache[cache_key]
            return
        sweep_order = self._fixed_angle_sort_index
        fixed_elevation = self.scan_info["fixed_angle"].values[sweep_order]
        vol_azimuth = []
        vol_range = []
        vol_value = []
        for sweep in sweep_order:
            azimuth, ranges, values = self._extract_sweep_volume(
                sweep,
                field_name,
                range_mode=range_mode,
                max_range_km=max_range_km,
            )
            vol_azimuth.append(azimuth)
            vol_range.append(ranges)
            # _extract_sweep_volume already returns a sorted float64 copy.
            np.copyto(values, fillvalue, where=np.isnan(values))
            vol_value.append(values)
        radar_height = float(self.scan_info["altitude"].values)
        radar_lon_0 = float(self.scan_info["longitude"].values)
        radar_lat_0 = float(self.scan_info["latitude"].values)
        self.vol = vol_azimuth, vol_range, fixed_elevation.astype(np.float64), vol_value, radar_height, radar_lon_0, radar_lat_0
        self._vol_cache[cache_key] = self.vol

    def get_RHI_data(self, az, field_name="dBZ", range_mode=None):
        """
        Extract an RHI-style vertical cross-section at the nearest azimuth.
        :param az:
        :param field_name:
        :return:
        """
        section = self.extract_rhi(azimuth=az, field_name=field_name, range_mode=range_mode)
        values = _legacy_section_values(section, field_name)
        mesh_rhi = []
        mesh_range = []
        mesh_z = []
        if section.attrs.get("scan_type") == "rhi":
            for idx in range(section.sizes["sweep"]):
                mesh_rhi.append(values[idx].reshape(1, -1))
                mesh_range.append(np.asarray(section["distance_ground"].isel(sweep=idx).values, dtype=np.float64).reshape(1, -1))
                mesh_z.append(np.asarray(section["z"].isel(sweep=idx).values, dtype=np.float64).reshape(1, -1))
            return mesh_range, mesh_z, mesh_rhi

        radar_altitude = float(np.asarray(self.scan_info.altitude.values))
        for idx in range(section.sizes["sweep"]):
            source_sweep = int(section["source_sweep"].values[idx])
            ranges = np.asarray(section["range"].isel(sweep=idx).values, dtype=np.float64)
            azimuth = np.asarray(section["azimuth"].isel(sweep=idx).values[0], dtype=np.float64)
            elevation = np.asarray(section["elevation"].isel(sweep=idx).values[0], dtype=np.float64)
            beam_width = float(self.scan_info.beam_width.values[source_sweep])
            x_coords, y_coords, z_coords = antenna_vectors_to_cartesian_rhi(
                ranges,
                np.asarray([azimuth], dtype=np.float64),
                np.asarray([elevation], dtype=np.float64),
                radar_altitude,
                BeamWidth=beam_width,
                effective_earth_radius=self.effective_earth_radius,
            )
            mesh_range.append(np.sqrt(x_coords ** 2 + y_coords ** 2))
            mesh_z.append(z_coords)
            mesh_rhi.append(values[idx].reshape(1, -1))
        return mesh_range, mesh_z, mesh_rhi

    def get_vcs_data(self, start_point, end_point, field_name, range_mode=None):
        """
        Extract a vertical cross-section along a Cartesian line segment.
        :param start_point:
        :param end_point:
        :param field_name:
        :return:
        """
        section = self.extract_section(
            start_point,
            end_point,
            field_name=field_name,
            point_units="m",
            interpolation="linear",
            range_mode=range_mode,
        )
        values = _legacy_section_values(section, field_name)
        mesh_xy = []
        mesh_z = []
        mesh_vcs = []
        radar_altitude = float(np.asarray(self.scan_info.altitude.values))
        for idx in range(section.sizes["sweep"]):
            source_sweep = int(section["source_sweep"].values[idx])
            beam_width = float(self.scan_info.beam_width.values[source_sweep])
            distance = np.asarray(section["distance"].values, dtype=np.float64)
            azimuth = np.asarray(section["azimuth"].isel(sweep=idx).values, dtype=np.float64)
            ranges = np.asarray(section["range"].isel(sweep=idx).values, dtype=np.float64)
            elevation = np.asarray(section["elevation"].isel(sweep=idx).values, dtype=np.float64)
            _, _, z_coords = antenna_vectors_to_cartesian_vcs(
                ranges,
                azimuth,
                elevation,
                radar_altitude,
                BeamWidth=beam_width,
                effective_earth_radius=self.effective_earth_radius,
            )
            mesh_xy.append(np.stack([distance, distance], axis=0))
            mesh_z.append(z_coords)
            mesh_vcs.append(values[idx].reshape(1, -1))
        return mesh_xy, mesh_z, mesh_vcs


def grid_3d_network_xy(
    radars,
    XRange,
    YRange,
    level_heights,
    field_name="dBZ",
    fillvalue=-999.,
    lon_0=None,
    lat_0=None,
    range_mode=None,
):
    """
    Compute a 3D multi-radar CAPPI network on a shared Cartesian grid.
    Radar values are combined using maximum-value compositing.
    """
    if not radars:
        raise ValueError("radars must contain at least one PRD instance.")

    XRange = np.asarray(XRange, dtype=np.float64)
    YRange = np.asarray(YRange, dtype=np.float64)
    level_heights = np.asarray(level_heights, dtype=np.float64)

    from ..io.util import _require_site_coordinates

    for radar in radars:
        _require_site_coordinates(radar)
    radar_lons = np.array([float(radar.scan_info["longitude"].values) for radar in radars], dtype=np.float64)
    radar_lats = np.array([float(radar.scan_info["latitude"].values) for radar in radars], dtype=np.float64)
    if lon_0 is None:
        lon_0 = float(np.mean(radar_lons))
    if lat_0 is None:
        lat_0 = float(np.mean(radar_lats))

    proj = pyproj.Proj({"proj": "aeqd", "lon_0": lon_0, "lat_0": lat_0})
    GridX, GridY = np.meshgrid(XRange, YRange, indexing="ij")

    vol_azimuth = []
    vol_range = []
    fix_elevation = []
    vol_value = []
    radar_x = np.empty(len(radars), dtype=np.float64)
    radar_y = np.empty(len(radars), dtype=np.float64)
    radar_height = np.empty(len(radars), dtype=np.float64)
    radar_effective_earth_radius = []

    for iradar, radar in enumerate(radars):
        effective_range_mode = radar._resolve_field_range_mode(field_name, range_mode=range_mode)
        radar.get_vol_data(field_name=field_name, fillvalue=fillvalue, range_mode=effective_range_mode)
        radar_vol_azimuth, radar_vol_range, radar_fix_elevation, radar_vol_value, \
        radar_height_value, radar_lon, radar_lat = radar.vol
        radar_x[iradar], radar_y[iradar] = proj(radar_lon, radar_lat, inverse=False)
        radar_height[iradar] = radar_height_value
        radar_effective_earth_radius.append(getattr(radar, "effective_earth_radius", None))
        vol_azimuth.append(radar_vol_azimuth)
        vol_range.append(radar_vol_range)
        fix_elevation.append(radar_fix_elevation)
        vol_value.append(radar_vol_value)

    GridV = get_mosaic_CAPPI_3d(
        vol_azimuth,
        vol_range,
        fix_elevation,
        vol_value,
        radar_x,
        radar_y,
        radar_height,
        GridX.astype(np.float64),
        GridY.astype(np.float64),
        level_heights,
        fillvalue,
        radar_effective_earth_radius,
    )

    product = xr.Dataset(coords={"z": level_heights, "x": XRange, "y": YRange})
    product["network_3d"] = (("z", "x", "y"), np.where(GridV == fillvalue, np.nan, GridV))
    product["network_3d"].attrs = {
        "units": "dBZ",
        "long_name": "3D_multi_radar_CAPPI_network",
        "comment": "Maximum-value multi-radar CAPPI mosaic on a shared Cartesian grid",
        "grid_origin_lon": lon_0,
        "grid_origin_lat": lat_0,
        "field_name": field_name,
        "range_mode": radars[0]._resolve_field_range_mode(field_name, range_mode=range_mode),
    }
    return product

class AzimuthSortedPRD:
    """Lightweight azimuth-sorted view of a PRD volume."""

    __slots__ = ("scan_info", "fields", "product", "effective_earth_radius", "metadata", "gate_flags")

    def __init__(self, scan_info=None, fields=None, product=None, effective_earth_radius=None, *,
                 metadata=None, gate_flags=None):
        self.metadata = {} if metadata is None else metadata
        self.gate_flags = {} if gate_flags is None else gate_flags
        self.scan_info = scan_info
        self.fields = [] if fields is None else list(fields)
        self.product = xr.Dataset() if product is None else product
        self.effective_earth_radius = effective_earth_radius

    def get_gate_mask(self, sweep, field_name, code, range_mode=None, sort_by_azimuth=False):
        """Return source flags on the already sorted, aligned view grid."""
        if code not in (0, 1, 2, 4):
            raise ValueError("gate code must be 0, 1, 2 or 4")
        sweep = PRD._sweep_index(self, sweep)
        shape = self.fields[sweep][field_name].shape
        masks = getattr(self, "gate_flags", {}).get(code, {}).get(field_name, {}).get(sweep)
        if not masks:
            return np.zeros(shape, dtype=bool)
        return np.unpackbits(masks["aligned"], axis=1, count=shape[1]).view(bool)

    get_range_folded = PRD.get_range_folded
    get_below_threshold = PRD.get_below_threshold


PRD_AZ = AzimuthSortedPRD
