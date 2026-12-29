# -*- coding: utf-8 -*-
import warnings

import numpy as np
from .BaseDataProtocol.SABProtocol import dtype_sab, record_layout
from ._volume import (
    SAB_FIELDS, SAB_HEADER, decode_prd, merge_gate_flags, native_fields, packed_gate_flags,
    sab_cut, sab_first_gate, sab_records, sab_sweep_bounds,
)
from .util import (
    UnknownStationError, _byte_moment_table, _matched_rays, _nearest_rays, _prepare_for_read,
    _read_all, _reader_stream, _signed_elevation, _station_id, _unpack_from_buf, julian2date as julian2date,
    date2num, get_radar_info, get_radar_sitename, _sab_times, make_time_unit_str,
)
from ..core.NRadar import PRD
from ..configure.pyart_config import get_metadata, get_fillvalue
from ..configure.default_config import CINRAD_field_mapping, _LIGHT_SPEED
from ..core.PyartRadar import Radar


_SAB_HEADER = dtype_sab.RadialHeader()
_GATE_FLAGS = ("below_threshold", "range_folded")


class SABBaseData(object):
    """Decode SA/SB/CB/SC2.0 base data into a lightweight radial structure."""

    def __init__(self, filename, station_lon=None, station_lat=None, station_alt=None):
        """
        :param filename:  radar basedata filename
        :param station_lon:  radar station longitude //units: degree east
        :param station_lat:  radar station latitude //units:degree north
        :param station_alt:  radar station altitude //units: meters
        """
        super(SABBaseData, self).__init__()
        self.filename = filename
        self.station_lon = station_lon
        self.station_lat = station_lat
        self.station_alt = station_alt
        self.fid = _prepare_for_read(self.filename)
        with _reader_stream(self.filename, self.fid):
            self._raw_buf = _read_all(self.fid, "SAB radial payload")
        self.RadialNum, self.nrays = self._determine_radial_record_layout()
        headers = np.ndarray((self.nrays,), SAB_HEADER, buffer=self._raw_buf, strides=(self.RadialNum,))
        self._status = headers["RadialStatus"].astype(int)
        self.sweep_start_ray_index, stops = sab_sweep_bounds(self._status)
        self.sweep_end_ray_index = stops - 1
        self.nsweeps = len(stops)
        self._cuts, layouts = zip(*(sab_cut(headers[start:stop], self.RadialNum)
                                    for start, stop in zip(self.sweep_start_ray_index, stops)))
        self.radial = self._parse_radial(headers, layouts)
        self._azimuth = headers["AZ"] * (180. / 32768.)
        self._elevation = headers["El"] * (180. / 32768.)
        self._julian_date = headers["JulianDate"].astype(int)
        self._msends = headers["mSends"].astype(np.int64)
        self._nyquist = headers["Nyquist"] / 100.
        self._unambiguous_range = headers["URange"] / 10.
        self._scan_time = None
        self._raw_buf = None

    def _determine_radial_record_layout(self):
        """Determine the radial record size and radar family from the raw buffer."""
        if len(self._raw_buf) < 16:
            raise ValueError("SAB file header is truncated.")
        if self._raw_buf[14:16] != b'\x01\x00':
            raise ValueError("File is not a valid SA/SB/CB file.")
        data_len = len(self._raw_buf)
        width, self.Type = record_layout(data_len, self._raw_buf)
        return width, data_len // width

    def _RadialNum_SAB_CB(self):
        """Backward-compatible alias for ``_determine_radial_record_layout``."""
        return self._determine_radial_record_layout()

    def _parse_radial(self, headers, layouts):
        """Keep the public raw reader's editable per-ray dictionaries."""
        radial = []
        buf = memoryview(self._raw_buf)
        for start, end, layout in zip(self.sweep_start_ray_index, self.sweep_end_ray_index, layouts):
            for index in range(start, end + 1):
                pos = index * self.RadialNum
                radial.append(self._parse_radial_single(buf[pos:pos + self.RadialNum], layout, index - start))
        return radial

    def _parse_radial_single(self, radial_buf, layout=None, index=0):
        radial, _ = _unpack_from_buf(radial_buf, 0, _SAB_HEADER)
        if layout is None:
            _, layout = sab_cut(np.frombuffer(radial_buf, SAB_HEADER, 1), len(radial_buf))
        fields = {}
        for name in SAB_FIELDS:
            if name not in layout:
                fields[name] = np.empty(0, dtype=np.float32)
                continue
            offsets, counts = layout[name]
            raw = np.frombuffer(radial_buf, "u1", int(counts[index]), int(offsets[index]))
            scale = 1 if name == "V" and radial["ResolutionOfVelocity"] == 4 else 2
            fields[name] = _byte_moment_table(66 if name == "dBZ" else 129, scale, 2)[raw]
            for code, flag in enumerate(_GATE_FLAGS):
                mask = raw == code
                if mask.any():
                    radial.setdefault(flag, {})[name] = mask
        radial["fields"] = fields
        return radial

    @staticmethod
    def _decode_field(raw, base):
        return _byte_moment_table(2 - 2 * base, 2, 2)[raw]

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        return self._nyquist

    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range in kilometers."""
        return self._unambiguous_range

    def get_scan_time(self):
        """Return the acquisition time for each ray."""
        if self._scan_time is None:
            self._scan_time = _sab_times(self._julian_date, self._msends)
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
        try:
            lat, lon, alt, frequency = get_radar_info(self.filename)
        except UnknownStationError as exc:
            lat = lon = alt = frequency = np.nan
            if None in (self.station_lon, self.station_lat, self.station_alt):
                warnings.warn(
                    f"{exc} SAB contains no site coordinates. Unspecified site values and "
                    "frequency are NaN. Supply station_lon, station_lat and station_alt "
                    "(metres) before using georeferenced data.",
                    UserWarning, stacklevel=2,
                )
        if self.station_lon is not None:
            lon = self.station_lon
        if self.station_lat is not None:
            lat = self.station_lat
        if self.station_alt is not None:
            alt = self.station_alt
        return lat, lon, alt, frequency

    def get_scan_type(self):
        """Return the scan type string."""
        return "ppi"

    def get_sitename(self):
        return get_radar_sitename(self.filename)


class _Volume(SABBaseData):
    """Collect encoded columns for regular combined or paired SAB sweeps."""

    def _parse_radial(self, headers, layouts):
        sweeps = sab_records(self._raw_buf, self.RadialNum, self.sweep_start_ray_index, self._cuts, layouts)
        if sweeps is None:
            return super()._parse_radial(headers, layouts)
        self.columns = sweeps
        return headers


class SAB2NRadar(object):
    """Bridge from raw SAB data to an NRadar object."""

    def __init__(self, SAB):
        self.SAB = SAB
        self._dbz_index_cache = {}
        columns = getattr(SAB, "columns", None)
        if columns is None:
            radial = list(SAB.radial)
            dbz_only = self.get_dbz_idx()
            velocity_only = set(self.get_v_idx())
        else:
            dbz_only = np.flatnonzero(["V" not in sweep for sweep in columns])
            velocity_only = {i for i, sweep in enumerate(columns) if "dBZ" not in sweep}
        cuts = [dict(cut) for cut in SAB._cuts]
        self.dBZ_Res = cuts[0]["GateSizeOfReflectivity"]
        elevations = _signed_elevation(SAB.get_elevation())
        angles = elevations[SAB.sweep_start_ray_index]
        # Only remove reflectivity cuts which actually supplied data to the
        # next Doppler cut. Standalone reflectivity scans retain their grid.
        self.dBZ_index_alone = np.array([i for i in dbz_only if i + 1 in velocity_only
                                        and abs(angles[i + 1] - angles[i]) < 0.5], dtype=np.intp)
        self.v_index_alone = self.dBZ_index_alone + 1
        standalone = np.zeros(SAB.nsweeps, dtype=bool)
        standalone[dbz_only] = True
        self._standalone = np.delete(standalone, self.dBZ_index_alone)
        removed = set(self.dBZ_index_alone)
        unpaired = velocity_only.difference(self.v_index_alone)
        self._field_names = tuple(
            ("dBZ",) if standalone[i] else ("V", "W") if i in unpaired else ("dBZ", "V", "W")
            for i in range(SAB.nsweeps) if i not in removed
        )
        for src, dst in zip(self.dBZ_index_alone, self.v_index_alone):
            for key in ("GateSizeOfReflectivity", "RangeToFirstGateOfRef"):
                cuts[dst][key] = cuts[src][key]
            nearest = _nearest_rays(SAB, src, dst)
            counts = cuts[src].get("GatesNumberOfReflectivityByRay")
            if counts is not None:
                cuts[dst]["GatesNumberOfReflectivityByRay"] = tuple(counts[j] for j in nearest)
            if columns is not None:
                raw, offset, scale = columns[src]["dBZ"]
                columns[dst]["dBZ"] = raw[nearest], offset, scale
            else:
                sources = nearest + SAB.sweep_start_ray_index[src]
                for target, source in enumerate(sources, SAB.sweep_start_ray_index[dst]):
                    fields = dict(radial[target]["fields"], dBZ=radial[source]["fields"]["dBZ"])
                    radial[target] = dict(radial[target], fields=fields)
                    for flag in _GATE_FLAGS:
                        mask = radial[source].get(flag, {}).get("dBZ")
                        if mask is not None:
                            radial[target][flag] = dict(radial[target].get(flag, {}), dBZ=mask)
        self._cuts = tuple(cut for i, cut in enumerate(cuts) if i not in removed)
        keep_mask = np.ones(SAB.nrays, dtype=bool)
        keep_mask[self.get_remove_radial_indices()] = False
        if columns is None:
            self.radial = [iray for iray, keep in zip(radial, keep_mask) if keep]
        else:
            self.radial = SAB.radial[keep_mask]
            columns = [fields for i, fields in enumerate(columns) if i not in removed]
        self._azimuth = self.SAB.get_azimuth()[keep_mask]
        self._elevation = elevations[keep_mask]
        self._julian_date = self.SAB._julian_date[keep_mask]
        self._msends = self.SAB._msends[keep_mask]
        self._nyquist = self.SAB.get_nyquist_velocity()[keep_mask]
        self._unambiguous_range = self.SAB.get_unambiguous_range()[keep_mask]
        self._scan_time = None
        self.nrays = len(self.radial)
        self.nsweeps = self.SAB.nsweeps - self.dBZ_index_alone.size
        status = self.SAB._status[keep_mask]
        self.sweep_start_ray_index = np.where((status == 0) | (status == 3))[0]
        self.sweep_end_ray_index = np.where((status == 2) | (status == 4))[0]
        self.scan_type = self.SAB.get_scan_type()
        self.latitude, self.longitude, self.altitude, self.frequency = \
            self.SAB.get_latitude_longitude_altitude_frequency()
        if columns is None:
            self.bins_per_sweep = self.get_nbins_per_sweep()
        else:
            self.bins_per_sweep = np.array([fields["dBZ" if solo else "V"][0].shape[1]
                                            for fields, solo in zip(columns, self._standalone)])
        if np.any(self.bins_per_sweep <= 0):
            raise ValueError("SAB sweep contains no gate data.")
        self.max_bins = self.bins_per_sweep.max()
        self.range = self.get_range_per_radial(self.max_bins)
        self._ranges = tuple(self.get_range_per_radial(n, i) for i, n in enumerate(self.bins_per_sweep))
        self.azimuth = self.get_azimuth()
        self.elevation = self.get_elevation()
        self.extended_fields = self._build_extended_fields(columns)
        if columns is None:
            self.fields = self._get_fields()
            self.gate_flags = merge_gate_flags([self._ray_flags(i) for i in range(self.nsweeps)])
        else:
            self.fields = self._decode_columns(columns)
        self.sitename = self.SAB.get_sitename()

    def _decode_columns(self, columns):
        aligned = []
        support = [None] * self.nsweeps
        for i, (fields, bins) in enumerate(zip(columns, self.bins_per_sweep)):
            if i not in self.extended_fields.get("dBZ", {}):
                aligned.append(fields)
                continue
            raw, offset, scale = fields["dBZ"]
            target, source = self._get_dbz_resample_index(raw.shape[1], i)
            support[i] = slice(target[0], target[-1] + 1) if target.size else slice(0, 0)
            if target.size and target[0] == 0:
                # The common case needs only a prefix. decode_prd pads the far end.
                dbz = np.take(raw, source, axis=1, mode="clip")
            else:
                # A later first reflectivity gate leaves the leading Doppler bins empty.
                dbz = np.zeros((len(raw), bins), dtype=np.uint8)
                dbz[:, target] = raw[:, source]
            aligned.append(dict(fields, dBZ=(dbz, offset, scale)))

        pending = [[] for _ in columns]

        def collect(sweep, name, raw, present):
            # Each decoder owns one sweep. Merge in file order after all workers finish.
            active = support[sweep] if name == "dBZ" else None
            if active is None:
                packed = packed_gate_flags(raw, (0, 1), present)
            else:
                packed = packed_gate_flags(columns[sweep][name][0], (0, 1))
            for code, bits in packed.items():
                item = {"native": bits}
                if active is not None:
                    # Restrict code 0 to actual observations, excluding padding.
                    mask = np.zeros((len(raw), self.bins_per_sweep[sweep]), dtype=bool)
                    np.equal(raw[:, active], code, out=mask[:, active])
                    item["aligned"] = np.packbits(mask, axis=1)
                pending[sweep].append((name, code, item))

        # Legacy SAB always exposes all three fields, with NaN for absent gates.
        result = decode_prd(aligned, 2, self.bins_per_sweep, names=("dBZ", "V", "W"), collect_flags=collect)
        self.gate_flags = merge_gate_flags(pending)
        return result

    def get_remove_radial_indices(self):
        """Return the radial indices removed after sweep alignment."""
        index_romove = []
        for isweep in self.dBZ_index_alone:
            index_romove.extend(range(self.SAB.sweep_start_ray_index[isweep], \
                                      self.SAB.sweep_end_ray_index[isweep] + 1))
        return index_romove

    def get_reomve_radial_num(self):
        """Backward-compatible alias for ``get_remove_radial_indices``."""
        return self.get_remove_radial_indices()

    def _single_moment_sweeps(self, wanted, excluded):
        result = []
        for i, (start, end) in enumerate(zip(self.SAB.sweep_start_ray_index, self.SAB.sweep_end_ray_index)):
            rays = self.SAB.radial[start:end + 1]
            if any(r["fields"][wanted].size for r in rays) and not any(r["fields"][excluded].size for r in rays):
                result.append(i)
        return np.asarray(result, dtype=np.intp)

    def get_v_idx(self):
        """Return sweep indices that contain Doppler moments without reflectivity."""
        return self._single_moment_sweeps("V", "dBZ")

    def get_dbz_idx(self):
        """Return sweep indices that contain reflectivity without Doppler moments."""
        return self._single_moment_sweeps("dBZ", "V")

    def interp_dBZ(self, field_with_dBZ_num, field_without_dBZ_num):
        """
        Copy reflectivity rays onto the matching Doppler-only sweep by azimuth.
        :param field_with_dBZ_num: source sweep index, 0-based.
        :param field_without_dBZ_num: target sweep index, 0-based.
        """
        assert (field_with_dBZ_num + 1) == field_without_dBZ_num, "check interp sweep!"
        for ind_dbz, ind_v in _matched_rays(self.SAB, field_with_dBZ_num, field_without_dBZ_num):
            self.SAB.radial[ind_v]["fields"]['dBZ'] = self.SAB.radial[ind_dbz]["fields"]['dBZ']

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
            self._scan_time = _sab_times(self._julian_date, self._msends)
        return self._scan_time

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        return self._nyquist

    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range."""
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
        for i, (start, end) in enumerate(zip(self.sweep_start_ray_index, self.sweep_end_ray_index)):
            key = "dBZ" if self._standalone[i] else "V"
            bins.append(max(ray["fields"][key].size for ray in self.radial[start:end + 1]))
        return np.asarray(bins)

    def _range_step(self, sweep):
        group = "Reflectivity" if self._standalone[sweep] else "Doppler"
        return self._cuts[sweep]["GateSizeOf" + group]

    def _range_start(self, sweep):
        group = "Ref" if self._standalone[sweep] else "Dop"
        return sab_first_gate(self._cuts[sweep]["RangeToFirstGateOf" + group], self._range_step(sweep))

    def get_range_per_radial(self, length, sweep=0):
        """Return the retained sweep's gate-center ranges in metres."""
        return self._range_start(sweep) + np.arange(length, dtype=np.float64) * self._range_step(sweep)

    def get_dbz_range_per_radial(self, length, sweep=0):
        """Return reflectivity ranges used for alignment to the Doppler grid."""
        cut = self._cuts[sweep]
        first = sab_first_gate(cut["RangeToFirstGateOfRef"], self._range_start(sweep))
        return first + np.arange(length, dtype=np.float64) * cut["GateSizeOfReflectivity"]

    def _get_fields(self):
        """Assemble the retained fields into dense 2-D arrays."""
        field_keys = tuple(self.radial[0]['fields'].keys())
        fields = {ikey: np.full((self.nrays, self.max_bins), np.nan, dtype=np.float64) for ikey in field_keys}
        sweep = 0
        for iray, radial in enumerate(self.radial):
            if iray > self.sweep_end_ray_index[sweep]:
                sweep += 1
            radial_fields = radial['fields']
            for ikey in field_keys:
                data = radial_fields.get(ikey)
                if data is None or not data.size:
                    continue
                row = fields[ikey][iray]
                if ikey == "dBZ":
                    target, source = self._get_dbz_resample_index(data.size, sweep)
                    row[target] = data[source]
                else:
                    row[:data.size] = data[:self.max_bins]
        return fields

    def _build_extended_fields(self, columns=None):
        # Without an explicit first gate, retain the historical one-spacing
        # origin for native data and the Doppler origin for aligned data.
        def native_range(n, sweep, name):
            cut = self._cuts[sweep]
            step = cut["GateSizeOfReflectivity"]
            first = sab_first_gate(cut["RangeToFirstGateOfRef"], step)
            return first + np.arange(n, dtype=np.float64) * step

        names = [("dBZ",) if "dBZ" in fields else () for fields in self._field_names]
        fields = native_fields(self, columns, 2, native_range, names)
        for i, item in fields.get("dBZ", {}).items():
            item["alignment_start_m"] = float(self.get_dbz_range_per_radial(1, i)[0])
        return fields

    def _ray_flags(self, sweep):
        """Pack the original codes of editable and variable-length rays."""
        bins = self.bins_per_sweep[sweep]
        start, end = self.sweep_start_ray_index[sweep], self.sweep_end_ray_index[sweep]
        rays = self.radial[start:end + 1]
        result = []
        for name in self._field_names[sweep]:
            native = self.extended_fields.get(name, {}).get(sweep)
            width = bins if native is None else native["data"].shape[1]
            for code, flag in enumerate(_GATE_FLAGS):
                mask = np.zeros((len(rays), width), dtype=bool)
                for j, ray in enumerate(rays):
                    row = ray.get(flag, {}).get(name)
                    values = ray["fields"].get(name)
                    if row is not None and values is not None:
                        # Editable raw observations may have been filled or shortened.
                        n = min(len(row), len(values), width)
                        mask[j, :n] = row[:n] & np.isnan(values[:n])
                if not mask.any():
                    continue
                item = {"native": np.packbits(mask, axis=1)}
                if native is not None:
                    aligned = np.zeros((len(mask), bins), dtype=bool)
                    # A short ray ends at its own last gate.
                    for j in np.flatnonzero(mask.any(axis=1)):
                        n = len(rays[j]["fields"][name])
                        target, source = self._get_dbz_resample_index(n, sweep)
                        aligned[j, target] = mask[j, source]
                    item["aligned"] = np.packbits(aligned, axis=1)
                result.append((name, code, item))
        return result

    def _get_dbz_resample_index(self, source_length, sweep=0):
        key = (sweep, source_length)
        cached = self._dbz_index_cache.get(key)
        if cached is not None:
            return cached

        source = self.get_dbz_range_per_radial(source_length, sweep)
        target = self._ranges[sweep]
        right = np.searchsorted(source, target, side="left")
        left = np.clip(right - 1, 0, source_length - 1)
        right = np.clip(right, 0, source_length - 1)
        choose_right = np.abs(source[right] - target) < np.abs(target - source[left])
        nearest = np.where(choose_right, right, left)
        valid = (target >= source[0]) & (target <= source[-1])
        # Cache only the supported gate pairs. Other bins stay NaN.
        indices = (np.flatnonzero(valid), nearest[valid])
        self._dbz_index_cache[key] = indices
        return indices

    def get_nradar_nyquist_speed(self):
        """array shape (nsweeps)"""
        return np.array([self.radial[idx]['Nyquist'] / 100. for idx in self.sweep_start_ray_index])

    def get_NRadar_nyquist_speed(self):
        """Backward-compatible alias for ``get_nradar_nyquist_speed``."""
        return self.get_nradar_nyquist_speed()

    def get_nradar_unambiguous_range(self):
        """array shape (nsweeps)"""
        return np.array([self.radial[idx]['URange'] / 10. for idx in self.sweep_start_ray_index])

    def get_NRadar_unambiguous_range(self):
        """Backward-compatible alias for ``get_nradar_unambiguous_range``."""
        return self.get_nradar_unambiguous_range()

    def get_fixed_angle(self):
        observed = self._elevation[self.sweep_start_ray_index]
        if self.nsweeps == 9:
            fixed_angle = np.array([0.50, 1.45, 2.40, 3.35, 4.30, 6.00, 9.00, 14.6, 19.5])
            if self._cuts[0]["VcpNumber"] == 21:
                fixed_angle[6] = 9.9
        elif self.nsweeps == 14:
            fixed_angle = np.array([0.50, 1.45, 2.40, 3.35, 4.30, 5.25, 6.2, 7.5, 8.7, 10, 12, 14, 16.7, 19.5])
        elif self.nsweeps == 6:
            fixed_angle = np.array([0.50, 1.50, 2.50, 2.50, 3.50, 4.50])
        elif self.nsweeps == 4:
            fixed_angle = np.array([0.50, 2.50, 3.50, 4.50])
        else:
            return observed
        # Nominal VCP tables do not describe below-horizon cuts.
        return np.where(observed < 0, observed, fixed_angle)

    def to_prd(self, effective_earth_radius=None):
        """Build an ``NRadar.PRD`` object from the decoded SAB volume."""
        return PRD(**self._prd_kwargs(effective_earth_radius))

    def _prd_kwargs(self, effective_earth_radius):
        """Detach PRD inputs so one-shot readers can release raw rays before projection."""
        metadata = {"original_container": "CINRAD/SAB", "radar_name": "CINRAD/SA/SB/CB/SC",
                    "sweep_fields": self._field_names, "sab_type": self.SAB.Type,
                    "sab_cuts": self._cuts}
        station_id = _station_id(self.SAB.filename)
        if station_id is not None and self.sitename != "Unknown":
            metadata["site_code"] = f"Z{station_id:04d}"
        return dict(fields=self.fields, scan_type=self.scan_type, time=self.get_scan_time(), \
                          range=self._ranges, azimuth=self.azimuth, elevation=self.elevation, latitude=self.latitude, \
                          longitude=self.longitude, altitude=self.altitude,
                          sweep_start_ray_index=self.sweep_start_ray_index, \
                          sweep_end_ray_index=self.sweep_end_ray_index, fixed_angle=self.get_fixed_angle(), \
                          bins_per_sweep=self.bins_per_sweep, nyquist_velocity=self.get_nradar_nyquist_speed(), \
                          frequency=self.frequency, unambiguous_range=self.get_nradar_unambiguous_range() * 1000, \
                          nrays=self.nrays, nsweeps=self.nsweeps, sitename = self.sitename,
                          pyart_radar=None, effective_earth_radius=effective_earth_radius,
                          extended_fields=self.extended_fields, gate_flags=self.gate_flags,
                          metadata=metadata)

    def ToPRD(self, effective_earth_radius=None):
        """Backward-compatible alias for ``to_prd``."""
        return self.to_prd(effective_earth_radius=effective_earth_radius)

    def to_pyart_radar(self, effective_earth_radius=None, **kwargs):
        """Export the decoded SAB volume through the PRD Py-ART adapter."""
        return self.to_prd(effective_earth_radius=effective_earth_radius).to_pyart_radar(**kwargs)

    def ToPyartRadar(self, effective_earth_radius=None, **kwargs):
        """Backward-compatible alias for ``to_pyart_radar``."""
        return self.to_pyart_radar(effective_earth_radius=effective_earth_radius, **kwargs)

    def _get_instrument_parameters(self):
        """ Return a dictionary containing instrument parameters. """

        # pulse width
        pulse_width = get_metadata('pulse_width')
        pulse_width['data'] = np.array([self.radial[0]["GateSizeOfDoppler"] / _LIGHT_SPEED,], dtype='float32')  # m->sec

        # assume that the parameters in the first ray represent the beam widths,
        # bandwidth and frequency in the entire volume

        wavelength_hz = self.frequency * 10 ** 9

        # radar_beam_width_h
        radar_beam_width_h = get_metadata('radar_beam_width_h')
        radar_beam_width_h['data'] = np.array([1, ], dtype='float32')

        # radar_beam_width_v
        radar_beam_width_v = get_metadata('radar_beam_width_v')
        radar_beam_width_v['data'] = np.array([1, ], dtype='float32')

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
