# -*- coding: utf-8 -*-
import warnings

import numpy as np

from ._volume import native_fields as _native_fields
from .BaseDataProtocol.PAProtocol import dtype_PA
from .util import (
    _prepare_for_read,
    _read_all,
    _read_exact,
    _reader_stream,
    _unpack_from_buf,
    _validate_count,
    julian2date_SEC,
    make_time_unit_str,
    date2num,
)
from ..core.NRadar import PRD
from ..configure.pyart_config import get_metadata, get_fillvalue
from ..configure.default_config import CINRAD_field_mapping
from ..core.PyartRadar import Radar


MAX_PA_BEAMS = 4096
MAX_PA_SWEEPS = 512
MAX_PA_MOMENTS_PER_RADIAL = 64
MAX_PA_MOMENT_DATA_BYTES = 32 * 1024 * 1024
PA_VALID_CODE_MIN = 5
PA_REFLECTIVITY_FIELDS = ("dBT", "dBZ", "Zc")
PA_MOMENT_BIN_DTYPES = {1: "u1", 2: "<u2"}
_PA_DOPPLER_FIELDS = ("V", "Vc", "W", "Wc", "VELSZ")


def _pa_site(site, station_lon=None, station_lat=None, station_alt=None):
    """Resolve the PA site identically for full volumes and header-only reads."""
    lat = site["Latitude"] if station_lat is None else station_lat
    lon = site["Longitude"] if station_lon is None else station_lon
    alt = site["Height"] if station_alt is None else station_alt
    if not -90 <= lat <= 90:
        lat = np.nan
    if not -180 <= lon <= 180:
        lon = np.nan
    if station_alt is None and not 0 <= alt <= 9000:
        alt = np.nan
    if not np.isfinite((lat, lon, alt)).all():
        warnings.warn(
            "PA site coordinates are missing or invalid. Unresolved values are NaN. "
            "Supply station_lon, station_lat and station_alt (metres) for georeferenced data.",
            UserWarning, stacklevel=3,
        )
    return lat, lon, alt


class PABaseData(object):
    """
    解码相控阵天气雷达基数据。
    """

    def __init__(self, filename, station_lon=None, station_lat=None, station_alt=None):
        """
        :param filename:  radar basedata filename
        :param station_lon:  radar station longitude //units: degree east
        :param station_lat:  radar station latitude //units:degree north
        :param station_alt:  radar station altitude //units: meters
        """
        super(PABaseData, self).__init__()
        self.filename = filename
        self.station_lon = station_lon
        self.station_lat = station_lat
        self.station_alt = station_alt
        self.fid = _prepare_for_read(self.filename)  ##对压缩的文件进行解码
        with _reader_stream(self.filename, self.fid):
            self._check_standard_basedata()  ##确定文件是standard文件
            self.header = self._parse_BaseDataHeader()
            self.radial = self._parse_radial()
            self.nrays = len(self.radial)
            self.nsweeps = _validate_count("CutNumber", self.header['TaskConfig']['CutNumber'], minimum=1, maximum=MAX_PA_SWEEPS)
            if self.nrays < self.nsweeps:
                raise ValueError("PA radial count is smaller than the declared sweep count.")
            self.sweep_start_ray_index, self.sweep_end_ray_index = self._build_sweep_indices()

    def _check_standard_basedata(self):
        """
        :param fid: file fid
        :return:
        """
        signature = _read_exact(self.fid, 12, "PA file signature")
        if signature[:4] != b'RSTM' or signature[8:] != b'\x10\x00\x00\x00':
            raise ValueError("Expected a phased-array base data file (RSTM, type 16).")
        self.fid.seek(0, 0)
        return

    def _parse_BaseDataHeader(self):
        BaseDataHeader = {}
        fixed_buf = _read_exact(self.fid, dtype_PA.BeamConfigurationBlockPos, "PA fixed header")  ##读取前面固定头的信息

        BaseDataHeader['GenericHeader'], _ = _unpack_from_buf(fixed_buf, \
                                                              dtype_PA.GenericHeaderBlockPos,
                                                              dtype_PA.BaseDataHeader['GenericHeaderBlock'])
        BaseDataHeader['SiteConfig'], _ = _unpack_from_buf(fixed_buf, \
                                                           dtype_PA.SiteConfigurationBlockPos,
                                                           dtype_PA.BaseDataHeader['SiteConfigurationBlock'])
        BaseDataHeader['TaskConfig'], _ = _unpack_from_buf(fixed_buf,
                                                           dtype_PA.TaskConfigurationBlockPos,
                                                           dtype_PA.BaseDataHeader['TaskConfigurationBlock'])

        beam_count = _validate_count("BeamNumber", BaseDataHeader['TaskConfig']['BeamNumber'], minimum=0, maximum=MAX_PA_BEAMS)
        cut_count = _validate_count("CutNumber", BaseDataHeader['TaskConfig']['CutNumber'], minimum=1, maximum=MAX_PA_SWEEPS)
        beam_buf = _read_exact(
            self.fid,
            dtype_PA.BeamConfigurationBlockSize * beam_count,
            "PA beam configuration block",
        )
        cut_buf = _read_exact(
            self.fid,
            dtype_PA.CutConfigurationBlockSize * cut_count,
            "PA cut configuration block",
        )
        BaseDataHeader["BeamConfig"] = np.frombuffer(beam_buf, dtype_PA.BaseDataHeader['BeamConfigurationBlock'])
        BaseDataHeader['CutConfig'] = np.frombuffer(cut_buf, dtype_PA.BaseDataHeader['CutConfigurationBlock'])
        # The site block contains two integers, not beam widths (CMA 2020,
        # table 2-3). Keep the legacy keys as first-transmit-beam summaries.
        beams = BaseDataHeader["BeamConfig"]
        site = BaseDataHeader["SiteConfig"]
        for alias, key in (("BeamWidthHori", "TxBeamWidthH"), ("BeamWidthVert", "TxBeamWidthV")):
            width = float(beams[key][0]) if beam_count else np.nan
            site[alias] = np.nan if width == -999999. else width
        return BaseDataHeader

    @staticmethod
    def _decode_moment_payload(moment_header, data_buf):
        bin_length = int(moment_header["BinLength"])
        if bin_length not in PA_MOMENT_BIN_DTYPES:
            raise ValueError("PA moment bin length must be 1 or 2 bytes.")

        data_len = _validate_count(
            "PA moment length",
            moment_header["Length"],
            minimum=0,
            maximum=MAX_PA_MOMENT_DATA_BYTES,
        )
        if data_len % bin_length != 0:
            raise ValueError("PA moment payload length does not match the bin length.")

        scale = int(moment_header["Scale"])
        if scale == 0:
            raise ValueError("PA moment scale cannot be zero.")

        raw = np.frombuffer(data_buf, dtype=PA_MOMENT_BIN_DTYPES[bin_length]).astype(np.int32, copy=False)
        decoded = np.where(
            raw >= PA_VALID_CODE_MIN,
            (raw - moment_header["Offset"]) / moment_header["Scale"],
            np.nan,
        )
        return decoded.astype(np.float32, copy=False)

    def _parse_radial(self):
        radial = []
        buf = self.fid.read(dtype_PA.RadialHeaderBlockSize)
        while len(buf) == dtype_PA.RadialHeaderBlockSize:  ##read until EOF
            RadialDict, _ = _unpack_from_buf(buf, 0, dtype_PA.RadialHeader())
            self.MomentNum = _validate_count(
                "PA MomentNumber",
                RadialDict['MomentNumber'],
                minimum=0,
                maximum=MAX_PA_MOMENTS_PER_RADIAL,
            )
            self.LengthOfData = RadialDict['LengthOfData']
            RadialDict['fields'] = self._parse_radial_single()
            if RadialDict["fields"]:
                radial.append(RadialDict)
            buf = self.fid.read(dtype_PA.RadialHeaderBlockSize)
        if buf:
            raise ValueError("PA radial header is truncated.")
        return radial

    def _build_sweep_indices(self):
        """Build sweep start/end indices from explicit PA radial metadata."""
        if not self.radial:
            return np.array([], dtype=np.int32), np.array([], dtype=np.int32)

        # In acquisition order a wide transmit beam may produce several
        # receive elevations at once. Group by cut without sorting within it.
        if self.nsweeps > 1 and self.header["TaskConfig"]["RayOrder"] == 0:
            numbers = {ray["ElevationNumber"] for ray in self.radial}
            if numbers == set(range(1, self.nsweeps + 1)):
                cut_order = {cut: i for i, cut in enumerate(self.header["CutConfig"]["CutIndex"])}
                if cut_order.keys() == numbers:
                    self.radial.sort(key=lambda ray: cut_order[ray["ElevationNumber"]])
                else:
                    self.radial.sort(key=lambda ray: ray["ElevationNumber"])

        elevation_starts = [0]
        state_starts = [0]
        for idx in range(1, self.nrays):
            prev = self.radial[idx - 1]
            curr = self.radial[idx]
            if int(curr["ElevationNumber"]) != int(prev["ElevationNumber"]):
                elevation_starts.append(idx)
            if int(curr["RadialNumber"]) == 1 or int(curr["RadialState"]) in (0, 3):
                state_starts.append(idx)

        elevation_starts = np.asarray(sorted(set(elevation_starts)), dtype=np.int32)
        state_starts = np.asarray(sorted(set(state_starts)), dtype=np.int32)

        if state_starts.size == self.nsweeps:
            starts = state_starts
        elif elevation_starts.size == self.nsweeps:
            starts = elevation_starts
        else:
            raise ValueError(
                "PA sweep segmentation does not match the declared CutNumber: "
                "declared %d, elevation-based %d, state-based %d."
                % (self.nsweeps, elevation_starts.size, state_starts.size)
            )

        ends = np.concatenate((starts[1:] - 1, np.array([self.nrays - 1], dtype=np.int32)))
        self._validate_sweep_layout(starts, ends)
        return starts, ends

    def _validate_sweep_layout(self, starts, ends):
        if starts.size != ends.size:
            raise ValueError("PA sweep start/end index arrays are inconsistent.")
        if starts.size != self.nsweeps:
            raise ValueError("PA sweep count does not match CutNumber.")
        if int(starts[0]) != 0 or int(ends[-1]) != self.nrays - 1:
            raise ValueError("PA sweep boundaries do not cover the full radial sequence.")

        for cut, start, end in zip(self.header["CutConfig"]["CutIndex"], starts, ends):
            if int(end) < int(start):
                raise ValueError("PA sweep contains a negative-length radial segment.")
            segment = self.radial[int(start): int(end) + 1]
            elevation_numbers = {int(radial["ElevationNumber"]) for radial in segment}
            if len(elevation_numbers) != 1:
                raise ValueError("PA sweep contains multiple elevation numbers.")
            if cut > 0 and cut not in elevation_numbers:
                raise ValueError("PA CutIndex disagrees with radial ElevationNumber.")
            radial_numbers = np.array([int(radial["RadialNumber"]) for radial in segment], dtype=np.int32)
            if radial_numbers[0] != 1:
                raise ValueError("PA sweep does not start at radial number 1.")
            if np.any(np.diff(radial_numbers) <= 0):
                raise ValueError("PA radial numbers are not strictly increasing within a sweep.")

    def _parse_radial_single(self):
        radial_var = {}
        size = self.MomentNum * dtype_PA.MomentHeaderBlockSize
        for _ in range(self.MomentNum):
            Mom_buf = _read_exact(self.fid, dtype_PA.MomentHeaderBlockSize, "PA moment header")
            Momheader, _ = _unpack_from_buf(Mom_buf, 0, dtype_PA.RadialData())
            data_len = _validate_count("PA moment length", Momheader['Length'], minimum=0, maximum=MAX_PA_MOMENT_DATA_BYTES)
            size += data_len
            if 0 < self.LengthOfData < size:
                raise ValueError("PA LengthOfData is shorter than its moments.")
            Data_buf = _read_exact(self.fid, data_len, "PA moment payload")
            field_name = dtype_PA.flag2Product.get(int(Momheader['DataType']))
            if field_name is None:
                continue
            if field_name in radial_var and field_name not in ("Flag", "FLAG"):
                raise ValueError(f"PA radial contains duplicate {field_name} moments.")
            # The PA standard marks codes below 5 as special values:
            # 0 below threshold, 1 range-folded, 2 not scanned, 3 unknown,
            # 4 reserved. These values must stay missing after decode.
            radial_var[field_name] = self._decode_moment_payload(Momheader, Data_buf)
        if self.LengthOfData > size:
            raise ValueError("PA LengthOfData is longer than its moments.")
        return radial_var

    def get_nyquist_velocity(self):
        """get nyquist vel per ray
        获取每根径向的不模糊速度
        :return:(nRays)
        """
        return np.concatenate([[nyquist, ] * ray for nyquist, ray in zip(self.header['CutConfig']['NyquistSpeed'], \
                                                                         self.get_rays_per_sweep())], axis=0)

    def get_unambiguous_range(self):
        """
        获取每根径向的不模糊距离
        :return:(nRays)
        """
        return np.concatenate([[nyquist, ] * ray for nyquist, ray in zip(self.header['CutConfig']['MaximumRange'], \
                                                                         self.get_rays_per_sweep())], axis=0)

    def get_scan_time(self):
        """
        获取每根径向的扫描时间
        :return:(nRays)
        """
        return np.array(
            [julian2date_SEC(int(radial["Seconds"]), int(radial["MicroSeconds"])) for radial in self.radial]
        )

    def get_sweep_end_ray_index(self):
        """
        获取每个sweep的结束的index，包含在内
        :return:(nsweep)
        """
        return self.sweep_end_ray_index

    def get_sweep_start_ray_index(self):
        """
        获取每个sweep的开始的index
        :return:(nsweep)
        """
        return self.sweep_start_ray_index

    def get_rays_per_sweep(self):
        """
        获取每个sweep的径向数
        :return:(nsweep)
        """
        return self.sweep_end_ray_index - self.sweep_start_ray_index + 1

    def get_azimuth(self):
        """
        获取每根径向的方位角
        :return:(nRays)
        """
        return np.array([self.radial[iray]['Azimuth'] for iray in range(self.nrays)])

    def get_elevation(self):
        """
        获取每根径向的仰角
        :return: (nRays)
        """
        return np.array([self.radial[iray]['Elevation'] for iray in range(self.nrays)])

    def get_latitude_longitude_altitude_frequency(self):
        """
        获取经纬度高度，雷达频率
        :return:lat, lon, alt, frequency
        """
        site = self.header["SiteConfig"]
        lat, lon, alt = _pa_site(site, self.station_lon, self.station_lat, self.station_alt)
        frequency = site["Frequency"] / 1000. if site["Frequency"] > 0 else np.nan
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


class PA2NRadar(object):
    """到NRadar object 的桥梁"""

    def __init__(self, pa_reader):
        super(PA2NRadar, self).__init__()
        self.pa_reader = pa_reader
        self.radial = list(self.pa_reader.radial)
        self.nrays = len(self.radial)
        self.nsweeps = int(self.pa_reader.header['TaskConfig']['CutNumber'])
        self.scan_type = self.pa_reader.get_scan_type()
        self.latitude, self.longitude, self.altitude, self.frequency = \
            self.pa_reader.get_latitude_longitude_altitude_frequency()
        self.header = self.pa_reader.header
        self.sweep_start_ray_index = np.asarray(self.pa_reader.sweep_start_ray_index, dtype=np.int32)
        self.sweep_end_ray_index = np.asarray(self.pa_reader.sweep_end_ray_index, dtype=np.int32)
        self.rays_per_sweep = self.get_rays_per_sweep()
        self._field_names = [
            sorted({name for row in self.radial[start:end + 1] for name, v in row["fields"].items() if v.size})
            for start, end in zip(self.sweep_start_ray_index, self.sweep_end_ray_index)
        ]
        self._has_doppler = [any(k in _PA_DOPPLER_FIELDS for k in names) for names in self._field_names]
        self.bins_per_sweep = self.get_nbins_per_sweep()
        self._warned_zero_spacing = False
        self.range = self.get_range_per_radial(self.bins_per_sweep.max())
        self._ranges = tuple(self._range_axis(i, n, self._has_doppler[i])
                             for i, n in enumerate(self.bins_per_sweep))
        self.azimuth = self._azimuth = self.get_azimuth()
        self.elevation = self._elevation = self.get_elevation()
        self._scan_time = self.pa_reader.get_scan_time()
        self.extended_fields = self._build_extended_fields()
        self.fields = self._get_fields()
        self.sitename = self.pa_reader.get_sitename()

    def _range_axis(self, sweep, length, doppler):
        cut = self.header["CutConfig"][sweep]
        step = float(cut["DopplerResolution" if doppler else "LogResolution"])
        if step == 0:
            if not self._warned_zero_spacing:
                warnings.warn(
                    "PA gate spacing is zero. Assuming 30 m for affected fields. "
                    "Verify the distance scale before using radar coordinates.",
                    UserWarning, stacklevel=3,
                )
                self._warned_zero_spacing = True
            step = 30.
        if not np.isfinite(step) or step < 0:
            raise ValueError("Invalid PA gate spacing.")
        first = int(cut["StartRange"])
        return (first if first > 0 else step) + np.arange(length, dtype=np.float64) * step

    @staticmethod
    def _pad_field_array(values, length):
        if values.ndim != 1:
            raise ValueError("PA radial field arrays must be one-dimensional.")
        if values.size >= length:
            return values[:length]
        out = np.full((length,), np.nan, dtype=np.float32)
        out[:values.size] = values
        return out


    def get_nbins_per_sweep(self):
        """Number of gates on each sweep's aligned grid."""
        return np.array([
            max((v.size for row in self.radial[start:end + 1] for name, v in row["fields"].items()
                 if not self._has_doppler[i] or name in _PA_DOPPLER_FIELDS), default=0)
            for i, (start, end) in enumerate(zip(self.sweep_start_ray_index, self.sweep_end_ray_index))
        ], dtype=np.int32)

    def get_rays_per_sweep(self):
        return self.sweep_end_ray_index - self.sweep_start_ray_index + 1

    def get_azimuth(self):
        """
        获取每根径向的方位角
        :return:(nRays)
        """
        return np.array([self.radial[iray]['Azimuth'] for iray in range(self.nrays)])

    def get_elevation(self):
        """
        获取每根径向的仰角
        :return: (nRays)
        """
        elevation = np.array([self.radial[iray]['Elevation'] for iray in range(self.nrays)])
        return np.where(elevation>180, elevation-360, elevation)

    def get_scan_time(self):
        """Return the collection time of each ray in the bridge's sweep order."""
        return self._scan_time.copy()

    def get_nyquist_velocity(self):
        """get nyquist vel per ray
        获取每根径向的不模糊速度
        :return:(nRays)
        """
        return np.concatenate(
            [[nyquist] * int(ray_count) for nyquist, ray_count in zip(self.header['CutConfig']['NyquistSpeed'], self.rays_per_sweep)],
            axis=0,
        )

    def get_unambiguous_range(self):
        """
        获取每根径向的不模糊距离
        :return:(nRays)
        """
        return np.concatenate(
            [[nyquist] * int(ray_count) for nyquist, ray_count in zip(self.header['CutConfig']['MaximumRange'], self.rays_per_sweep)],
            axis=0,
        )

    def get_range_per_radial(self, length):
        """
        确定径向每个库的距离 range变量
        :param length:
        :return:
        """
        return self._range_axis(0, length, self._has_doppler[0])

    def get_dbz_range_per_radial(self, length):
        """
        确定径向每个库的距离
        :param length:
        :return:
        """
        return self._range_axis(0, length, False)

    def _get_fields(self):
        """将所有的field的数据提取出来"""
        max_bins = int(self.bins_per_sweep.max())
        fields = {}
        field_keys = sorted({key for radial in self.radial for key in radial['fields'].keys()})
        for ikey in field_keys:
            fields[ikey] = np.array(
                [self._field_row(radial["fields"], ikey, max_bins) for radial in self.radial],
                dtype=np.float32,
            )
        # Only copy gates at exactly coincident ranges. Never assign a value
        # to a different slant range or interpolate unobserved gates.
        mixed = False
        for name, sweeps in self.extended_fields.items():
            for i, native in sweeps.items():
                cut = self.header["CutConfig"][i]
                if (name in _PA_DOPPLER_FIELDS or not self._has_doppler[i] or
                        cut["LogResolution"] == cut["DopplerResolution"]):
                    continue
                mixed = True
                src = self._range_axis(i, native["data"].shape[1], False)
                _, target, source = np.intersect1d(self._ranges[i], src, assume_unique=True, return_indices=True)
                rows = fields[name][self.sweep_start_ray_index[i]:self.sweep_end_ray_index[i] + 1]
                rows.fill(np.nan)
                rows[:, target] = native["data"][:, source]
        if mixed:
            warnings.warn(
                "PA log and Doppler gate spacings differ. The aligned grid keeps only coincident "
                "gates. Use get_sweep_field(..., range_mode='native') for all source gates.",
                UserWarning, stacklevel=3,
            )
        return fields

    def _build_extended_fields(self):
        """Keep native gates for fields not on the common range grid."""
        def ranges(n, i, name):
            doppler = name in _PA_DOPPLER_FIELDS
            if n == self.bins_per_sweep[i] and doppler == self._has_doppler[i]:
                return self._ranges[i]
            return self._range_axis(i, n, doppler)

        return _native_fields(self, None, PA_VALID_CODE_MIN, ranges, self._field_names)

    def _field_row(self, dat_fields, key, length):
        """
        根据fields的key提取数据
        :param dat_fields: fields的数据
        :param key: key words
        :param flag_match: dop和dbz分辨率是否匹配, 匹配则为True，不匹配为False
        :return:
        """
        dat_ray = dat_fields.get(key)
        if dat_ray is None:
            return np.full((length,), np.nan, dtype=np.float32)
        return self._pad_field_array(np.asarray(dat_ray, dtype=np.float32), length)

    def get_NRadar_nyquist_speed(self):
        """array shape (nsweeps)"""
        return self.header['CutConfig']['NyquistSpeed']

    def get_NRadar_unambiguous_range(self):
        """array shape (nsweeps)"""
        return self.header['CutConfig']['MaximumRange']

    def get_fixed_angle(self):
        if self.scan_type == "rhi":
            return self.header['CutConfig']['Azimuth']
        else:
            return self.header['CutConfig']['Elevation']

    def ToPRD(self, effective_earth_radius=None):
        """Convert a PA volume while retaining each cut's native gate spacing."""
        times = self.get_scan_time()
        ordered = np.all(times[1:] >= times[:-1])
        blank = np.asarray([row["SpotBlank"] for row in self.radial], dtype=np.int32)
        prd = PRD(fields=self.fields, scan_type=self.scan_type, time=times,
                  range=self._ranges, azimuth=self.azimuth, elevation=self.elevation,
                  latitude=self.latitude, longitude=self.longitude, altitude=self.altitude,
                  sweep_start_ray_index=self.sweep_start_ray_index,
                  sweep_end_ray_index=self.sweep_end_ray_index, fixed_angle=self.get_fixed_angle(),
                  bins_per_sweep=self.bins_per_sweep, nyquist_velocity=self.get_NRadar_nyquist_speed(),
                  frequency=self.frequency, unambiguous_range=self.get_NRadar_unambiguous_range(),
                  nrays=self.nrays, nsweeps=self.nsweeps, sitename=self.sitename,
                  pyart_radar=None, effective_earth_radius=effective_earth_radius,
                  extended_fields=self.extended_fields, spot_blank=blank if np.any(blank) else None,
                  metadata={"original_container": "PA", "radar_name": "PA",
                            "ray_times_increase": "true" if ordered else "false"})
        if not ordered:
            prd.scan_info["start_time"].data[...] = times.min()
            prd.scan_info["end_time"].data[...] = times.max()
        return prd

    def to_pyart_radar(self, effective_earth_radius=None, **kwargs):
        """Export the decoded PA volume through the PRD Py-ART adapter."""
        return self.ToPRD(effective_earth_radius=effective_earth_radius).to_pyart_radar(**kwargs)

    def ToPyartRadar(self, effective_earth_radius=None, **kwargs):
        """Backward-compatible alias for ``to_pyart_radar``."""
        return self.to_pyart_radar(effective_earth_radius=effective_earth_radius, **kwargs)

    def _get_instrument_parameters(self):
        """ Return a dictionary containing instrument parameters. """

        # pulse width
        pulse_width = get_metadata('pulse_width')
        pulse_width['data'] = np.array([self.header["BeamConfig"]['SubPulseWidth']/10**9,], dtype='float32')  # nanosec->sec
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
