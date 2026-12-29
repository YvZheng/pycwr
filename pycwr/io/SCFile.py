# -*- coding: utf-8 -*-
import warnings
import numpy as np
from .BaseDataProtocol.SCProtocol import dtype_sc
from .util import (
    _prepare_for_read, _read_all, _read_exact, _reader_stream, _unpack_from_buf,
    date2num, get_radar_sitename, make_time_unit_str,
)
import pandas as pd
import datetime
from ..core.NRadar import PRD
from ..configure.pyart_config import get_metadata, get_fillvalue
from ..configure.default_config import CINRAD_field_mapping, _LIGHT_SPEED
from ..core.PyartRadar import Radar


def _sc_site(site, wavelength=None, station_lon=None, station_lat=None, station_alt=None):
    """Decode SC/CD site values for both volume and network readers."""
    notes = []
    lat, lon = site["latitudevalue"], site["longitudevalue"]
    if station_lat is None or station_lon is None:
        if abs(lat) <= 9000 and abs(lon) <= 18000 and not (lat and lon):
            lat = lon = np.nan
        elif 0 < abs(lat) <= 9000 and 0 < abs(lon) <= 18000:
            notes.append("interpreting legacy site coordinates as centidegrees")
            lat, lon = lat / 100., lon / 100.
        else:
            lat, lon = lat / 3600000., lon / 3600000.  # milliarcseconds, §1.3.1
    lat = station_lat if station_lat is not None else lat
    lon = station_lon if station_lon is not None else lon
    alt = station_alt if station_alt is not None else site["height"] / 1000.
    if not (-90 <= lat <= 90 and -180 <= lon <= 180):
        notes.append("missing or invalid coordinates set to NaN, supply station_lon and station_lat")
        lat = lat if -90 <= lat <= 90 else np.nan
        lon = lon if -180 <= lon <= 180 else np.nan
    frequency = None
    if wavelength is not None:
        if wavelength > 0:
            frequency = _LIGHT_SPEED / (1000. * wavelength)  # micrometres to GHz
        else:
            notes.append("invalid wavelength, assuming 2.765 GHz")
            frequency = 2.765
    if notes:
        warnings.warn("SC/CD header: " + ", ".join(notes), UserWarning, stacklevel=3)
    return lat, lon, alt, frequency


class SCBaseData(object):
    """Decode SC/CD 1.0 base data."""
    def __init__(self, filename, station_lon=None, station_lat=None, station_alt=None):
        """
        :param filename:  radar basedata filename
        :param station_lon:  radar station longitude //units: degree east
        :param station_lat:  radar station latitude //units:degree north
        :param station_alt:  radar station altitude //units: meters
        """
        super(SCBaseData, self).__init__()
        self.filename = filename
        self.station_lon = station_lon
        self.station_lat = station_lat
        self.station_alt = station_alt
        self.fid = _prepare_for_read(self.filename)
        with _reader_stream(self.filename, self.fid):
            buf_header = _read_exact(self.fid, dtype_sc.BaseDataHeaderSize, "SC header")
            self.header = self._parse_BaseDataHeader(buf_header)
            self.MaxV = self.header['LayerParam']['MaxV'][0] / 100.
            self._radial_buf = self._check_sc_basedata()
            self.radial = self._parse_radial()

    def _check_sc_basedata(self):
        """Check that the radial payload length matches the header metadata."""
        buf_radial_data = _read_all(self.fid, "SC radial payload")
        expected = self.nrays * dtype_sc.PerRadialSize
        if len(buf_radial_data) != expected:
            raise ValueError("SC radial payload size does not match the header metadata.")
        return buf_radial_data

    def _parse_BaseDataHeader(self, buf_header):
        """
        :param buf_header: header-only byte buffer
        :return:
        """
        BaseDataHeader_dict = {}
        # Decode radar site information.
        BaseDataHeader_dict['RadarSite'], _ = _unpack_from_buf(buf_header,\
        dtype_sc.RadarSitePos,dtype_sc.BaseDataHeader['RadarSite'])
        # Decode radar performance parameters.
        BaseDataHeader_dict['RadarPerformanceParam'], _ = _unpack_from_buf(buf_header,\
        dtype_sc.RadarPerformanceParamPos,dtype_sc.BaseDataHeader['RadarPerformanceParam'])
        # Decode the first observation-parameter block.
        BaseDataHeader_dict['RadarObserationParam_1'], _ = _unpack_from_buf(buf_header, \
        dtype_sc.RadarObserationParamPos_1, dtype_sc.BaseDataHeader['RadarObserationParam_1'])
        # Only volume scans are supported here.
        if BaseDataHeader_dict['RadarObserationParam_1']['stype'] <= 100:
            raise ValueError("Only volume-scan SC files are supported.")
        self.nsweeps = BaseDataHeader_dict['RadarObserationParam_1']['stype'] - 100
        if self.nsweeps > 30:
            raise ValueError("SC header allows at most 30 sweeps.")
        # Decode per-sweep layer parameters.
        BaseDataHeader_dict['LayerParam'] = np.frombuffer(buf_header, \
        dtype_sc.BaseDataHeader['LayerParamX30'],count=self.nsweeps, offset=dtype_sc.LayerParamPos)
        layers = BaseDataHeader_dict["LayerParam"]
        if not layers["recordnumber"].all():
            raise ValueError("SC sweeps must contain at least one ray.")
        if np.any(layers["binnumber"] > 998):
            raise ValueError("SC records contain at most 998 range gates.")
        # Fall back only for missing header values. Preserve valid per-sweep geometry.
        if not layers["binnumber"].all() or not layers["binWidth"].all():
            warnings.warn("SC/CD header: using 500 gates for missing counts and 500 m for "
                          "missing gate spacing.", UserWarning, stacklevel=3)
        self._bins = np.where(layers["binnumber"], layers["binnumber"], 500)
        widths = layers["binWidth"].astype(np.int32)
        widths[widths == 0] = 5000
        BaseDataHeader_dict["binWidth"] = widths
        # Decode the remaining observation parameters.
        BaseDataHeader_dict['RadarObserationParam_2'], _ = _unpack_from_buf(buf_header,\
            dtype_sc.RadarObserationParamPos_2, dtype_sc.BaseDataHeader['RadarObserationParam_2'])
        self.nrays = np.sum((BaseDataHeader_dict['LayerParam']['recordnumber']).astype(np.int64))
        self.sweep_end_ray_index_add1 = np.cumsum((BaseDataHeader_dict['LayerParam']['recordnumber']).astype(np.int64))
        self.sweep_start_ray_index = self.sweep_end_ray_index_add1 - \
                                     (BaseDataHeader_dict['LayerParam']['recordnumber']).astype(np.int64)
        return BaseDataHeader_dict

    def _parse_radial(self):
        """Decode the four interleaved byte fields using the §1.4 code tables."""
        radial = []
        pos = 0
        header, dtype = dtype_sc.RadialHeader(), dtype_sc.RadialData()
        codes = np.arange(256, dtype=np.float64)
        codes[0] = np.nan
        intensity = ((codes - 64) / 2).astype(np.float32)
        layers = self.header["LayerParam"]
        if not layers["MaxV"].all():
            warnings.warn("SC/CD header: MaxV is zero. V and W are NaN in the affected sweeps.",
                          UserWarning, stacklevel=3)
        for layer, bins in zip(layers, self._bins):
            max_v = layer["MaxV"] / 100. or np.nan
            velocity = (max_v * (codes - 128) / 127.5).astype(np.float32)
            velocity[128] = np.nan  # Echo present, no velocity measurement.
            width = (max_v * codes / 256).astype(np.float32)
            for _ in range(layer["recordnumber"]):
                ray, size = _unpack_from_buf(self._radial_buf, pos, header)
                data = np.frombuffer(self._radial_buf, dtype, count=bins, offset=pos + size)
                ray["fields"] = {"dBZ": intensity[data["dBZ"]], "dBT": intensity[data["dBT"]],
                                 "V": velocity[data["V"]], "W": width[data["W"]]}
                radial.append(ray)
                pos += dtype_sc.PerRadialSize
        return radial

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        nyquist_velocity = np.concatenate([np.array([self.header['LayerParam']['MaxV'][isweep] / \
                          100.] * self.header['LayerParam']['recordnumber'][isweep]) for \
                            isweep in range(self.nsweeps)])
        return nyquist_velocity.astype(np.float32)
    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range."""
        return np.concatenate([np.array([self.header['LayerParam']['MaxL'][isweep] *10. \
                            ] * self.header['LayerParam']['recordnumber'][isweep]) for \
                            isweep in range(self.nsweeps)])

    def get_scan_time(self):
        """Return the acquisition time for each ray."""
        Start_params = self.header['RadarObserationParam_1']
        End_params = self.header['RadarObserationParam_2']
        if min(Start_params['syear'], End_params['Eyear']) < 100:
            warnings.warn("SC/CD timestamps contain a two-digit year. Verify the century "
                          "before using the literal header years.", UserWarning, stacklevel=2)
        start_time = datetime.datetime(year=Start_params['syear'], month=Start_params['smonth'],
                                       day=Start_params['sday'], hour=Start_params['shour'],
                                       minute=Start_params['sminute'], second=Start_params['ssecond'],
                                       microsecond=Start_params['smillisecond'])
        end_time = datetime.datetime(year=End_params['Eyear'], month=End_params['Emonth'],
                                       day=End_params['Eday'], hour=End_params['Ehour'],
                                       minute=End_params['Eminute'], second=End_params['Esecond'],
                                       microsecond=End_params['Etenth'] * 10000)
        # Interpolate offsets so a short year need not fit pandas' nanosecond epoch.
        offsets = pd.timedelta_range(datetime.timedelta(), end_time - start_time, periods=self.nrays)
        return start_time - datetime.timedelta(hours=8) + offsets.to_numpy(dtype="timedelta64[us]").astype(object)

    def get_sweep_end_ray_index(self):
        """Return the inclusive end index of each sweep."""
        return self.sweep_end_ray_index_add1 - 1
    def get_sweep_start_ray_index(self):
        """Return the start index of each sweep."""
        return self.sweep_start_ray_index

    def get_rays_per_sweep(self):
        """Return the number of rays in each sweep."""
        return self.sweep_end_ray_index_add1 - self.sweep_start_ray_index

    def get_azimuth(self):
        """Return each ray's circular midpoint in degrees, including crossings of north."""
        angles = np.array([(ray["sStrAz"], ray["sEndAz"]) for ray in self.radial])
        start, end = angles.T
        delta = (end - start + 32768) % 65536 - 32768
        azimuth = (start + delta / 2) % 65536 * (360. / 65536)
        for lo, hi in zip(self.sweep_start_ray_index, self.sweep_end_ray_index_add1):
            if not angles[lo:hi].any():
                warnings.warn("SC/CD header: missing azimuths, assuming evenly spaced rays.",
                              UserWarning, stacklevel=2)
                azimuth[lo:hi] = np.linspace(0., 360., hi - lo, endpoint=False)
        return azimuth

    def get_elevation(self):
        """Return ray midpoints. The elevation encoder spans 120°, not 360°."""
        return np.array([(ray["sStrEl"] + ray["sEndEl"]) * (60. / 65536) for ray in self.radial])

    def get_latitude_longitude_altitude_frequency(self):
        """Return latitude, longitude, altitude, and radar frequency."""
        return _sc_site(self.header["RadarSite"], self.header["RadarPerformanceParam"]["wavelength"],
                        self.station_lon, self.station_lat, self.station_alt)

    def get_scan_type(self):
        """Return the scan type string."""
        if self.header['RadarObserationParam_1']['stype'] == 1:
            return "rhi"
        else:
            return "ppi"
    def get_sitename(self):
        return get_radar_sitename(self.filename)

class SC2NRadar(object):
    """Bridge from raw SC data to an NRadar object."""

    def __init__(self, SC):
        self.SC = SC
        self.radial = self.SC.radial
        self.azimuth = self.get_azimuth()
        self.elevation = self.get_elevation()
        self.sweep_start_ray_index = self.get_sweep_start_ray_index()
        self.sweep_end_ray_index = self.get_sweep_end_ray_index()
        self.nrays = self.SC.nrays
        self.nsweeps = self.SC.nsweeps
        self.scan_type = self.SC.get_scan_type()
        self.latitude, self.longitude, self.altitude, self.frequency = \
            self.SC.get_latitude_longitude_altitude_frequency()
        self.bins_per_sweep = self.get_nbins_per_sweep()
        self.max_bins = self.bins_per_sweep.max()
        self.range = self.get_range_per_radial(self.max_bins)
        self.fields = self._get_fields()
        self.sitename = self.SC.get_sitename()

    def get_azimuth(self):
        """Return the azimuth angle for each ray."""
        return self.SC.get_azimuth()

    def get_elevation(self):
        """Return the elevation angle for each ray."""
        return self.SC.get_elevation()

    def get_rays_per_sweep(self):
        """Return the number of rays in each sweep."""
        return (self.SC.header['LayerParam']['recordnumber']).astype(int)

    def get_scan_time(self):
        """Return the acquisition time for each ray."""
        return self.SC.get_scan_time()

    def get_nyquist_velocity(self):
        """Return the per-ray Nyquist velocity."""
        return self.SC.get_nyquist_velocity()

    def get_unambiguous_range(self):
        """Return the per-ray unambiguous range."""
        return self.SC.get_unambiguous_range()

    def get_sweep_end_ray_index(self):
        """Return the inclusive end index of each sweep."""
        return self.SC.sweep_end_ray_index_add1 - 1

    def get_sweep_start_ray_index(self):
        """Return the start index of each sweep."""
        return self.SC.sweep_start_ray_index

    def get_nbins_per_sweep(self):
        """Return the gate count for each sweep."""
        return np.array([self.radial[idx]['fields']['dBZ'].size for idx in self.sweep_start_ray_index])

    def get_range_per_radial(self, length):
        """Return the first sweep's radial gate ranges, in metres."""
        Resolution = self.SC.header['binWidth'][0]/10.
        return np.linspace(Resolution, Resolution * length, length)

    def _get_fields(self):
        """Keep the dense bridge arrays, padding shorter sweeps with missing values."""
        fields = {}
        for key in self.radial[0]['fields']:
            data = np.full((self.nrays, self.max_bins), np.nan, dtype=np.float32)
            for i, ray in enumerate(self.radial):
                values = ray['fields'][key]
                data[i, :values.size] = values
            fields[key] = data
        return fields

    def get_nradar_nyquist_speed(self):
        """array shape (nsweeps)"""
        return self.SC.header['LayerParam']['MaxV'] / 100.

    def get_NRadar_nyquist_speed(self):
        """Backward-compatible alias for ``get_nradar_nyquist_speed``."""
        return self.get_nradar_nyquist_speed()

    def get_nradar_unambiguous_range(self):
        """array shape (nsweeps)"""
        return self.SC.header['LayerParam']['MaxL'] * 10.

    def get_NRadar_unambiguous_range(self):
        """Backward-compatible alias for ``get_nradar_unambiguous_range``."""
        return self.get_nradar_unambiguous_range()

    def get_fixed_angle(self):
        return self.SC.header['LayerParam']['Swangles'] / 100.

    def to_prd(self, effective_earth_radius=None):
        """Build an ``NRadar.PRD`` object from the decoded SC volume."""
        widths = self.SC.header["binWidth"]
        ranges = self.range
        if np.any(widths != widths[0]):
            ranges = tuple(np.arange(1, n + 1) * (width / 10.)
                           for n, width in zip(self.bins_per_sweep, widths))
        return PRD(fields=self.fields, scan_type=self.scan_type, time=self.get_scan_time(), \
                          range=ranges, azimuth=self.azimuth, elevation=self.elevation, latitude=self.latitude, \
                          longitude=self.longitude, altitude=self.altitude,
                          sweep_start_ray_index=self.sweep_start_ray_index, \
                          sweep_end_ray_index=self.sweep_end_ray_index, fixed_angle=self.get_fixed_angle(), \
                          bins_per_sweep=self.bins_per_sweep, nyquist_velocity=self.get_nradar_nyquist_speed(), \
                          frequency=self.frequency, unambiguous_range=self.get_nradar_unambiguous_range(), \
                          nrays=self.nrays, nsweeps=self.nsweeps, sitename = self.sitename,
                          pyart_radar=None, effective_earth_radius=effective_earth_radius,
                          metadata={"original_container": "CINRAD/SC", "radar_name": "CINRAD/SC"})

    def ToPRD(self, effective_earth_radius=None):
        """Backward-compatible alias for ``to_prd``."""
        return self.to_prd(effective_earth_radius=effective_earth_radius)

    def to_pyart_radar(self, effective_earth_radius=None, **kwargs):
        """Export the decoded SC volume through the PRD Py-ART adapter."""
        return self.to_prd(effective_earth_radius=effective_earth_radius).to_pyart_radar(**kwargs)

    def ToPyartRadar(self, effective_earth_radius=None, **kwargs):
        """Backward-compatible alias for ``to_pyart_radar``."""
        return self.to_pyart_radar(effective_earth_radius=effective_earth_radius, **kwargs)

    def _get_instrument_parameters(self):
        """ Return a dictionary containing instrument parameters. """

        # pulse width
        pulse_width = get_metadata('pulse_width')
        pulse_width['data'] = np.array([self.range[0] / _LIGHT_SPEED,], dtype='float32')  # nanosec->sec
        # assume that the parameters in the first ray represent the beam widths,
        # bandwidth and frequency in the entire volume
        wavelength_hz = self.frequency * 10 ** 9
        # radar_beam_width_h
        radar_beam_width_h = get_metadata('radar_beam_width_h')
        radar_beam_width_h['data'] = np.array([1., ], dtype='float32')
        # radar_beam_width_v
        radar_beam_width_v = get_metadata('radar_beam_width_v')
        radar_beam_width_v['data'] = np.array([1., ], dtype='float32')
        # frequency
        frequency = get_metadata('frequency')
        frequency['data'] = np.array([wavelength_hz, ], dtype='float32')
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
