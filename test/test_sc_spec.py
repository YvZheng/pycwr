"""Synthetic CINRAD SC/CD volume built from §§1.3–1.4 of the 2018-03-13 specification."""
from datetime import datetime
from io import BytesIO
import struct
import unittest

import numpy as np

from pycwr.io import read_SC, read_auto
from pycwr.io.SCFile import SCBaseData


def sc_volume():
    # No reader dtype here. Place each block independently at the published offset.
    header = bytearray(1024)
    struct.pack_into("<20s", header, 100, b"CINRAD/SC")
    struct.pack_into("<iii", header, 152, 432450000, 112500000, 123456)
    struct.pack_into("<i", header, 184, 106500)
    struct.pack_into("<BH6BI", header, 201, 102, 2024, 3, 2, 8, 13, 10, 2, 123456)
    struct.pack_into("<HhhH6B", header, 847, 65535, -32768, -32768, 2024, 3, 2, 8, 15, 10, 31)
    for i, (rays, gates, step, angle, speed) in enumerate(((360, 998, 2500, 50, 2550),
                                                          (361, 460, 5000, 150, 1530))):
        struct.pack_into("<5Hh", header, 217 + 21*i + 9, speed, gates*step//100, step, gates, rays, angle)
        for j in range(rays):
            ray = bytearray(4000)
            az = round((j - 5) * 65536 / rays)
            el = round(angle * 65536 / 12000)
            struct.pack_into("<4H", ray, 0, (az-91) % 65536, el-1, (az+91) % 65536, el+1)
            ray[8:28] = bytes([64, 1, 82, 20, 66, 128, 80, 1, 71, 255, 50, 255,
                               76, 129, 51, 128, 0, 0, 0, 0])
            struct.pack_into("<4B", ray, 8 + 4*(gates-1), 110, 178, 101, 10)
            if gates < 998:
                struct.pack_into("<4B", ray, 8 + 4*gates, 242, 20, 25, 30)
            header.extend(ray)
    return header


class SCFormatTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = sc_volume()
        cls.radar = read_auto(BytesIO(cls.data))

    def test_site_time_and_ray_angles(self):
        from pycwr.interp.RadarInterp import _read_station_info

        raw = SCBaseData(BytesIO(self.data))
        expected = (31.25, 120.125, 123.456)
        np.testing.assert_allclose(_read_station_info(BytesIO(self.data)), expected)
        np.testing.assert_allclose(raw.get_latitude_longitude_altitude_frequency(),
                                   (*expected, 299792458 / 106500000))
        times = raw.get_scan_time()
        self.assertEqual(times[0], datetime(2024, 3, 2, 0, 13, 10, 123456))
        self.assertEqual(times[-1], datetime(2024, 3, 2, 0, 15, 10, 310000))
        np.testing.assert_allclose(raw.get_azimuth()[[0, 5, 6]], [355.001220703125, 0, .999755859375])
        np.testing.assert_allclose(raw.get_elevation()[[0, 360]], [273*120/65536, 819*120/65536])

    def test_gate_count_spacing_velocity_codes_and_padding(self):
        for i, (rays, gates, step, speed) in enumerate(((360, 998, 250, 25.5), (361, 460, 500, 15.3))):
            sweep = self.radar.fields[i]
            self.assertEqual(sweep.dBZ.shape, (rays, gates))
            np.testing.assert_equal(sweep.range.values, np.arange(1, gates+1)*step)
            np.testing.assert_allclose(sweep.dBZ[0, :5], [0, 1, 3.5, 6, np.nan])
            np.testing.assert_allclose(sweep.dBT[0, :5], [9, 8, -7, -6.5, np.nan])
            np.testing.assert_allclose(sweep.V[0, :5], np.array([-127, np.nan, 127, 1, np.nan])*speed/127.5)
            np.testing.assert_allclose(sweep.W[0, :5], np.array([20, 1, 255, 128, np.nan])*speed/256)
            np.testing.assert_equal(sweep.dBZ[:, -1].values, 23.)

    def test_pyart_and_xradar_range_placement(self):
        radar = self.radar.to_pyart_radar(use_external=False)
        np.testing.assert_equal(radar.range["data"][[1, 919]], [500, 230000])
        refl = radar.fields["reflectivity"]["data"][360:]
        np.testing.assert_equal(refl[:, 1].filled(np.nan), 0.)
        np.testing.assert_equal(refl[:, 919].filled(np.nan), 23.)
        self.assertTrue(np.ma.getmaskarray(refl[:, ::2]).all())
        self.assertTrue(np.ma.getmaskarray(refl[:, 920:]).all())
        for i, ds in enumerate(self.radar.to_xradar_sweeps().values()):
            np.testing.assert_equal(ds.range.values, self.radar.fields[i].range.values)

    def test_legacy_header_and_missing_values_are_visible(self):
        data = self.data.copy()
        struct.pack_into("<ii", data, 152, 12000, 3000)
        struct.pack_into("<i", data, 184, -1)
        struct.pack_into("<HH", data, 230, 0, 0)
        with self.assertWarnsRegex(UserWarning, "500"):
            raw = SCBaseData(BytesIO(data))
        self.assertEqual(raw.radial[0]["fields"]["dBZ"].size, 500)
        self.assertEqual(raw.header["binWidth"][0], 5000)
        with self.assertWarnsRegex(UserWarning, "centidegrees.*2.765"):
            np.testing.assert_allclose(raw.get_latitude_longitude_altitude_frequency(), [30, 120, 123.456, 2.765])

    def test_unknown_and_explicit_site(self):
        for lon, lat in [(0, 0), (12000, 0), (700000000, -500000000)]:
            data = self.data.copy()
            struct.pack_into("<ii", data, 152, lon, lat)
            with self.assertWarnsRegex(UserWarning, "station_lon"):
                site = SCBaseData(BytesIO(data)).get_latitude_longitude_altitude_frequency()
            self.assertTrue(np.isnan(site[:2]).all())
            radar = read_SC(BytesIO(data), station_lon=-120, station_lat=-30, station_alt=90)
            np.testing.assert_allclose([radar.scan_info[x].item() for x in ("latitude", "longitude", "altitude")],
                                       [-30, -120, 90])

    def test_bad_counts(self):
        for pos, fmt, value in [(201, "B", 131), (232, "H", 999), (234, "H", 0)]:
            data = self.data.copy()
            struct.pack_into("<" + fmt, data, pos, value)
            with self.subTest(pos=pos), self.assertRaisesRegex(ValueError, "SC.*(sweep|gate|ray)"):
                SCBaseData(BytesIO(data))

    def test_missing_azimuths_only_fall_back_in_the_affected_sweep(self):
        data = self.data.copy()
        for pos in range(1024, 1024 + 360*4000, 4000):
            struct.pack_into("<H", data, pos, 0)
            struct.pack_into("<H", data, pos + 4, 0)
        with self.assertWarnsRegex(UserWarning, "azimuths"):
            radar = read_auto(BytesIO(data))
        np.testing.assert_equal(radar.fields[0].azimuth.values, np.arange(360))
        np.testing.assert_equal(radar.fields[1].azimuth.values, self.radar.fields[1].azimuth.values)

    def test_short_header_year_does_not_silently_infer_a_century(self):
        data = self.data.copy()
        for offset in (202, 853):
            struct.pack_into("<H", data, offset, 24)
        with self.assertWarnsRegex(UserWarning, "century"):
            times = SCBaseData(BytesIO(data)).get_scan_time()
        self.assertEqual(times[0].year, 24)
        self.assertEqual(times[-1].year, 24)

    def test_unknown_velocity_scale_only_masks_that_sweeps_doppler_fields(self):
        data = self.data.copy()
        struct.pack_into("<H", data, 226, 0)
        with self.assertWarnsRegex(UserWarning, "MaxV"):
            candidate = read_auto(BytesIO(data))
        for i, ds in enumerate(candidate.fields):
            for field in ("dBZ", "dBT", "V", "W"):
                if i == 0 and field in ("V", "W"):
                    self.assertTrue(np.isnan(ds[field].values).all())
                else:
                    np.testing.assert_equal(ds[field].values, self.radar.fields[i][field].values)
