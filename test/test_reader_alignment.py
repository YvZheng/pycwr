"""Regression tests for moment decoding and split sweeps in CINRAD archives."""
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pycwr.io import read_auto, read_SAB
from pycwr.io.util import UnknownStationError, get_radar_info, get_radar_sitename
from pycwr.io.SABFile import SABBaseData, SAB2NRadar
from pycwr.io.WSR98DFile import WSR98DBaseData, WSR98D2NRadar
from test_public_io_contracts import _packed, sab_fixture, wsr98d_fixture


class ReaderAlignmentTests(unittest.TestCase):
    def test_decoders_preserve_reserved_codes_and_precision(self):
        from pycwr.io.BaseDataProtocol.WSR98DProtocol import dtype_98D

        codes = np.arange(256, dtype=np.uint8)
        for base in (-32., -63.5):
            expected = (codes.astype(np.float32) - 2) / 2 + base
            expected[:2] = np.nan
            np.testing.assert_equal(SABBaseData._decode_field(codes, base), expected)

        reader = WSR98DBaseData(io.BytesIO(wsr98d_fixture()))
        for raw in (codes, np.array([0, 4, 5, 256, 36049, 65535], dtype="<u2")):
            header = _packed(dtype_98D.RadialData(), DataType=2, Scale=100, Offset=50,
                             BinLength=raw.itemsize, Length=raw.nbytes)
            payload = header + raw.tobytes()
            fields, end = reader._parse_radial_single(payload, 0, 1)
            expected = (raw.astype(np.float32) - 50) / 100
            expected[raw < 5] = np.nan
            self.assertEqual(end, len(payload))
            self.assertEqual(fields["dBZ"].dtype, np.float32)
            np.testing.assert_equal(fields["dBZ"], expected)

    def test_unknown_site_never_inherits_nanjing_metadata(self):
        for name in ("radar.bin", "Z0000_20260329064800.bin", "Z_RADR_I_ZB9250_20140713102331.bin",
                     "vol_ZA702_9250_20240609.bin", "Z9200_Z9250.bin", "9200_9250.bin",
                     r"C:\Z9200\20160701001000.bin", rb"\\server\Z9250\20160701001000.bin"):
            with self.subTest(name=name):
                with self.assertRaises(UnknownStationError):
                    get_radar_info(name)
                self.assertEqual(get_radar_sitename(name), "Unknown")
                stream = io.BytesIO(sab_fixture())
                stream.name = name
                with self.assertWarnsRegex(UserWarning, "station_lon"):
                    radar = read_auto(stream)
                for field in ("longitude", "latitude", "altitude", "frequency"):
                    self.assertTrue(np.isnan(radar.scan_info[field].item()))
                self.assertTrue(np.isnan(radar.fields[0].lon.values).all())
                self.assertTrue(np.isfinite(radar.fields[0].dBZ.values).any())

    def test_known_site_without_name_keeps_station_code(self):
        stream = io.BytesIO(sab_fixture())
        stream.name = r"C:\Z9200\Z9572_20160701001000.bin"
        radar = read_auto(stream)
        self.assertEqual(radar.sitename, "Z9572")
        self.assertEqual(radar.metadata["site_code"], "Z9572")
        self.assertAlmostEqual(radar.scan_info.longitude.item(), get_radar_info("Z9572.bin")[1])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "volume.bin.bz2"
            radar.to_wsr98d(path)
            restored = read_auto(path)
        self.assertEqual(restored.sitename, "Z9572")
        self.assertEqual(restored.metadata["site_code"], "Z9572")

    def test_invalid_user_coordinates_are_rejected(self):
        for key, value in (("station_lat", 111.0), ("station_lon", 999.0), ("station_alt", np.inf)):
            with self.assertRaisesRegex(ValueError, key):
                read_auto(io.BytesIO(sab_fixture()), **{key: value})

    def test_missing_location_stops_geolocated_exports_and_compositing(self):
        from pycwr.interp import RadarInterp

        with self.assertWarns(UserWarning):
            radar = read_SAB(io.BytesIO(sab_fixture()))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unknown.bin"
            for export in (radar.to_wsr98d, radar.to_nexrad_level2_msg31):
                with self.assertRaisesRegex(ValueError, "station_lon"):
                    export(path)
                self.assertFalse(path.exists())
            with patch.object(RadarInterp, "select_radar_files", return_value=[{"path": path}]), \
                    patch.object(RadarInterp, "read_auto", return_value=radar):
                with self.assertRaisesRegex(ValueError, "Missing radar location"):
                    RadarInterp.run_radar_network_3d(
                        "2026-03-29T06:48:00", radar_dirs=[directory], level_heights=[1000],
                        lon_min=110, lon_max=111, lat_min=30, lat_max=31,
                        lon_res_deg=0.01, lat_res_deg=0.01,
                    )

    def test_sab_manual_site_without_station_id(self):
        radar = read_SAB(io.BytesIO(sab_fixture()), station_lon=120, station_lat=30, station_alt=0)
        self.assertEqual(radar.summary()["site"], dict(longitude=120, latitude=30, altitude=0))
        self.assertTrue(np.isnan(radar.scan_info.frequency.item()))
        self.assertTrue(np.isfinite(radar.fields[0].lon.values).all())
        with self.assertWarnsRegex(UserWarning, "station_lat"):
            partial = read_SAB(io.BytesIO(sab_fixture()), station_lon=120)
        self.assertEqual(partial.scan_info.longitude.item(), 120)
        self.assertTrue(np.isnan(partial.scan_info.latitude.item()))

    def test_sab_prd_unambiguous_range_in_meters(self):
        prd = read_SAB(io.BytesIO(sab_fixture()))
        self.assertEqual(prd.scan_info.unambiguous_range.item(), 150000.)
        params = prd.to_pyart_radar(use_external=False).instrument_parameters
        np.testing.assert_allclose(params["unambiguous_range"]["data"], [150000., 150000.])

    def test_split_sweep_nearest_ray_crosses_north(self):
        for raw_type, adapter, fixture in ((SABBaseData, SAB2NRadar, sab_fixture),
                                           (WSR98DBaseData, WSR98D2NRadar, wsr98d_fixture)):
            with self.subTest(reader=raw_type.__name__):
                raw = raw_type(io.BytesIO(fixture(split=True)))
                raw._azimuth[:] = [359.9, 1., 0., 1.]
                result = adapter(raw)
                np.testing.assert_equal(result.fields["dBZ"][:, 0], [0., 10.])
                np.testing.assert_equal(adapter(raw).fields["dBZ"], result.fields["dBZ"])

    def test_missing_reflectivity_ray_with_different_resolutions(self):
        raw = WSR98DBaseData(io.BytesIO(wsr98d_fixture()))
        cuts = raw.header["CutConfig"].copy()
        cuts["LogResolution"] = 500
        raw.header["CutConfig"] = cuts
        raw.radial[1]["fields"]["dBZ"] = np.empty(0, dtype=np.float32)
        result = WSR98D2NRadar(raw)
        self.assertTrue(np.isnan(result.fields["dBZ"][1]).all())

    def test_wsr_split_sweep_keeps_raw_cut_metadata_and_sparse_fields(self):
        raw = WSR98DBaseData(io.BytesIO(wsr98d_fixture(split=True)))
        raw.radial[1]["fields"]["ZDR"] = np.arange(4.)
        result = WSR98D2NRadar(raw)
        self.assertEqual(len(raw.header["CutConfig"]), 2)
        self.assertEqual(len(result.header["CutConfig"]), 1)
        np.testing.assert_equal(result.fields["ZDR"][0], np.arange(4.))
        self.assertTrue(np.isnan(result.fields["ZDR"][1]).all())
