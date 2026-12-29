"""Network input, location and data-only output contracts."""
import bz2
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import xarray as xr

from pycwr.interp import RadarInterp as network
from pycwr.io import read_auto
from pycwr.io.util import UnknownStationError, _get_radar_type, _station_code, get_radar_sitename
from test_public_io_contracts import cc_fixture, pa_fixture, sab_fixture, sc_fixture, wsr98d_fixture


class NetworkLocationTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.folder = Path(work.name)
        self.path = self.folder / "Z_RADR_I_Z9250_20260329064800_O_DOR_SAD_CAP_FMT.bin.bz2"
        self.path.write_bytes(bz2.compress(wsr98d_fixture()))

    def mosaic(self, **options):
        kwargs = dict(radar_dirs=[self.folder], target_time="2026-03-29T14:48:00+08:00",
                      lon_min=119.99, lon_max=120.01, lat_min=29.99, lat_max=30.01,
                      lon_res_deg=0.02, lat_res_deg=0.02, level_heights=[1000.0],
                      output_products=["CR"], parallel=False)
        return network.run_radar_network_3d(**{**kwargs, **options})

    def test_site_headers_take_precedence_over_a_known_station_name(self):
        def cc_d_fixture():
            return cc_fixture(radar_type=b"CINRAD-CC-D")

        for fixture in (wsr98d_fixture, pa_fixture, cc_fixture, cc_d_fixture, sc_fixture):
            with self.subTest(fixture=fixture.__name__):
                self.path.write_bytes(bz2.compress(fixture()))
                site = read_auto(self.path).summary()["site"]
                with patch.object(network, "get_radar_info", side_effect=AssertionError("station lookup")):
                    self.assertEqual(network._read_station_info(self.path),
                                     (site["latitude"], site["longitude"], site["altitude"]))

    def test_pa_missing_altitude_cannot_become_a_network_site(self):
        data = bytearray(pa_fixture())
        data[80:84] = (-2147483648).to_bytes(4, "little", signed=True)
        self.path.write_bytes(bz2.compress(data))
        with self.assertWarnsRegex(UserWarning, "station_alt"):
            self.assertTrue(np.isnan(network._read_station_info(self.path)[2]))
        with self.assertWarnsRegex(UserWarning, "station_alt"), self.assertRaisesRegex(ValueError, "location"):
            self.mosaic()

    def test_embedded_or_malformed_station_codes_do_not_locate_sab(self):
        for name in ("dbz9250.bin", "SR_ZB12345_9200.bin", "Z92500_9200.bin", "Z9250A_9200.bin",
                     "ZAA111_9200.bin"):
            with self.subTest(name=name):
                path = self.folder / name
                path.write_bytes(sab_fixture())
                self.assertIsNone(_station_code(path))
                self.assertIsNone(_get_radar_type(path))
                self.assertEqual(get_radar_sitename(path), "Unknown")
                with self.assertRaises(UnknownStationError):
                    network._read_station_info(path)
                with self.assertWarnsRegex(UserWarning, "station_lon"):
                    radar = read_auto(path)
                self.assertTrue(np.isnan(radar.scan_info.longitude.item()))
                self.assertNotIn("site_code", radar.metadata)

    def test_station_lookup_prefers_complete_codes_in_the_basename(self):
        expected = network.get_radar_info("Z9200.bin")
        for name in ("Z9250/20260329_Z_RADR_I_z9200_9250.bin", "z9200_Z9200.bin", "9200.bin",
                     r"C:\Z9250\Z9200_20160701001000.bin"):
            with self.subTest(name=name):
                self.assertEqual(network.get_radar_info(os.fsencode(name)), expected)
        self.assertEqual(_station_code("R_RADR_I_ZA702_20230703130657.bin.bz2"), "ZA702")
        self.assertIsNone(_station_code("9200.bin"))

    def test_read_once_use_header_location_and_preserve_projection_override(self):
        with patch.object(network, "read_auto", wraps=read_auto) as reader:
            dataset = self.mosaic()
            reader.assert_called_once()
        self.assertEqual(dataset.attrs["projection_lon_0"], 120.0)
        self.assertEqual(dataset.attrs["projection_lat_0"], 30.0)
        self.assertEqual(dataset.attrs["target_time"], "2026-03-29T06:48:00")
        self.assertEqual(json.loads(dataset.attrs["field_range_mode"]), {"dBZ": "native"})
        custom = self.mosaic(lon_0=119.99, lat_0=30.01, field_range_mode="aligned")
        self.assertEqual(custom.attrs["projection_lon_0"], 119.99)
        self.assertEqual(custom.attrs["projection_lat_0"], 30.01)
        self.assertEqual(json.loads(custom.attrs["field_range_mode"]), {"dBZ": "aligned"})

    def test_missing_or_invalid_site_stops_before_gridding(self):
        self.path.write_bytes(sab_fixture())
        self.assertEqual(network._read_station_info(self.path), network.get_radar_info(self.path)[:3])
        self.path.rename(self.folder / "Z0000_20260329064800.bin")
        with patch.object(network, "read_auto") as reader:
            with self.assertRaisesRegex(ValueError, "Missing radar location"):
                self.mosaic()
            for site in ((90.1, 120, 100), (30, 190, 100), (30, 120, np.nan)):
                with patch.object(network, "_read_station_info", return_value=site):
                    with self.assertRaisesRegex(ValueError, "invalid site"):
                        self.mosaic()
            reader.assert_not_called()

    def test_all_missing_sweep_still_reports_its_coverage(self):
        prd = read_auto(self.path)
        prd.fields[0]["dBZ"].values[:] = np.nan
        prd._invalidate_cached_views()
        axis = np.zeros((2, 2))
        grid, metadata = network.grid_single_radar_to_latlon_3d(
            prd, "dBZ", axis, axis, [1000.0], 0, 0, return_metadata=True,
        )
        np.testing.assert_equal(grid, np.full((1, 2, 2), -999.0))
        self.assertEqual(metadata["actual_max_range_km_by_sweep"], [1.0])

    def test_duplicate_date_directories_keep_both_stations(self):
        paths = [self.folder / station / "20260329" for station in ("Z9250", "Z9515")]
        for path in paths:
            path.mkdir(parents=True)
            shutil.copyfile(self.path, path / self.path.name.replace("Z9250", path.parent.name))
        files = network.select_radar_files([*paths, paths[0]], "2026-03-29T06:48:00Z")
        self.assertEqual([item["radar_id"] for item in files], [str(path.resolve()) for path in paths])
        self.assertEqual([Path(item["path"]).parent for item in files], paths)
        files = network.select_radar_files(paths[:1], "2026-03-29T06:48:00Z")
        self.assertEqual(files[0]["radar_id"], "20260329")
        result = self.mosaic(radar_dirs=paths, plot=False)
        self.assertEqual(result.attrs["radar_count"], 2)

    def test_target_time_accepts_offsets_and_utc(self):
        cst = timezone(timedelta(hours=8))
        for moment in (datetime(2026, 3, 29, 6, 48), datetime(2026, 3, 29, 14, 48, tzinfo=cst),
                       "2026-03-29T06:48:00Z", "2026-03-29T02:48:00-04:00"):
            with self.subTest(moment=moment):
                files = network.select_radar_files([self.folder], moment, tolerance_minutes=0)
                self.assertEqual(files[0]["delta_seconds"], 0)
                self.assertEqual(files[0]["scan_time"], datetime(2026, 3, 29, 6, 48))

    def test_data_only_skips_all_plots_and_reference_resolution_constraint(self):
        target = self.folder / "network.nc"
        with patch.object(network, "find_spec", side_effect=AssertionError("plotting dependency check")):
            result = self.mosaic(output_path=target, plot=False, plot_output_dir=self.folder)
        self.assertEqual(json.loads(result.attrs["plot_files"]), {})
        self.assertFalse(list(self.folder.glob("*.png")))
        with xr.open_dataset(target) as saved:
            np.testing.assert_equal(result.dBZ.values, saved.dBZ.values)
        with self.assertRaisesRegex(ValueError, "reference plot"):
            self.mosaic(plot=True, plot_output_dir=self.folder)

    def test_missing_optional_packages_preserve_automatic_netcdf_output(self):
        target = self.folder / "network.nc"
        with patch.object(network, "find_spec", return_value=None):
            with self.assertWarnsRegex(UserWarning, "plot=False"):
                result = self.mosaic(output_path=target)
        self.assertEqual(json.loads(result.attrs["plot_files"]), {})
        self.assertTrue(target.is_file())

    @unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
    def test_renamed_real_volume_keeps_station_and_mosaic(self):
        source = Path(os.environ["PYCWR_SAMPLE_DIR"]) / "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
        shutil.copyfile(source, self.path)
        area = dict(lon_min=112.8, lon_max=113.3, lat_min=22.9, lat_max=23.4,
                    lon_res_deg=.01, lat_res_deg=.01, level_heights=[1000., 3000.])
        renamed = self.mosaic(**area)
        self.path.rename(self.folder / source.name)
        original = self.mosaic(**area)
        self.assertAlmostEqual(renamed.attrs["projection_lon_0"], 113.010559, places=5)
        self.assertAlmostEqual(renamed.attrs["projection_lat_0"], 23.144722, places=5)
        self.assertTrue(np.isfinite(original.dBZ.values).any())
        for name in original.data_vars:
            np.testing.assert_equal(original[name].values, renamed[name].values)
