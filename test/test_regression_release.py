"""Regression checks for volume processing and public export contracts."""
import unittest

import numpy as np

from pycwr.core import RadarGrid, RadarGridC
from pycwr.core.RadarProduct import derive_et, derive_vil, dBZ_to_linear
from pycwr.io.util import get_radar_info, get_radar_sitename
from pycwr.qc.attenuation import correct_attenuation_kdp, pia_from_kdp
from test_public_science_contracts import make_radar


class VolumeRegressionTests(unittest.TestCase):
    def test_station_code_precedes_timestamp_and_can_end_filename(self):
        expected = get_radar_info("Z9200.bin")
        for name in ("20260329_Z_RADR_I_Z9200_060000.bin", "Z9200", "9200"):
            self.assertEqual(get_radar_info(name), expected)
            self.assertEqual(get_radar_sitename(name), "GuangZhou")

    def test_export_field_iterables_preserve_selection_and_cache_key(self):
        radar = make_radar(native=True)
        for export in (radar.to_pyart_radar, radar.to_xradar_sweeps, radar.to_xradar):
            with self.subTest(export=export.__name__):
                kwargs = {} if export == radar.to_xradar_sweeps else {"strict": False}
                expected = export(field_names=["dBZ"], **kwargs)
                for fields in (iter(["dBZ"]), "dBZ", np.array(["dBZ"])):
                    self.assertIs(export(field_names=fields, **kwargs), expected)
                self.assertIsNot(export(field_names=iter(["V"]), **kwargs), expected)

    def test_qc_shared_kdp_uses_each_rays_mask(self):
        ref = np.array([[10.0, np.nan, 10.0], [10.0, 10.0, 10.0]])
        corrected, pia, _, _ = correct_attenuation_kdp(ref, np.ones(3), 1.0, gamma=0.5)
        np.testing.assert_allclose(pia, [[1.0, np.nan, 1.0], [1.0, 2.0, 3.0]])
        np.testing.assert_allclose(corrected, ref + pia)

    def test_masked_gates_reset_attenuation(self):
        mask = np.ma.array([True, True, True], mask=[False, True, False])
        np.testing.assert_allclose(
            pia_from_kdp([1.0, 1.0, 1.0], 1.0, gamma=0.5, mask=mask), [1.0, np.nan, 1.0]
        )
        self.assertTrue(np.isnan(dBZ_to_linear(np.ma.array([50], mask=True))[0]))

    def test_vertical_products_are_independent_of_level_order(self):
        levels = np.array([1000.0, 2000.0, 3000.0])
        volume = np.array([35.0, 20.0, 10.0])[:, None, None]
        for derive in (derive_et, derive_vil):
            with self.subTest(product=derive.__name__):
                np.testing.assert_allclose(derive(volume[::-1], levels[::-1]), derive(volume, levels))
                for bad in ([1, 2], [1, 2, 2], [1, np.nan, 3]):
                    with self.assertRaises(ValueError):
                        derive(volume, bad)

    def test_shared_coordinates_cannot_relabel_existing_product(self):
        radar = make_radar(native=True)
        axis = np.array([2000.0, 3000.0])
        radar.add_product_CR_xy(axis, axis, range_mode="native")
        before = radar.product.copy(deep=True)
        with self.assertRaisesRegex(ValueError, "x_cr"):
            radar.add_product_CR_xy(axis + 1000.0, axis, range_mode="aligned")
        self.assertTrue(radar.product.identical(before))
        radar.add_product_CR_xy(axis, axis, range_mode="aligned")
        self.assertIn("CR", radar.product)

    def test_redrawing_product_can_resize_only_its_own_axes(self):
        wide = np.linspace(-0.05, 0.05, 9)
        tight = np.linspace(-0.02, 0.02, 5)
        for method, args in (("add_product_CR_lonlat", ()), ("add_product_CAPPI_lonlat", (500.,))):
            with self.subTest(method=method):
                radar, fresh = make_radar(), make_radar()
                for obj in (radar, fresh):
                    obj.add_product_CR_xy(wide * 1e5, wide * 1e5)
                render = getattr(radar, method)
                render(120 + wide, 30 + wide, *args)
                render(120 + tight, 30 + tight, *args)
                getattr(fresh, method)(120 + tight, 30 + tight, *args)
                self.assertTrue(radar.product.identical(fresh.product))
                render(120 + tight, 30 + tight, *args, range_mode="aligned")
                before = radar.product.copy(deep=True)
                with self.assertRaisesRegex(ValueError, "shared with"):
                    render(120 + wide, 30 + wide, *args)
                self.assertTrue(radar.product.identical(before))

    def test_auxiliary_coordinates_prevent_resize_and_relabelling(self):
        radar = make_radar()
        axis = np.array([2000., 3000.])
        radar.add_product_CR_xy(axis, axis)
        radar.product.coords["aux"] = ("y_cr", [1, 2])
        before = radar.product.copy(deep=True)
        for x in (axis, np.append(axis, 4000.)):
            with self.subTest(x=x), self.assertRaisesRegex(ValueError, "shared with aux"):
                radar.add_product_CR_xy(x, axis + 500.)
            self.assertTrue(radar.product.identical(before))

    def test_grid_shapes_are_checked_before_interpolation(self):
        axis = np.array([0.0, 180.0])
        grid = np.zeros((1, 2))
        for backend in (RadarGrid, RadarGridC):
            with self.subTest(backend=backend.__name__):
                with self.assertRaises(ValueError):
                    backend.ppi_to_grid(axis, axis, 1.0, np.ones((2, 2)), 0.0, grid, grid.T, -999.0)
                with self.assertRaises(ValueError):
                    backend.get_CAPPI_xy([axis], [axis], np.array([1.0]), [grid], 0.0, grid, grid, 1000.0, -999.0)
                with self.assertRaises(ValueError):
                    backend.get_mosaic_CAPPI_3d([], [], [], [], axis, axis, np.array([]), grid, grid, axis, -999.0)

    def test_masked_samples_are_excluded_from_grids_and_display(self):
        from pycwr.draw._plot_core import as_numpy
        from pycwr.qc.polarimetric import despeckle_mask

        data = np.ma.array(np.full((2, 2), 40.0), mask=True)
        self.assertTrue(np.isnan(as_numpy(data)).all())
        self.assertFalse(despeckle_mask(data, min_size=1).any())
        az = np.array([0.0, 180.0])
        gates = np.array([500.0, 1500.0])
        x, y = np.array([[0.0]]), np.array([[1000.0]])
        for backend in (RadarGrid, RadarGridC):
            ppi = backend.ppi_to_grid(az, gates, 0.0, data, 0.0, x, y, -999.0)
            np.testing.assert_array_equal(ppi, [[-999.0]])
            cappi = backend.get_CAPPI_xy([az], [gates], np.array([0.0]), [data], 0.0, x, y, 0.0, -999.0)
            np.testing.assert_array_equal(cappi, [[-999.0]])

    def test_composite_ignores_positive_fill_and_missing_planes(self):
        az = np.array([0.0, 180.0])
        gates = np.array([500.0, 1500.0])
        x, y = np.array([[0.0]]), np.array([[1000.0]])
        planes = [np.full((2, 2), v) for v in (999.0, -10.0, np.nan, -15.0)]
        for backend in (RadarGrid, RadarGridC):
            result = backend.get_CR_xy([az] * 4, [gates] * 4, np.arange(4.0), planes, 0.0, x, y, 999.0)
            np.testing.assert_allclose(result, [[-10.0]])

    def test_viewer_refreshes_when_archive_replaced_at_same_timestamp(self):
        import os
        from pathlib import Path
        import tempfile
        from unittest.mock import patch
        from pycwr.GraphicalInterface.web_app import RadarFileCache

        with tempfile.TemporaryDirectory() as root, patch(
            "pycwr.GraphicalInterface.web_app.read_auto", side_effect=["first", "second"]
        ):
            path = Path(root) / "current.bin"
            path.write_bytes(b"one")
            timestamp = path.stat().st_mtime_ns
            cache = RadarFileCache()
            self.assertEqual(cache.get(path), "first")
            self.assertEqual(cache.get(path), "first")
            replacement = Path(root) / "new.bin"
            replacement.write_bytes(b"two")
            os.utime(replacement, ns=(timestamp, timestamp))
            replacement.replace(path)
            self.assertEqual(cache.get(path), "second")

    def test_empty_phase_windows_stay_missing_without_runtime_warnings(self):
        import warnings
        from pycwr.qc.polarimetric import phidp_texture, smooth_phidp

        phase = np.array([[np.nan] * 9, [3.0] * 9])
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            smoothed = smooth_phidp(phase)
            texture = phidp_texture(phase)
        np.testing.assert_allclose(smoothed, phase)
        self.assertTrue(np.isnan(texture[0]).all())
        np.testing.assert_allclose(texture[1], 0.0)

    def test_reflectivity_and_doppler_gate_spacing_are_independent(self):
        import io
        from pycwr.io.WSR98DFile import WSR98D2NRadar, WSR98DBaseData
        from test_public_io_contracts import wsr98d_fixture

        raw = WSR98DBaseData(io.BytesIO(wsr98d_fixture()))
        cuts = raw.header["CutConfig"].copy()
        cuts["LogResolution"] = 32768 + 6250
        raw.header["CutConfig"] = cuts
        bridge = WSR98D2NRadar(raw)
        np.testing.assert_allclose(bridge.get_dbz_range_per_radial(3), [62.5, 125., 187.5])
        np.testing.assert_allclose(bridge.get_range_per_radial(3), [250., 500., 750.])
