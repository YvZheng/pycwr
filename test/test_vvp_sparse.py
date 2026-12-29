"""Subsample the fitted wind field without thinning the input observations."""
import unittest
from unittest.mock import patch

import numpy as np
import xarray as xr

import pycwr.retrieve.WindField as wind
from test_public_science_contracts import make_radar


class SparseVVPTests(unittest.TestCase):
    def test_sampled_centers_match_dense_with_missing_gates(self):
        radar = make_radar()
        data = radar.fields[0]["V"].values
        data[::7, 3:7] = np.nan
        data[5, 1] = -999.0
        data[9, 7] += 12.0
        options = dict(az_num=9, bin_num=5, min_valid_fraction=0.85, max_range_km=11.0)
        dense = radar.retrieve_vvp(0, **options)
        for rays, gates in ((1, 3), (7, 1), (7, 3), (50, 20)):
            with self.subTest(azimuth_step=rays, range_step=gates):
                expected = dense.isel(azimuth=slice(None, None, rays), range=slice(None, None, gates))
                expected.attrs.update(azimuth_step=rays, range_step=gates)
                actual = radar.retrieve_vvp(0, azimuth_step=rays, range_step=gates, **options)
                xr.testing.assert_identical(actual, expected)

    def test_skips_unrequested_fits_and_incomplete_windows(self):
        radar = make_radar()
        solve = wind._solve_weighted_least_squares
        with patch.object(wind, "_solve_weighted_least_squares", wraps=solve) as fits:
            result = radar.retrieve_vvp(0, az_num=9, bin_num=3, azimuth_step=7, range_step=3)
        # Rays 0..35 include the north crossing. Gate 0 has no complete window.
        self.assertEqual(fits.call_count, 6 * 3)
        self.assertEqual(result.u.shape, (6, 4))
        self.assertTrue(np.isnan(result.u.values[:, 0]).all())
        np.testing.assert_equal(result.valid_count.values[:, 0], 0)
        np.testing.assert_equal(result.valid_count.values[:, 1:], 27)
        np.testing.assert_allclose(result.u.values[:, 1:], 8.0, atol=1e-6)
        np.testing.assert_allclose(result.v.values[:, 1:], -4.0, atol=1e-6)

    def test_zero_fit_residual_receives_unit_weight(self):
        with np.errstate(divide="raise"):
            fit = wind._solve_weighted_least_squares(np.ones((5, 1)), np.arange(-2., 3.))
        self.assertEqual(fit["weights"][2], 1.0)
        self.assertEqual(fit["coefficients"][0], 0.0)

    def test_volume_worker_returns_the_same_sampled_grid(self):
        radar = make_radar()
        field = radar.get_sweep_field(0, "V", range_mode="aligned", sort_by_azimuth=True)
        options = dict(az_num=9, bin_num=5, azimuth_step=8, range_step=3, fillvalue=-999.0,
                       min_valid_fraction=0.7, min_valid_count=20, min_azimuth_coverage_deg=0.0,
                       min_azimuth_sector_count=2, max_condition_number=1e9)
        task = dict(options, sweep=0, selected_field="V", range_mode="aligned", values=field.values)
        for key in ("azimuth", "elevation", "range", "x", "y", "z"):
            task[key] = field[key].values
        result = wind._run_vvp_worker(task)
        expected = radar.retrieve_vvp(0, **options)
        for key in (*expected.data_vars, "azimuth", "elevation", "range", "x", "y", "z"):
            np.testing.assert_equal(result[key], expected[key].values)
        for step in ("range_step", "azimuth_step"):
            with self.assertRaisesRegex(ValueError, "positive"):
                wind._run_vvp_worker(dict(task, **{step: 0}))


class WindStorageTests(unittest.TestCase):
    options = dict(sweeps=[0, 1, 2], az_num=9, bin_num=3, azimuth_step=6, range_step=3,
                   horizontal_radius_m=8000., horizontal_min_neighbors=1, vertical_tolerance_m=1000.)

    def test_aligned_and_native_winds_cannot_relabel_the_other_grid(self):
        for grid, x, y, dx in (("xy", 3000., 3000., 1000.), ("lonlat", 120.03, 30.03, 0.01)):
            with self.subTest(grid=grid):
                radar = make_radar()
                store = getattr(radar, "add_product_WIND_VOLUME_" + grid)
                store([x], [y], [400.], **self.options)
                previous = radar.product.copy(deep=True)
                with self.assertRaisesRegex(ValueError, "shared with"):
                    store([x + dx], [y], [500.], range_mode="native", **self.options)
                xr.testing.assert_identical(radar.product, previous)
                store([x], [y], [400.], range_mode="native", **self.options)
                for key in previous.data_vars:
                    xr.testing.assert_identical(radar.product[key], previous[key])
                    np.testing.assert_equal(radar.product[key + "_native"].values, previous[key].values)

    def test_default_products_and_datetime_coordinates_roundtrip_netcdf(self):
        from pathlib import Path
        import tempfile

        from pycwr.configure.default_config import DEFAULT_METADATA

        radar = make_radar()
        cases = (
            radar.scan_info, radar.fields[0], radar.ordered_az().fields[0],
            radar.retrieve_vad(), radar.retrieve_vvp(0, az_num=9, bin_num=3),
            radar.retrieve_wind_volume_xy([3000.], [3000.], [400.], **self.options),
            radar.retrieve_wind_volume_lonlat([120.03], [30.03], [400.], **self.options),
        )
        with tempfile.TemporaryDirectory() as folder:
            for i, dataset in enumerate(cases):
                with self.subTest(dataset=i):
                    dest = Path(folder) / "wind.nc"
                    dataset.to_netcdf(dest)
                    with xr.open_dataset(dest) as restored:
                        for name, variable in dataset.variables.items():
                            np.testing.assert_equal(restored[name].values, variable.values)
                            if variable.dtype.kind == "M":
                                self.assertEqual(restored[name].encoding["calendar"], "gregorian")
        for name in ("time", "start_time", "end_time"):
            self.assertEqual(DEFAULT_METADATA[name]["calendar"], "gregorian")
        vad = radar.retrieve_vad(max_range_km=9.)
        self.assertEqual(vad.attrs["max_range_km"], 9.)
