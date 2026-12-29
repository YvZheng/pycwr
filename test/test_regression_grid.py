"""Grid-product consistency checks that also serve as low-level examples."""

import subprocess
import sys
import unittest
import warnings

import numpy as np


class RadarGridConsistencyTests(unittest.TestCase):
    def test_exact_ray_and_north_seam_choose_the_same_neighbours(self):
        from pycwr.core import RadarGrid, RadarGridC

        az = np.array([0., 90., 132.36328125, 180., 270.])
        gates = np.array([500., 1500.])
        field = np.repeat([[-999.], [12.], [-999.], [18.], [31.]], 2, axis=1)
        rays = np.array([[-1e-6, 360. - 1e-12, 0., 360., az[2] - 1e-6, az[2] - 1e-12, az[2]]])
        x, y, _ = RadarGrid.antenna_to_cartesian(1000., rays, .5, 100.)
        for backend in (RadarGrid, RadarGridC):
            actual = backend.ppi_to_grid(az, gates, .5, field, 100., x, y, -999.)
            np.testing.assert_allclose(actual, [[31., 12., 12., 12., 12., 18., 18.]])

    def test_single_sweep_width_is_consistent_across_backends(self):
        from pycwr.core import RadarGrid, RadarGridC

        az = np.arange(4.) * 90
        gates = np.array([500., 1500.])
        field = np.full((4, 2), 15.)
        x, y, z = RadarGrid.antenna_to_cartesian(1000., np.array([[90.]]), .75, 100.)
        args = ([az], [gates], np.array([.5]), [field], 100., x, y, z.item(), -999.)
        for backend in (RadarGrid, RadarGridC):
            self.assertEqual(backend.get_CAPPI_xy(*args).item(), 15.)
            self.assertEqual(backend.get_CAPPI_xy(*args, beam_width_deg=.1).item(), -999.)
            for width in (0., -1., np.nan, np.inf, -np.inf):
                with self.assertWarnsRegex(RuntimeWarning, "beam_width_deg") as warning:
                    self.assertEqual(backend.get_CAPPI_xy(*args, beam_width_deg=width).item(), 15.)
                self.assertEqual(warning.filename, __file__)
                with self.assertWarns(RuntimeWarning):
                    outside = backend.get_CAPPI_xy(*args[:7], 200., -999., beam_width_deg=width)
                self.assertEqual(outside.item(), -999.)

    def test_missing_gate_uses_same_side_after_projection(self):
        from pycwr.core import RadarGrid, RadarGridC

        # At an internal node searchsorted(side="right") chooses the next
        # interval. A missing node must not switch neighbours due to roundoff.
        az = np.array([0., 180.])
        gates = np.array([1500., 1750., 2000.])
        field = np.tile([39.5, -999., -26.], (2, 1))
        ranges = np.array([[1749.99, 1750. - 2e-12, 1750., 1750. + 2e-12, 1750.01]])
        x, y, _ = RadarGrid.antenna_to_cartesian(ranges, 0., 1.5, 299.)
        for backend in (RadarGrid, RadarGridC):
            actual = backend.ppi_to_grid(az, gates, 1.5, field, 299., x, y, -999.)
            np.testing.assert_allclose(actual, [[39.5, -26., -26., -26., -26.]])

    def test_range_endpoints_survive_projection_roundoff(self):
        from pycwr.core import RadarGrid, RadarGridC

        az = np.array([0., 180.])
        gates = np.array([75., 72975.])
        field = np.array([[10., 20.], [10., 20.]])
        tilt = 2.7899999618530273  # ZG170, second recorded sweep
        distances = np.array([[74.99, 75., 72975., 72975.01]])
        x, y, _ = RadarGrid.antenna_to_cartesian(distances, 0., tilt, 100.)
        for backend in (RadarGrid, RadarGridC):
            actual = backend.ppi_to_grid(az, gates, tilt, field, 100., x, y, -999.)
            np.testing.assert_allclose(actual, [[-999., 10., 20., -999.]])

    def test_cappi_sweep_edge_roundoff_and_half_beam(self):
        from pycwr.core import RadarGrid, RadarGridC

        az = np.array([0., 180.])
        gates = np.array([500., 1500.])
        field = np.full((2, 2), 10.)
        x, y = np.array([[1000.]]), np.array([[0.]])
        for backend in (RadarGrid, RadarGridC):
            el = backend.cartesian_to_antenna(1000., 0., 50., 0.)[2]
            for offset, expected in [(1e-14, 10.), (1e-5, -999.)]:
                for sign in (-1., 1.):
                    edge = el + sign * offset
                    for angles in ([edge + sign * .5], sorted([edge, edge + sign])):
                        n = len(angles)
                        actual = backend.get_CAPPI_xy(
                            [az] * n, [gates] * n, np.array(angles), [field] * n,
                            0., x, y, 50., -999.)
                        np.testing.assert_allclose(actual, [[expected]])

    def test_immutable_range_and_radar_inputs(self):
        from pycwr.core import RadarGrid, RadarGridC

        az = np.array([0., 90., 180., 270.])
        gates = np.array([500., 1500.])
        field = np.full((4, 2), 15.)
        elevation = np.array([0.])
        x = np.array([[0.]])
        y = np.array([[1000.]])
        for a in (az, gates, field, elevation, x, y):
            a.setflags(write=False)
        args = ([az], [gates], elevation, [field], 0., x, y)
        for backend in (RadarGrid, RadarGridC):
            np.testing.assert_allclose(backend.get_CR_xy(*args, -999.), [[15.]])
            np.testing.assert_allclose(backend.get_CAPPI_xy(*args, 0., -999.), [[15.]])

    def test_python_grid_accepts_compiled_and_legacy_angle_keywords(self):
        from pycwr.core import RadarGrid, RadarGridC

        expected = RadarGridC.antenna_to_cartesian(1500., 90., 1., 100.)
        for backend in (RadarGrid, RadarGridC):
            pos = backend.antenna_to_cartesian(ranges=1500., azimuth=90., elevation=1., h=100.)
            np.testing.assert_allclose(pos, expected, atol=1e-8)
        legacy = RadarGrid.antenna_to_cartesian(ranges=1500., azimuths=90., elevations=1., h=100.)
        np.testing.assert_allclose(legacy, expected, atol=1e-8)
        with self.assertRaises(TypeError):
            RadarGrid.antenna_to_cartesian(1500., azimuth=80., azimuths=90., elevation=1., h=100.)

    def test_load_radargrid_backend_falls_back_on_numpy_abi_warning(self):
        from pycwr import core

        def fake_import(_name, _package=None):
            warnings.warn(
                "numpy.ndarray size changed, may indicate binary incompatibility. Expected 16 from C header, got 96 from PyObject",
                RuntimeWarning,
            )
            return object()

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            backend = core._load_radargrid_backend(import_module=fake_import)

        self.assertIs(backend, core.RadarGrid)
        self.assertTrue(any("Falling back to pycwr.core.RadarGrid" in str(item.message) for item in caught))

    def test_grid_consumers_share_fallback_on_first_import(self):
        # A new interpreter is required to catch eager imports before the ABI check.
        subprocess.run([sys.executable, "-c", """
import importlib.abc, importlib.util, sys, warnings

class IncompatibleGrid(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    calls = 0

    def find_spec(self, fullname, path=None, target=None):
        if fullname == "pycwr.core.RadarGridC":
            self.calls += 1
            return importlib.util.spec_from_loader(fullname, self)

    def exec_module(self, module):
        raise ValueError("numpy.dtype size changed")

loader = IncompatibleGrid()
sys.meta_path.insert(0, loader)
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    from pycwr.core import NRadar, RadarGrid, RadarGridC
    from pycwr.core.RadarGridC import xy_to_azimuth
    from pycwr.interp import RadarInterp
assert loader.calls == 1
assert RadarGridC is RadarGrid
assert NRadar.get_CR_xy is RadarGrid.get_CR_xy
assert RadarInterp.get_CAPPI_3d is RadarGrid.get_CAPPI_3d
assert any("Falling back" in str(item.message) for item in caught)
"""], check=True)

    @staticmethod
    def _synthetic_volume(sweep_values):
        azimuth = np.array([0.0, 90.0, 180.0, 270.0], dtype=np.float64)
        ranges = np.array([1000.0, 2000.0], dtype=np.float64)
        vol_azimuth = [azimuth.copy(), azimuth.copy()]
        vol_range = [ranges.copy(), ranges.copy()]
        fix_elevation = np.array([1.0, 2.0], dtype=np.float64)
        vol_value = [
            np.full((azimuth.size, ranges.size), sweep_values[0], dtype=np.float64),
            np.full((azimuth.size, ranges.size), sweep_values[1], dtype=np.float64),
        ]
        return vol_azimuth, vol_range, fix_elevation, vol_value

    def _target_grid(self, radar_height):
        from pycwr.core.transforms import antenna_to_cartesian_cwr

        x, y, z = antenna_to_cartesian_cwr(
            np.array([1500.0], dtype=np.float64),
            np.array([0.0], dtype=np.float64),
            np.array([1.5], dtype=np.float64),
            radar_height,
        )
        return (
            np.array([[x[0]]], dtype=np.float64),
            np.array([[y[0]]], dtype=np.float64),
            np.array([z[0]], dtype=np.float64),
        )

    def test_get_cappi_3d_python_and_cython_match(self):
        from pycwr.core import RadarGrid

        try:
            from pycwr.core import RadarGridC
        except ImportError:
            self.skipTest("RadarGridC extension is not available")

        radar_height = 100.0
        vol_azimuth, vol_range, fix_elevation, vol_value = self._synthetic_volume((10.0, 20.0))
        grid_x, grid_y, levels = self._target_grid(radar_height)

        py_value = RadarGrid.get_CAPPI_3d(
            vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, grid_x, grid_y, levels, -999.0
        )
        cy_value = RadarGridC.get_CAPPI_3d(
            vol_azimuth, vol_range, fix_elevation, vol_value, radar_height, grid_x, grid_y, levels, -999.0
        )

        self.assertTrue(np.allclose(py_value, cy_value, rtol=1e-10, atol=1e-6))
        self.assertTrue(np.isclose(py_value[0, 0, 0], 15.0, rtol=0.0, atol=1e-6))

    def test_get_mosaic_cappi_3d_python_and_cython_match(self):
        from pycwr.core import RadarGrid

        try:
            from pycwr.core import RadarGridC
        except ImportError:
            self.skipTest("RadarGridC extension is not available")

        radar_height = np.array([100.0, 100.0], dtype=np.float64)
        radar_x = np.array([0.0, 0.0], dtype=np.float64)
        radar_y = np.array([0.0, 0.0], dtype=np.float64)
        grid_x, grid_y, levels = self._target_grid(radar_height[0])

        vol_azimuth = []
        vol_range = []
        fix_elevation = []
        vol_value = []
        for sweep_values in ((10.0, 20.0), (30.0, 40.0)):
            radar_vol_azimuth, radar_vol_range, radar_fix_elevation, radar_vol_value = self._synthetic_volume(sweep_values)
            vol_azimuth.append(radar_vol_azimuth)
            vol_range.append(radar_vol_range)
            fix_elevation.append(radar_fix_elevation)
            vol_value.append(radar_vol_value)

        py_value = RadarGrid.get_mosaic_CAPPI_3d(
            vol_azimuth, vol_range, fix_elevation, vol_value, radar_x, radar_y, radar_height, grid_x, grid_y, levels, -999.0
        )
        cy_value = RadarGridC.get_mosaic_CAPPI_3d(
            vol_azimuth, vol_range, fix_elevation, vol_value, radar_x, radar_y, radar_height, grid_x, grid_y, levels, -999.0
        )

        self.assertTrue(np.allclose(py_value, cy_value, rtol=1e-10, atol=1e-6))
        self.assertTrue(np.isclose(py_value[0, 0, 0], 35.0, rtol=0.0, atol=1e-6))

    def test_get_cappi_xy_single_sweep_python_and_cython_match(self):
        from pycwr.core import RadarGrid
        from pycwr.core.transforms import antenna_to_cartesian_cwr

        try:
            from pycwr.core import RadarGridC
        except ImportError:
            self.skipTest("RadarGridC extension is not available")

        radar_height = 100.0
        azimuth = np.array([0.0, 90.0, 180.0, 270.0], dtype=np.float64)
        ranges = np.array([1000.0, 2000.0], dtype=np.float64)
        fix_elevation = np.array([1.0], dtype=np.float64)
        vol_azimuth = [azimuth.copy()]
        vol_range = [ranges.copy()]
        vol_value = [np.full((azimuth.size, ranges.size), 10.0, dtype=np.float64)]
        x, y, _ = antenna_to_cartesian_cwr(
            np.array([1500.0], dtype=np.float64),
            np.array([0.0], dtype=np.float64),
            np.array([1.0], dtype=np.float64),
            radar_height,
        )
        grid_x = np.array([[x[0]]], dtype=np.float64)
        grid_y = np.array([[y[0]]], dtype=np.float64)

        py_value = RadarGrid.get_CAPPI_xy(
            vol_azimuth,
            vol_range,
            fix_elevation,
            vol_value,
            radar_height,
            grid_x,
            grid_y,
            126.0,
            -999.0,
        )
        cy_value = RadarGridC.get_CAPPI_xy(
            vol_azimuth,
            vol_range,
            fix_elevation,
            vol_value,
            radar_height,
            grid_x,
            grid_y,
            126.0,
            -999.0,
        )

        self.assertTrue(np.allclose(py_value, cy_value, rtol=1e-10, atol=1e-6))
        self.assertTrue(np.isclose(py_value[0, 0], 10.0, rtol=0.0, atol=1e-6))


if __name__ == "__main__":
    unittest.main()
