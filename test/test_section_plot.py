"""Check plotted positions and masks for transects and vertical azimuth scans."""
import unittest

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import test_examples_sections as examples
from pycwr.core.transforms import cartesian_to_geographic_aeqd
from pycwr.draw import get_color_scale, plot_rhi, plot_section, plot_section_lonlat
from pycwr.draw._plot_core import _rhi_mesh_coordinates, section_dataset_to_arrays
from pycwr.draw.VerticalSectionPlot import VerticalSection


class SectionPlotTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_legacy_title_helpers_remain_importable(self):
        from pycwr.draw import VerticalSectionPlot, easy
        from pycwr.draw._plot_core import default_sweep_title

        self.assertIs(VerticalSectionPlot.default_sweep_title, default_sweep_title)
        self.assertIs(easy.default_sweep_title, default_sweep_title)

    def test_legacy_velocity_panels_infer_a_shared_field_name(self):
        import xarray as xr

        x, z = np.meshgrid(np.arange(5) * 1000., [0., 1000.])
        values = xr.DataArray(np.tile([-2., -1., 0., 1., 2.], (2, 1)), name="V")
        for panels in (list, tuple):
            fig, ax = plt.subplots()
            mesh = VerticalSection.SectionPlot_VCS(
                fig, ax, None, panels([x, x]), panels([z, z]), panels([values, values]),
            )
            fig.canvas.draw()
            np.testing.assert_allclose(mesh.get_facecolors()[1:4, :3], 224 / 255)
            self.assertTrue(mesh.norm.signed)
        fig, ax = plt.subplots()
        mesh = VerticalSection.SectionPlot_VCS(fig, ax, None, [x], [z], [values], field_name="W")
        self.assertEqual(mesh.norm.table.number, 4)

    def test_section_float32_breaks_match_the_standalone_scale(self):
        for field in ("CC", "KDP"):
            scale = get_color_scale(field)
            values = np.tile(np.asarray(scale.levels, dtype="f4"), (2, 1))
            x, z = np.meshgrid(np.arange(values.shape[1]) * 1000., [0., 1000.])
            fig, ax = plt.subplots()
            mesh = VerticalSection.SectionPlot_VCS(fig, ax, None, x, z, values, field_name=field)
            fig.canvas.draw()
            np.testing.assert_allclose(mesh.get_facecolors(), scale.rgba(values).reshape(-1, 4))

    def test_legacy_map_and_dataset_sections_preserve_neutral_velocities(self):
        from test_public_science_contracts import make_radar

        radar = make_radar()
        lon, lat = cartesian_to_geographic_aeqd([1000., 5000.], [2000., 2000.], 120., 30.)
        for sweep in radar.fields:
            sweep.V.values[:] = 0.
            sweep["Vc"] = sweep.V.copy()
        for name in ("V", "Vc"):
            fig, ax = plt.subplots()
            mesh = VerticalSection.SectionPlot_VCS_map(
                fig, ax, None, (lon[0], lat[0]), (lon[1], lat[1]), name, radar,
            )
            fig.canvas.draw()
            np.testing.assert_allclose(mesh.get_facecolors()[:, :3], 224 / 255)
            section = radar.extract_section((1., 2.), (5., 2.), point_units="km", field_name=name)
            for variable in (name, None):
                fig, ax = plt.subplots()
                mesh = VerticalSection.SectionPlot_VCS(fig, ax, None, section, variable, None)
                fig.canvas.draw()
                np.testing.assert_allclose(mesh.get_facecolors()[:, :3], 224 / 255)

    def test_transect_axis_is_distance_from_start(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        for start, end in (((-5, 0), (5, 0)), ((4, 2), (-3, 3))):
            with self.subTest(start=start):
                section = radar.extract_section(start, end)
                x, _, _, _ = section_dataset_to_arrays(section)
                np.testing.assert_equal(x, np.broadcast_to(section.distance.values, x.shape))
                result = plot_section(radar, start=start, end=end)
                length = np.linalg.norm(np.subtract(end, start))
                np.testing.assert_allclose(result.ax.get_xlim(), (0, length))
                self.assertTrue(np.all(np.diff(result.artist.get_coordinates()[..., 0], axis=1) > 0))
                self.assertNotIn("Elevation", result.ax.get_title())

    def test_geographic_transect_uses_full_line(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        lon, lat = cartesian_to_geographic_aeqd([-4000., 3000.], [2000., 2000.], 120., 30.)
        result = plot_section_lonlat(radar, (lon[0], lat[0]), (lon[1], lat[1]))
        np.testing.assert_allclose(result.ax.get_xlim(), (0., 7.))
        self.assertTrue(np.all(np.diff(result.artist.get_coordinates()[..., 0], axis=1) > 0))

    def test_rhi_preserves_longer_beams_and_missing_gates(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        complete = radar.extract_rhi(azimuth=90.)
        radar.fields[1] = radar.fields[1].isel(range=slice(0, 3))
        cut = radar.extract_rhi(azimuth=90.)
        x, z, values, _ = section_dataset_to_arrays(cut)
        np.testing.assert_equal(x, cut.distance_ground.values)
        projected = _rhi_mesh_coordinates(cut, x, z)
        np.testing.assert_allclose(projected[0], complete.distance_ground.values)
        np.testing.assert_allclose(projected[1], complete.z.values)
        self.assertTrue(np.isnan(x[1, 3:]).all())
        result = plot_rhi(radar, azimuth=90.)
        mesh = result.artist.get_array().reshape(values.shape)
        np.testing.assert_equal(np.ma.filled(mesh, np.nan), values)
        self.assertTrue(np.isfinite(result.artist.get_coordinates()).all())
        self.assertIn("90.0", result.ax.get_title())
        self.assertIn("radar", result.ax.get_xlabel())
        del cut.attrs["radar_altitude_m"]
        for grid in _rhi_mesh_coordinates(cut, x, z):
            self.assertTrue(np.isfinite(grid).all())

    def test_rhi_padding_uses_each_sweeps_own_gate_spacing(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        radar.fields[1] = radar.fields[1].isel(range=slice(1, None, 2))
        section = radar.extract_rhi(azimuth=90.)
        x, z, _, _ = section_dataset_to_arrays(section)
        new_x, _ = _rhi_mesh_coordinates(section, x, z)
        self.assertTrue(np.all(np.diff(new_x, axis=1) > 0))
        result = plot_rhi(radar, azimuth=90.)
        self.assertAlmostEqual(result.ax.get_xlim()[1], np.nanmax(x) / 1000.0)

    def test_native_rhi_keeps_beam_geometry(self):
        radar = examples.SectionExtractionTests()._build_rhi_prd()
        section = radar.extract_rhi()
        x, _, _, _ = section_dataset_to_arrays(section)
        np.testing.assert_equal(x, section.distance_ground.values)
        self.assertFalse(np.array_equal(x[0], x[-1]))
        result = plot_rhi(radar)
        self.assertIn("RHI", result.ax.get_title())
        self.assertNotIn("Elevation", result.ax.get_title())
