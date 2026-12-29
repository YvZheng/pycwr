"""Section colours, class IDs and source flags on native and aligned grids."""
import io
import os
from pathlib import Path
import tempfile
import unittest

import matplotlib
import numpy as np
import xarray as xr

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgba

import test_examples_sections as examples
from test_sab_standard import _SITE, _volume as sab_volume
from test_wsr98d_flags import _volume as wsr_volume
from test_wsr98d_rhi import _rhi
from pycwr.draw.VerticalSectionPlot import VerticalSection
from pycwr import read_auto
from pycwr.draw import Graph, plot_ppi, plot_rhi, plot_section


def _facecolors(mesh, shape):
    mesh.figure.canvas.draw()
    return mesh.get_facecolors().reshape(*shape, 4)


class SectionFlagTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_negative_sweep_on_native_and_aligned_grids(self):
        radar = read_auto(io.BytesIO(sab_volume(ref=bytes([0, 1, 75, 76, 216]))), **_SITE)
        self.assertTrue(radar.has_extended_field(-1, "dBZ"))
        for mode, width in (("native", 5), ("aligned", 8)):
            field = radar.get_sweep_field(-1, "dBZ", mode)
            self.assertEqual(field.shape, (2, width))
            self.assertIs(field, radar.get_sweep_field(0, "dBZ", mode))
            for code in (0, 1):
                mask = radar.get_gate_mask(-1, "dBZ", code, mode)
                self.assertEqual(mask.shape, field.shape)
                np.testing.assert_equal(mask, radar.get_gate_mask(0, "dBZ", code, mode))
            section = radar.extract_rhi(0, range_mode=mode)
            self.assertEqual(section.gate_code.shape, (1, width))
            np.testing.assert_equal(section.gate_code.values[0] == 1, radar.get_range_folded(0, "dBZ", mode)[0])
        mesh = plot_ppi(radar, sweep=-1, field="dBZ", folded_color="purple").artist
        np.testing.assert_equal(_facecolors(mesh, (2, 5))[0, 1], to_rgba("purple"))
        for get in (radar.get_native_sweep_field, radar.get_sweep_field, radar.get_range_folded):
            with self.assertRaises(IndexError):
                get(-2, "dBZ")

    def test_codes_after_azimuth_sort_and_netcdf_round_trip(self):
        codes = [0, 1, 2, 3, 4, 5, 107, 60, 1, 0]
        data = wsr_volume([(90, {"dBZ": codes[::-1]}), (0, {"dBZ": codes})])
        radar = read_auto(io.BytesIO(data))
        for sorted_az in (False, True):
            if sorted_az:
                radar.ordered_az(inplace=True)
            section = radar.extract_rhi(360)
            self.assertIn("gate_code", section.coords)
            self.assertNotIn("gate_code", section.data_vars)
            np.testing.assert_equal(section.gate_code.values[0], np.minimum(codes, 5))
            np.testing.assert_equal(np.isnan(section.dBZ.values[0]), np.array(codes) < 5)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "section.nc"
            section.to_netcdf(path, engine="scipy")
            with xr.open_dataset(path, engine="scipy") as decoded:
                self.assertIn("gate_code", decoded.coords)
                np.testing.assert_equal(decoded.gate_code.values, section.gate_code.values)
                np.testing.assert_equal(decoded.gate_code.attrs["flag_values"], np.arange(6))

    def test_native_rhi_easy_and_graph_distinguish_flagged_nan(self):
        radar = examples.SectionExtractionTests()._build_rhi_prd()
        codes = np.tile([0, 1, 2, 3], (3, 1))
        radar.fields[0].dBZ.values[:] = np.nan
        radar.gate_flags = {
            code: {"dBZ": {0: {"native": np.packbits(codes == code, axis=1)}}} for code in (0, 1, 2)
        }
        np.testing.assert_equal(radar.extract_rhi().gate_code.values, codes)
        options = dict(missing_color="white", under_color="transparent", folded_color="purple", cbar=False)
        _, ax = plt.subplots()
        for mesh in (plot_rhi(radar, **options).artist, Graph(radar).plot_rhi(ax, 0, "dBZ", **options)):
            colors = _facecolors(mesh, codes.shape)
            np.testing.assert_equal(colors[0], [to_rgba(c) for c in ("none", "purple", "white", "white")])
        radar.fields[0].dBZ.values[:, 1] = 42.
        self.assertTrue((radar.extract_rhi().gate_code.values[:, 1] == 5).all())
        custom = plot_rhi(radar, cmap="viridis", cbar=False).artist
        self.assertFalse(hasattr(custom.norm, "flags"))

    def test_mixed_neighbours_and_padding_do_not_invent_flags(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd(elevations=(3., 1.))
        radar.fields[0] = radar.fields[0].isel(range=slice(0, 4))
        radar.fields[0].dBZ.values[:] = np.nan
        codes = np.zeros((8, 4), dtype=np.uint8)
        codes[0, :2] = 1
        codes[1, 1:3] = 1
        radar.gate_flags = {
            code: {"dBZ": {0: {"native": np.packbits(codes == code, axis=1)}}} for code in (0, 1)
        }
        cut = radar.extract_rhi(22.5)
        np.testing.assert_equal(cut.source_sweep.values, [1, 0])
        np.testing.assert_equal(cut.gate_code.values[0], [5] * 8)
        np.testing.assert_equal(cut.gate_code.values[1], [3, 1, 3, 0, 3, 3, 3, 3])
        self.assertTrue(np.isnan(cut.dBZ.values[1]).all())
        result = plot_rhi(radar, azimuth=22.5, missing_color="transparent", under_color="white",
                          folded_color="purple", cbar=False)
        colors = _facecolors(result.artist, cut.dBZ.shape)
        np.testing.assert_equal(colors[1, 1], to_rgba("purple"))
        np.testing.assert_equal(colors[1, 3], to_rgba("white"))
        np.testing.assert_equal(colors[1, 4:, 3], 0)

    def test_transect_does_not_overwrite_continuous_interpolation(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        radar.fields[0].dBZ.values[:, :4] = np.nan
        points = ((0., 1.), (0., 6.))
        original = radar.extract_section(*points, sample_spacing=250)
        self.assertNotIn("gate_code", original.coords)
        mask = np.isnan(radar.fields[0].dBZ.values)
        radar.gate_flags = {1: {"dBZ": {0: {"native": np.packbits(mask, axis=1)}}}}
        cut = radar.extract_section(*points, sample_spacing=250)
        np.testing.assert_equal(cut.dBZ.values, original.dBZ.values)
        self.assertEqual(cut.attrs["interpolation"], "linear")
        self.assertTrue((cut.gate_code.values[0, :8] == 1).all())
        self.assertTrue((cut.gate_code.values[1] == 5).all())
        result = plot_section(radar, *points, folded_color="purple", cbar=False)
        self.assertIn(1, result.artist.norm.flags)

    def test_classes_and_masks_are_nearest_in_both_section_types(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        for name in ("HCL", "QC_MASK", "other"):
            ids = [2, 8] if name == "HCL" else [0, 1]
            for field in radar.fields:
                field[name] = (("time", "range"), np.broadcast_to(np.tile(ids, 4)[:, None], (8, 8)))
                if name == "other":
                    field[name].attrs["flag_values"] = ids
            for az, expected in ((22.5, ids[0]), (31, ids[1]), (337.5, ids[1]), (-0.1, ids[0])):
                section = radar.extract_rhi(az, field_name=name)
                self.assertEqual(section.attrs["interpolation"], "nearest")
                np.testing.assert_equal(section[name].values, expected)
            section = radar.extract_section((1, 2), (5, 2), field_name=name, sample_spacing=50)
            np.testing.assert_equal(np.unique(section[name].values), ids)
        mesh = plot_rhi(radar, azimuth=31, field="HCL", cbar=False).artist
        np.testing.assert_equal(_facecolors(mesh, (2, 8))[..., 3], 1.)

    def test_nearest_does_not_fill_an_unobserved_sector_or_extrapolate(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd(azimuths=[355., 0., 5., 10.])
        for field in radar.fields:
            field["HCL"] = (("time", "range"), np.tile([2., 8.] * 4, (4, 1)))
        self.assertTrue(np.isnan(radar.extract_rhi(180., "HCL").HCL.values).all())
        np.testing.assert_equal(radar.extract_rhi(358., "HCL").HCL.values[0], [2, 8] * 4)
        section = radar.extract_section((0, 0), (0, 9), field_name="HCL")
        self.assertTrue(np.isnan(section.HCL.values[:, [0, -1]]).all())
        self.assertTrue(np.isfinite(section.HCL.values[:, 1:-2]).all())

    def test_exact_rhi_and_ppi_share_float32_thresholds(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        radar.metadata["original_container"] = "WSR98D"
        thresholds = np.array([.7, .9, .94, .95, .96, .97, .98, .99], dtype=np.float32)
        for field in radar.fields:
            field["CC"] = (("time", "range"), np.tile(thresholds.astype(float), (8, 1)))
        ppi = plot_ppi(radar, field="CC", cbar=False).artist
        rhi = plot_rhi(radar, azimuth=45., field="CC", cbar=False).artist
        np.testing.assert_equal(_facecolors(rhi, (2, 8))[0], _facecolors(ppi, (8, 8))[1])

    def test_native_rhi_selects_one_azimuth_and_uses_its_timestamp(self):
        blob = _rhi(azimuths=(90., 270.), fields=("dBZ", "V"), sizes=(4, 7))
        radar = read_auto(io.BytesIO(blob))
        del radar.fields[0]["V"]
        radar.fields[1].V.attrs["source"] = "west"
        self.assertEqual(radar.extract_rhi().dBZ.shape, (3, 4))
        self.assertEqual(radar.extract_rhi(0).attrs["target_azimuth"], 90.)
        cut = radar.extract_rhi(-85, field_name="V")
        self.assertEqual(cut.attrs["target_azimuth"], 270.)
        self.assertEqual(cut.V.attrs["source"], "west")
        np.testing.assert_equal(cut.source_sweep.values, 1)
        np.testing.assert_equal(cut.V.values, radar.fields[1].V.values)
        for mesh in (plot_rhi(radar, -85, field="V").artist, VerticalSection(radar).RHI(275., "V")):
            self.assertIn("00:00:04 RHI at 270.0", mesh.axes.get_title())
            np.testing.assert_equal(_facecolors(mesh, (3, 7))[0, 0], to_rgba("#7c007c"))
        cut.V.values[:, :] = -8
        np.testing.assert_equal(radar.fields[1].V.values[:, 2], [4., 5., 6.])

    def test_native_rhi_only_joins_contiguous_elevation_fragments(self):
        radar = read_auto(io.BytesIO(_rhi(azimuths=(45., 45.), sizes=(4, 7))))
        # The second cut retraces the first in reverse. It must remain separate.
        self.assertEqual(radar.extract_rhi().dBZ.shape, (3, 4))
        radar.fields[1].elevation.values[:] = [65, 70, 75]
        cut = radar.extract_rhi()
        self.assertEqual(cut.dBZ.shape, (6, 7))
        np.testing.assert_equal(cut.source_sweep.values, [0, 0, 0, 1, 1, 1])
        np.testing.assert_equal(cut.gate_code.values[:3, 4:], 3)
        np.testing.assert_equal(cut.gate_code.values[:, 0], 1)
        np.testing.assert_equal(cut.gate_code.values[:, 1], 0)
        self.assertTrue(np.isnan(cut.dBZ.values[:3, 4:]).all())
        radar.fields[1] = radar.fields[1].assign_coords(time=radar.fields[1].time + np.timedelta64(5, "m"))
        self.assertEqual(radar.extract_rhi().dBZ.shape, (3, 4))

    def test_nearest_range_tie_and_missing_class(self):
        radar = examples.SectionExtractionTests()._build_ppi_prd()
        values = np.array([[2., np.nan, 8.], [8., 2., 8.]])
        flags = {1: np.packbits(np.isnan(values), axis=1)}
        result, codes = radar._sample_ppi_strip(
            [10., 20.], [100., 200., 300.], values, [10.] * 4, [99., 150., 151., 250.],
            nearest=True, masks=flags,
        )
        np.testing.assert_equal(result, [np.nan, 2., np.nan, np.nan])
        np.testing.assert_equal(codes, [3, 5, 1, 1])

    @unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
    def test_real_sab_exact_doppler_ray_retains_flags(self):
        path = Path(os.environ["PYCWR_SAMPLE_DIR"]) / "Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin"
        if not path.exists():
            self.skipTest(path.name)
        radar = read_auto(path)
        self.assertEqual(radar.get_sweep_field(-1, "dBZ").shape, radar.get_range_folded(-1, "dBZ").shape)
        ray = np.argmax(radar.get_range_folded(0, "V").sum(axis=1))
        azimuth = float(radar.fields[0].azimuth.values[ray])
        cut = radar.extract_rhi(azimuth, "V")
        row = int(np.flatnonzero(cut.source_sweep.values == 0)[0])
        mesh = plot_rhi(radar, azimuth=azimuth, field="V", under_color="white", folded_color="purple").artist
        rgba = _facecolors(mesh, cut.V.shape)
        for code, color in ((0, "white"), (1, "purple")):
            mask = radar.get_gate_mask(0, "V", code)[ray]
            self.assertTrue(mask.any())
            np.testing.assert_equal(cut.gate_code.values[row] == code, mask)
            np.testing.assert_equal(rgba[row, mask], np.tile(to_rgba(color), (mask.sum(), 1)))
