"""Contracts for QX/T 836—2026 plots and the source masks they display."""
import hashlib
import io
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgba

from pycwr import read_auto
from pycwr.draw import Graph, get_color_scale, plot_ppi
from pycwr.draw._plot_core import build_colormap
from pycwr.draw.SingleRadarPlot import RadarGraph
from test_sab_standard import _SITE, _volume


class RadarColorTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_all_tables_match_transcribed_thresholds_and_rgb(self):
        # SHA-256 of the 226 printed lower bounds (little-endian float64,
        # with table 10's two punctuation errors resolved) and RGB triplets.
        # Table 15 uses level numbers. Low signal is checked separately.
        fields = ("R", "clear_air", "V", "SW", "ET", "VIL", "CS", "USP", "ZDR",
                  "LDR", "CC", "ΦDP", "KDP", "QPE", "HCL", "VWP")
        levels, colors = hashlib.sha256(), hashlib.sha256()
        for n, field in enumerate(fields, 1):
            with self.subTest(field=field):
                scale = get_color_scale(field, velocity_mode="table", hcl_mode="table",
                                        missing_color="black", under_color="black")
                self.assertEqual(scale.table_number, n)
                bounds = np.asarray(scale.levels, dtype="<f8")
                levels.update(bounds.tobytes())
                rgba = scale.rgba(bounds, bytes=True)
                colors.update(rgba[:, :3].tobytes())
                np.testing.assert_equal(rgba[:, 3], 255)
                np.testing.assert_equal(scale.rgba([np.nan], below_threshold=[True], bytes=True),
                                        [[0, 0, 0, 255]])
                for dtype in (np.float32, np.float64):
                    x = bounds.astype(dtype)
                    np.testing.assert_equal(scale.rgba(x, bytes=True), rgba)
                    if n != 15:
                        below = np.nextafter(x[1:], dtype(-np.inf))
                        above = np.nextafter(x, dtype(np.inf))
                        np.testing.assert_equal(scale.rgba(below, bytes=True), rgba[:-1])
                        np.testing.assert_equal(scale.rgba(above, bytes=True), rgba)
        self.assertEqual(levels.hexdigest(), "d9ee3bfad5a4e84c72753c2c044cb57bf57361d49e17ad64a2a198c007f7b2c4")
        self.assertEqual(colors.hexdigest(), "8dda888855967f23ab89a1707d4c9ed6b90d6c7e3640670c68ed88c539c4b87d")

    def test_missing_under_over_and_real_values_are_distinct(self):
        values = np.ma.array([np.nan, -np.inf, np.inf, 4.99, 5, 74.99, 75, 99, 20],
                             mask=[False] * 8 + [True])
        original = values.copy()
        scale = get_color_scale("CR", missing_color="white", under_color="black")
        rgba = scale.rgba(values, bytes=True)
        np.testing.assert_equal(rgba[:3], [[255, 255, 255, 255]] * 3)
        np.testing.assert_equal(rgba[3:], [[0, 0, 0, 255], [156, 156, 156, 255],
                                          [152, 84, 200, 255], [231, 0, 255, 255],
                                          [231, 0, 255, 255], [255, 255, 255, 255]])
        default = get_color_scale("reflectivity")
        np.testing.assert_equal(default.rgba(values)[:4], 1)
        np.testing.assert_equal(default.rgba([np.nan], range_folded=[True], bytes=True),
                                [[124, 0, 124, 255]])
        np.testing.assert_equal(values, original)
        np.testing.assert_equal(values.mask, original.mask)
        with self.assertRaisesRegex(ValueError, "shape"):
            default.rgba(values, range_folded=[True])

    def test_clear_air_and_automatic_vcp(self):
        for vcp in (11, 21, 31, 32):
            radar = read_auto(io.BytesIO(_volume(vcp=vcp)), **_SITE)
            mesh = plot_ppi(radar).artist
            self.assertEqual(mesh.norm.table.number, 2 if vcp >= 31 else 1)
            self.assertEqual(plot_ppi(radar, reflectivity_mode="precipitation").artist.norm.table.number, 1)
        scale = get_color_scale("Zc", reflectivity_mode="clear_air")
        np.testing.assert_equal(scale.rgba([-33, -32, -25, 0, 40], bytes=True),
                                [[255, 255, 255, 255], [44, 44, 44, 255], [60, 60, 60, 255],
                                 [140, 140, 140, 255], [252, 244, 100, 255]])
        with self.assertRaisesRegex(ValueError, "reflectivity_mode"):
            get_color_scale("dBZ", reflectivity_mode="guess")

    def test_opacity_cannot_reveal_hidden_gates(self):
        scale = get_color_scale("dBZ", missing_color="transparent", under_color="transparent")
        bins = scale.norm([np.nan, 4., 5., 75.])
        np.testing.assert_equal(scale.cmap(bins, alpha=.75, bytes=True)[:, 3], [0, 0, 191, 191])
        np.testing.assert_equal(scale.cmap(bins, alpha=[1, 1, .25, .75])[:, 3], [0, 0, .25, .75])
        self.assertEqual(scale.cmap(-1, alpha=.7)[3], 0.)
        self.assertEqual(scale.cmap(0, alpha=.7)[3], .7)
        with self.assertRaisesRegex(ValueError, "alpha"):
            scale.cmap(bins, alpha=[.1, .2])
        radar = read_auto(io.BytesIO(_volume(ref=bytes([0, 1, 75, 76, 216]))), **_SITE)
        mesh = plot_ppi(radar, field="dBZ", range_mode="native", alpha=.7,
                        missing_color="transparent", under_color="transparent").artist
        mesh.figure.canvas.draw()
        self.assertEqual(mesh.pycwr_colorbar.ax.get_ylabel(), "dBZ")
        np.testing.assert_allclose(mesh.get_facecolors()[:5, 3], [0, .7, 0, .7, .7])

    def test_gate_flags_do_not_override_finite_edits(self):
        scale = get_color_scale("dBZ", under_color="white")
        np.testing.assert_equal(scale.rgba([np.nan, 20., 30.], below_threshold=[True, True, False],
                                           range_folded=[False, False, True]),
                                scale.rgba([4., 20., 30.]))
        self.assertEqual(scale.rgba(12., range_folded=True), scale.rgba(12.))
        self.assertEqual(scale.rgba(float("nan"), below_threshold=True, bytes=True),
                         (255, 255, 255, 255))

    def test_replacing_folded_gates_also_updates_the_legend(self):
        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        folded = radar.get_range_folded(0, "V")
        self.assertGreater(folded.sum(), 1)
        radar.fields[0].V.values[folded] = 0.
        mesh = plot_ppi(radar, field="V").artist
        mesh.figure.canvas.draw()
        self.assertNotIn("RF", [t.get_text() for t in mesh.pycwr_colorbar.ax.texts])
        np.testing.assert_allclose(mesh.get_facecolors()[folded.ravel(), :3], 224 / 255)
        radar.fields[0].V.values.flat[np.flatnonzero(folded)[0]] = np.nan
        mesh = plot_ppi(radar, field="V").artist
        self.assertIn("RF", [t.get_text() for t in mesh.pycwr_colorbar.ax.texts])

    def test_promoted_gate_precision_preserves_double_precision_edits(self):
        for field in ("CC", "KDP", "ZDR"):
            scale = get_color_scale(field)
            limits = np.asarray(scale.levels)
            expected = np.arange(len(limits))
            scale.norm.source_float32 = True
            np.testing.assert_equal(scale.norm(limits.astype("f4").astype("f8")), expected)
            np.testing.assert_equal(scale.norm(limits), expected)
            np.testing.assert_equal(scale.norm(np.nextafter(limits, -np.inf)), expected - 1)
            self.assertEqual(scale.norm(limits[1]), 1)

    def test_real_mesh_uses_gate_masks_and_preserves_data(self):
        for width in (2432, 4132):
            radar = read_auto(io.BytesIO(_volume(width, ref=bytes([0, 1, 75, 76, 216]))), **_SITE)
            for mode in ("aligned", "native"):
                for name in ("dBZ", "V", "W"):
                    with self.subTest(width=width, mode=mode, field=name):
                        original = radar.get_sweep_field(0, name, mode).values.copy()
                        mesh = plot_ppi(radar, field=name, range_mode=mode,
                                        missing_color="black", under_color="white").artist
                        mesh.figure.canvas.draw()
                        rf = radar.get_range_folded(0, name, mode)
                        low = radar.get_below_threshold(0, name, mode)
                        expected = get_color_scale(name, missing_color="black", under_color="white").rgba(
                            original, below_threshold=low, range_folded=rf,
                        )
                        actual = mesh.get_facecolors().reshape(expected.shape)
                        np.testing.assert_allclose(actual, expected)
                        np.testing.assert_equal(radar.get_sweep_field(0, name, mode).values, original)
                        np.testing.assert_equal(np.ma.getmaskarray(mesh.get_array()).reshape(original.shape),
                                                np.isnan(original))
                        self.assertIn("RF", [t.get_text() for t in mesh.pycwr_colorbar.ax.texts])
                        plt.close(mesh.figure)

    def test_special_intervals_categories_and_units(self):
        phase = get_color_scale("PhiDP", missing_color="transparent")
        np.testing.assert_equal(phase.rgba([-1, 0, 359.99, 360])[:, 3], [0, 1, 1, 0])
        np.testing.assert_equal(get_color_scale("STP").rgba([0], bytes=True), [[170, 170, 170, 255]])
        np.testing.assert_equal(get_color_scale("RR").rgba([80], bytes=True), [[255, 255, 0, 255]])
        np.testing.assert_equal(get_color_scale("ET").rgba([3, 4, 17]),
                                get_color_scale("ET", units="m").rgba([3000, 4000, 17000]))
        np.testing.assert_equal(get_color_scale("SWS").rgba([0, 5, 10, 250]),
                                get_color_scale("CS", units="s^-1").rgba([0, .0005, .001, .025]))
        self.assertEqual(get_color_scale("CRC").colors, ("#ffffff",))
        self.assertEqual(get_color_scale("VWP").colors[-1], "#fefefe")
        standard = get_color_scale("HCL", hcl_mode="table")
        self.assertEqual(standard.ticklabels[-1], "未知")
        np.testing.assert_equal(standard.rgba([11], bytes=True), [[231, 0, 255, 255]])
        np.testing.assert_equal(get_color_scale("HCL").rgba([3, 6, 7, 8, 9, 10]),
                                standard.rgba([9, 9, 10, 10, 11, 4]))
        with self.assertRaises(KeyError):
            get_color_scale("custom")

    def test_velocity_sign_and_printed_domain(self):
        signed = get_color_scale("Vc")
        grades = np.array([3, 4, 5, 6, 7, 8, 2, 2, 16, 13, 12, 11, 10, 9])
        table = get_color_scale("V", velocity_mode="table")
        printed = table.rgba(grades - 2, bytes=True)
        np.testing.assert_equal(signed.rgba(signed.levels, bytes=True), printed)
        self.assertEqual(signed.norm(np.int8(-128)), 0)
        np.testing.assert_equal(signed.norm(signed.levels), np.arange(14))
        for dtype in (np.float32, np.float64):
            values = np.array([-1, -.5, -0., 0., .5, 1], dtype=dtype)
            np.testing.assert_equal(signed.rgba(values, bytes=True), [[224, 224, 224, 255]] * 6)
            outside = np.nextafter(dtype(1), dtype(np.inf))
            np.testing.assert_equal(signed.rgba([-outside, outside], bytes=True),
                                    [[0, 128, 0, 255], [255, 0, 0, 255]])
            v = np.asarray([5, 10, 15, 20, 27], dtype=dtype)
            np.testing.assert_equal(signed.norm(v), np.arange(9, 14))
            np.testing.assert_equal(signed.norm(-v), np.arange(4, -1, -1))
            inner = np.nextafter(v, dtype(0))
            np.testing.assert_equal(signed.norm(inner), np.arange(8, 13))
            np.testing.assert_equal(signed.norm(-inner), np.arange(5, 0, -1))
        np.testing.assert_equal(signed.rgba([np.nan, -np.inf, np.inf]), 1.)
        raw = np.array([-100., -8., -.5, 0., .5, 1., 14., 50.])
        np.testing.assert_equal(table.rgba(raw[3:]), get_color_scale("W").rgba(raw[3:]))
        with self.assertRaisesRegex(ValueError, "negative"):
            table.rgba(raw)

    def test_signed_velocity_colorbar_has_all_bins_and_centered_zero(self):
        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        mesh = plot_ppi(radar, field="V").artist
        mesh.figure.canvas.draw()
        bar = mesh.pycwr_colorbar
        scale = get_color_scale("V")
        np.testing.assert_equal(bar.get_ticks(), scale.ticks)
        np.testing.assert_allclose(bar.solids.get_facecolors(), scale.rgba(scale.levels))
        self.assertEqual(bar.ax.get_yticklabels()[6].get_text(), "0")

    @unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
    def test_nanjing_neutral_gates_and_backgrounds(self):
        path = Path(os.environ["PYCWR_SAMPLE_DIR"]) / "Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin"
        radar = read_auto(path)
        v = radar.fields[0].V.values
        low = radar.get_below_threshold(0, "V")
        folded = radar.get_range_folded(0, "V")
        neutral = np.abs(v) <= 1
        self.assertEqual((neutral.sum(), (v == -1).sum(), (v == 1).sum()), (8915, 2549, 2093))
        self.assertEqual((low.sum(), folded.sum()), (23145, 134989))
        for background, channel in (("black", 0), ("white", 255)):
            scale = get_color_scale("V", missing_color=background, under_color=background)
            rgba = scale.rgba(v, below_threshold=low, range_folded=folded, bytes=True)
            np.testing.assert_equal((rgba == [224, 224, 224, 255]).all(axis=-1), neutral)
            np.testing.assert_equal((rgba == [124, 0, 124, 255]).all(axis=-1), folded)
            np.testing.assert_equal(rgba[np.isnan(v) & ~folded, :3], channel)

    def test_figure_transparency_and_custom_style(self):
        from PIL import Image

        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        with tempfile.TemporaryDirectory() as folder:
            for transparent in (True, False):
                out = Path(folder) / "ppi.png"
                plot_ppi(radar, save=out, transparent=transparent)
                with Image.open(out) as png:
                    self.assertEqual(png.getpixel((0, 0))[3], 0 if transparent else 255)
                with plt.rc_context({"savefig.transparent": transparent}):
                    plot_ppi(radar, save=out, cbar=False, cmap="viridis")
                    with Image.open(out) as png:
                        self.assertEqual(png.getpixel((0, 0))[3], 0 if transparent else 255)
        fig, ax = plt.subplots()
        mesh = Graph(radar).plot_ppi(ax, 0, "dBZ", cmap="viridis", min_max=(-20, 80),
                                     continuously=True, missing_color="white")
        self.assertEqual(mesh.cmap.name, "viridis")
        self.assertEqual(mesh.get_clim(), (-20., 80.))
        np.testing.assert_equal(mesh.cmap(np.nan), to_rgba("white"))
        np.testing.assert_equal(plt.get_cmap("viridis")(np.nan), to_rgba("none"))

    def test_legacy_dataarray_name_and_masked_float32(self):
        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        data = radar.get_sweep_field(0, "V").copy()
        data.values[:] = [-1.5, -1., -.5, -0., .5, 1., 1.5, np.nan]
        mesh = RadarGraph.simple_plot_ppi(data)
        mesh.figure.canvas.draw()
        actual = mesh.get_facecolors().reshape(data.shape + (4,))
        np.testing.assert_allclose(actual, get_color_scale("V").rgba(data.values))
        cc = get_color_scale("CC")
        values = np.ma.array(np.tile(np.asarray(cc.levels, dtype=np.float32), (2, 1)))
        values[0, -1] = np.ma.masked
        mesh = RadarGraph.simple_plot_ppi_xy(np.arange(values.shape[1]) * 1000,
                                             [0, 1000], values, field_name="CC")
        mesh.figure.canvas.draw()
        np.testing.assert_allclose(mesh.get_facecolors().reshape(values.shape + (4,)), cc.rgba(values))

    def test_sorted_view_preserves_source_flags_and_clear_air(self):
        radar = read_auto(io.BytesIO(_volume(vcp=31, first=(500, 250))), **_SITE)
        for field, table in (("V", 3), ("dBZ", 2)):
            options = dict(missing_color="black", under_color="white")
            view = radar.ordered_az()
            fig, ax = plt.subplots()
            mesh = Graph(view).plot_ppi(ax, 0, field, "aligned", cbar=False, **options)
            fig.canvas.draw()
            self.assertEqual(mesh.norm.table.number, table)
            rgba = get_color_scale(field, reflectivity_mode="clear_air", **options).rgba(
                view.fields[0][field].values,
                below_threshold=radar.get_below_threshold(0, field, "aligned", True),
                range_folded=radar.get_range_folded(0, field, "aligned", True),
            )
            np.testing.assert_allclose(mesh.get_facecolors().reshape(rgba.shape), rgba)

    def test_custom_palette_uses_explicit_gate_colors_without_changing_finite_values(self):
        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        for options in (dict(continuously=True), dict(cmap="viridis"), dict(cmap_bins=10),
                        dict(min_max=(-30, 30))):
            with self.subTest(options=options):
                plain = plot_ppi(radar, field="V", **options).artist
                mesh = plot_ppi(radar, field="V", missing_color="white", under_color="black",
                                folded_color="purple", **options).artist
                mesh.figure.canvas.draw()
                plain.figure.canvas.draw()
                data = radar.fields[0].V.values
                colors = mesh.get_facecolors().reshape(data.shape + (4,))
                base = plain.get_facecolors().reshape(colors.shape)
                finite = np.isfinite(data)
                np.testing.assert_allclose(colors[finite], base[finite])
                for code, color in ((0, "black"), (1, "purple")):
                    mask = radar.get_gate_mask(0, "V", code)
                    self.assertTrue(mask.any())
                    np.testing.assert_allclose(colors[mask], np.tile(to_rgba(color), (mask.sum(), 1)))

    def test_vvp_draws_missing_then_folds_then_valid_observations(self):
        import xarray as xr

        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        retrieval = xr.Dataset({name: ("point", [0.]) for name in ("x", "y", "u", "v", "wind_speed")})
        for mask in ("white", "black", "transparent"):
            fig, ax = plt.subplots()
            Graph(radar).plot_vvp(ax, 0, retrieval=retrieval, background_field="V",
                                  background_alpha=1., missing_color=mask, under_color=mask)
            fig.canvas.draw()
            artist = ax._pycwr_last_mappable
            data = radar.fields[0].V.values
            low = radar.get_below_threshold(0, "V")
            rf = radar.get_range_folded(0, "V")
            expected = get_color_scale("V", missing_color=mask, under_color=mask).rgba(
                data, below_threshold=low, range_folded=rf)
            order = np.concatenate([np.flatnonzero(part) for part in (low, rf, np.isfinite(data))])
            np.testing.assert_allclose(artist.get_facecolors(), expected.reshape(-1, 4)[order])
            self.assertTrue(np.isfinite(artist.get_array()[-1]))

    def test_class_ids_and_default_legend_fit(self):
        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        radar.fields[0]["HCL"] = (("time", "range"), np.resize(np.arange(1., 11.), radar.fields[0].V.shape))
        for mode in ("pycwr", "table"):
            scale = get_color_scale("HCL", hcl_mode=mode, missing_color="white", under_color="black")
            np.testing.assert_equal(scale.rgba([-9999., 0., 1.5, 12.]), 1)
            if mode == "table":
                np.testing.assert_equal(scale.rgba(1.), to_rgba("black"))
        with patch("pycwr.draw._plot_core.cjk_font_name", return_value=None):
            for orientation in ("horizontal", "vertical"):
                mesh = RadarGraph(radar).plot(0, "HCL", colorbar_orientation=orientation,
                                              continuously=True, cmap_bins=3)
                mesh.figure.canvas.draw()
                self.assertEqual(mesh.cmap.N, 10)
                cax = mesh.pycwr_colorbar.ax
                labels = cax.get_xticklabels() if orientation == "horizontal" else cax.get_yticklabels()
                boxes = [label.get_window_extent() for label in labels]
                self.assertEqual(len(boxes), 10)
                self.assertFalse(any(a.overlaps(b) for a, b in zip(boxes, boxes[1:])))
                for box in boxes:
                    self.assertTrue(all(mesh.figure.bbox.contains(*point) for point in box.get_points()))

    def test_viewer_and_python_share_scales(self):
        from pycwr.GraphicalInterface.web_colors import build_web_style

        radar = read_auto(io.BytesIO(_volume()), **_SITE)
        for name in ("dBZ", "V", "W", "KDP", "PhiDP", "ZDR", "Zc", "CC", "LDR", "HCL"):
            data = np.array([np.nan, -.2, 0., 1., 2., 10., 55., 100.])
            style = build_web_style(radar, 0, name, data)
            cmap, norm, _, _ = build_colormap(style)
            np.testing.assert_equal(cmap(norm(data)), get_color_scale(name).rgba(data))
