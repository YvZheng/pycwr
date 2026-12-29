"""Offline viewer rendering and Cartesian section-picking regressions."""
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from test_public_science_contracts import make_radar


class ViewerGeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import pycwr.GraphicalInterface.web_app as viewer
        except ImportError as exc:
            raise unittest.SkipTest(f"Viewer dependencies unavailable: {exc}") from exc
        cls.viewer = viewer
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.path = Path(folder.name) / "volume.bin"
        make_radar().to_wsr98d(cls.path)
        cls.client = viewer.create_app([folder.name], auth_token="test").test_client()

    def image(self, kind="ppi", **options):
        response = self.client.get(
            f"/plot/{kind}.png", query_string=dict(path=str(self.path), field="dBZ", token="test", **options),
        )
        self.addCleanup(response.close)
        self.assertEqual(response.mimetype, "image/png")
        self.assertTrue(response.data.startswith(b"\x89PNG\r\n\x1a\n"))
        return response

    def test_catalog_ambiguous_station_code(self):
        extract = self.viewer._extract_station_code
        self.assertEqual(extract("Z9200_Z9250.bin"), "UNKNOWN")
        self.assertEqual(extract("Z92001.bin"), "UNKNOWN")
        self.assertEqual(extract("zg170_ZG170.bin.bz2"), "ZG170")

    def test_section_picking_uses_final_cartesian_png_coordinates(self):
        draw = self.viewer.Figure.draw
        points = np.array([[0.0, 0.0], [3.0, -4.0], [-2.0, 5.0]])
        pixels = []

        def remember_pixels(figure, renderer):
            draw(figure, renderer)
            pixels.append(figure.axes[0].transData.transform(points))

        for width, height, sweep in ((760, 620, 0), (920, 860, 2)):
            with self.subTest(width=width), patch.object(self.viewer.Figure, "draw", remember_pixels):
                response = self.image(width=width, height=height, max_range_km=7, sweep=sweep)
                self.assertEqual(response.status_code, 200)
                bounds = json.loads(response.headers["X-Pycwr-Plot-Bounds"])
                png_width, png_height = struct.unpack_from(">II", response.data, 16)
                self.assertLessEqual(bounds["left"] + bounds["width"], png_width)
                self.assertLessEqual(bounds["top"] + bounds["height"], png_height)
                x, y = pixels[-1].T
                east = 2 * (x - bounds["left"]) / bounds["width"] - 1
                north = 1 - 2 * (png_height - y - bounds["top"]) / bounds["height"]
                actual = np.column_stack((east, north)) * bounds["rangeKm"]
                np.testing.assert_allclose(actual, points, rtol=0, atol=1.e-6)

    def test_map_uses_packaged_boundaries_offline(self):
        if self.viewer.ccrs is None:
            self.skipTest("Map dependencies unavailable")
        with patch("cartopy.io.Downloader._urlopen", side_effect=AssertionError("Unexpected map download")):
            response = self.image("ppi_map", width=600, height=490)
        self.assertEqual(response.status_code, 200)
        self.assertNotIn("X-Pycwr-Plot-Bounds", response.headers)

    def test_map_has_visible_province_outline_and_sweep_time(self):
        if self.viewer.ccrs is None:
            self.skipTest("Map dependencies unavailable")
        from cartopy.mpl.feature_artist import FeatureArtist

        radar = make_radar()
        for color in ("transparent", "white", "black"):
            with self.subTest(color=color), patch.object(self.viewer, "_send_png", side_effect=lambda fig, ax: fig):
                figure = self.viewer._render_png(
                    radar, "dBZ", 0, True, False, 600, 490, "aligned", None, "standard",
                    missing_color=color, under_color=color,
                )
                ax = figure.axes[0]
                self.assertEqual(ax.get_title(), self.viewer.default_sweep_title(radar, 0))
                outline, = ax.findobj(FeatureArtist)
                self.assertGreater(outline.get_zorder(), ax.pycwr_last_mappable.get_zorder())
                self.assertEqual(np.mean(outline.get_edgecolors()[0, :3]) > 0.5, color == "black")

    def test_failed_render_does_not_register_a_figure_or_allow_picking(self):
        from matplotlib import pyplot as plt
        before = plt.get_fignums()
        with patch.object(self.viewer, "plot_cartesian", side_effect=ValueError("Invalid field")):
            response = self.image()
        self.assertEqual(response.status_code, 400)
        self.assertNotIn("X-Pycwr-Plot-Bounds", response.headers)
        self.assertEqual(plt.get_fignums(), before)
