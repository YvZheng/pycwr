"""Keep pyplot helpers consistent with extraction, retrieval and map limits."""
import unittest
import warnings
from unittest.mock import patch

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt

import test_examples_sections as sections
import test_examples_wind as wind
from pycwr import draw


class PlotForwardingTests(unittest.TestCase):
    def setUp(self):
        self.radar = sections.SectionExtractionTests()._build_ppi_prd()

    def tearDown(self):
        plt.close("all")

    def test_transects_use_the_requested_sampling(self):
        cases = (
            (draw.plot_section, self.radar.extract_section, ((1, 2), (5, 2))),
            (draw.plot_section_lonlat, self.radar.extract_section_lonlat, ((120.01, 30.01), (120.05, 30.01))),
        )
        for plot, extract, line in cases:
            with self.subTest(plot=plot.__name__):
                options = dict(interpolation="linear", sample_spacing=375)
                expected = extract(*line, **options).dBZ.values
                mesh = plot(self.radar, *line, **options, alpha=0.6).artist
                np.testing.assert_equal(np.ma.filled(mesh.get_array(), np.nan).reshape(expected.shape), expected)
                self.assertEqual(mesh.get_alpha(), 0.6)
        with self.assertRaisesRegex(ValueError, "linear"):
            draw.plot_section(self.radar, interpolation="nearest")
        with self.assertRaisesRegex(ValueError, "sample_spacing"):
            draw.plot_section(self.radar, sample_spacing=-1)

    @staticmethod
    def _map_inputs():
        try:
            import cartopy.crs as ccrs
        except ImportError as exc:
            raise unittest.SkipTest("Cartopy is unavailable") from exc
        options = draw.MapOptions(add_ocean=False, add_land=False, add_lakes=False,
                                  add_rivers=False, add_province_outline=False)
        return ccrs, options

    def test_map_extent_alias_applies_to_product_grids(self):
        ccrs, options = self._map_inputs()
        crs = ccrs.PlateCarree()
        bounds = (119.94, 120.06, 29.93, 30.07)
        graph = draw.GraphMap(self.radar, crs)
        for method, args in ((graph.plot_ppi_map, (0, "dBZ")),
                             (graph.plot_cappi_map, (500,)), (graph.plot_crf_map, ())):
            with self.subTest(method=method.__name__):
                _, ax = plt.subplots(subplot_kw={"projection": crs})
                method(ax, *args, extent=bounds, map_options=options, title="")
                self.assertEqual(ax.get_title(), "")
                np.testing.assert_allclose(ax.get_extent(), bounds)
                if not args or len(args) == 1:
                    size = np.arange(*bounds[:2], 0.01).size * np.arange(*bounds[2:], 0.01).size
                    self.assertEqual(ax.pycwr_last_mappable.get_array().size, size)
                with self.assertRaisesRegex(ValueError, "extent"):
                    method(ax, *args, extend=bounds, extent=bounds, map_options=options)

    def test_explicit_crs_is_not_lost_or_written_to_options(self):
        ccrs, options = self._map_inputs()
        crs = ccrs.PlateCarree(central_longitude=1)
        bounds = (119.94, 120.06, 29.93, 30.07)
        result = draw.plot_ppi_map(self.radar, data_crs=crs, map_options=options, extend=bounds)
        np.testing.assert_allclose(result.ax.get_extent(crs), bounds)
        self.assertIsNone(options.data_crs)
        options.data_crs = ccrs.PlateCarree()
        result = draw.plot_ppi_map(self.radar, data_crs=crs, map_options=options, extent=bounds)
        np.testing.assert_allclose(result.ax.get_extent(options.data_crs), bounds)

    def test_error_closes_only_internally_created_figures(self):
        fig, ax = plt.subplots()
        before = plt.get_fignums()
        for target in (None, ax):
            with self.assertRaises(KeyError):
                draw.plot_ppi(self.radar, field="unknown", ax=target)
            with self.assertRaisesRegex(ValueError, "azimuth"):
                draw.plot_rhi(self.radar, ax=target)
            with patch.object(type(fig), "savefig", side_effect=OSError("failed save")):
                with self.assertRaises(OSError):
                    draw.plot_ppi(self.radar, ax=target, save="plot.png")
            self.assertEqual(plt.get_fignums(), before)
            self.assertIs(plt.gcf(), fig)
        with self.assertRaises(ValueError):
            draw.plot_ppi_map(self.radar, projection="unknown-projection")
        self.assertEqual(plt.get_fignums(), before)

    def test_precomputed_vvp_background_needs_a_radar(self):
        radar = wind.WindRetrievalTests._build_uniform_wind_prd()
        result = radar.retrieve_vvp(0, az_num=9, bin_num=5)
        with self.assertRaisesRegex(ValueError, "background_field"):
            draw.plot_vvp(result, background_field="dBZ")
        with patch.object(radar, "retrieve_vvp") as mocked:
            draw.plot_vvp(radar, retrieval=result, background_field="dBZ")
            mocked.assert_not_called()

    def test_wind_dispatch_respects_explicit_velocity_selection(self):
        radar = wind.WindRetrievalTests._build_uniform_wind_prd(include_vc=True)
        for kind, method in (("vvp", "retrieve_vvp"), ("wind_profile", "retrieve_vwp")):
            with self.subTest(kind=kind), patch.object(radar, method, wraps=getattr(radar, method)) as retrieve:
                draw.plot(radar, kind=kind)
                self.assertIsNone(retrieve.call_args.kwargs["field_name"])
                for name, expected in (("V", "V"), ("Vc", "Vc")):
                    draw.plot(radar, kind=kind, field=name)
                    self.assertEqual(retrieve.call_args.kwargs["field_name"], expected)
                with self.assertRaisesRegex(ValueError, "field_name"):
                    draw.plot(radar, kind=kind, field="Vc", field_name="V")
                with self.assertRaisesRegex(ValueError, "field"):
                    draw.plot(radar, kind=kind, field="ZDR")

    def test_direct_wind_helpers_forward_field_only_when_retrieving(self):
        radar = wind.WindRetrievalTests._build_uniform_wind_prd()
        for plot, method in ((draw.plot_vvp, "retrieve_vvp"), (draw.plot_wind_profile, "retrieve_vwp")):
            with self.subTest(plot=plot.__name__), patch.object(radar, method, wraps=getattr(radar, method)) as get:
                plot(radar, field="V")
                self.assertEqual(get.call_args.kwargs["field_name"], "V")
                with self.assertRaises(KeyError):
                    plot(radar, field="Vc")
                with self.assertRaisesRegex(ValueError, "field"):
                    plot(radar, field="W")
        retrieval = radar.retrieve_vvp(0)
        with patch.object(radar, "retrieve_vvp") as get:
            draw.plot_vvp(radar, retrieval=retrieval, field="V")
            draw.plot_vvp(retrieval, field="V")
            get.assert_not_called()

    def test_rhi_warns_only_when_the_physical_field_changes(self):
        from pycwr.draw.VerticalSectionPlot import VerticalSection

        radar = wind.WindRetrievalTests._build_uniform_wind_prd()
        expected = radar.extract_rhi(90, "V").V.values
        for plot in (lambda field: draw.plot_rhi(radar, 90, field).artist,
                     lambda field: VerticalSection(radar).RHI(90, field)):
            with self.subTest(plot=plot), self.assertWarnsRegex(UserWarning, "'Vc'.*'V'"):
                mesh = plot("Vc")
            np.testing.assert_equal(np.ma.filled(mesh.get_array(), np.nan).reshape(expected.shape), expected)
            with warnings.catch_warnings():
                warnings.filterwarnings("error", category=UserWarning, message=".*RHI.*")
                plot("V")
                plot("reflectivity")

    def test_precomputed_vvp_defaults_to_the_retrieved_sweep(self):
        radar = wind.WindRetrievalTests._build_uniform_wind_prd()
        result = radar.retrieve_vvp(1, az_num=9, bin_num=5, max_range_km=3)
        result.attrs["sweep"] = np.int32(1)
        options = dict(retrieval=result, background_field="dBZ")
        expected = draw.plot_vvp(radar, sweep=1, **options).ax._pycwr_last_mappable.get_offsets()
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            for plot, kwargs in ((draw.plot_vvp, {}), (draw.plot, {"kind": "vvp"})):
                with self.subTest(plot=plot.__name__):
                    actual = plot(radar, **options, **kwargs).ax._pycwr_last_mappable
                    np.testing.assert_equal(actual.get_offsets(), expected)
            _, ax = plt.subplots()
            draw.Graph(radar).plot_vvp(ax, None, **options)
            np.testing.assert_equal(ax._pycwr_last_mappable.get_offsets(), expected)
            draw.plot_vvp(radar, sweep=-1, **options)
        with self.assertWarnsRegex(UserWarning, "1.*0"):
            other = draw.plot_vvp(radar, sweep=0, **options)
        self.assertFalse(np.array_equal(other.ax._pycwr_last_mappable.get_offsets(), expected))

    def test_precomputed_vvp_unverified_sweep(self):
        radar = wind.WindRetrievalTests._build_uniform_wind_prd()
        result = radar.retrieve_vvp(0, az_num=9, bin_num=5)
        result.attrs.clear()
        expected = draw.plot_vvp(radar, sweep=0, retrieval=result, background_field="V")
        for value in (None, "1", True, 0.5, 2, -3):
            if value is not None:
                result.attrs["sweep"] = value
            with self.subTest(sweep=value), self.assertWarnsRegex(UserWarning, "sweep 0"):
                plot = draw.plot_vvp(radar, retrieval=result, background_field="V")
                np.testing.assert_equal(plot.ax._pycwr_last_mappable.get_offsets(),
                                        expected.ax._pycwr_last_mappable.get_offsets())
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            draw.plot_vvp(result)
            draw.plot_vvp(radar, sweep=1, retrieval=result, background_field="V")

    def test_rhi_on_a_single_ppi_sweep_gives_guidance(self):
        _, ax = plt.subplots()
        with self.assertWarnsRegex(UserWarning, "PPI.*azimuth"):
            mesh = draw.Graph(self.radar).plot_rhi(ax, 0, "dBZ")
        self.assertEqual(mesh.get_array().size, self.radar.fields[0].dBZ.size)
        rhi = sections.SectionExtractionTests()._build_rhi_prd()
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            draw.Graph(rhi).plot_rhi(ax, 0, "dBZ")
