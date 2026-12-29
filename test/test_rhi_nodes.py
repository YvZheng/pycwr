"""A PPI section sampled at original gates must retain their values and masks."""

import io
import unittest

import numpy as np

from pycwr.core.NRadar import PRD
from pycwr.io import read_auto
from test_public_io_contracts import sab_fixture


class RHINodeTests(unittest.TestCase):
    def test_rhi_preserves_complete_measured_ray(self):
        radar = read_auto(io.BytesIO(sab_fixture()), station_lon=121., station_lat=31., station_alt=40.)
        values = np.array([[1., np.nan, 3., np.nan], [11., 12., 13., 14.]])
        radar.fields[0]["dBZ"].values[:] = values
        for angle, row in ((0., 0), (360., 0), (180., 1)):
            section = radar.extract_rhi(azimuth=angle)
            np.testing.assert_equal(section.dBZ.values[0], values[row])

    def test_wrap_duplicates_and_range_edges(self):
        result = PRD._interpolate_ppi_strip_arrays(
            [0., 180., 180., 360.], [100., 200.],
            [[np.nan, 5.], [10., np.nan], [18., 19.], [24., 25.]],
            [360., -360., 180., -180., 0., 180.], [100., 200., 100., 200., 99., 201.],
        )
        np.testing.assert_equal(result, [np.nan, 5., 10., np.nan, np.nan, np.nan])

    def test_single_azimuth_or_gate_only_returns_exact_values(self):
        result = PRD._interpolate_ppi_strip_arrays(
            [45., 45.], [100., 200.], [[1., 2.], [3., 4.]],
            [45., 45., 44.], [100., 150., 100.],
        )
        np.testing.assert_equal(result, [1., np.nan, np.nan])
        result = PRD._interpolate_ppi_strip_arrays(
            [90., 180.], [500.], [[5.], [6.]], [90., 95., 180.], [500.] * 3,
        )
        np.testing.assert_equal(result, [5., np.nan, 6.])

    def test_non_nodes_keep_linear_interpolation_and_missing_neighbour_fallback(self):
        result = PRD._interpolate_ppi_strip_arrays(
            [10., 350.], [100., 200., 300.], [[0., 10., np.nan], [20., 30., 40.]],
            [0., 0., 350., 350.], [150., 250., 250., 300.],
        )
        np.testing.assert_equal(result, [15., 35., 35., 40.])
