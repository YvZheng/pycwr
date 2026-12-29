"""Check that smoothing cannot create observations outside a VWP profile."""
import unittest

import numpy as np

from pycwr.retrieve.WindField import _robust_weighted_location, _vertical_smooth
from test_public_science_contracts import make_radar


class VerticalProfileGapTests(unittest.TestCase):
    def setUp(self):
        self.radar = make_radar()
        sweep = self.radar.fields[0]
        # Three well-observed layers with two and three empty bins between them.
        sweep["z"].values[:] = np.repeat([150., 450., 850.], 4)
        sweep["V"].values[:] *= np.repeat([1., 2., 3.], 4)
        self.options = dict(sweeps=[0], height_bins=np.arange(0., 1101., 100.))

    def test_smoothing_preserves_the_mask_and_observed_fits(self):
        values = np.array([np.nan, 8., 13., 9., np.nan, 12., np.nan])
        weights = np.array([0., 1., 2., 3., 0., 4., 0.])
        expected = values.copy()
        for i in np.flatnonzero(np.isfinite(values)):
            window = slice(i - 1, i + 2)
            expected[i] = _robust_weighted_location(values[window], weights[window])
        np.testing.assert_equal(_vertical_smooth(values, weights), expected)

    def test_no_fill_preserves_all_empty_layers(self):
        for options in (dict(interpolate_gaps=False), dict(max_gap_bins=0), dict(max_gap_bins=1)):
            with self.subTest(**options):
                profile = self.radar.retrieve_vwp(**self.options, **options)
                np.testing.assert_equal(np.flatnonzero(profile.sample_count.values), [1, 4, 8])
                for key in ("u", "v", "wind_speed", "wind_direction"):
                    np.testing.assert_equal(np.flatnonzero(np.isfinite(profile[key].values)), [1, 4, 8])
                np.testing.assert_allclose(profile.u.values[[1, 4, 8]], [8., 16., 24.])

    def test_only_short_interior_gap_is_interpolated(self):
        profile = self.radar.add_product_VWP(**self.options, max_gap_bins=2)
        np.testing.assert_equal(np.flatnonzero(np.isfinite(profile.u.values)), [1, 2, 3, 4, 8])
        np.testing.assert_allclose(profile.u.values[1:5], np.linspace(8., 16., 4))
        np.testing.assert_allclose(profile.v.values[1:5], np.linspace(-4., -8., 4))
        np.testing.assert_equal(profile.sample_count.values[2:4], [0, 0])
        self.assertTrue(np.isnan(profile.fit_rmse.values[2:4]).all())
        np.testing.assert_equal(self.radar.product.VWP_u.values, profile.u.values)

    def test_nonuniform_bins_use_physical_heights(self):
        edges = [100., 200., 300., 600., 800., 900.]
        profile = self.radar.retrieve_vwp(sweeps=[0], height_bins=edges, max_gap_bins=1)
        np.testing.assert_equal(profile.height.values, [150., 250., 450., 700., 850.])
        np.testing.assert_allclose(profile.u.values, [8., 8. + 8. / 3., 16., 21., 24.])
        for invalid in ([0., 0., 100.], [0., np.nan], [100., 50.]):
            with self.assertRaisesRegex(ValueError, "height_bins"):
                self.radar.retrieve_vwp(sweeps=[0], height_bins=invalid)
