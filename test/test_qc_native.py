"""Recomputed QC fields must not resolve to older native-range measurements."""

import unittest

import numpy as np
import xarray as xr

from test_public_science_contracts import make_radar


def radar_with_prior_corrections():
    radar = make_radar(native=True)
    for name, value in (("Zc", 49.5), ("ZDRc", 3.)):
        radar.extended_fields[name] = {}
        for i, ds in enumerate(radar.fields):
            ds[name] = xr.full_like(ds.dBZ, value)
            ref = radar.extended_fields["dBZ"][i]
            radar.extended_fields[name][i] = dict(ref, data=np.full_like(ref["data"], value))
    return radar


class NativeQCTests(unittest.TestCase):
    def test_only_recomputed_fields_and_sweeps_change(self):
        source = radar_with_prior_corrections()
        before = source.get_sweep_field(1, "Zc").copy(deep=True)
        source.summary()
        result = source.apply_dualpol_qc(sweeps=[1])
        xr.testing.assert_identical(source.get_sweep_field(1, "Zc"), before)
        self.assertNotIn("QC_MASK", source.fields[1])
        for name in ("Zc", "ZDRc"):
            self.assertEqual(set(result.extended_fields[name]), {0, 2})
            xr.testing.assert_identical(result.get_native_sweep_field(1, name), result.fields[1][name])
            for i in (0, 2):
                xr.testing.assert_identical(result.get_native_sweep_field(i, name),
                                            source.get_native_sweep_field(i, name))
        xr.testing.assert_identical(result.get_sweep_field(1, "dBZ"), source.get_sweep_field(1, "dBZ"))
        xr.testing.assert_identical(result.get_sweep_field(1, "Zc"), result.fields[1].Zc)
        self.assertNotIn("Zc", result.summary()["sweeps"][1]["native_max_range_m_by_field"])
        self.assertTrue((result.fields[1].Zc < 49.5).all())

    def test_inplace_replaces_all_previous_corrected_grids(self):
        radar = radar_with_prior_corrections()
        radar.get_vol_data("Zc")
        self.assertIs(radar.apply_dualpol_qc(inplace=True), radar)
        self.assertEqual(set(radar.extended_fields), {"dBZ"})
        radar.get_vol_data("Zc")
        for i, ranges in enumerate(radar.vol[1]):
            np.testing.assert_equal(ranges, radar.fields[i].range.values)
            xr.testing.assert_identical(radar.get_sweep_field(i, "Zc"), radar.fields[i].Zc)

    def test_inplace_partial_failure_does_not_leave_stale_cached_fields(self):
        radar = radar_with_prior_corrections()
        radar.fields[0] = radar.fields[0].drop_vars(["KDP", "PhiDP"])
        radar.get_sweep_field(2, "Zc")
        with self.assertRaisesRegex(ValueError, "KDP or PhiDP"):
            radar.apply_dualpol_qc(sweeps=[-1, 0], inplace=True)
        xr.testing.assert_identical(radar.get_sweep_field(2, "Zc"), radar.fields[2].Zc)
        self.assertEqual(set(radar.extended_fields["Zc"]), {0, 1})

    def test_hydrometeor_classification_replaces_previous_native_result(self):
        source = make_radar(native=True)
        source.fields[1]["HCL"] = xr.full_like(source.fields[1].dBZ, 9.)
        ref = source.extended_fields["dBZ"][1]
        source.extended_fields["HCL"] = {1: dict(ref, data=np.full_like(ref["data"], 9.))}
        before = source.get_native_sweep_field(1, "HCL")
        result = source.classify_hydrometeors(
            sweeps=[1], profile_height=[0., 2000.], profile_temperature=[20., 0.]
        )
        self.assertNotIn("HCL", result.extended_fields)
        xr.testing.assert_identical(result.get_native_sweep_field(1, "HCL"), result.fields[1].HCL)
        xr.testing.assert_identical(source.get_native_sweep_field(1, "HCL"), before)
        self.assertTrue((before == 9.).all())
