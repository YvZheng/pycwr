"""Validate PRD exports with bundled objects and installed CF/Radial readers."""
import importlib.util
import io
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from test_public_science_contracts import make_radar


def dualpol_volume():
    prd = make_radar()
    prd.fields[0].dBZ.values[1, 2] = np.nan
    prd.fields[0].CC.values[1, 2] = 1.05
    prd.fields[0].PhiDP.values[1, 2] = 359
    return prd


class InteropTests(unittest.TestCase):
    def test_fractional_gate_spacings_survive_export(self):
        from pycwr.io import read_PA, read_SC
        from test_pa_spec import _volume
        from test_sc_spec import sc_volume

        data = bytearray(sc_volume())
        for offset in (230, 251):
            struct.pack_into("<H", data, offset, 2501)  # Decimetres per gate.
        sc = read_SC(io.BytesIO(data))
        data = bytearray(_volume(mixed=True))
        for start in (1056, 1312):
            struct.pack_into("<2f3i", data, start + 72, 150.2, 75.1, 100000, 100000, 500)
        with self.assertWarnsRegex(UserWarning, "coincident"):
            pa = read_PA(io.BytesIO(data))
        for radar, step, first, count in ((sc, 250.1, 250.1, 998), (pa, float(np.float32(75.1)), 500., 13)):
            for mode in ("aligned", "native"):
                with self.subTest(step=step, mode=mode):
                    expected = first + step * np.arange(7 if mode == "aligned" and radar is pa else count)
                    ref = radar.get_sweep_field(0, "dBZ", range_mode=mode)
                    spacing = 2 if mode == "native" and radar is pa else 1
                    np.testing.assert_allclose(ref.range, expected[::spacing], rtol=0, atol=1e-8)
                    art = radar.to_pyart_radar(use_external=False, range_mode=mode)
                    sweep = radar.to_xradar_sweeps(range_mode=mode)["sweep_0"]
                    for axis in (art.range["data"], sweep.range):
                        np.testing.assert_allclose(axis, expected, rtol=0, atol=1e-8)
                    np.testing.assert_equal(sweep.DBZ.values[:, ::spacing], ref.values)
                    if spacing == 2:
                        self.assertTrue(np.isnan(sweep.DBZ.values[:, 1::2]).all())

    def test_misaligned_gates_are_not_rounded_into_the_same_bin(self):
        from pycwr.core.interop import _resolve_range_index
        exact = [75.1, 150.2, 225.3]
        np.testing.assert_equal(_resolve_range_index(exact, [75.1, np.nextafter(225.3, np.inf)]), [0, 2])
        with self.assertRaisesRegex(ValueError, "incompatible"):
            _resolve_range_index(exact, [75.1, 150.201])

    def test_scan_metadata_has_ordered_limits_and_describes_nominal_spacing(self):
        from pycwr.configure.default_config import DEFAULT_METADATA

        for name, attrs in DEFAULT_METADATA.items():
            if "valid_min" in attrs and "valid_max" in attrs:
                self.assertLess(attrs["valid_min"], attrs["valid_max"], name)
        radar = make_radar()
        width = radar.scan_info.beam_width
        self.assertNotEqual(width.attrs.get("standard_name"), "clutter_phase_alignment")
        np.testing.assert_allclose(width, 360. / radar.scan_info.rays_per_sweep)

    @unittest.skipUnless(importlib.util.find_spec("netCDF4"), "requires netCDF4")
    def test_sweep_qc_and_scan_info_remain_visible_to_netcdf_readers(self):
        from netCDF4 import Dataset

        radar = dualpol_volume()
        sweep = radar.fields[0]
        sweep.dBZ.values[0, 0] = -31.5
        sweep.ZDR.values[0, 0] = -3.
        sweep.KDP.values[0, 0] = 11.3
        sweep.ZDR.values[2] = 8.1
        sweep.KDP.values[2] = 6.
        qc = radar.apply_dualpol_qc(band="X", inplace=False).fields[0]
        self.assertGreater(float(qc.ZDRc.max()), 8.)
        self.assertGreater(float(qc.KDPc.max()), 5.)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "radar.nc"
            for dataset, names in ((radar.scan_info, ("beam_width",)),
                                   (sweep, ("dBZ", "ZDR", "KDP", "CC")),
                                   (qc, ("ZDRc", "KDPc"))):
                dataset.to_netcdf(path, engine="netcdf4")
                with Dataset(path) as nc:
                    for name in names:
                        with self.subTest(name=name):
                            actual = np.ma.filled(nc[name][:], np.nan)
                            np.testing.assert_equal(actual, dataset[name].values)

    def test_frequency_and_range_units(self):
        radar = make_radar()
        params = radar.to_pyart_radar(use_external=False).instrument_parameters
        self.assertEqual(params["frequency"]["units"], "s-1")
        np.testing.assert_allclose(params["frequency"]["data"], [5.6e9])
        sweep = radar.to_xradar_sweeps()["sweep_0"]
        self.assertEqual(sweep.frequency.attrs["units"], "s-1")
        np.testing.assert_allclose(sweep.frequency, [5.6e9])
        self.assertEqual(sweep.nyquist_velocity.item(), 25.)
        self.assertEqual(sweep.unambiguous_range.item(), 150000.)
        self.assertEqual(radar.scan_info.frequency.item(), 5.6)

    def test_uncorrected_data_never_fills_missing_qc_sweeps(self):
        radar = make_radar()
        with self.assertRaises(KeyError):
            radar.to_xradar_sweeps(field_names=["corrected_reflectivity"])
        radar.fields[0]["Zc"] = radar.fields[0].dBZ + 3
        result = radar.to_pyart_radar(use_external=False)
        np.testing.assert_allclose(result.get_field(0, "corrected_reflectivity"), 33.)
        self.assertEqual(result.get_field(1, "corrected_reflectivity").count(), 0)
        sweeps = radar.to_xradar_sweeps()
        self.assertNotIn("corrected_reflectivity", sweeps["sweep_1"])
        self.assertIn("DBZ", sweeps["sweep_1"])

    def test_alias_preserves_native_range_and_standard_moment_name(self):
        radar = make_radar(native=True)
        exported = radar.to_pyart_radar(field_names=["reflectivity"], use_external=False)
        self.assertEqual(exported.ngates, 16)
        sweep = radar.to_xradar_sweeps(field_names=["reflectivity"])["sweep_0"]
        self.assertEqual(sweep.DBZ.shape, (36, 16))
        aligned = radar.to_xradar_sweeps(field_names=["velocity", "reflectivity"])["sweep_0"]
        self.assertEqual(aligned.VR.shape, (36, 12))
        self.assertEqual(aligned.DBZ.shape, (36, 12))

    def test_rebuild_after_replacing_prd_field(self):
        radar = make_radar()
        old = radar.to_pyart_radar(use_external=False)
        radar.to_xradar_sweeps()
        radar.fields[0]["dBZ"] = radar.fields[0].dBZ + 5
        new = radar.to_pyart_radar(use_external=False, force_rebuild=True)
        self.assertIsNot(new, old)
        np.testing.assert_allclose(old.get_field(0, "reflectivity"), 30.)
        np.testing.assert_allclose(new.get_field(0, "reflectivity"), 35.)
        sweep = radar.to_xradar_sweeps(force_rebuild=True)["sweep_0"]
        np.testing.assert_allclose(sweep.DBZ, 35.)

    def test_azimuth_ordered_rays_keep_time_and_field_alignment(self):
        radar = make_radar()
        radar.ordered_az(inplace=True)
        result = radar.to_pyart_radar(use_external=False)
        self.assertEqual(result.nrays, 108)
        for i, sweep in enumerate(radar.fields):
            sl = result.get_slice(i)
            np.testing.assert_allclose(result.azimuth["data"][sl], sweep.azimuth)
            np.testing.assert_allclose(result.get_field(i, "velocity"), sweep.V)
            expected = (sweep.time.values - radar.scan_info.start_time.values) / np.timedelta64(1, "s")
            np.testing.assert_allclose(result.time["data"][sl], expected)

    def test_subsecond_time_precision(self):
        radar = make_radar()
        for i, sweep in enumerate(radar.fields):
            radar.fields[i] = sweep.assign_coords(time=sweep.time.values + np.timedelta64(123456789, "ns"))
        result = radar.to_pyart_radar(use_external=False)
        np.testing.assert_allclose(result.time["data"], np.arange(108) + .123456789, rtol=0, atol=1e-9)

    @unittest.skipUnless(importlib.util.find_spec("pyart"), "requires arm_pyart")
    def test_external_pyart_cfradial_roundtrip(self):
        import pyart

        prd = dualpol_volume()
        radar = prd.to_pyart_radar(use_external=True, strict=True)
        self.assertIsInstance(radar, pyart.core.Radar)
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder) / "volume.nc")
            pyart.io.write_cfradial(path, radar)
            restored = pyart.io.read_cfradial(path)
        self.assertEqual(restored.nrays, prd.nrays)
        self.assertEqual(restored.get_nyquist_vel(0), 25.)
        self.assertEqual(pyart.retrieve.get_freq_band(restored.instrument_parameters["frequency"]["data"][0]), "C")
        for i, sweep in enumerate(prd.fields):
            for name, values in (("reflectivity", sweep.dBZ), ("differential_phase", sweep.PhiDP),
                                 ("cross_correlation_ratio", sweep.CC)):
                np.testing.assert_allclose(restored.get_field(i, name).filled(np.nan), values)

    @unittest.skipUnless(importlib.util.find_spec("xradar"), "requires xradar")
    def test_xradar_georeference_and_cfradial_roundtrip(self):
        import xradar as xd
        import xarray as xr

        prd = dualpol_volume()
        tree = prd.to_xradar()
        self.assertEqual(tree["frequency"].attrs["units"], "s-1")
        np.testing.assert_allclose(tree["frequency"], [5.6e9])
        geo = tree.xradar.georeference()
        self.assertEqual(geo["sweep_0/x"].shape, (36, 12))
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder) / "volume.nc")
            xd.io.to_cfradial2(tree, path)
            with xr.open_datatree(path) as restored:
                for i, sweep in enumerate(prd.fields):
                    actual = restored[f"sweep_{i}"].ds
                    np.testing.assert_allclose(actual.DBZ, sweep.dBZ)
                    np.testing.assert_allclose(actual.PHIDP, sweep.PhiDP)
                    np.testing.assert_allclose(actual.RHOHV, sweep.CC)
                    np.testing.assert_allclose(actual.VR, sweep.V, atol=1e-6)
                    np.testing.assert_array_equal(actual.time, sweep.time)
                    np.testing.assert_array_equal(actual.range, sweep.range)
