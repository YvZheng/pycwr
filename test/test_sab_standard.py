"""CINRAD SA/SB and CB fixed records, packed independently of the reader."""
import io
import struct
import unittest

import numpy as np

from pycwr import iter_sweeps, read_array, read_auto
from pycwr.io.SABFile import SAB2NRadar, SABBaseData


_SITE = dict(station_lon=120., station_lat=30., station_alt=12.)


def _ray(width, state, *, ref=b"\x42\x01\x44\x00", vel=b"\x00\x01\x83\x85" * 2,
         sw=None, first=(0, 0), resolution=4, azimuth=0, vcp=21, replay=False):
    """Use the document's 1-based byte positions translated to zero-based offsets."""
    data = bytearray(width)
    dr, dv = (500, 125) if width == 4132 else (1000, 250)
    struct.pack_into("<H", data, 14, 1)
    struct.pack_into("<I7H", data, 28, azimuth, 20455, 1500, azimuth, 1, state, 91, 1)
    struct.pack_into("<7HI", data, 46, *first, dr, dv, len(ref), len(vel), 3, 0xc1340000)
    ptrs = (100 if ref else 0, 100 + len(ref) if vel else 0, 100 + len(ref) + len(vel) if vel else 0)
    struct.pack_into("<3H", data, 82 if replay else 64, *ptrs)
    struct.pack_into("<2H", data, 70, resolution, vcp)
    struct.pack_into("<H", data, 88, 2050)
    payload = ref + vel + (sw if sw is not None else vel)
    data[128:128 + len(payload)] = payload
    return data


def _volume(width=2432, **kwargs):
    return _ray(width, 3, **kwargs) + _ray(width, 4, azimuth=32768, **kwargs)


def _readers(data):
    yield read_auto(io.BytesIO(data), **_SITE)
    yield SAB2NRadar(SABBaseData(io.BytesIO(data), **_SITE)).to_prd()


class SABStandardTests(unittest.TestCase):
    def test_wrapped_elevation_in_split_sweep_preserves_raw_angle(self):
        for width in (2432, 4132, 3132):
            data = bytearray()
            for state, code in ((3, -12), (2, -12), (0, 12), (4, 12)):
                ray = _ray(width, state, vel=b"") if state in (3, 2) else _ray(width, state, ref=b"")
                struct.pack_into("<h", ray, 42, code)
                data.extend(ray)
            raw = SABBaseData(io.BytesIO(data), **_SITE)
            self.assertEqual(raw.radial[0]["El"], 65536 - 12)
            self.assertGreater(raw.get_elevation()[0], 359.)
            for radar in _readers(data):
                self.assertEqual(radar.nsweeps, 1)
                self.assertEqual(radar.scan_info.fixed_angle.item(), 12 * 180 / 32768)

    def test_unknown_velocity_resolution_rejected_only_on_doppler_rays(self):
        for code in (3, 9):
            data = _volume(resolution=code)
            with self.assertRaisesRegex(ValueError, "velocity resolution"):
                read_auto(io.BytesIO(data), **_SITE)
            with self.assertRaisesRegex(ValueError, "velocity resolution"):
                read_array(io.BytesIO(data), "V")
            no_velocity = _volume(resolution=code, vel=b"")
            np.testing.assert_equal(read_array(io.BytesIO(no_velocity), "dBZ")[0, 0], 0.)
        np.testing.assert_equal(read_array(io.BytesIO(_volume(resolution=0)), "V")[0, 2], 1.)

    def test_full_payload_all_codes_at_both_velocity_resolutions(self):
        for width, family, nr, nv, dr, dv in ((2432, "SAB", 460, 920, 1000, 250),
                                              (4132, "CB", 800, 1600, 500, 125)):
            for resolution in (2, 4):
                with self.subTest(width=width, resolution=resolution):
                    ref = np.arange(nr).astype("u1")
                    vel = np.arange(nv).astype("u1")
                    sw = vel[::-1]
                    data = _volume(width, ref=ref.tobytes(), vel=vel.tobytes(), sw=sw.tobytes(),
                                   resolution=resolution, replay=resolution == 4)
                    arrays = next(iter_sweeps(io.BytesIO(data)))
                    for radar in _readers(data):
                        self.assertEqual(radar.metadata["sab_type"], family)
                        cut = radar.metadata["sab_cuts"][0]
                        self.assertEqual(cut["CalibrationConst"], 0xc1340000)
                        self.assertEqual(cut["CutSectorNumber"], 3)
                        self.assertEqual(cut["ResolutionOfVelocity"], resolution)
                        for name, raw, offset, scale, step in (
                            ("dBZ", ref, 66, 2, dr), ("V", vel, 129, 4 // resolution, dv),
                            ("W", sw, 129, 2, dv)
                        ):
                            expected = (raw.astype(float) - offset) / scale
                            expected[raw < 2] = np.nan
                            native = radar.get_native_sweep_field(0, name)
                            np.testing.assert_equal(native.range.values, np.arange(1, len(raw) + 1) * step)
                            np.testing.assert_equal(native.values, [expected, expected])
                            np.testing.assert_equal(arrays[name], native.values)
                            for code, getter in ((0, radar.get_below_threshold), (1, radar.get_range_folded)):
                                np.testing.assert_equal(getter(0, name, "native"), [raw == code, raw == code])

    def test_explicit_origins_alignment_and_range_limit(self):
        data = _volume(first=(500, 250))
        for radar in _readers(data):
            np.testing.assert_equal(radar.fields[0].range.values, np.arange(250, 2001, 250))
            np.testing.assert_equal(radar.get_native_sweep_field(0, "dBZ").range.values, [500, 1500, 2500, 3500])
            np.testing.assert_equal(radar.fields[0].dBZ.values[0],
                                    [np.nan, 0., 0., 0., np.nan, np.nan, np.nan, np.nan])
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ", "aligned")[0], [0, 0, 0, 0, 1, 1, 1, 1])
            self.assertFalse(radar.get_below_threshold(0, "dBZ", "aligned").any())
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ", "native")[0], [0, 0, 0, 1])
        for limit, nr, nv in ((0.24999, 0, 0), (0.49999, 0, 1), (0.5, 1, 2), (1.5, 2, 6)):
            arrays = next(iter_sweeps(io.BytesIO(data), max_range_km=limit))
            self.assertEqual(arrays["dBZ"].shape, (2, nr))
            self.assertEqual(arrays["V"].shape, (2, nv))
            self.assertEqual(arrays["W"].shape, (2, nv))

    def test_no_overlap_between_explicit_range_grids(self):
        for radar in _readers(_volume(first=(3000, 125))):
            self.assertTrue(np.isnan(radar.fields[0].dBZ.values).all())
            for getter in (radar.get_below_threshold, radar.get_range_folded):
                self.assertFalse(getter(0, "dBZ", "aligned").any())
                self.assertTrue(getter(0, "dBZ", "native").any())

    def test_legacy_first_gate_and_edited_raw_observations(self):
        raw = SABBaseData(io.BytesIO(_volume(first=(0, 65161))), **_SITE)
        raw.radial[0]["fields"]["dBZ"] = np.empty(0, dtype=np.float32)
        raw.radial[1]["fields"]["dBZ"][1] = 12.5
        radar = SAB2NRadar(raw).to_prd()
        self.assertEqual(radar.fields[0].range.values[0], 250)
        self.assertEqual(radar.get_native_sweep_field(0, "dBZ").range.values[0], 1000)
        self.assertTrue(np.isnan(radar.fields[0].dBZ.values[0]).all())
        self.assertEqual(radar.fields[0].dBZ.values[1, 4], 12.5)
        for mode in ("aligned", "native"):
            self.assertFalse(radar.get_range_folded(0, "dBZ", mode).any())
            self.assertFalse(radar.get_below_threshold(0, "dBZ", mode)[0].any())

    def test_split_scans_keep_source_geometry_flags_and_stable_order(self):
        rays = [_ray(2432, 3, ref=b"\x01\x42\x44", vel=b"", first=(500, 0)),
                _ray(2432, 2, ref=b"\x00\x42", vel=b"", first=(500, 0), azimuth=32768),
                _ray(2432, 0, ref=b"", first=(0, 250), azimuth=32768, resolution=2),
                _ray(2432, 4, ref=b"", first=(0, 250), resolution=4)]
        for i, ray in enumerate(rays):
            struct.pack_into("<H", ray, 52 if i < 2 else 50, 0)
        for radar in _readers(b"".join(rays)):
            self.assertEqual(radar.nsweeps, 1)
            cut = radar.metadata["sab_cuts"][0]
            self.assertEqual(cut["RangeToFirstGateOfRef"], 500)
            self.assertEqual(cut["RangeToFirstGateOfDop"], 250)
            self.assertEqual(cut["ResolutionOfVelocityByRay"], (2, 4))
            self.assertEqual(cut["GatesNumberOfReflectivityByRay"], (2, 3))
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ", "native")[:, 0], [0, 1])
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ", "native")[:, 0], [1, 0])
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ", "aligned", True)[:, 1], [1, 0])
            view = radar.ordered_az()
            self.assertEqual(view.metadata["sab_cuts"][0]["ResolutionOfVelocityByRay"], (4, 2))
            self.assertEqual(cut["ResolutionOfVelocityByRay"], (2, 4))
            np.testing.assert_equal(view.get_range_folded(-1, "dBZ"),
                                    radar.get_range_folded(0, "dBZ", "aligned", True))
            np.testing.assert_equal(view.get_below_threshold(0, "dBZ")[:, 1], [0, 1])
            radar.ordered_az(inplace=True)
            cut = radar.metadata["sab_cuts"][0]
            self.assertEqual(cut["ResolutionOfVelocityByRay"], (4, 2))
            self.assertEqual(cut["GatesNumberOfReflectivityByRay"], (3, 2))
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ", "native")[:, 0], [1, 0])
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ", "aligned")[:, 1], [0, 1])

    def test_reusing_raw_bridge_after_reordering_another_prd(self):
        data = _ray(2432, 3, ref=b"\x01\x42", azimuth=32768, resolution=2)
        data += _ray(2432, 4, ref=b"\x00\x44\x42", resolution=4)
        bridge = SAB2NRadar(SABBaseData(io.BytesIO(data), **_SITE))
        original = bridge.to_prd()
        sorted_radar = bridge.to_prd()
        sorted_radar.ordered_az(inplace=True)
        np.testing.assert_equal(sorted_radar.get_range_folded(0, "dBZ", "native")[:, 0], [0, 1])
        for radar in (original, bridge.to_prd()):
            np.testing.assert_equal(radar.fields[0].azimuth.values, [180, 0])
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ", "native")[:, 0], [1, 0])
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ", "aligned")[:, 0], [0, 1])
            cut = radar.metadata["sab_cuts"][0]
            self.assertEqual(cut["ResolutionOfVelocityByRay"], (2, 4))
            self.assertEqual(cut["GatesNumberOfReflectivityByRay"], (2, 3))

    def test_missing_and_short_rays_do_not_create_flags_or_select_geometry(self):
        first = _ray(2432, 3, ref=b"", first=(0, 65161))
        struct.pack_into("<H", first, 50, 0)
        struct.pack_into("<H", first, 64, 65535)
        data = first + _ray(2432, 1, ref=b"\x00", first=(250, 65161), azimuth=16384)
        data += _ray(2432, 4, ref=b"\x01\x42\x00", first=(250, 65161), azimuth=32768)
        arrays = next(iter_sweeps(io.BytesIO(data), max_range_km=0.25))
        np.testing.assert_equal(arrays["dBZ"], np.full((3, 1), np.nan))
        for radar in _readers(data):
            np.testing.assert_equal(radar.get_native_sweep_field(0, "dBZ").range.values, [250, 1250, 2250])
            self.assertEqual(radar.metadata["sab_cuts"][0]["GatesNumberOfReflectivityByRay"], (0, 1, 3))
            self.assertEqual(radar.fields[0].range.values[0], 250)
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ", "aligned")[1],
                                    [1, 0, 0, 0, 0, 0, 0, 0])
            for getter in (radar.get_below_threshold, radar.get_range_folded):
                self.assertFalse(getter(0, "dBZ", "native")[0].any())
                self.assertFalse(getter(0, "dBZ", "aligned")[0].any())

    def test_cb_size_also_divisible_by_sa_size(self):
        data = _ray(4132, 3) + _ray(4132, 1) * 606 + _ray(4132, 4)
        self.assertEqual(len(data) % 2432, 0)
        self.assertEqual(read_array(io.BytesIO(data), "W").shape, (608, 8))
        radar = read_auto(io.BytesIO(data), **_SITE)
        self.assertEqual((radar.metadata["sab_type"], radar.nrays), ("CB", 608))

    def test_primary_pointer_wins_and_zero_pointer_uses_replay(self):
        data = _volume(3132)
        for pos in (0, 3132):
            struct.pack_into("<3H", data, pos + 82, 120, 104, 65535)
            struct.pack_into("<H", data, pos + 66, 0)
        for radar in _readers(data):
            self.assertEqual(radar.metadata["sab_type"], "SC")
            self.assertEqual(radar.fields[0].dBZ.values[0, 0], 0)
            self.assertEqual(radar.fields[0].V.values[0, 2], 2)
            self.assertEqual(radar.fields[0].W.values[0, 2], 1)

    def test_corrupt_records_rejected_by_all_readers(self):
        for pos, value in ((14, 0), (40, 7), (46, 500), (50, 0), (52, 500),
                           (64, 99), (66, 103), (68, 2393), (68, 65535), (68, 0)):
            with self.subTest(pos=pos, value=value):
                data = _volume()
                struct.pack_into("<H", data, 2432 + pos, value)
                for reader in (SABBaseData, read_auto, lambda f: list(iter_sweeps(f))):
                    with self.assertRaisesRegex(ValueError, "SAB"):
                        reader(io.BytesIO(data))

    def test_nonstandard_gate_count_remains_readable_with_warning(self):
        data = _volume(ref=bytes([66]) * 461)
        with self.assertWarnsRegex(UserWarning, "460 gates"):
            self.assertEqual(read_array(io.BytesIO(data)).shape, (2, 461))

    def test_nominal_vcp21_angle_only(self):
        for vcp, expected in ((21, 9.9), (0, 9.0)):
            rays = [_ray(2432, 3 if i == 0 else 4 if i == 17 else 2 if i % 2 else 0, vcp=vcp)
                    for i in range(18)]
            radar = read_auto(io.BytesIO(b"".join(rays)), **_SITE)
            self.assertAlmostEqual(float(radar.scan_info.fixed_angle.values[6]), expected, places=5)
