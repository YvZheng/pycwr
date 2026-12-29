"""Inspect Level II headers directly, before third-party range interpolation."""
from pathlib import Path
import struct
import tempfile
import unittest
import warnings

import numpy as np

from pycwr.core.NRadar import PRD


def volume(ref_gates=460, doppler_gates=920, ref_spacing=1000):
    times = np.datetime64("2026-01-01T00:00:01.001") + np.arange(4).astype("timedelta64[s]")
    azimuth = np.array([0.0, 180.0, 0.0, 180.0])
    elevation = np.array([0.5, 0.5, 1.5, 1.5])
    native = {}
    for i in range(2):
        section = slice(2 * i, 2 * i + 2)
        native[i] = {
            "time": times[section], "azimuth": azimuth[section], "elevation": elevation[section],
            "range": np.arange(1, ref_gates + 1) * float(ref_spacing),
            "data": np.full((2, ref_gates), 21.5),
        }
    shape = (4, doppler_gates)
    return PRD(
        fields={"dBZ": np.full(shape, 5.0), "V": np.full(shape, -5.0), "W": np.full(shape, 2.0)},
        scan_type="ppi", time=times, range=np.arange(1, doppler_gates + 1) * 250.0,
        azimuth=azimuth, elevation=elevation, latitude=30.0, longitude=120.0, altitude=100.0,
        sweep_start_ray_index=np.array([0, 2]), sweep_end_ray_index=np.array([1, 3]),
        fixed_angle=np.array([0.5, 1.5]), bins_per_sweep=np.array([doppler_gates, doppler_gates]),
        nyquist_velocity=np.array([25.0, 30.0]), frequency=5.6,
        unambiguous_range=np.array([147900.0, 336300.0]), nrays=4, nsweeps=2, sitename="TEST",
        extended_fields={"dBZ": native},
    )


class NexradIntegrityTests(unittest.TestCase):
    def test_msg1_native_grids_and_offsets(self):
        radar = volume()
        with tempfile.TemporaryDirectory() as folder, warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            path = Path(folder) / "volume.ar2v"
            radar.to_nexrad_level2_msg1(path)
            data = path.read_bytes()
        self.assertEqual(len(seen), 1)
        self.assertIn("site coordinates", str(seen[0].message))
        self.assertNotIn("truncat", str(seen[0].message))
        self.assertEqual(len(data), 36 + 4 * 2432)
        for ray in range(4):
            start = 36 + ray * 2432 + 16
            self.assertEqual(struct.unpack_from(">I", data, start)[0], 1001 + 1000 * ray)
            self.assertEqual(struct.unpack_from(">h", data, start + 6)[0], (1479, 3363)[ray // 2])
            self.assertEqual(struct.unpack_from(">6H", data, start + 18), (1000, 250, 1000, 250, 460, 920))
            self.assertEqual(struct.unpack_from(">3H", data, start + 36), (100, 560, 1480))
            self.assertEqual(data[start + 100:start + 2400],
                             bytes([109]) * 460 + bytes([119]) * 920 + bytes([133]) * 920)

    def test_msg1_large_equal_grids_warn_before_writing(self):
        radar = volume(1334, 1334, 250)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "large.ar2v"
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                with self.assertRaisesRegex(UserWarning, "truncates.*1334 to 770.*MSG31"):
                    radar.to_nexrad_level2_msg1(path)
            self.assertFalse(path.exists())
            with self.assertWarnsRegex(UserWarning, "truncates.*MSG31") as seen:
                radar.to_nexrad_level2_msg1(path)
            self.assertEqual(len(seen.warnings), 1)
            self.assertEqual(struct.unpack_from(">2H", path.read_bytes(), 36 + 16 + 26), (770, 770))

    def test_msg31_instrument_range_and_single_field(self):
        radar = volume()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "volume.ar2v"
            radar.to_nexrad_level2_msg31(path, field_names="dBZ")
            data = path.read_bytes()
            radar.to_nexrad_level2_msg31(path, field_names=iter(["dBZ", "dBZ"]), overwrite=True)
            self.assertEqual(path.read_bytes(), data)
        start = 36 + 2432  # Volume header, compression record and MSG5.
        for ray in range(4):
            msg = start + 16
            self.assertEqual(struct.unpack_from(">H", data, msg + 30)[0], 4)
            rad, ref = struct.unpack_from(">II", data, msg + 40)
            self.assertEqual(data[msg + rad + 1:msg + rad + 4], b"RAD")
            self.assertEqual(struct.unpack_from(">h", data, msg + rad + 6)[0], (1479, 3363)[ray // 2])
            self.assertEqual(data[msg + ref + 1:msg + ref + 4], b"REF")
            self.assertEqual(struct.unpack_from(">Hhh", data, msg + ref + 8), (460, 1000, 1000))
            start += struct.unpack_from(">H", data, start)[0] * 2 + 12
        self.assertEqual(start, len(data))

    def test_msg1_clipping_never_turns_valid_values_into_missing(self):
        radar = volume()
        radar.fields[0]["V"].values[0, :4] = [-200, -64, np.nan, 200]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "clipped.ar2v"
            with self.assertWarnsRegex(UserWarning, "clips values in V.*MSG31") as seen:
                radar.to_nexrad_level2_msg1(path)
            self.assertEqual(len(seen.warnings), 1)
            start = 36 + 16 + 560
            self.assertEqual(path.read_bytes()[start:start + 4], bytes([2, 2, 0, 255]))

    def test_validate_range_before_overwrite(self):
        radar = volume()
        radar.scan_info.unambiguous_range.values[-1] = 4_000_000.0
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "original.ar2v"
            path.write_bytes(b"original")
            for write in (radar.to_nexrad_level2_msg1, radar.to_nexrad_level2_msg31):
                with self.assertRaisesRegex(ValueError, "Unambiguous range"):
                    write(path, overwrite=True)
                self.assertEqual(path.read_bytes(), b"original")
