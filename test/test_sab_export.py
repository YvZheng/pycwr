"""Independent byte-level and native-grid checks for SA/SB and CB writers."""
import bz2
import io
import os
from pathlib import Path
import struct
import tempfile
import unittest
import warnings

import numpy as np

from pycwr.io import read_auto, write_sab


def _example(cb=False, full=False, mixed=False):
    """Two three-ray sweeps crossing midnight, packed from the published offsets."""
    width, ref, dop = (4132, 500, 125) if cb else (2432, 1000, 250)
    nr, nd = ((800, 1600) if cb else (460, 920)) if full else (6, 9)
    pointers = 100, 100 + nr, 100 + nr + nd
    records = bytearray()
    for i, status in enumerate((3, 1, 2, 0, 1, 4)):
        sweep, ray = divmod(i, 3)
        day, ms = divmod(86_399_950 + i * 25, 86_400_000)
        record = bytearray(width)
        struct.pack_into("<H", record, 14, 1)
        struct.pack_into("<I7H", record, 28, ms, day + 1, 2306, (32768, 0, 16384)[ray],
                         ray + 1, status, 182 + 200 * sweep, sweep + 1)
        struct.pack_into("<7HI", record, 46, 700, 100, ref, dop, nr, nd, 3, 0xABCD1234)
        resolution = 2 if (ray if mixed else sweep) else 4
        struct.pack_into("<5H", record, 64, *pointers, resolution, 21)
        struct.pack_into("<4H", record, 82, *pointers, 2632)
        for j, (pointer, count) in enumerate(zip(pointers, (nr, nd, nd))):
            # Exercise all 256 codes on the full-capacity records.
            prefix = bytes(range(256)) if full else bytes([0, 1, 2, 3, 129, 255])
            data = prefix + bytes([130 + i + j]) * (count - len(prefix))
            record[pointer + 28:pointer + 28 + count] = data
        records.extend(record)
    return bytes(records)


def _read(data):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*SAB contains no site coordinates.*", category=UserWarning)
        return read_auto(io.BytesIO(data) if isinstance(data, bytes) else data)


class SABExportTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "result.bin"

    def test_conflicting_output_station_warns_without_changing_records(self):
        radar = _read(_example())
        radar.metadata["site_code"] = "Z9250"
        same = self.path.with_name("9250_copy.bin")
        other = self.path.with_name("Z9200_copy.bin")
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            radar.to_sab(same)
        with self.assertWarnsRegex(UserWarning, "Z9200.*Z9250"):
            radar.to_sab(other)
        self.assertEqual(same.read_bytes(), other.read_bytes())

    def test_signed_elevation_and_unsigned_azimuth(self):
        for cb, width in ((False, 2432), (True, 4132)):
            source = bytearray(_example(cb=cb))
            for i in range(3):
                struct.pack_into("<h", source, i * width + 42, -91)
            radar = _read(bytes(source))
            self.assertEqual(radar.scan_info.fixed_angle.values[0], -91 * 180 / 32768)
            for mode in ("native", "aligned"):
                field = radar.get_sweep_field(0, "dBZ", mode)
                np.testing.assert_equal(field.elevation.values, [-91 * 180 / 32768] * 3)
            radar.to_sab(self.path, overwrite=True)
            self.assertEqual(self.path.read_bytes(), source)
            for angle, code in ((-.5, -91), (.5, 91), (-90., -16384), (90., 16384)):
                radar.fields[0].elevation.values[0] = angle
                radar.to_sab(self.path, overwrite=True)
                self.assertEqual(struct.unpack_from("<h", self.path.read_bytes(), 42)[0], code)
            for name, value in (("elevation", -90.01), ("elevation", 90.01), ("azimuth", -.5)):
                radar.fields[0][name].values[0] = value
                with self.assertRaisesRegex(ValueError, name):
                    radar.to_sab(self.path, overwrite=True)
                radar.fields[0][name].values[0] = 0.

    def test_sa_sb_cb_exact_records_and_bzip2(self):
        for family in ("SA", "SB", "CB"):
            with self.subTest(family=family):
                source = _example(cb=family == "CB", full=True)
                radar = _read(source)
                self.assertTrue(np.isnan(radar.scan_info.latitude.item()))
                self.assertEqual(radar.fields[0].V.values[0, 3], -126)
                self.assertEqual(radar.fields[0].W.values[0, 3], -63)
                self.assertEqual(radar.fields[1].V.values[0, 3], -63)
                np.testing.assert_equal(radar.fields[0].time.values[2], np.datetime64("1970-01-02T00:00:00"))
                returned = write_sab(radar, self.path, radar_type=family, overwrite=True)
                self.assertEqual(returned, str(self.path))
                self.assertEqual(self.path.read_bytes(), source)
                compressed = self.path.with_suffix(".bz2")
                radar.to_sab(compressed, compresslevel=1, overwrite=True)
                self.assertEqual(bz2.decompress(compressed.read_bytes()), source)
                restored = _read(compressed)
                for name in ("dBZ", "V", "W"):
                    for i in range(2):
                        np.testing.assert_equal(restored.fields[i][name].values, radar.fields[i][name].values)
                        mask = restored.get_range_folded(i, name, range_mode="native")
                        np.testing.assert_equal(mask[0, :3], [False, True, False])
                        low = restored.get_below_threshold(i, name, range_mode="native")
                        np.testing.assert_equal(low[0, :3], [True, False, False])

    def test_variable_counts_preserve_padding_and_zero_length_blocks(self):
        source = bytearray(_example())
        struct.pack_into("<2H", source, 54, 4, 5)
        struct.pack_into("<H", source, 2432 + 54, 0)
        radar = _read(bytes(source))
        radar.to_sab(self.path)
        result = self.path.read_bytes()
        self.assertEqual(struct.unpack_from("<2H", result, 54), (4, 5))
        self.assertEqual(struct.unpack_from("<H", result, 2432 + 64), (0,))
        restored = _read(result)
        for name in ("dBZ", "V", "W"):
            for code in (0, 1):
                np.testing.assert_equal(restored.get_gate_mask(0, name, code, range_mode="native"),
                                        radar.get_gate_mask(0, name, code, range_mode="native"))
        radar.fields[0]["V"].values[0, -1] = 1
        with self.assertRaisesRegex(ValueError, "ray length"):
            radar.to_sab(self.path, overwrite=True)
        self.assertEqual(self.path.read_bytes(), result)

    def test_mixed_velocity_resolution_and_sorted_rays(self):
        source = _example(mixed=True)
        radar = _read(source)
        radar.to_sab(self.path)
        self.assertEqual(self.path.read_bytes(), source)
        radar.ordered_az(inplace=True)
        radar.to_sab(self.path, overwrite=True)
        data = self.path.read_bytes()
        for i, original in enumerate((1, 2, 0, 4, 5, 3)):
            # Radial number and status change with the sort order.
            a, b = i * 2432, original * 2432
            self.assertEqual(data[a:a + 38], source[b:b + 38])
            self.assertEqual(data[a + 42:a + 2432], source[b + 42:b + 2432])

    def test_field_selection_and_absent_groups(self):
        radar = _read(_example())
        radar.fields[0]["ZDR"] = radar.fields[0]["V"]
        with self.assertRaisesRegex(ValueError, "field_names"):
            radar.to_sab(self.path)
        radar.to_sab(self.path, field_names="dBZ")
        data = self.path.read_bytes()
        self.assertEqual(struct.unpack_from("<2H", data, 54), (6, 0))
        self.assertEqual(struct.unpack_from("<3H", data, 64), (100, 0, 0))
        self.assertEqual(data[64:70], data[82:88])
        self.assertEqual(_read(data).fields[0].dBZ.shape, (3, 6))
        radar.to_sab(self.path, field_names=["V", "W"], overwrite=True)
        data = self.path.read_bytes()
        self.assertEqual(struct.unpack_from("<2H", data, 54), (0, 9))
        self.assertEqual(struct.unpack_from("<3H", data, 64), (0, 100, 109))
        self.assertEqual(data[64:70], data[82:88])
        self.assertTrue(np.isnan(_read(data).fields[0].dBZ.values).all())

    def test_require_explicit_layout_without_sab_metadata(self):
        radar = _read(_example(cb=True))
        radar.metadata.clear()
        with self.assertRaisesRegex(ValueError, "radar_type"):
            radar.to_sab(self.path)
        radar.to_sab(self.path, radar_type="cb", field_names="dBZ", vcp_number=31,
                     velocity_resolution=1, compression="bz2")
        record = bz2.decompress(self.path.read_bytes())
        self.assertEqual(struct.unpack_from("<2H", record, 70), (4, 31))
        self.assertEqual(len(record), 6 * 4132)

    def test_invalid_inputs_never_clobber_existing_volume(self):
        radar = _read(_example())
        self.path.write_bytes(b"keep")
        with self.assertRaises(FileExistsError):
            radar.to_sab(self.path)
        for kwargs in ({"radar_type": "CB"}, {"radar_type": "SC"}, {"velocity_resolution": 2},
                       {"field_names": ["V"]}, {"compression": "gzip"}, {"vcp_number": 65536},
                       {"compression": "bz2", "compresslevel": 0}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                radar.to_sab(self.path, overwrite=True, **kwargs)
        for invalid in (-64, 63.5, 1.25, np.inf):
            radar.fields[-1].V.values[-1, -1] = invalid
            with self.subTest(value=invalid), self.assertRaisesRegex(ValueError, "SAB V"):
                radar.to_sab(self.path, overwrite=True)
        self.assertEqual(self.path.read_bytes(), b"keep")

    def test_reject_unsupported_flags_bad_headers_and_gate_grids(self):
        for code in (2, 4):
            radar = _read(_example())
            radar.gate_flags[code] = radar.gate_flags[1]
            with self.assertRaisesRegex(ValueError, f"flag {code}"):
                radar.to_sab(self.path)
        for key, value in (("nyquist_velocity", np.nan), ("unambiguous_range", -1)):
            radar = _read(_example())
            radar.scan_info[key].values[0] = value
            with self.assertRaisesRegex(ValueError, key):
                radar.to_sab(self.path)
        for first in (0, 0.5, 32768):
            radar = _read(_example())
            radar.extended_fields["dBZ"][0]["range"][0] = first
            with self.assertRaisesRegex(ValueError, "first gate"):
                radar.to_sab(self.path)
        for cb, limit in ((False, 460), (True, 800)):
            radar = _read(_example(cb=cb))
            radar.extended_fields["dBZ"][0]["range"] = np.arange(limit + 1)
            with self.assertRaisesRegex(ValueError, f"{limit} gates"):
                radar.to_sab(self.path)
        self.assertFalse(self.path.exists())

    @unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
    def test_paired_archived_sa_volumes(self):
        directory = Path(os.environ["PYCWR_SAMPLE_DIR"])
        samples = sorted(directory.glob("*_SA_CAP.bin"))
        if not samples:
            self.skipTest("no archived SA volumes found")
        for sample in samples:
            with self.subTest(sample=sample.name):
                radar = read_auto(sample)
                destination = self.path.parent / sample.name
                radar.to_sab(destination)
                self.assertEqual(destination.stat().st_size, 2432 * radar.nrays)
                restored = read_auto(destination)
                self.assertEqual((restored.nsweeps, restored.nrays), (radar.nsweeps, radar.nrays))
                for name in ("nyquist_velocity", "unambiguous_range"):
                    np.testing.assert_equal(restored.scan_info[name].values, radar.scan_info[name].values)
                for i, (actual, expected) in enumerate(zip(restored.fields, radar.fields)):
                    for name in ("time", "azimuth", "elevation", "range", "dBZ", "V", "W"):
                        np.testing.assert_equal(actual[name].values, expected[name].values)
                    for name in ("data", "range"):
                        np.testing.assert_equal(restored.extended_fields["dBZ"][i][name],
                                                radar.extended_fields["dBZ"][i][name])
                    for name in ("dBZ", "V", "W"):
                        for code in (0, 1):
                            np.testing.assert_equal(restored.get_gate_mask(i, name, code, range_mode="native"),
                                                    radar.get_gate_mask(i, name, code, range_mode="native"))
                del radar, restored
