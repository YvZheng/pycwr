"""Verify WSR-98D station, acquisition and range metadata against the wire format."""
import bz2
import io
import os
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from pycwr.io import read_auto
from test_public_io_contracts import wsr98d_fixture
from test_public_science_contracts import make_radar
from test_wsr98d_grids import _cuts, _volume


class WSR98DMetadataTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "out.bin"

    def test_bad_last_timestamp_does_not_damage_destination(self):
        from test_wsr98d_flags import _volume as wire_volume

        original = wire_volume([(az, {"dBZ": [66, 75, 3]}) for az in [90, 180, 270]])
        radar = read_auto(io.BytesIO(original))
        self.path.write_bytes(original)
        for when in ("NaT", "1969-12-31T23:59:59.790", "2038-01-19T03:14:08"):
            times = radar.fields[0].time.values.copy()
            times[-1] = np.datetime64(when, "us")
            radar.fields[0] = radar.fields[0].assign_coords(time=times)
            for compression in (None, "bz2"):
                with self.subTest(when=when, compression=compression):
                    with self.assertRaisesRegex(ValueError, "WSR98D time"):
                        radar.to_wsr98d(self.path, overwrite=True, compression=compression)
                    self.assertEqual(self.path.read_bytes(), original)
                    self.assertEqual(list(self.path.parent.iterdir()), [self.path])
        times[-1] = np.datetime64("2038-01-19T03:14:07.999999")
        radar.fields[0] = radar.fields[0].assign_coords(time=times)
        radar.to_wsr98d(self.path, overwrite=True)
        np.testing.assert_equal(read_auto(self.path).fields[0].time.values, times)

    def test_spot_blank_follows_sorted_rays_and_preserves_observations(self):
        from test_wsr98d_flags import _readers, _volume as wire_volume

        source = bytearray(wire_volume([(az, {"dBZ": [66, 75, 3]}) for az in [270, 90, 180]]))
        struct.pack_into("<i", source, 416 + 256 + 4, 1)
        for radar in _readers(source):
            np.testing.assert_equal(radar.fields[0].spot_blank.values, [1, 0, 0])
            radar.ordered_az(inplace=True)
            radar.to_wsr98d(self.path, overwrite=True, compression="bz2")
            saved = read_auto(self.path)
            np.testing.assert_equal(saved.fields[0].spot_blank.values, [0, 0, 1])
            np.testing.assert_equal(saved.fields[0].dBZ.values[-1], [0., 4.5, np.nan])

    def check_header(self, source, radar):
        """Check defined bytes independently of the pycwr writer and reader."""
        radar.to_wsr98d(self.path, field_names="dBZ", overwrite=True)
        with self.path.open("rb") as stream:
            header = stream.read(416 + 256 * radar.nsweeps)
        self.assertEqual(header[32:106], source[32:106])  # station, both beam widths, type
        self.assertEqual(header[160:376], source[160:376])  # task, UTC start and calibration
        for i in range(radar.nsweeps):
            pos = 416 + 256 * i
            # Omit reserved bytes and verify masks for the requested field only.
            for a, b in ((0, 84), (100, 132), (136, 156), (168, 184)):
                self.assertEqual(header[pos + a:pos + b], source[pos + a:pos + b])
            self.assertEqual(struct.unpack_from("<Q", header, pos + 84)[0], 1 << 2)
        radar.to_wsr98d(self.path, field_names="dBZ", compression="bz2", overwrite=True)
        with bz2.open(self.path, "rb") as stream:
            self.assertEqual(stream.read(len(header)), header)

    @unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
    def test_real_wsr_task_and_acquisition_headers(self):
        folder = Path(os.environ["PYCWR_SAMPLE_DIR"])
        paths = list(folder.glob("*ZG170_20260329064800*.bin.bz2"))
        paths.extend(folder.glob("*ZA702_20230703130657*.bin.bz2"))
        if not paths:
            self.skipTest("No pinned WSR-98D samples found")
        for path in paths:
            with self.subTest(site=path.name), bz2.open(path, "rb") as stream:
                radar = read_auto(path)
                self.check_header(stream.read(416 + 256 * radar.nsweeps), radar)
                del radar

    def test_scan_metadata_and_modified_times(self):
        source = bytearray(wsr98d_fixture())
        struct.pack_into("<ff", source, 92, .91, .87)
        source[192:200] = b"low scan"
        struct.pack_into("<iii", source, 324, 1, 500, 1767225598)
        struct.pack_into("<9f", source, 340, -70, -80, 7, 10, 100, 200, -.4, 135., -999999.)
        cuts = _cuts(source, 1)
        cuts["StartAngle"], cuts["EndAngle"], cuts["AngleResolution"] = -1., 359., .5
        cuts["Direction"], cuts["ScanSync"] = 1, 1
        radar = read_auto(io.BytesIO(source))
        self.check_header(source, radar)
        radar.fields[0].coords["time"] = radar.fields[0].time.values + np.timedelta64(80, "s")
        radar.to_wsr98d(self.path, overwrite=True)
        self.assertEqual(struct.unpack_from("<i", self.path.read_bytes(), 332)[0], 1767225680)
        radar.scan_info["start_time"] = np.datetime64("2026-01-01T00:01:15", "ns")
        radar.to_wsr98d(self.path, overwrite=True)
        self.assertEqual(struct.unpack_from("<i", self.path.read_bytes(), 332)[0], 1767225675)

    def test_non_wsr_prd_defaults(self):
        radar = make_radar()
        radar.to_wsr98d(self.path)
        data = self.path.read_bytes()
        self.assertEqual(struct.unpack_from("<ff", data, 92), (10., 10.))
        self.assertEqual(struct.unpack_from("<9f", data, 340), (-1.,) * 9)
        np.testing.assert_equal(_cuts(data, 3)["AngleResolution"], [10.] * 3)

    def test_explicit_log_origin_cannot_be_mistaken_for_doppler_alignment(self):
        data = _volume({"dBZ": 8}, {"V": 9}, log=1000, doppler=250)
        cuts = _cuts(data, 2)
        cuts["StartRange"], cuts["Elevation"] = 250, .5
        radar = read_auto(io.BytesIO(data))
        self.assertEqual(radar.nsweeps, 2)
        radar.to_wsr98d(self.path)
        for volume in (radar, read_auto(self.path)):
            np.testing.assert_equal(volume.fields[0].range.values, 250 + 1000 * np.arange(8))

    def test_mixed_grid_with_missing_mask_rejects_ambiguous_origin(self):
        data = _volume({"dBZ": 8, "V": 9}, log=1000, doppler=250)
        cuts = _cuts(data, 1)
        cuts["StartRange"], cuts["MomentsMask"] = 250, 0
        radar = read_auto(io.BytesIO(data))
        with self.assertRaisesRegex(ValueError, "range_mode='aligned'"):
            radar.to_wsr98d(self.path)
        self.assertFalse(self.path.exists())
        radar.to_wsr98d(self.path, field_names="dBZ")
        np.testing.assert_equal(read_auto(self.path).fields[0].range.values, 250 + 1000 * np.arange(8))

    def test_single_gate_and_fractional_native_resolution(self):
        resolution = 32768 + 1234
        data = _volume({"dBZ": 1}, {"dBZ": 23, "V": 7}, log=resolution)
        _cuts(data, 2)["StartRange"][0] = 500
        radar = read_auto(io.BytesIO(data))
        radar.to_wsr98d(self.path)
        saved = _cuts(self.path.read_bytes(), 2)
        np.testing.assert_equal(saved["LogResolution"], [resolution] * 2)
        restored = read_auto(self.path)
        for i in (0, 1):
            np.testing.assert_equal(radar.get_native_sweep_field(i, "dBZ").range.values,
                                    restored.get_native_sweep_field(i, "dBZ").range.values)

    def test_one_ray_cannot_encode_both_sweep_boundaries(self):
        radar = read_auto(io.BytesIO(wsr98d_fixture()))
        radar.fields[0] = radar.fields[0].isel(time=slice(0, 1))
        radar.scan_info.rays_per_sweep.values[0] = 1
        radar.nrays = 1
        self.path.write_bytes(b"prior data")
        with self.assertRaisesRegex(ValueError, "at least two rays"):
            radar.to_wsr98d(self.path, overwrite=True)
        self.assertEqual(self.path.read_bytes(), b"prior data")

    def test_unrepresentable_grids_do_not_shift_gates(self):
        radar = read_auto(io.BytesIO(wsr98d_fixture()))
        for start, step in ((0., 250.), (-20., 250.), (1., 12.345), (2.5, 250.)):
            radar.fields[0].coords["range"] = start + step * np.arange(4)
            with self.subTest(start=start, step=step), self.assertRaises(ValueError):
                radar.to_wsr98d(self.path)
            self.assertFalse(self.path.exists())
        radar.fields[0].coords["range"] = 1. + 33000. * np.arange(4)
        radar.to_wsr98d(self.path)
        np.testing.assert_equal(read_auto(self.path).fields[0].range.values, radar.fields[0].range.values)
