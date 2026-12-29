"""Preserve original quantization and the last observed gate of short rays."""
import bz2
import io
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from pycwr import read_auto
from test_sab_standard import _SITE, _ray, _volume as sab_volume
from test_wsr98d_flags import _readers, _volume, _wire


def _moment_positions(data):
    """Locate moment headers using the lengths and counts on the wire."""
    pos = 416 + 256 * struct.unpack_from("<i", data, 336)[0]
    while pos < len(data):
        size, count = struct.unpack_from("<ii", data, pos + 36)
        pos += 64
        end = pos + size
        for _ in range(count):
            yield pos
            pos += 32 + struct.unpack_from("<i", data, pos + 16)[0]
        assert pos == end
    assert pos == len(data)


class WSR98DPrecisionTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "out.bin"

    def test_sab_single_native_gate_preserves_recorded_spacing(self):
        for width, log_step, dop_step in ((2432, 1000, 250), (4132, 500, 125)):
            data = sab_volume(width, first=(100, 100), ref=b"\x48", vel=b"\x81")
            radar = read_auto(io.BytesIO(data), **_SITE)
            for mode in ("native", "aligned"):
                radar.to_wsr98d(self.path, frequency=5.6, overwrite=True, range_mode=mode)
                expected = log_step if mode == "native" else dop_step
                self.assertEqual(struct.unpack_from("<ii", self.path.read_bytes(), 416 + 44),
                                 (expected, dop_step))
                self.assertEqual(read_auto(self.path).fields[0].range.item(), 100)

    def test_short_native_rays_do_not_extend_reflectivity_or_flags(self):
        for end in (88, 0, 1, 2, 4):
            first, second = [68, end], [74, 76, 78, 80]
            velocity = [129] * 16
            wsr = _volume([(0, {"dBZ": first, "V": velocity}),
                           (180, {"dBZ": second, "V": velocity})], log=1000)
            sab = (_ray(2432, 3, ref=bytes(first), vel=bytes(velocity)) +
                   _ray(2432, 4, ref=bytes(second), vel=bytes(velocity), azimuth=32768))
            for source in (wsr, sab):
                radar = read_auto(io.BytesIO(source), **_SITE)
                radar.to_wsr98d(self.path, overwrite=True, frequency=5.6)
                saved = _wire(self.path.read_bytes(), stack=False)[2]
                self.assertEqual(list(map(len, saved)), [2, 4])
                restored = read_auto(self.path)
                for mode in ("native", "aligned"):
                    np.testing.assert_equal(restored.get_sweep_field(0, "dBZ", mode).values,
                                            radar.get_sweep_field(0, "dBZ", mode).values)
                    for code in (0, 1, 2, 4):
                        np.testing.assert_equal(restored.get_gate_mask(0, "dBZ", code, mode),
                                                radar.get_gate_mask(0, "dBZ", code, mode))

    def test_sparse_subset_retains_blank_ray_and_user_supplied_gates(self):
        data = _volume([(0, {"dBZ": [66, 70, 68], "V": [129] * 3}), (180, {"V": [129] * 3})])
        radar = read_auto(io.BytesIO(data))
        radar.to_wsr98d(self.path)
        self.assertEqual(len(_wire(self.path.read_bytes(), stack=False)[2]), 1)
        radar.to_wsr98d(self.path, field_names="dBZ", overwrite=True)
        np.testing.assert_equal(_wire(self.path.read_bytes())[2], [[66, 70, 68], [3, 3, 3]])
        radar.fields[0].dBZ.values[1, 1] = 7.
        radar.to_wsr98d(self.path, overwrite=True)
        np.testing.assert_equal(_wire(self.path.read_bytes(), stack=False)[2][1], [3, 80])

    def test_uniform_fine_scale_survives_both_decoders_and_export_modes(self):
        values = [0, 1, 2, 3, 4, 52, 53, 54, 56, 57]
        data = bytearray(_volume([(0, {"dBZ": values}), (180, {"dBZ": values})]))
        for pos in _moment_positions(data):
            struct.pack_into("<ii", data, pos + 4, 10, 50)
        for radar in _readers(data):
            for mode in ("native", "aligned"):
                radar.to_wsr98d(self.path, range_mode=mode, overwrite=True)
                saved = self.path.read_bytes()
                for pos in _moment_positions(saved):
                    self.assertEqual(struct.unpack_from("<iih", saved, pos + 4), (10, 50, 1))
                np.testing.assert_equal(_wire(saved)[2], [values, values])
                np.testing.assert_equal(read_auto(self.path).fields[0].dBZ.values, radar.fields[0].dBZ.values)

    def test_mixed_scales_and_lengths_survive_batching_sort_and_replacement(self):
        rows = [(i * 180 % 360, {"dBZ": [i % 5, 52 + i, 53, 54][:2 + i % 3]}) for i in range(67)]
        data = bytearray(_volume(rows))
        scales = [(10, 50), (3, 50), (2, 66)]
        for i, pos in enumerate(_moment_positions(data)):
            struct.pack_into("<ii", data, pos + 4, *scales[i % 3])
        radar = read_auto(io.BytesIO(data))
        radar.ordered_az(inplace=True)
        radar.to_wsr98d(self.path, compression="bz2")
        saved = bz2.decompress(self.path.read_bytes())
        order = np.argsort([az for az, _ in rows], kind="stable")
        codes = _wire(saved, stack=False)[2]
        for i, pos in enumerate(_moment_positions(saved)):
            original = order[i]
            self.assertEqual(struct.unpack_from("<ii", saved, pos + 4), scales[original % 3])
            np.testing.assert_equal(codes[i], rows[original][1]["dBZ"])
        np.testing.assert_equal(read_auto(self.path).fields[0].dBZ.values, radar.fields[0].dBZ.values)
        # One updated value needs two bytes. The cut mask must match every row.
        radar.fields[0].dBZ.values[0, 1] = 3000.
        radar.to_wsr98d(self.path, overwrite=True)
        saved = self.path.read_bytes()
        self.assertEqual(struct.unpack_from("<Q", saved, 416 + 92)[0], 1 << 2)
        for pos in _moment_positions(saved):
            self.assertEqual(struct.unpack_from("<h", saved, pos + 12)[0], 2)
        np.testing.assert_equal(read_auto(self.path).fields[0].dBZ.values, radar.fields[0].dBZ.values)
        radar._invalidate_cached_views(sweep=0, replaced_fields=("dBZ",))
        self.assertNotIn("dBZCountByRay", radar.metadata["wsr98d_cuts"][0])
        self.assertNotIn("dBZEncodingByRay", radar.metadata["wsr98d_cuts"][0])
