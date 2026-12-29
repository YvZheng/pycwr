"""WSR-98D gate codes 0..4 survive decoding, grid changes and export."""
import bz2
import io
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from pycwr.io import read_auto
from pycwr.io.WSR98DFile import WSR98DBaseData, WSR98D2NRadar
from test_public_io_contracts import wsr98d_fixture


# Small independently encoded records, including non-byte-aligned gate counts.
_MOMENTS = {"dBZ": (2, 2, 66, 1), "V": (3, 2, 129, 1),
            "W": (4, 2, 129, 1), "PhiDP": (10, 100, 50, 2)}


def _volume(*cuts, log=250, doppler=250):
    data = bytearray(wsr98d_fixture()[:416])
    struct.pack_into("<i", data, 336, len(cuts))
    for rays in cuts:
        cut = bytearray(256)
        struct.pack_into("<f", cut, 24, 0.5)
        struct.pack_into("<iii", cut, 44, log, doppler, 150000)
        struct.pack_into("<f", cut, 80, 15.)
        names = {name for _, ray in rays for name in ray}
        struct.pack_into("<Q", cut, 84, sum(1 << _MOMENTS[name][0] for name in names))
        data += cut
    sequence = 0
    for i, rays in enumerate(cuts):
        for j, (azimuth, ray) in enumerate(rays):
            sequence += 1
            payload = bytearray()
            for name, values in ray.items():
                kind, scale, offset, width = _MOMENTS[name]
                raw = np.asarray(values, dtype="u1" if width == 1 else "<u2").tobytes()
                payload += struct.pack("<iiihhi12x", kind, scale, offset, width, 0, len(raw)) + raw
            state = 1
            if j == 0:
                state = 3 if i == 0 else 0
            elif j == len(rays) - 1:
                state = 4 if i == len(cuts) - 1 else 2
            data += struct.pack("<5i2f4i20x", state, 0, sequence, j + 1, i + 1, azimuth, 0.5,
                                1767225600 + sequence, 0, len(payload), len(ray))
            data += payload
    return bytes(data)


def _readers(blob):
    yield read_auto(io.BytesIO(blob))
    yield WSR98D2NRadar(WSR98DBaseData(io.BytesIO(blob))).to_prd()


def _wire(data, *, stack=True):
    """Read the exported gate bytes without using pycwr's parser."""
    pos = 416 + 256 * struct.unpack_from("<i", data, 336)[0]
    fields = {}
    while pos < len(data):
        size, count = struct.unpack_from("<ii", data, pos + 36)
        pos += 64
        end = pos + size
        for _ in range(count):
            kind, _, _, width, _, length = struct.unpack_from("<iiihhi", data, pos)
            pos += 32
            values = np.frombuffer(data, "u1" if width == 1 else "<u2", length // width, pos)
            fields.setdefault(kind, []).append(values)
            pos += length
        assert pos == end
    return {kind: np.stack(rows) for kind, rows in fields.items()} if stack else fields


class WSR98DGateFlagTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "out.bin"

    def _check_masks(self, radar, field, codes, mode="native", sweep=0, sorted_az=False):
        codes = np.asarray(codes)
        for code in (0, 1, 2, 4):
            mask = radar.get_gate_mask(sweep, field, code, mode, sort_by_azimuth=sorted_az)
            self.assertEqual(mask.dtype, np.bool_)
            np.testing.assert_array_equal(mask, codes == code)
        values = radar.get_sweep_field(sweep, field, mode, sort_by_azimuth=sorted_az)
        np.testing.assert_array_equal(np.isnan(values.values), codes < 5)

    def test_special_codes_and_non_byte_aligned_last_batch(self):
        # Vary every ray to catch both whole-byte and 64-ray batch offsets.
        dbz = np.array([0, 1, 2, 3, 4, 5, 66, 88, 0, 1, 2], dtype=np.uint8)
        phase = np.array([256, 257, 258, 259, 260, 0, 1, 2, 3, 4, 36049], dtype="<u2")
        rays = [(i, {"dBZ": np.roll(dbz, i), "PhiDP": np.roll(phase, -i)}) for i in range(67)]
        for radar in _readers(_volume(rays)):
            radar.to_wsr98d(self.path, overwrite=True)
            data = self.path.read_bytes()
            radar.to_wsr98d(self.path, overwrite=True, compression="bz2")
            self.assertEqual(bz2.decompress(self.path.read_bytes()), data)
            saved = _wire(data)
            restored = read_auto(self.path)
            for field, kind in (("dBZ", 2), ("PhiDP", 10)):
                codes = np.stack([ray[field] for _, ray in rays])
                self._check_masks(radar, field, codes)
                self._check_masks(restored, field, codes)
                np.testing.assert_array_equal(saved[kind], codes)

    def test_split_cuts_and_stable_sort_keep_flag_order(self):
        dbz = np.asarray([[66, 1, 0], [2, 3, 4]])
        vel = np.asarray([[4, 1, 129], [0, 130, 2]])
        data = _volume([(0, {"dBZ": dbz[0]}), (180, {"dBZ": dbz[1]})],
                       [(180, {"V": vel[0]}), (0, {"V": vel[1]})])
        for radar in _readers(data):
            self.assertEqual(radar.nsweeps, 1)
            self._check_masks(radar, "dBZ", dbz[::-1])
            self._check_masks(radar, "V", vel)
            self._check_masks(radar, "dBZ", dbz, sorted_az=True)
            self._check_masks(radar, "V", vel[::-1], sorted_az=True)
            view = radar.ordered_az()
            for code in (0, 1, 2, 4):
                np.testing.assert_equal(view.get_gate_mask(0, "dBZ", code), dbz == code)
                np.testing.assert_equal(view.get_gate_mask(0, "V", code), vel[::-1] == code)
            radar.ordered_az(inplace=True)
            self._check_masks(radar, "dBZ", dbz)
            self._check_masks(radar, "V", vel[::-1])
            radar.to_wsr98d(self.path, overwrite=True)
            saved = _wire(self.path.read_bytes())
            np.testing.assert_array_equal(saved[2], dbz)
            np.testing.assert_array_equal(saved[3], vel[::-1])

    def test_resampling_does_not_create_false_low_signal(self):
        # Centres at 500,1000,1500,2000 m. Nearest ties choose the left gate.
        velocity = [129] * 10
        full = [0, 1, 2, 4]
        for second in (full, [1, 0]):  # irregular second ray exercises fallback
            data = _volume([(0, {"dBZ": full, "V": velocity}),
                            (180, {"dBZ": second, "V": velocity})], log=500)
            native = [full, second + [3] * (len(full) - len(second))]
            aligned = [3, 0, 0, 1, 1, 2, 2, 4, 3, 3]
            expected = [aligned, aligned if second == full else [3, 1, 1, 0, 3, 3, 3, 3, 3, 3]]
            for radar in _readers(data):
                for mode, codes in (("native", native), ("aligned", expected)):
                    self._check_masks(radar, "dBZ", codes, mode)
                    radar.to_wsr98d(self.path, range_mode=mode, overwrite=True)
                    rows = _wire(self.path.read_bytes(), stack=False)[2]
                    self.assertEqual(len(rows), 2)
                    for actual, original in zip(rows, [full, second] if mode == "native" else codes):
                        np.testing.assert_array_equal(actual, original)
                    self._check_masks(read_auto(self.path), "dBZ", expected, "aligned")

    def test_single_velocity_gate_and_truncated_native_only_flags(self):
        for log in (250, 1000):
            rays = [(0, {"dBZ": [66, 0, 1], "V": [1]}), (180, {"dBZ": [68, 2, 4], "V": [2]})]
            for radar in _readers(_volume(rays, log=log)):
                self._check_masks(radar, "dBZ", [[66, 0, 1], [68, 2, 4]])
                aligned = [[66], [68]] if log == 250 else [[3], [3]]
                self._check_masks(radar, "dBZ", aligned, "aligned")
                for fields in (None, ["dBZ"]):
                    radar.to_wsr98d(self.path, range_mode="aligned", field_names=fields, overwrite=True)
                    data = self.path.read_bytes()
                    self.assertEqual(struct.unpack_from("<ii", data, 416 + 44), (250, 250))
                    np.testing.assert_array_equal(_wire(data)[2], aligned)

    def test_absent_clip_and_pad(self):
        # Same sample spacing, different gate counts and missing second ray.
        first = {"dBZ": [0, 1, 2, 4], "V": [1, 3, 0], "W": [2, 4]}
        second = {"dBZ": [3, 2, 1, 0], "V": [3, 0, 1]}
        for radar in _readers(_volume([(0, first), (180, second)])):
            self._check_masks(radar, "dBZ", [[0, 1, 2], [3, 2, 1]], "aligned")
            self._check_masks(radar, "W", [[2, 4], [3, 3]])
            self._check_masks(radar, "W", [[2, 4, 3], [3, 3, 3]], "aligned")
            self._check_masks(radar, "V", [[1, 3, 0], [3, 0, 1]])

    def test_infinities_do_not_change_encoding_or_fabricate_flags(self):
        rows = [(0, {"dBZ": [0, 66, 1, 66, 2]}), (180, {"dBZ": [3] * 5})]
        radar = read_auto(io.BytesIO(_volume(rows)))
        radar.fields[0].dBZ.values[0] = [-np.inf, np.inf, np.nan, -31.5, np.nan]
        radar.to_wsr98d(self.path)
        # The finite low value requires a different offset to avoid code 3.
        np.testing.assert_equal(_wire(self.path.read_bytes())[2][0], [0, 3, 1, 5, 2])
        np.testing.assert_equal(read_auto(self.path).fields[0].dBZ.values[0],
                                [np.nan, np.nan, np.nan, -31.5, np.nan])

    def test_new_observations_override_original_flags(self):
        rows = [(0, {"dBZ": [0, 1, 2, 4, 80]}), (180, {"dBZ": [80] * 5})]
        for radar in _readers(_volume(rows)):
            radar.fields[0].dBZ.values[0] = [0, 1, 2, 3, np.nan]
            radar.to_wsr98d(self.path, overwrite=True)
            np.testing.assert_equal(_wire(self.path.read_bytes())[2][0], [66, 68, 70, 72, 3])
        raw = WSR98DBaseData(io.BytesIO(_volume(rows)))
        raw.radial[0]["fields"]["dBZ"][:] = [0, 1, 2, 3, np.nan]
        radar = WSR98D2NRadar(raw).to_prd()
        self._check_masks(radar, "dBZ", [[66, 68, 70, 72, 3], [80] * 5])
