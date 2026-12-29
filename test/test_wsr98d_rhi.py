"""WSR-98D vertical sweeps, packed from the published byte offsets."""
import bz2
import io
import struct
import unittest

import numpy as np

from pycwr import read_auto
from pycwr.io.WSR98DFile import WSR98DBaseData, WSR98D2NRadar


def _rhi(azimuths=(90.,), fields=None, sizes=None, states=(5, 1, 6)):
    """Three rays per cut, alternating upward and downward scans."""
    n = len(azimuths)
    fields = fields or ("dBZ",) * n
    sizes = sizes or (4,) * n
    data = bytearray(416 + n * 256)
    struct.pack_into("<4shhi", data, 0, b"RSTM", 2, 0, 1)
    struct.pack_into("<8s32sffii3f", data, 32, b"Z0000", b"RHI", 30, 120, 100, 80, 5600, 1, 1)
    struct.pack_into("<4i", data, 324, 2 if n == 1 else 5, 500, 1767225600, n)
    for i, azimuth in enumerate(azimuths):
        cut = 416 + 256 * i
        kind, offset = (2, 66) if fields[i] == "dBZ" else (3, 129)
        struct.pack_into("<f", data, cut + 20, azimuth)
        struct.pack_into("<3i", data, cut + 44, 250, 250, 150000)
        struct.pack_into("<fQ", data, cut + 80, 15., 1 << kind)
        elevations = (1., 30., 60.) if i % 2 == 0 else (60., 30., 1.)
        for j, (state, el) in enumerate(zip(states, elevations)):
            seq = 3 * i + j + 1
            codes = bytes([1, 0] + [offset + 2 * seq] * (sizes[i] - 2))
            data += struct.pack("<5i2f4i20x", state, 0, seq, j + 1, i + 1, azimuth, el,
                                1767225600 + seq, 0, 32 + len(codes), 1)
            data += struct.pack("<iiihhi12x", kind, 2, offset, 1, 0, len(codes)) + codes
    return bytes(data)


class WSR98DRHITests(unittest.TestCase):
    def test_wrapped_negative_elevation_does_not_change_rhi_azimuth(self):
        data = bytearray(_rhi((270.,)))
        struct.pack_into("<f", data, 416 + 256 + 24, 359.5)
        radar = read_auto(io.BytesIO(data))
        self.assertEqual(radar.scan_info.fixed_angle.item(), 270.)
        np.testing.assert_equal(radar.fields[0].elevation.values, [-.5, 30., 60.])
        np.testing.assert_equal(radar.fields[0].azimuth.values, [270.] * 3)

    def test_ppi_elevation_agrees_on_native_and_aligned_grids(self):
        from test_wsr98d_grids import _cuts, _volume

        data = _volume({"dBZ": 4}, {"V": 16}, log=1000)
        _cuts(data, 2)["Elevation"] = [-.5, 359.5]
        pos = 416 + 2 * 256
        for angle in (-.5, -.5, 359.5, 359.5):
            struct.pack_into("<f", data, pos + 24, angle)
            pos += 64 + struct.unpack_from("<i", data, pos + 36)[0]
        raw = WSR98DBaseData(io.BytesIO(data))
        for radar in (WSR98D2NRadar(raw).to_prd(), read_auto(io.BytesIO(data))):
            self.assertEqual(radar.nsweeps, 1)
            self.assertEqual(radar.scan_info.fixed_angle.item(), -.5)
            for mode in ("native", "aligned"):
                field = radar.get_sweep_field(0, "dBZ", mode)
                np.testing.assert_equal(field.elevation.values, [-.5, -.5])
        np.testing.assert_equal(raw.get_elevation(), [-.5, -.5, 359.5, 359.5])

    def test_vertical_scan_preserves_azimuth_elevations_and_gate_codes(self):
        blob = _rhi()
        raw = WSR98DBaseData(io.BytesIO(blob))
        self.assertEqual([ray["RadialState"] for ray in raw.radial], [5, 1, 6])
        for radar in (WSR98D2NRadar(raw).to_prd(), read_auto(io.BytesIO(bz2.compress(blob)))):
            self.assertEqual(radar.scan_info.scan_type.item(), "rhi")
            self.assertEqual(radar.scan_info.fixed_angle.item(), 90.)
            scan = radar.fields[0]
            np.testing.assert_equal(scan.elevation.values, [1., 30., 60.])
            np.testing.assert_equal(scan.azimuth.values, [90.] * 3)
            np.testing.assert_allclose(scan.y.values, 0., atol=1e-10)
            self.assertTrue(np.all(np.diff(scan.z.values, axis=0) > 0))
            np.testing.assert_equal(scan.dBZ.values[:, 2], [1., 2., 3.])
            np.testing.assert_equal(radar.get_range_folded(0, "dBZ")[:, 0], True)
            np.testing.assert_equal(radar.get_below_threshold(0, "dBZ")[:, 1], True)
            np.testing.assert_equal(radar.extract_rhi().dBZ.values, scan.dBZ.values)

    def test_distinct_azimuths_never_merge_as_split_ppi_cuts(self):
        for states in ((5, 1, 6), (0, 1, 2)):
            blob = _rhi((90., 270.), ("dBZ", "V"), sizes=(4, 7), states=states)
            raw = WSR98DBaseData(io.BytesIO(blob))
            np.testing.assert_equal(raw.get_sweep_start_ray_index(), [0, 3])
            np.testing.assert_equal(raw.get_sweep_end_ray_index(), [2, 5])
            for radar in (WSR98D2NRadar(raw).to_prd(), read_auto(io.BytesIO(blob))):
                self.assertEqual((radar.nsweeps, radar.nrays), (2, 6))
                np.testing.assert_equal(radar.scan_info.fixed_angle.values, [90., 270.])
                east, west = radar.fields
                self.assertEqual((east.dBZ.shape, west.V.shape), ((3, 4), (3, 7)))
                self.assertTrue(np.all(east.x.values > 0) and np.all(west.x.values < 0))
                np.testing.assert_equal(west.elevation.values, [60., 30., 1.])
                np.testing.assert_equal(west.V.values[:, 2], [4., 5., 6.])
                self.assertTrue(np.isnan(west.dBZ.values).all())

    def test_bad_boundaries_and_rhi_markers_in_ppi_are_invalid(self):
        for states in ((1, 1, 6), (5, 1, 1), (5, 7, 6), (5, 5, 6), (5, 4, 6)):
            with self.subTest(states=states), self.assertRaisesRegex(ValueError, "boundaries"):
                read_auto(io.BytesIO(_rhi(states=states)))
        data = bytearray(_rhi())
        struct.pack_into("<i", data, 324, 0)
        with self.assertRaisesRegex(ValueError, "boundaries"):
            read_auto(io.BytesIO(data))
