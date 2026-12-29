"""Equivalence and failure cases for eager SAB / WSR-98D volume reads."""
import bz2
from concurrent.futures import ThreadPoolExecutor
import io
import os
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import xarray as xr

from pycwr import iter_sweeps
from pycwr.io import read_auto, read_SAB, read_WSR98D
from pycwr.io import _bzip2, _volume
from pycwr.io.BaseDataProtocol.WSR98DProtocol import dtype_98D
from pycwr.io.SABFile import SABBaseData, SAB2NRadar
from pycwr.io.WSR98DFile import WSR98DBaseData, WSR98D2NRadar
from pycwr.io.util import _nearest_rays, _sab_times, _wsr_times, julian2date, julian2date_SEC
from pycwr.core.transforms import cartesian_to_geographic_aeqd
from test_public_io_contracts import _packed, sab_fixture, wsr98d_fixture


def standard_volume(cuts=3, rays=150, gates=601):
    """Include an unaligned two-byte field, different gate counts and per-cut scales."""
    p = dtype_98D
    head = bytearray(wsr98d_fixture()[:416])
    head[160:] = _packed(p.BaseDataHeader["TaskConfigurationBlock"], CutNumber=cuts, ScanType=0)
    config = np.zeros(cuts, dtype=p.BaseDataHeader["CutConfigurationBlock"])
    config["Elevation"] = np.arange(cuts) + 0.5
    config["LogResolution"] = config["DopplerResolution"] = 250
    body = bytearray(config.tobytes())
    rng = np.random.default_rng(147)
    for cut in range(cuts):
        n = gates + 2 * cut
        for ray in range(rays):
            state = 1
            if ray == 0:
                state = 0 if cut else 3
            if ray == rays - 1:
                state = 4 if cut == cuts - 1 else 2
            moments = bytearray()
            for kind, width, scale in ((2, 1, 2), (10, 2, 100), (3, 1, 2), (11, 1, 10 + cut)):
                moments += _packed(p.RadialData(), DataType=kind, BinLength=width, Scale=scale,
                                   Offset=50, Length=width * n)
                moments += rng.bytes(width * n)
            body += _packed(p.RadialHeader(), RadialState=state, SequenceNumber=cut * rays + ray + 1,
                            RadialNumber=ray + 1, ElevationNumber=cut + 1, Azimuth=ray * 360 / rays,
                            Elevation=cut + 0.5, Seconds=1700000000 + cut, MicroSeconds=ray * 100,
                            MomentNumber=4, LengthOfData=len(moments))
            body += moments
    return bytes(head + body)


def split_volume(log_spacing):
    """Cross north, align unequal sweep lengths and preserve the longer dBZ."""
    p = dtype_98D
    head = bytearray(wsr98d_fixture()[:416])
    head[160:] = _packed(p.BaseDataHeader["TaskConfigurationBlock"], CutNumber=3, ScanType=0)
    config = np.zeros(3, dtype=p.BaseDataHeader["CutConfigurationBlock"])
    config["Elevation"] = [0.5, 0.5, 1.5]
    config["LogResolution"] = log_spacing
    config["DopplerResolution"] = 250
    body = bytearray(config.tobytes())
    for cut, (azimuths, kinds, bins) in enumerate((
        ([359.9, 4, 180], [2, 7, 10], 11),
        ([0.1, 181], [3, 4], 7),
        ([0, 180], [3, 2, 11], 5),
    )):
        for ray, azimuth in enumerate(azimuths):
            state = (0 if cut else 3) if ray == 0 else 1
            if ray == len(azimuths) - 1:
                state = 4 if cut == 2 else 2
            moments = bytearray()
            for kind in kinds:
                width = 2 if kind == 10 else 1
                moments += _packed(p.RadialData(), DataType=kind, Scale=2, Offset=66,
                                   BinLength=width, Length=bins * width)
                moments += bytes(66 + 20 * ray + j for j in range(bins * width))
            body += _packed(p.RadialHeader(), RadialState=state, RadialNumber=ray + 1,
                            ElevationNumber=cut + 1, Azimuth=azimuth, Elevation=config["Elevation"][cut],
                            Seconds=1700000000 + cut, MomentNumber=len(kinds), LengthOfData=len(moments))
            body += moments
    return bytes(head + body)


class ParallelBzip2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = np.random.default_rng(567).bytes(531719)
        cls.packed = bz2.compress(cls.data, compresslevel=1)

    def test_blocks_and_stream_crc(self):
        offsets = _bzip2._block_offsets(self.packed)
        self.assertEqual(_bzip2._python_offsets(self.packed), offsets[:-1])
        self.assertGreater(len(offsets), 3)
        self.assertTrue(any(position % 8 for position in offsets))
        self.assertEqual(_bzip2._parallel_decode(self.packed, 3, 2**21), self.data)
        self.assertIsNone(_bzip2._block_offsets(self.packed[:-1]))
        corrupt = bytearray(self.packed)
        corrupt[-3] ^= 2
        self.assertIsNone(_bzip2._block_offsets(corrupt))
        corrupt = bytearray(self.packed)
        corrupt[len(corrupt) // 2] ^= 1
        with self.assertRaises(OSError):
            _bzip2._parallel_decode(corrupt, 2, 2**21)

    def test_unaligned_markers_and_empty_buffers(self):
        for n in range(11):
            self.assertIsNone(_bzip2._block_offsets(bytes(n)))
        for shift in range(8):
            marker = (_bzip2._BLOCK << shift).to_bytes(7, "big")
            data = bytes(17) + marker + bytes(21)
            expected = [18 * 8 - shift]
            self.assertEqual(_bzip2._python_offsets(data), expected)
            self.assertEqual(_bzip2._scan(data), expected)

    def test_budget_single_block_and_multiple_streams(self):
        with self.assertRaises(OverflowError):
            _bzip2._parallel_decode(self.packed, 2, 100)
        self.assertIsNone(_bzip2._parallel_decode(bz2.compress(self.data), 4, 2**21))
        self.assertIsNone(_bzip2._parallel_decode(self.packed * 2, 4, 2**21))

    def test_parallel_stream_resumes_inside_a_read_on_serial_fallback(self):
        decode = _bzip2._decode_block
        second = _bzip2._block_offsets(self.packed)[1]
        for cause in (OverflowError, OSError):
            def fail_second(data, start, end, limit):
                if start == second:
                    raise cause("use the serial decoder")
                return decode(data, start, end, limit)

            with self.subTest(error=cause), patch.object(_bzip2, "_decode_block", fail_second):
                with _bzip2._parallel_decode(self.packed, 2, 2**21, streaming=True) as reader:
                    parts = reader.read(1234), reader.read(155000), reader.read()
                self.assertEqual(b"".join(parts), self.data)

    def test_filtered_volume_reads_only_a_bounded_number_of_blocks_ahead(self):
        data = standard_volume(cuts=8, rays=18, gates=601)
        packed = bz2.compress(data, compresslevel=1)
        offsets = _bzip2._block_offsets(packed)
        opts = dict(fields=("dBZ", "V"), max_range_km=40)
        expected = list(iter_sweeps(io.BytesIO(data), **opts))
        with tempfile.TemporaryDirectory() as folder, patch.dict(os.environ, PYCWR_NUM_THREADS="2"), \
                patch.object(_bzip2, "_indexed_reader", return_value=None):
            path = Path(folder) / "volume.bz2"
            path.write_bytes(packed)
            with patch.object(_bzip2, "_decode_block", wraps=_bzip2._decode_block) as decode:
                sweeps = iter_sweeps(path, **opts)
                try:
                    np.testing.assert_equal(next(sweeps), expected[0])
                finally:
                    sweeps.close()
                self.assertEqual(decode.call_count, 2)
                self.assertGreater(len(offsets) - 1, decode.call_count)
            np.testing.assert_equal(list(iter_sweeps(path, **opts)), expected)
            damaged = bytearray(packed)
            damaged[offsets[-2] // 8 + 100] ^= 1
            path.write_bytes(damaged)
            with self.assertRaises((OSError, EOFError, ValueError)):
                list(iter_sweeps(path, **opts))

    def test_parallel_writer_produces_one_stream_at_every_level(self):
        # Include runs of 4 and 255 that straddle input chunks, and the
        # non-byte-aligned suffix left by each completed bzip2 block.
        raw = self.data[:120000] + b"aaaabbbb" * 27000 + bytes(255) * 80
        for level in range(1, 10):
            with self.subTest(level=level), patch.dict(os.environ, PYCWR_NUM_THREADS="3"):
                out = io.BytesIO()
                chunks = (raw[i:i + 27109] for i in range(0, len(raw), 27109))
                _bzip2.write_compressed(out, chunks, level)
                self.assertEqual(out.getvalue(), bz2.compress(raw, level))
                decoder = bz2.BZ2Decompressor()
                self.assertEqual(decoder.decompress(out.getvalue()), raw)
                self.assertTrue(decoder.eof)
                self.assertEqual(decoder.unused_data, b"")

    def test_writer_handles_sparse_runs_and_fallbacks(self):
        for workers in (1, 3):
            with self.subTest(workers=workers), patch.dict(os.environ, PYCWR_NUM_THREADS=str(workers)):
                out = io.BytesIO()
                _bzip2.write_compressed(out, (bytes(1024 * 1024) for _ in range(9)), 9)
                decoder = bz2.BZ2Decompressor()
                self.assertEqual(decoder.decompress(out.getvalue()), bytes(9 * 1024 * 1024))
                self.assertTrue(decoder.eof)
                self.assertFalse(decoder.unused_data)
        with patch.object(_bzip2, "bzip2_block_ends", None):
            out = io.BytesIO()
            _bzip2.write_compressed(out, [self.data], 1)
            self.assertEqual(out.getvalue(), self.packed)

    def test_sequential_fallback(self):
        with tempfile.TemporaryDirectory() as folder, patch.dict(sys.modules, indexed_bzip2=None):
            path = Path(folder) / "volume"
            path.write_bytes(self.packed)
            with patch.dict(os.environ, PYCWR_NUM_THREADS="1"):
                self.assertIsNone(_bzip2.load_volume(path, 2**21))
            with patch.dict(os.environ, PYCWR_NUM_THREADS="3"):
                with _bzip2.load_volume(path, 2**21) as source:
                    self.assertEqual(source.read(), self.data)
                self.assertIsNone(_bzip2.load_volume(path, 100))
                path.write_bytes(self.packed[:-1])
                self.assertIsNone(_bzip2.load_volume(path, 2**21))


class VolumeTests(unittest.TestCase):
    def assert_same(self, left, right):
        self.assertEqual((left.nrays, left.nsweeps), (right.nrays, right.nsweeps))
        self.assertEqual(left.metadata, right.metadata)
        xr.testing.assert_identical(left.scan_info, right.scan_info)
        for a, b in zip(left.fields, right.fields):
            self.assertEqual(list(a.variables), list(b.variables))
            xr.testing.assert_identical(a, b)
            for name in a.variables:
                self.assertEqual(a[name].dtype, b[name].dtype)
        np.testing.assert_equal(left.vol, right.vol)
        np.testing.assert_equal(left.extended_fields, right.extended_fields)

    def test_full_volume_compressed_plain_and_fallback(self):
        raw = standard_volume()
        ref = WSR98D2NRadar(WSR98DBaseData(io.BytesIO(raw))).to_prd()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "volume"
            for data in (raw, bz2.compress(raw, compresslevel=1)):
                path.write_bytes(data)
                with patch("pycwr.io.WSR98DFile.WSR98DBaseData._parse_records",
                           side_effect=AssertionError("unexpected fallback")):
                    self.assert_same(ref, read_auto(path))
                    with patch.dict(os.environ, PYCWR_NUM_THREADS="1"), patch.object(_volume, "_decode_codes", None):
                        self.assert_same(ref, read_WSR98D(path))
                for expected, actual in zip(ref.fields, iter_sweeps(path)):
                    self.assertEqual(set(expected.data_vars), set(actual))
                    for name, value in actual.items():
                        np.testing.assert_equal(value, expected[name].values)
            path.write_bytes(data[:-6])
            with self.assertRaises((OSError, EOFError, ValueError)):
                read_auto(path)

    def test_different_encodings_use_general_reader(self):
        raw = bytearray(wsr98d_fixture())
        second = 672 + 64 + 3 * 36
        struct.pack_into("<i", raw, second + 64 + 4, 4)
        expected = WSR98D2NRadar(WSR98DBaseData(io.BytesIO(raw))).to_prd()
        self.assert_same(expected, read_auto(io.BytesIO(raw)))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "irregular.bin"
            path.write_bytes(raw)
            native = list(iter_sweeps(path))
            self.assertEqual(len(native), 1)
            np.testing.assert_equal(native[0]["dBZ"], expected.fields[0].dBZ.values)
        struct.pack_into("<i", raw, second + 64 + 4, 0)
        with self.assertRaisesRegex(ValueError, "scale"):
            read_auto(io.BytesIO(raw))

    def test_split_scans_variable_gate_counts_and_padding(self):
        site = dict(station_lon=119.0, station_lat=35.0, station_alt=46.0)
        split = sab_fixture(split=True)
        alternate = bytearray(sab_fixture())
        struct.pack_into("<H", alternate, 2432 + 54, 2)
        padded = bytearray(sab_fixture())
        for pos in (0, 2432):
            struct.pack_into("<HH", padded, pos + 66, 106, 110)
            padded[pos + 134:pos + 142] = padded[pos + 132:pos + 140]
        for data in (split, alternate, padded):
            expected = SAB2NRadar(SABBaseData(io.BytesIO(data), **site)).to_prd()
            self.assert_same(expected, read_SAB(io.BytesIO(data), **site))
        raw = wsr98d_fixture(split=True)
        expected = WSR98D2NRadar(WSR98DBaseData(io.BytesIO(raw))).to_prd()
        self.assert_same(expected, read_auto(io.BytesIO(raw)))

    def test_unpaired_sab_scans_keep_their_physical_layers(self):
        site = dict(station_lon=120., station_lat=30., station_alt=50.)
        for kinds in (("dBZ",), ("V",), ("dBZ", "both"), ("both", "dBZ"),
                      ("both", "V"), ("dBZ", "V")):
            raw = bytearray()
            for i, kind in enumerate(kinds):
                piece = bytearray(sab_fixture())
                for ray in range(2):
                    pos = ray * 2432
                    struct.pack_into("<H", piece, pos + 42, 182 + 300 * i)
                    struct.pack_into("<H", piece, pos + 50, 1000)
                    if kind != "both":
                        struct.pack_into("<H", piece, pos + (56 if kind == "dBZ" else 54), 0)
                struct.pack_into("<H", piece, 40, 0 if i else 3)
                struct.pack_into("<H", piece, 2432 + 40, 4 if i == len(kinds) - 1 else 2)
                raw.extend(piece)
            prd = read_auto(io.BytesIO(raw), **site)
            self.assert_same(prd, SAB2NRadar(SABBaseData(io.BytesIO(raw), **site)).to_prd())
            self.assertEqual(prd.nsweeps, len(kinds))
            for kind, layer in zip(kinds, prd.fields):
                self.assertEqual(np.isnan(layer.dBZ.values).all(), kind == "V")
                self.assertEqual(np.isnan(layer.V.values).all(), kind == "dBZ")
                self.assertEqual(layer.range.values[0], 1000 if kind == "dBZ" else 250)

    def test_wrong_sab_sweep_boundaries_raise_consistently(self):
        for offset, state in ((40, 1), (2432 + 40, 1)):
            raw = bytearray(sab_fixture())
            struct.pack_into("<H", raw, offset, state)
            with self.assertRaisesRegex(ValueError, "SAB sweep boundaries"):
                read_auto(io.BytesIO(raw))
            with self.assertRaisesRegex(ValueError, "SAB sweep boundaries"):
                list(iter_sweeps(io.BytesIO(raw)))

    def test_each_sweep_uses_its_own_range_grid(self):
        wsr = bytearray(standard_volume(cuts=2, rays=3, gates=5))
        config = np.ndarray(2, dtype_98D.BaseDataHeader["CutConfigurationBlock"], buffer=wsr, offset=416)
        config["LogResolution"] = config["DopplerResolution"] = [250, 1000]
        sab = bytearray(sab_fixture() * 2)
        for i, state in enumerate((3, 2, 0, 4)):
            struct.pack_into("<H", sab, i * 2432 + 40, state)
            if i >= 2:
                struct.pack_into("<HH", sab, i * 2432 + 50, 1000, 1000)
        for raw in (wsr, sab):
            prd = read_auto(io.BytesIO(raw), station_lon=110., station_lat=31., station_alt=0.)
            self.assertEqual(prd.nsweeps, 2)
            for i, spacing in enumerate((250, 1000)):
                for key in ("V", "dBZ"):
                    field = prd.get_sweep_field(i, key, range_mode="native")
                    np.testing.assert_equal(field.range.values, spacing * np.arange(1, field.shape[1] + 1))

    def test_first_ray_is_not_the_longest(self):
        sab = bytearray(sab_fixture())
        struct.pack_into("<HH", sab, 54, 2, 2)
        wsr = bytearray(wsr98d_fixture()[:672])
        for i, n in enumerate((2, 4)):
            moments = b"".join(
                _packed(dtype_98D.RadialData(), DataType=kind, Scale=2, Offset=66, BinLength=1, Length=n)
                + bytes((66, 68, 0, 70))[:n] for kind in (2, 3, 4)
            )
            wsr += _packed(dtype_98D.RadialHeader(), RadialState=3 + i, RadialNumber=i + 1,
                           ElevationNumber=1, Azimuth=i * 180, Elevation=1, Seconds=1767225600 + i,
                           MomentNumber=3, LengthOfData=len(moments)) + moments
        for raw in (sab, wsr):
            prd = read_auto(io.BytesIO(raw), station_lon=110., station_lat=31., station_alt=0.)
            fields = next(iter_sweeps(io.BytesIO(raw)))
            for name in ("V", "W", "dBZ"):
                np.testing.assert_equal(prd.fields[0][name].values, fields[name])
                self.assertEqual(fields[name].shape, (2, 4))
                self.assertTrue(np.isnan(fields[name][0, 3]))
                self.assertEqual(fields[name][1, 3], 2.)

    def test_mixed_spacing_split_uses_reflectivity_sweep(self):
        raw = bytearray(split_volume(1000))
        cuts = np.ndarray(3, dtype_98D.BaseDataHeader["CutConfigurationBlock"], buffer=raw, offset=416)
        for placeholder in (0, 250, 1000):
            cuts["LogResolution"][1] = placeholder
            prd = read_auto(io.BytesIO(raw))
            self.assertEqual(prd.nsweeps, 2)
            np.testing.assert_equal(prd.get_native_sweep_field(0, "dBZ").range.values,
                                    np.arange(1, 12) * 1000)
            np.testing.assert_equal(prd.fields[0].range.values, np.arange(1, 8) * 250)

    def test_duplicate_moment_or_invalid_rstm_type(self):
        for offset, code in ((672 + 64 + 36, 2), (8, 17), (8, 3)):
            raw = bytearray(wsr98d_fixture())
            struct.pack_into("<i", raw, offset, code)
            with self.assertRaises(ValueError):
                read_auto(io.BytesIO(raw))
            with self.assertRaises(ValueError):
                list(iter_sweeps(io.BytesIO(raw)))

    def test_circular_matching_agrees_with_exhaustive_search(self):
        rng = np.random.default_rng(42)
        for n in (1, 3, 19, 360, 721):
            source = np.r_[359., 1., 1., 359., rng.integers(2, 359, n)]
            target = np.r_[0., 1., 359., rng.uniform(-360, 720, 301)]
            raw = type("Radar", (), {
                "sweep_start_ray_index": [0, source.size],
                "sweep_end_ray_index": [source.size - 1, source.size + target.size - 1],
                "get_azimuth": lambda _: np.r_[source, target],
            })()
            delta = np.abs(source[:, None] - target[None, :] % 360)
            expected = np.minimum(delta, 360 - delta).argmin(axis=0)
            np.testing.assert_equal(_nearest_rays(raw, 0, 1), expected)

    def test_mapped_subset_stops_before_later_corruption(self):
        raw = bytearray(wsr98d_fixture(split=True))
        struct.pack_into("<i", raw, 928 + 200 + 64 + 4, 0)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "mixed.bin"
            path.write_bytes(raw)
            from pycwr import read_array
            np.testing.assert_equal(read_array(path, max_range_km=.5),
                                    [[0., 1.], [10., 11.]])
            with self.assertRaisesRegex(ValueError, "scale"):
                read_array(path, "V", sweep=1)

    def test_mapped_fallback_starts_at_irregular_cut(self):
        raw = bytearray(wsr98d_fixture(split=True))
        # V consists of four bytes plus a 32-byte header, followed by W.
        second_ray = 928 + 200 + 64 + 2 * 36
        struct.pack_into("<i", raw, second_ray + 64 + 4, 4)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sweeps.bin"
            path.write_bytes(raw)
            result = list(iter_sweeps(path))
            expected = list(iter_sweeps(io.BytesIO(raw)))
            self.assertEqual(len(result), 2)
            for a, b in zip(result, expected):
                np.testing.assert_equal(a, b)

    def test_mapped_records_observe_payload_limit(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "tiny.bin"
            path.write_bytes(wsr98d_fixture())
            # Each ray contains three 32-byte headers and 12 data bytes.
            # The arrays fit, but the encoded sweep with its headers does not.
            with patch("pycwr.io.util.DEFAULT_MAX_READ_BYTES", 200):
                with self.assertRaisesRegex(ValueError, "sweep exceeds"):
                    list(iter_sweeps(path))

    def test_preserve_native_reflectivity_and_split_azimuths(self):
        for spacing in (125, 250, 1000, 32768 + 6250):
            raw = split_volume(spacing)
            ref = WSR98D2NRadar(WSR98DBaseData(io.BytesIO(raw))).to_prd()
            with patch("pycwr.io.WSR98DFile.WSR98DBaseData._parse_records",
                       side_effect=AssertionError("unexpected fallback")):
                result = read_auto(io.BytesIO(raw))
            self.assert_same(ref, result)
            native = result.extended_fields["dBZ"][0]["data"]
            self.assertEqual(native.shape, (2, 11))
            np.testing.assert_equal(native[:, 0], [0.0, 20.0])
            self.assertTrue(np.isnan(result.fields[1].PhiDP.values).all())
        split = bytearray(sab_fixture(split=True))
        for ray in (2, 3):
            struct.pack_into("<H", split, ray * 2432 + 56, 2)
        site = dict(station_lon=119.0, station_lat=35.0, station_alt=46.0)
        expected = SAB2NRadar(SABBaseData(io.BytesIO(split), **site)).to_prd()
        with patch("pycwr.io.SABFile.SABBaseData._parse_radial",
                   side_effect=AssertionError("unexpected fallback")):
            actual = read_SAB(io.BytesIO(split), **site)
        self.assert_same(actual, expected)
        self.assertEqual(actual.extended_fields["dBZ"][0]["data"].shape, (2, 4))

    def test_product_header_is_not_base_data(self):
        product = bytearray(wsr98d_fixture())
        struct.pack_into("<i", product, 8, 2)
        for size in (12, len(product)):
            for reader in (read_auto, read_WSR98D):
                with self.assertRaisesRegex(ValueError, "product"):
                    reader(io.BytesIO(product[:size]))

    def test_no_reflectivity_is_a_valid_volume(self):
        prd = read_auto(io.BytesIO(standard_volume(cuts=1, rays=4, gates=15)))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "subset.bin.bz2"
            for key in ("V", "KDP", "PhiDP"):
                prd.to_wsr98d(path, field_names=key, overwrite=True)
                other = read_auto(path)
                self.assertEqual(other.available_fields(), [key])
                self.assertIsNone(other.vol)
                np.testing.assert_allclose(other.fields[0][key], prd.fields[0][key], rtol=0, atol=0.001)
                other.get_vol_data(key)
                self.assertIsNotNone(other.vol)
                with self.assertRaises(KeyError):
                    other.get_vol_data("dBZ")

    def test_missing_location_does_not_generate_spurious_grids(self):
        axis = np.array([0.0, 250.0, 500.0])
        with self.assertWarns(UserWarning):
            radar = read_SAB(io.BytesIO(sab_fixture()))
        self.assertTrue(np.isfinite(radar.fields[0].dBZ).any())
        for method, args in ((radar.add_product_CR_xy, ()), (radar.add_product_CAPPI_xy, (300,)),
                             (radar.add_product_CAPPI_3d_xy, ([300],)),
                             (radar.add_product_VIL_xy, ([300, 600],))):
            with self.assertRaisesRegex(ValueError, "altitude"):
                method(axis, axis, *args)
        with self.assertRaisesRegex(ValueError, "latitude"):
            radar.add_product_CR_lonlat(axis, axis)
        self.assertFalse(radar.product.data_vars)
        for method, args in ((radar.extract_section, ((0, 0), (1, 1))),
                             (radar.extract_rhi, (90,)), (radar.retrieve_vwp, ()),
                             (radar.retrieve_wind_volume_xy, (axis, axis, [500.]))):
            with self.assertRaisesRegex(ValueError, "station_alt"):
                method(*args)
        with self.assertWarnsRegex(UserWarning, "station_alt"):
            wind = radar.retrieve_vad()
        self.assertTrue(np.isnan(wind.height.values).all())

    def test_parallel_reads_do_not_share_mutable_data(self):
        data = standard_volume(cuts=2, rays=3, gates=5)
        with ThreadPoolExecutor(2) as pool:
            a, b = pool.map(read_auto, [io.BytesIO(data), io.BytesIO(data)])
        self.assert_same(a, b)
        a.fields[0]["dBZ"].values[:] = 42.0
        self.assertFalse(np.all(b.fields[0]["dBZ"].values == 42.0))
        a.fields[0]["dBZ"].attrs["units"] = "changed"
        self.assertNotEqual(b.fields[0]["dBZ"].attrs["units"], "changed")
        self.assertNotEqual(a.fields[1]["dBZ"].attrs["units"], "changed")

    def test_datetime_batches_match_scalar_decoders(self):
        from pycwr.io import SABFile, WSR98DFile

        self.assertIs(SABFile.julian2date, julian2date)
        self.assertIs(WSR98DFile.julian2date_SEC, julian2date_SEC)
        days = np.array([0, 1, 20001, 65535], dtype=np.uint16)
        ms = np.array([0, 2**32 - 1, 1, 234523], dtype=np.uint32)
        sec = np.array([-188000, 0, 12, 2147483647], dtype=np.int32)
        usec = np.array([-1, 999999, 1000000, 100], dtype=np.int32)
        np.testing.assert_equal(_sab_times(days, ms), [julian2date(d, t) for d, t in zip(days, ms)])
        np.testing.assert_equal(_wsr_times(sec, usec), [julian2date_SEC(s, t) for s, t in zip(sec, usec)])

    def test_native_reflectivity_and_doppler_grids_in_one_export(self):
        data = bytearray(sab_fixture())
        for start in (0, 2432):
            struct.pack_into("<H", data, start + 50, 1000)
            struct.pack_into("<H", data, start + 54, 2)
        radar = read_SAB(io.BytesIO(data), station_lon=120., station_lat=30., station_alt=50.)
        ref = radar.get_sweep_field(0, "dBZ", range_mode="native")
        np.testing.assert_equal(ref.range.values, [1000., 2000.])
        self.assertEqual(radar.fields[0].dBZ.shape, (2, 4))
        pyart = radar.to_pyart_radar(use_external=False, range_mode="native")
        ds = radar.to_xradar_sweeps(range_mode="native")["sweep_0"]
        for axis, values in ((pyart.range["data"], pyart.fields["reflectivity"]["data"].filled(np.nan)),
                             (ds.range.values, ds.DBZ.values)):
            np.testing.assert_equal(axis, np.arange(1, 9) * 250)
            np.testing.assert_equal(values[:, 3::4], ref.values)
            self.assertTrue(np.isnan(values[:, [0, 1, 2, 4, 5, 6]]).all())
        velocity = pyart.fields["velocity"]["data"].filled(np.nan)
        np.testing.assert_equal(velocity[:, :4], radar.fields[0].V.values)
        self.assertTrue(np.isnan(velocity[:, 4:]).all())

    def test_alignment_origin_survives_mixed_resolution_export(self):
        raw = bytearray(sab_fixture())
        for start in (0, 2432):
            struct.pack_into("<H", raw, start + 50, 1000)
        sab = read_SAB(io.BytesIO(raw), station_lon=120., station_lat=30., station_alt=50.)
        wsr = read_auto(io.BytesIO(split_volume(1000)))
        with tempfile.TemporaryDirectory() as folder:
            for prd in (sab, wsr):
                path = Path(folder) / "mixed.bin.bz2"
                prd.to_wsr98d(path, frequency=2.8, field_names=["dBZ", "V"], overwrite=True)
                restored = read_auto(path)
                for i in range(prd.nsweeps):
                    for mode in ("aligned", "native"):
                        left = prd.get_sweep_field(i, "dBZ", range_mode=mode)
                        right = restored.get_sweep_field(i, "dBZ", range_mode=mode)
                        np.testing.assert_equal(left.range.values, right.range.values)
                        np.testing.assert_equal(left.values, right.values)

    def test_repeated_azimuth_and_time_keep_raw_ray_order(self):
        raw = bytearray(sab_fixture())
        for start in (0, 2432):
            struct.pack_into("<I", raw, start + 28, 0)
            struct.pack_into("<H", raw, start + 36, 0)
            struct.pack_into("<H", raw, start + 50, 1000)
        raw[2432 + 128] = 86
        radar = read_SAB(io.BytesIO(raw), station_lon=120., station_lat=30., station_alt=50.)
        before = radar.get_native_sweep_field(0, "dBZ").values
        np.testing.assert_equal(before[:, 0], [0., 10.])
        radar.ordered_az(inplace=True)
        after = radar.get_native_sweep_field(0, "dBZ")
        self.assertEqual(after.dims, ("azimuth", "range"))
        np.testing.assert_equal(after.values, before)

    def test_sab_velocity_code_is_applied_per_ray(self):
        for codes in ((2, 2), (4, 4), (4, 2)):
            data = bytearray(sab_fixture())
            for i, code in enumerate(codes):
                struct.pack_into("<H", data, 2432 * i + 70, code)
            raw = SABBaseData(io.BytesIO(data))
            prd = read_auto(io.BytesIO(data), station_lat=30, station_lon=120, station_alt=0)
            arrays = next(iter_sweeps(io.BytesIO(data)))
            for name in ("V", "W"):
                expected = [2.0 if name == "V" and code == 4 else 1.0 for code in codes]
                np.testing.assert_equal(prd.fields[0][name].values[:, 1], expected)
                np.testing.assert_equal(arrays[name][:, 1], expected)
                np.testing.assert_equal([r["fields"][name][1] for r in raw.radial], expected)

    def test_reject_inconsistent_length_or_cut_boundaries(self):
        length = bytearray(wsr98d_fixture())
        struct.pack_into("<i", length, 672 + 36, 40)
        ended = bytearray(wsr98d_fixture(split=True))
        struct.pack_into("<i", ended, 928 + 100, 4)
        incomplete = wsr98d_fixture(split=True)[:928 + 200]
        for data in (length, ended, incomplete, wsr98d_fixture() + b"extra"):
            with self.assertRaises(ValueError):
                read_auto(io.BytesIO(data))
            with self.assertRaises(ValueError):
                list(iter_sweeps(io.BytesIO(data)))

    def test_late_errors_preserve_completed_sweeps(self):
        raw = bytearray(wsr98d_fixture(split=True))
        struct.pack_into("<i", raw, 928 + 200 + 64 + 4, 0)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "cuts.bin"
            path.write_bytes(raw)
            for source in (path, io.BytesIO(raw)):
                iterator = iter_sweeps(source)
                self.assertEqual(list(next(iterator)), ["dBZ"])
                with self.assertRaisesRegex(ValueError, "scale"):
                    next(iterator)

    def test_projection_dateline_origin_and_nan(self):
        rng = np.random.default_rng(26)
        x, y = rng.normal(size=(2, 310, 357)) * 200000
        x[0, :2] = 0, np.nan
        y[0, 0] = 0
        for lon0 in (179.92, -179.85, 118.5):
            lon, lat = cartesian_to_geographic_aeqd(x, y, lon0, 29.0)
            ref_lon, ref_lat = cartesian_to_geographic_aeqd(x.ravel(), y.ravel(), lon0, 29.0)
            np.testing.assert_equal(lon.ravel(), ref_lon)
            np.testing.assert_equal(lat.ravel(), ref_lat)
