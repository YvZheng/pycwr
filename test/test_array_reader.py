"""Contracts for calibrated, unaligned NumPy sweeps."""
import bz2
import gzip
import io
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

import pycwr
from pycwr.io import iter_sweeps, read_array
from pycwr.io.BaseDataProtocol.WSR98DProtocol import dtype_98D
from test_public_io_contracts import _packed, pa_fixture, sab_fixture, wsr98d_fixture


class ArrayReaderTests(unittest.TestCase):
    def test_public_imports(self):
        self.assertIs(pycwr.read_auto, pycwr.io.read_auto)
        self.assertIs(pycwr.read_array, read_array)
        self.assertIs(pycwr.iter_sweeps, iter_sweeps)
        subprocess.run([sys.executable, "-c", """
import io, sys
from pycwr import read_auto, read_array
read_array(io.BytesIO(sys.stdin.buffer.read()))
for name in ('pandas', 'xarray', 'scipy', 'pyproj', 'matplotlib', 'pyart', 'xradar'):
    assert name not in sys.modules, name
"""], input=wsr98d_fixture(), check=True)

    def test_split_sweeps_keep_file_order(self):
        for fixture in (sab_fixture, wsr98d_fixture):
            stream = io.BytesIO(fixture(split=True))
            stream.seek(9)
            first, second = iter_sweeps(stream)
            self.assertEqual(stream.tell(), 9)
            self.assertEqual(set(first), {"dBZ"})
            self.assertEqual(set(second), {"V", "W"})
            self.assertEqual(first["dBZ"].dtype, np.float32)
            np.testing.assert_equal(first["dBZ"], [[0, 1, np.nan, 2], [10, 11, np.nan, 12]])
            np.testing.assert_equal(read_array(stream, "V", 1), second["V"])
            self.assertEqual(next(iter_sweeps(stream, fields="V")), {})
            with self.assertRaises(KeyError):
                read_array(stream, "V", 0)
            with self.assertRaises(IndexError):
                read_array(stream, sweep=2)
            self.assertEqual(stream.tell(), 9)

    def test_range_bounds_include_exact_centimetre_gate_centres(self):
        from test_wsr98d_grids import _cuts, _volume

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "fractional.bin"
            for origin in (0, 125):
                raw = _volume({"dBZ": 9}, log=32768 + 1234)
                _cuts(raw, 1)["StartRange"] = origin
                path.write_bytes(raw)
                boundary = (origin * 100 + 3 * 1234 if origin else 4 * 1234) / 100000
                for source in (path, io.BytesIO(raw)):
                    for km, gates in ((np.nextafter(boundary, 0), 3), (boundary, 4),
                                      (np.nextafter(boundary, 1), 4)):
                        self.assertEqual(read_array(source, max_range_km=km).shape, (2, gates))
                        arrays, = iter_sweeps(source, max_range_km=km)
                        self.assertEqual(arrays["dBZ"].shape, (2, gates))

    def test_native_ranges_and_precision(self):
        for fixture in (sab_fixture, wsr98d_fixture):
            stream = io.BytesIO(fixture())
            arr = read_array(stream, max_range_km=0.749, dtype=np.float64)
            self.assertEqual(arr.dtype, np.float64)
            np.testing.assert_equal(arr, [[0, 1], [0, 1]])
            self.assertEqual(read_array(stream, max_range_km=0.1).shape, (2, 0))
            self.assertEqual(read_array(stream, max_range_km=100).shape, (2, 4))
            self.assertEqual(set(next(iter_sweeps(stream, ["V", "dBZ"]))), {"V", "dBZ"})

    def test_optional_prefix_reader_stops_after_one_sweep_and_closes(self):
        from unittest.mock import Mock

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "compressed.bin"
            raw = wsr98d_fixture(split=True)
            path.write_bytes(bz2.compress(raw))
            stream = io.BytesIO(raw)
            source = Mock(wraps=stream)
            with patch("pycwr.io._bzip2._indexed_reader") as reader:
                reader.return_value.return_value = source
                expected = read_array(io.BytesIO(raw))
                np.testing.assert_equal(read_array(path), expected)
                reader.return_value.assert_called_once_with(str(path), parallelization=1)
                source.close.assert_called_once()
                self.assertLess(sum(call.args[0] for call in source.read.call_args_list), len(raw))
                self.assertTrue(stream.closed)
                bad = Mock()
                bad.read.side_effect = RuntimeError("truncated compressed input")
                reader.return_value.return_value = bad
                with self.assertRaisesRegex(OSError, "decompress"):
                    read_array(path)
                bad.close.assert_called_once()

    def test_filtered_iterator_uses_indexed_stream_and_closes_early(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "volume.bz2"
            raw = wsr98d_fixture(split=True)
            path.write_bytes(bz2.compress(raw))
            for options in ({"fields": "dBZ"}, {"max_range_km": 40}):
                with self.subTest(**options), patch("pycwr.io._bzip2._indexed_reader") as reader:
                    stream = io.BytesIO(raw)
                    reader.return_value.return_value = stream
                    sweeps = iter_sweeps(path, **options)
                    first = next(sweeps)
                    self.assertLess(stream.tell(), len(raw))
                    sweeps.close()
                    self.assertTrue(stream.closed)
                    np.testing.assert_equal(first["dBZ"], read_array(io.BytesIO(raw)))
                    with path.open("rb") as borrowed:
                        borrowed.seek(7)
                        self.assertEqual(len(list(iter_sweeps(borrowed, **options))), 2)
                        self.assertEqual(borrowed.tell(), 7)
                    reader.return_value.assert_called_once_with(str(path), parallelization=1)

    def test_files_and_compression(self):
        with tempfile.TemporaryDirectory() as folder:
            for fixture in (wsr98d_fixture, sab_fixture):
                content = fixture(split=True)
                path = Path(folder) / "volume.bin"
                expected = read_array(io.BytesIO(content), "V", 1)
                for compress in (bytes, bz2.compress, gzip.compress):
                    path.write_bytes(compress(content))
                    np.testing.assert_equal(read_array(path, "V", 1), expected)
                with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
                    archive.writestr("scan", content)
                np.testing.assert_equal(read_array(path, "V", 1), expected)

    def test_wsr_stops_at_requested_sweep_and_restores_cursor(self):
        # Keep only the first of two advertised sweeps.
        stream = io.BytesIO(wsr98d_fixture(split=True)[:416 + 512 + 2 * (64 + 32 + 4)])
        stream.seek(7)
        self.assertEqual(read_array(stream).shape, (2, 4))
        self.assertEqual(stream.tell(), 7)
        iterator = iter_sweeps(stream)
        next(iterator)
        iterator.close()
        self.assertEqual(stream.tell(), 7)
        with self.assertRaisesRegex(ValueError, "truncated"):
            list(iter_sweeps(stream))
        self.assertEqual(stream.tell(), 7)

    def test_wsr_sparse_rays_and_per_ray_calibration(self):
        def moment(kind, width, codes):
            return _packed(dtype_98D.RadialData(), DataType=kind, Scale=10 * width, Offset=100,
                           BinLength=width, Length=len(codes)) + codes

        def ray(number, state, *moments):
            return _packed(dtype_98D.RadialHeader(), RadialState=state, RadialNumber=number,
                           ElevationNumber=1, MomentNumber=len(moments),
                           LengthOfData=sum(map(len, moments))) + b"".join(moments)

        head = bytearray(wsr98d_fixture()[:672])
        cuts = np.frombuffer(head, dtype_98D.BaseDataHeader["CutConfigurationBlock"], offset=416)
        cuts["LogResolution"] = 32768 + 6250
        data = head + ray(1, 3, moment(2, 1, bytes([110, 4, 120])), moment(3, 1, bytes([100, 90])))
        data += ray(2, 4, moment(2, 2, struct.pack("<HH", 300, 140)))
        sweep = next(iter_sweeps(io.BytesIO(data)))
        np.testing.assert_equal(sweep["dBZ"], [[1, np.nan, 2], [10, 2, np.nan]])
        np.testing.assert_equal(sweep["V"], [[0, -1], [np.nan, np.nan]])
        limited = next(iter_sweeps(io.BytesIO(data), max_range_km=0.125))
        self.assertEqual(limited["dBZ"].shape, (2, 2))
        self.assertEqual(limited["V"].shape, (2, 0))

    def test_sab_pointers_padding_and_reserved_codes(self):
        data = bytearray(sab_fixture())
        data[128] = 1
        # Second ray has two fewer gates and padding before velocity.
        struct.pack_into("<H", data, 2432 + 54, 2)
        struct.pack_into("<HH", data, 2432 + 66, 108, 112)
        data[2432 + 136:2432 + 144] = bytes([129, 131, 1, 133, 131, 133, 0, 135])
        for width in (2432, 3132, 4132):
            padded = data[:2432].ljust(width, b"\0") + data[2432:].ljust(width, b"\0")
            fields = next(iter_sweeps(io.BytesIO(padded)))
            np.testing.assert_equal(fields["dBZ"], [[np.nan, 1, np.nan, 2], [0, 1, np.nan, np.nan]])
            np.testing.assert_equal(fields["V"][1], [0, 1, np.nan, 2])
            np.testing.assert_equal(fields["W"][1], [1, 2, np.nan, 3])

    def test_sab_long_scans_and_velocity_resolution(self):
        data = bytearray(sab_fixture())
        struct.pack_into("<H", data, 70, 4)
        fields = next(iter_sweeps(io.BytesIO(data)))
        np.testing.assert_equal(fields["V"], [[0, 2, np.nan, 4], [0, 1, np.nan, 2]])
        np.testing.assert_equal(fields["W"], [[0, 1, np.nan, 2], [0, 1, np.nan, 2]])
        middle = data[:2432]
        struct.pack_into("<H", middle, 40, 1)
        long_scan = data[:2432] + middle * 600 + data[2432:]
        self.assertEqual(read_array(io.BytesIO(long_scan)).shape, (602, 4))

    def test_invalid_arguments(self):
        stream = io.BytesIO(sab_fixture())
        for kwargs in (dict(sweep=-1), dict(sweep=True), dict(dtype="uint8"),
                       dict(max_range_km=0), dict(max_range_km=np.inf), dict(max_range_km=np.nan)):
            with self.assertRaises(ValueError):
                read_array(stream, **kwargs)
        with self.assertRaises(TypeError):
            read_array(stream, sweep=0.5)
        with self.assertRaises(KeyError):
            read_array(stream, "ZDR")
        with self.assertRaises(ValueError):
            list(iter_sweeps(stream, fields=[]))

    def test_invalid_and_unsupported_records(self):
        product = bytearray(wsr98d_fixture())
        struct.pack_into("<i", product, 8, 2)
        with self.assertRaisesRegex(ValueError, "product"):
            read_array(io.BytesIO(product))
        bad_sab = bytearray(sab_fixture())
        struct.pack_into("<H", bad_sab, 64, 2431)
        for content in (bad_sab, sab_fixture()[:-1], pa_fixture(), bytes(30), wsr98d_fixture()[:-1]):
            with self.assertRaises(ValueError):
                read_array(io.BytesIO(content))
        for offset, value in ((0, 1), (36, 2**31 - 1), (40, 65), (64 + 4, 0), (64 + 16, 10000)):
            bad_wsr = bytearray(wsr98d_fixture())
            struct.pack_into("<i", bad_wsr, 672 + offset, value)
            with self.assertRaises(ValueError):
                read_array(io.BytesIO(bad_wsr))
        with patch("pycwr.io.util.DEFAULT_MAX_READ_BYTES", 128):
            for fixture in (wsr98d_fixture, sab_fixture):
                with self.assertRaises(ValueError):
                    list(iter_sweeps(io.BytesIO(fixture())))

    def test_filtered_reads_validate_unselected_moment_headers(self):
        duplicate = bytearray(wsr98d_fixture())
        struct.pack_into("<i", duplicate, 672 + 64 + 2 * 36, 3)  # W replaced by a second V
        bad_scale = bytearray(wsr98d_fixture(split=True))
        struct.pack_into("<i", bad_scale, 928 + 64 + 4, 0)  # invalid dBZ before the requested V sweep
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "volume.bin"
            for data, error in ((duplicate, "Duplicate"), (bad_scale, "scale")):
                for encoded in (data, bz2.compress(data)):
                    path.write_bytes(encoded)
                    for source in (path, io.BytesIO(encoded)):
                        with self.subTest(error=error, source=type(source)), self.assertRaisesRegex(ValueError, error):
                            if error == "Duplicate":
                                list(iter_sweeps(source, fields="dBZ"))
                            else:
                                read_array(source, "V", sweep=1)


@unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
class ArrayVolumeTests(unittest.TestCase):
    def test_match_native_decoder(self):
        from pycwr.io.SABFile import SABBaseData
        from pycwr.io.WSR98DFile import WSR98DBaseData

        folder = Path(os.environ["PYCWR_SAMPLE_DIR"])
        # Only the pinned samples have fixed per-sweep field layouts.
        for filename in (
            "Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin",
            "Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin",
            "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2",
            "Z_RADR_I_Z9411_20180806170200_O_DOR_SA_CAP.bin",
            "Z_RADR_I_Z9515_20160623063100_O_DOR_SA_CAP.bin",
            "R_RADR_I_ZA702_20230703130657_O_DOR_YLD4-D_CAP_FMT.bin.bz2",
        ):
            path = folder / filename
            if not path.exists():
                continue
            decoder = SABBaseData if path.suffix == ".bin" else WSR98DBaseData
            with self.subTest(path=path):
                raw = decoder(path)
                sweeps = iter_sweeps(path)
                for start, end in zip(raw.sweep_start_ray_index, raw.sweep_end_ray_index):
                    rows = raw.radial[start:end + 1]
                    fields = next(sweeps)
                    self.assertEqual(set(fields), {k for k, v in rows[0]["fields"].items() if v.size})
                    for name, values in fields.items():
                        expected = np.stack([row["fields"][name] for row in rows])
                        np.testing.assert_equal(values, expected)
                self.assertIsNone(next(sweeps, None))
                # Exercise direct access beyond the first physical sweep.
                np.testing.assert_equal(read_array(path, "dBZ", raw.nsweeps - 1), fields["dBZ"])
