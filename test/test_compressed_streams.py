"""Borrowed compressed streams must behave like paths without transferring ownership."""
import bz2
import gzip
import io
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

from pycwr.io import iter_sweeps, read_array, read_auto, read_SAB, read_WSR98D
from pycwr.io import _bzip2
from pycwr.io.util import _open_compressed, _prepare_for_read, radar_format
from test_public_io_contracts import sab_fixture, wsr98d_fixture


def _zip(data, extra=False):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("volume/", b"")
        archive.writestr("volume/Z9250.bin", data)
        if extra:
            archive.writestr("second.bin", data)
    return stream.getvalue()


def _stream(data):
    source = io.BytesIO(data)
    source.name = "Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin"
    source.seek(9)
    return source


class CompressedStreamTests(unittest.TestCase):
    def assert_borrowed(self, stream):
        self.assertFalse(stream.closed)
        self.assertEqual(stream.tell(), 9)
        self.assertTrue(stream.read(1))
        stream.seek(9)

    def test_all_readers_preserve_name_cursor_and_values(self):
        for kind, fixture, reader in (("SAB", sab_fixture, read_SAB), ("WSR98D", wsr98d_fixture, read_WSR98D)):
            data = fixture(split=True)
            expected = read_auto(_stream(data))
            physical = list(iter_sweeps(_stream(data)))
            for encode in (bytes, bz2.compress, gzip.compress, _zip):
                with self.subTest(kind=kind, encode=encode):
                    source = _stream(encode(data))
                    self.assertEqual(radar_format(source), kind)
                    self.assert_borrowed(source)
                    for read in (read_auto, reader):
                        radar = read(source)
                        self.assertEqual(radar.nrays, expected.nrays)
                        self.assertEqual(radar.metadata.get("site_code"), expected.metadata.get("site_code"))
                        if kind == "SAB":
                            self.assertEqual(radar.metadata["site_code"], "Z9200")
                        for name in ("dBZ", "V", "W"):
                            np.testing.assert_equal(radar.fields[0][name].values, expected.fields[0][name].values)
                        self.assert_borrowed(source)
                    np.testing.assert_equal(read_array(source, "V", sweep=1), physical[1]["V"])
                    self.assert_borrowed(source)
                    np.testing.assert_equal(list(iter_sweeps(source)), physical)
                    self.assert_borrowed(source)
                    iterator = iter_sweeps(source)
                    np.testing.assert_equal(next(iterator), physical[0])
                    iterator.close()
                    self.assert_borrowed(source)
                    with self.assertRaises(KeyError):
                        read_array(source, "V", sweep=0)
                    self.assert_borrowed(source)

    def test_already_decompressed_borrowed_decoders(self):
        data = sab_fixture()
        with zipfile.ZipFile(io.BytesIO(_zip(data))) as archive:
            for source in (archive.open("volume/Z9250.bin"),
                           bz2.BZ2File(io.BytesIO(bz2.compress(data))),
                           gzip.GzipFile(fileobj=io.BytesIO(gzip.compress(data)))):
                with source:
                    source.seek(9)
                    self.assertEqual(radar_format(source), "SAB")
                    self.assert_borrowed(source)
                    radar = read_auto(source, station_lon=120, station_lat=30, station_alt=0)
                    np.testing.assert_equal(read_array(source), radar.fields[0].dBZ.values)
                    self.assert_borrowed(source)

    def test_open_file_is_not_reopened_by_name_or_closed(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "Z9200.bin"
            path.write_bytes(bz2.compress(sab_fixture()))
            with path.open("rb") as stream:
                stream.seek(9)
                with patch("pycwr.io._bzip2._indexed_reader", side_effect=AssertionError):
                    self.assertEqual(read_array(stream).shape, (2, 4))
                    self.assertEqual(read_auto(stream).metadata["site_code"], "Z9200")
                self.assert_borrowed(stream)

    def test_single_worker_shares_one_decode_with_format_detection(self):
        for fixture in (sab_fixture, wsr98d_fixture):
            raw = fixture()
            expected = read_auto(_stream(raw))
            for encode in (bz2.compress, gzip.compress, _zip):
                source = _stream(encode(raw))
                with self.subTest(archive=encode, fixture=fixture), \
                        patch.object(_bzip2, "worker_count", return_value=1), \
                        patch.object(_bzip2, "_MIN_COMPRESSED", 0), \
                        patch.object(_bzip2, "_open_compressed", wraps=_open_compressed) as decoder, \
                        patch("pycwr.io.util._open_compressed", side_effect=AssertionError):
                    radar = read_auto(source)
                    decoder.assert_called_once_with(source, source.getvalue()[:4])
                self.assert_borrowed(source)
                self.assertEqual(radar.metadata, expected.metadata)
                np.testing.assert_equal(radar.fields[0].dBZ.values, expected.fields[0].dBZ.values)

    def test_multiblock_bytesio_uses_bounded_parallel_decoder(self):
        data = sab_fixture()
        # High-entropy reserved bytes exercise several bzip2 blocks while the
        # test retains the tiny, independently known moment values.
        rng = np.random.default_rng(905)
        middle = bytearray(data[:2432])
        struct.pack_into("<H", middle, 40, 1)
        rays = b"".join(middle[:140] + rng.bytes(2432 - 140) for _ in range(135))
        source = _stream(bz2.compress(data[:2432] + rays + data[2432:], compresslevel=1))
        with patch.object(_bzip2, "worker_count", return_value=2), \
                patch.object(_bzip2, "_indexed_reader", side_effect=AssertionError), \
                patch.object(_bzip2, "_parallel_decode", wraps=_bzip2._parallel_decode) as decode:
            radar = read_auto(source)
            self.assertEqual(radar.nrays, 137)
            self.assertEqual(radar.metadata["site_code"], "Z9200")
            self.assert_borrowed(source)
            arrays, = iter_sweeps(source)
            self.assertEqual(decode.call_count, 2)
            np.testing.assert_equal(arrays["V"], radar.fields[0].V.values)
            self.assert_borrowed(source)
            decode.side_effect = MemoryError
            with self.assertRaises(MemoryError):
                read_auto(source)
            self.assert_borrowed(source)
            decode.side_effect = OverflowError
            self.assertEqual(read_auto(source).nrays, 137)
            self.assert_borrowed(source)

    def test_single_sweep_still_stops_before_later_bad_records(self):
        data = wsr98d_fixture(split=True)[:928 + 2 * (64 + 32 + 4)]
        for encode in (bz2.compress, gzip.compress, _zip):
            source = _stream(encode(data))
            self.assertEqual(read_array(source).shape, (2, 4))
            self.assert_borrowed(source)
            with self.assertRaises(ValueError):
                list(iter_sweeps(source))
            self.assert_borrowed(source)

    def test_bad_archives_restore_position_on_open_and_decode_failures(self):
        data = sab_fixture()
        for malformed in (bz2.compress(data)[:-8], gzip.compress(data)[:-8], _zip(data)[:-20],
                          _zip(data, extra=True)):
            for reader in (radar_format, read_auto, read_SAB, read_array, lambda f: list(iter_sweeps(f))):
                stream = _stream(malformed)
                with self.assertRaises((ValueError, EOFError, OSError, zipfile.BadZipFile)):
                    reader(stream)
                self.assert_borrowed(stream)

    def test_decoded_size_limit_also_applies_to_format_probe(self):
        for encode in (bz2.compress, gzip.compress, _zip):
            stream = _stream(encode(sab_fixture()))
            with patch("pycwr.io.util.DEFAULT_MAX_READ_BYTES", 128):
                for reader in (radar_format, read_auto, read_SAB, read_array, lambda f: list(iter_sweeps(f))):
                    with self.assertRaisesRegex(ValueError, "maximum allowed"):
                        reader(stream)
                    self.assert_borrowed(stream)
            self.assertEqual(read_array(stream).shape, (2, 4))

    def test_memory_errors_restore_positions_and_release_decoders(self):
        data = _stream(bz2.compress(sab_fixture()))
        with patch("pycwr.io.util.bz2.BZ2File", side_effect=MemoryError):
            with self.assertRaises(MemoryError):
                read_array(data)
        self.assert_borrowed(data)
        with patch("pycwr.io.SABFile._read_all", side_effect=MemoryError):
            with self.assertRaises(MemoryError):
                read_SAB(data)
        self.assert_borrowed(data)
        decoder = _prepare_for_read(data)
        decoder.close()
        self.assertTrue(decoder.closed)
        self.assert_borrowed(data)
        data.seek(2)
        decoder.close()
        self.assertEqual(data.tell(), 2)
