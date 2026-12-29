"""Reproduce the NADPA XAD length convention without shipping a radar volume."""
import bz2
import io
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pycwr.io import iter_sweeps, read_array
from test_public_io_contracts import wsr98d_fixture


def nadpa_fixture():
    header = bytearray(wsr98d_fixture()[:672])
    header[32:40] = b"NADPA\0\0\0"
    struct.pack_into("<ii", header, 416 + 44, 30, 30)
    moments = b"".join(
        struct.pack("<3i2hi12x", kind, 100, 5000, 2, 0, 28800)
        + struct.pack("<4H", 4999, 5, 0, 5002) + bytes(28792)
        for kind in (1, 2, 3, 4, 7, 9, 10, 11, 16, 14, 23)
    )
    for i, state in enumerate((3, 4), 1):
        header += struct.pack("<5i2f4i20x", state, 0, i, i, 1, 0.9 * i, 0.89,
                              17300505, 0, 158752, 11) + moments
    return header


class NadpaArrayTests(unittest.TestCase):
    def test_stream_preserves_width_missing_codes_and_range(self):
        data = nadpa_fixture()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "unnamed.bin"
            path.write_bytes(data)
            for source in (io.BytesIO(data), path, io.BytesIO(bz2.compress(data))):
                with self.subTest(source=source):
                    result, = iter_sweeps(source, dtype="float64")
                    self.assertEqual(len(result), 10)  # Type 23 has no public mapping.
                    self.assertEqual(result["dBZ"].shape, (2, 14400))
                    expected = np.tile([-.01, -49.95, np.nan, .02], (2, 1))
                    np.testing.assert_equal(result["dBZ"][:, :4], expected)
                    np.testing.assert_allclose(read_array(source, "V", max_range_km=.12), expected)

    def test_does_not_relax_validation_for_other_layouts(self):
        for offset, value in ((32, 0), (672 + 36, 158751), (672 + 40, 10),
                              (736, 3), (736 + 12, 1), (736 + 16, 28798),
                              (736 + 28832 * 10, 24), (672 + 317216 + 36, 317152)):
            data = nadpa_fixture()
            struct.pack_into("<i", data, offset, value)
            with self.subTest(offset=offset), self.assertRaises(ValueError):
                read_array(io.BytesIO(data))
        with self.assertRaises(ValueError):
            read_array(io.BytesIO(nadpa_fixture()[:-1]))
        with patch("pycwr.io.arrays._validate_max_read_bytes", return_value=500000):
            with self.assertRaisesRegex(ValueError, "sweep exceeds"):
                read_array(io.BytesIO(nadpa_fixture()))

    def test_correct_length_nadpa_uses_normal_reader(self):
        data = bytearray(wsr98d_fixture())
        data[32:40] = b"NADPA\0\0\0"
        self.assertEqual(read_array(io.BytesIO(data)).shape, (2, 4))

