"""Check standard WSR-98D layout independently of the package reader."""
import bz2
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from pycwr.io import read_auto, read_WSR98D, write_wsr98d
from test_public_science_contracts import make_radar


class StandardOutputTests(unittest.TestCase):
    def test_compressed_and_plain_records(self):
        radar = make_radar()
        radar.fields[0].dBZ.values[0, 0] = np.nan
        with tempfile.TemporaryDirectory() as directory:
            raw = Path(directory) / 'radar.bin'
            compressed = raw.with_suffix('.bin.BZ2')
            opts = dict(field_names=['dBZ', 'PhiDP'], site_code='Z9200', task_name='VCP21')
            radar.to_wsr98d(raw, **opts)
            self.assertEqual(write_wsr98d(radar, compressed, **opts), str(compressed))
            content = raw.read_bytes()
            self.assertEqual(bz2.decompress(compressed.read_bytes()), content)
            self.assertEqual(struct.unpack_from('<4shhi', content), (b'RSTM', 2, 0, 1))
            self.assertEqual(content[32:40].rstrip(b'\0'), b'Z9200')
            for i in range(3):
                self.assertEqual(struct.unpack_from('<QQ', content, 416 + i * 256 + 84),
                                 ((1 << 2) | (1 << 10), 1 << 10))
            pos = 416 + 3 * 256
            for ray in range(radar.nrays):
                header = struct.unpack_from('<5i2f4i20x', content, pos)
                self.assertEqual(header[2:5], (ray+1, ray % 36+1, ray // 36+1))
                expected = 3 if ray == 0 else 4 if ray == 107 else {0: 0, 35: 2}.get(ray % 36, 1)
                self.assertEqual(header[0], expected)
                self.assertEqual(header[-1], 2)
                pos += 64
                start = pos
                for kind, width in ((2, 1), (10, 2)):
                    moment = struct.unpack_from('<iiihhi12x', content, pos)
                    self.assertEqual((moment[0], moment[3], moment[5]), (kind, width, 12 * width))
                    if not ray and kind == 2:
                        self.assertEqual(content[pos + 32], 3)
                    pos += 32 + moment[5]
                self.assertEqual(pos - start, header[-2])
            self.assertEqual(pos, len(content))
            for reader in (read_auto, read_WSR98D):
                result = reader(compressed)
                self.assertEqual(result.metadata['site_code'], 'Z9200')
                self.assertEqual(result.metadata['task_name'], 'VCP21')
                for a, b in zip(result.fields, radar.fields):
                    for name in ('dBZ', 'PhiDP', 'time'):
                        np.testing.assert_equal(a[name].values, b[name].values)
            with self.assertRaises(FileExistsError):
                radar.to_wsr98d(compressed)

    def test_explicit_compression_and_validation(self):
        radar = make_radar()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'volume'
            for opts in (dict(compression='gzip'), dict(compression='bz2', compresslevel=0)):
                with self.assertRaises(ValueError):
                    radar.to_wsr98d(path, **opts)
                self.assertFalse(path.exists())
            radar.to_wsr98d(path, compression='bz2', compresslevel=1, field_names='dBZ')
            self.assertTrue(path.read_bytes().startswith(b'BZh1'))
            self.assertEqual(read_auto(path).available_fields(), ['dBZ'])
