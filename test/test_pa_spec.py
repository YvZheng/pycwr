"""Small synthetic records from CMA's 2020-10 PA trial format, tables 2-2 to 3-3."""
import io
import struct
import unittest
import warnings

import numpy as np

from pycwr.io import read_PA, read_auto
from pycwr.io.PAFile import PABaseData, PA2NRadar


def _volume(order=1, location=(31., 118., 60), moments=(2, 3, 10), mixed=False):
    # One transmit beam, two receive cuts. Offsets are independent of PAProtocol.
    head = bytearray(416 + 640 + 2 * 256)
    struct.pack_into('<4sHHii', head, 0, b'RSTM', 2, 0, 16, 1)
    struct.pack_into('<8s32sffiifiiih', head, 32, b'SYNTH', b'SYNTH', *location,
                     40, 9500., 2, 64, 0, 70)
    struct.pack_into('<5iq', head, 320, 3, 0, 1, 2, order, 2200000000)
    struct.pack_into('<iii4f', head, 416, 1, 1, 1, 1., 1.5, 4., 36.)
    struct.pack_into('<iiffi', head, 544, 1, 1, 9500., 2., 2000)
    for i in range(2):
        offset = 1056 + i * 256
        struct.pack_into('<hhf', head, offset, i + 1, 1, i + .5)
        step = 150.5 / (i + 1)
        struct.pack_into('<2f3i', head, offset + 72, 150.5 if mixed else step, step,
                         100000, 100000, 500 if i else 0)
        struct.pack_into('<fQQ', head, offset + 108, 18. + i, sum(1 << k for k in moments),
                         (1 << 10) if 10 in moments else 0)

    for i in range(6):
        cut, ray = divmod(i, 3) if order else (i % 2, i // 2)
        chunks = []
        for k in moments:
            step, base, width = {2: (2, 66, 1), 3: (2, 129, 1), 10: (100, 50, 2)}.get(k, (1, 0, 1))
            if mixed and k == 2:
                data = bytes(range(66, 80, 2))
            else:
                data = struct.pack('<7H' if width == 2 else '<7B', 0, 1, 2, 3, 4, 5,
                                   36050 if k == 10 else base + k + i)
            chunks += [struct.pack('<iiihhi12x', k, step, base, width, 0, len(data)), data]
        state = 3 if i == 0 else 4 if i == 5 else ray
        head += struct.pack('<5i2fq3i3hI70x', state, int(i == 2), i + 1, ray + 1, cut + 1,
                            20. + ray, .5 + cut, 2200000000 + (i if order else ray),
                            123456, sum(map(len, chunks)), len(moments), 1, 9032, 9110, 11128888)
        head += b''.join(chunks)
    return bytes(head)


class PASpecTests(unittest.TestCase):
    def test_rejects_wrong_magic_even_with_generic_type_16(self):
        with self.assertRaises(ValueError):
            read_PA(io.BytesIO(b'BAD!' + _volume()[4:]))

    def test_inconsistent_lengths_duplicate_moments_and_wrong_cuts(self):
        first = 416 + 640 + 2 * 256
        for offset, value, reason in ((first + 40, 1, 'LengthOfData'),
                                      (first + 40, 999, 'LengthOfData'),
                                      (first + 128 + 32 + 7, 2, 'duplicate'),
                                      (1056, 3, 'CutIndex')):
            with self.subTest(reason=reason, value=value):
                data = bytearray(_volume())
                struct.pack_into('<h' if offset == 1056 else '<i', data, offset, value)
                with self.assertRaisesRegex(ValueError, reason):
                    read_PA(io.BytesIO(data))

    def test_integer_site_fields_and_beam_metadata(self):
        raw = PABaseData(io.BytesIO(_volume()))
        site = raw.header['SiteConfig']
        self.assertEqual(site['AntennaType'], 2)
        self.assertEqual(site['TRNumber'], 64)
        self.assertEqual(raw.get_latitude_longitude_altitude_frequency(), (31., 118., 60, 9.5))
        self.assertEqual(site['BeamWidthHori'], 1.5)
        self.assertEqual(site['BeamWidthVert'], 4.)
        params = PA2NRadar(raw)._get_instrument_parameters()
        np.testing.assert_allclose(params['pulse_width']['data'], 2e-6)
        payload = bytearray(_volume())
        struct.pack_into('<2f', payload, 416 + 16, -999999., -999999.)
        site = PABaseData(io.BytesIO(payload)).header['SiteConfig']
        self.assertTrue(np.isnan(site['BeamWidthHori']))
        self.assertTrue(np.isnan(site['BeamWidthVert']))

    def test_preserves_interleaved_sweep_times_and_data(self):
        raw = _volume(order=0)
        for read in (read_PA, read_auto):
            prd = read(io.BytesIO(raw))
            np.testing.assert_array_equal(prd.scan_info.rays_per_sweep, [3, 3])
            np.testing.assert_array_equal(prd.scan_info.nyquist_velocity, [18., 19.])
            self.assertEqual(prd.metadata['ray_times_increase'], 'false')
            for i, layer in enumerate(prd.fields):
                np.testing.assert_array_equal(layer.dBZ[:, -1], np.arange(3) + 1 + .5 * i)
                np.testing.assert_allclose(layer.elevation, np.full(3, .5 + i))
                times = np.datetime64('2039-09-18T23:06:40.123456') + np.arange(3).astype('timedelta64[s]')
                np.testing.assert_array_equal(layer.time, times)
            np.testing.assert_array_equal(prd.fields[0].spot_blank, [0, 1, 0])

    def test_grouping_preserves_per_cut_order_checks(self):
        raw = bytearray(_volume(order=0))
        # Two interleaved groups of three rays. Repeat the first radial
        # number on one cut instead of silently reordering or deduplicating.
        first = 416 + 640 + 2 * 256
        ray_size = (len(raw) - first) // 6
        struct.pack_into('<i', raw, first + 2 * ray_size + 12, 1)
        with self.assertRaisesRegex(ValueError, 'strictly increasing'):
            read_PA(io.BytesIO(raw))

    def test_per_cut_spacing(self):
        p = read_PA(io.BytesIO(_volume()))
        np.testing.assert_allclose(np.diff(p.fields[0].range), 150.5)
        np.testing.assert_allclose(np.diff(p.fields[1].range), 75.25)
        self.assertEqual(p.fields[0].range.values[0], 150.5)
        self.assertEqual(p.fields[1].range.values[0], 500.)
        pure = read_PA(io.BytesIO(_volume(moments=(2,), mixed=True)))
        np.testing.assert_allclose(np.diff(pure.fields[1].range), 150.5)

    def test_zero_spacing_uses_legacy_fallback_with_one_warning(self):
        payload = bytearray(_volume())
        for offset in (1056, 1056 + 256):
            struct.pack_into('<2f', payload, offset + 72, 0., 0.)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always', UserWarning)
            p = read_PA(io.BytesIO(payload))
        self.assertEqual(len(caught), 1)
        self.assertIn('30 m', str(caught[0].message))
        for sweep in p.fields:
            np.testing.assert_allclose(np.diff(sweep.range), 30.)

    def test_distinct_grids_are_not_merged_by_position(self):
        raw = bytearray(_volume(mixed=True))
        # Equal starting ranges permit a common Py-ART range grid.
        struct.pack_into('<i', raw, 1056 + 88, 500)
        with self.assertWarnsRegex(UserWarning, 'native'):
            p = read_PA(io.BytesIO(raw))
        aligned = p.fields[1].dBZ.values[0]
        np.testing.assert_allclose(aligned, [0., np.nan, 1., np.nan, 2., np.nan, 3.])
        native = p.get_sweep_field(1, 'dBZ', range_mode='native')
        np.testing.assert_array_equal(native.range, 500 + 150.5 * np.arange(7))
        np.testing.assert_array_equal(native.values[0], np.arange(7))
        np.testing.assert_array_equal(p.fields[1].range, 500 + 75.25 * np.arange(7))
        radar = p.to_pyart_radar(use_external=False, range_mode='native')
        refl = radar.fields['reflectivity']['data'][3]
        np.testing.assert_array_equal(refl[::2], np.arange(7))
        self.assertTrue(np.ma.getmaskarray(refl[1::2]).all())
        ds = p.to_xradar_sweeps(range_mode='native')['sweep_1']
        np.testing.assert_array_equal(ds.DBZ.values[0], refl.filled(np.nan))

    def test_unsigned_phase_and_missing_codes(self):
        layer = read_PA(io.BytesIO(_volume())).fields[0]
        for field in ('dBZ', 'V', 'PhiDP'):
            self.assertTrue(np.isnan(layer[field].values[:, :5]).all())
        np.testing.assert_allclose(layer.PhiDP.values[:, 5:], [[-.45, 360.]] * 3)
        np.testing.assert_allclose(layer.V.values[:, 5], -62.)

    def test_distinct_moment_codes(self):
        raw = PABaseData(io.BytesIO(_volume(moments=(19, 21, 26, 27))))
        for field, k in zip(('POTS', 'COP', 'VELSZ', 'DR'), (19, 21, 26, 27)):
            self.assertEqual(raw.radial[0]['fields'][field][-1], k)

    def test_missing_site_warns_unless_overridden(self):
        raw = _volume(location=(-999999., -999999., -2147483648))
        with self.assertWarnsRegex(UserWarning, 'station_lon'):
            prd = read_PA(io.BytesIO(raw))
        self.assertTrue(np.isnan(prd.scan_info.latitude.item()))
        self.assertTrue(np.isnan(prd.scan_info.longitude.item()))
        self.assertTrue(np.isnan(prd.scan_info.altitude.item()))
        self.assertTrue(np.isnan(prd.fields[0].lon.values).all())
        fixed = read_PA(io.BytesIO(raw), station_lon=116., station_lat=39., station_alt=60.)
        self.assertEqual(fixed.scan_info.longitude.item(), 116.)
        self.assertTrue(np.isfinite(fixed.fields[0].lon.values).all())
