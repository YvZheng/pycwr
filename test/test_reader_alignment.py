"""Regression tests for moment decoding and split sweeps in CINRAD archives."""
import io
import unittest

import numpy as np

from pycwr.io import read_SAB
from pycwr.io.SABFile import SABBaseData, SAB2NRadar
from pycwr.io.WSR98DFile import WSR98DBaseData, WSR98D2NRadar
from test_public_io_contracts import _packed, sab_fixture, wsr98d_fixture


class ReaderAlignmentTests(unittest.TestCase):
    def test_decoders_preserve_reserved_codes_and_precision(self):
        from pycwr.io.BaseDataProtocol.WSR98DProtocol import dtype_98D

        codes = np.arange(256, dtype=np.uint8)
        for base in (-32., -63.5):
            expected = (codes.astype(np.float32) - 2) / 2 + base
            expected[:2] = np.nan
            np.testing.assert_equal(SABBaseData._decode_field(codes, base), expected)

        reader = WSR98DBaseData(io.BytesIO(wsr98d_fixture()))
        for raw in (codes, np.array([0, 4, 5, 256, 36049, 65535], dtype="<u2")):
            header = _packed(dtype_98D.RadialData(), DataType=2, Scale=100, Offset=50,
                             BinLength=raw.itemsize, Length=raw.nbytes)
            payload = header + raw.tobytes()
            fields, end = reader._parse_radial_single(payload, 0, 1)
            expected = (raw.astype(np.float32) - 50) / 100
            expected[raw < 5] = np.nan
            self.assertEqual(end, len(payload))
            self.assertEqual(fields["dBZ"].dtype, np.float32)
            np.testing.assert_equal(fields["dBZ"], expected)

    def test_sab_prd_unambiguous_range_in_meters(self):
        prd = read_SAB(io.BytesIO(sab_fixture()))
        self.assertEqual(prd.scan_info.unambiguous_range.item(), 150000.)
        params = prd.to_pyart_radar(use_external=False).instrument_parameters
        np.testing.assert_allclose(params["unambiguous_range"]["data"], [150000., 150000.])

    def test_split_sweep_nearest_ray_crosses_north(self):
        for raw_type, adapter, fixture in ((SABBaseData, SAB2NRadar, sab_fixture),
                                           (WSR98DBaseData, WSR98D2NRadar, wsr98d_fixture)):
            with self.subTest(reader=raw_type.__name__):
                raw = raw_type(io.BytesIO(fixture(split=True)))
                raw._azimuth[:] = [359.9, 1., 0., 1.]
                result = adapter(raw)
                np.testing.assert_equal(result.fields["dBZ"][:, 0], [0., 10.])
                np.testing.assert_equal(adapter(raw).fields["dBZ"], result.fields["dBZ"])

    def test_missing_reflectivity_ray_with_different_resolutions(self):
        raw = WSR98DBaseData(io.BytesIO(wsr98d_fixture()))
        cuts = raw.header["CutConfig"].copy()
        cuts["LogResolution"] = 500
        raw.header["CutConfig"] = cuts
        raw.radial[1]["fields"]["dBZ"] = np.empty(0, dtype=np.float32)
        result = WSR98D2NRadar(raw)
        self.assertTrue(np.isnan(result.fields["dBZ"][1]).all())

    def test_wsr_split_sweep_keeps_raw_cut_metadata_and_sparse_fields(self):
        raw = WSR98DBaseData(io.BytesIO(wsr98d_fixture(split=True)))
        raw.radial[1]["fields"]["ZDR"] = np.arange(4.)
        result = WSR98D2NRadar(raw)
        self.assertEqual(len(raw.header["CutConfig"]), 2)
        self.assertEqual(len(result.header["CutConfig"]), 1)
        np.testing.assert_equal(result.fields["ZDR"][0], np.arange(4.))
        self.assertTrue(np.isnan(result.fields["ZDR"][1]).all())
