"""Optional regression suite for public CINRAD archives in PYCWR_SAMPLE_DIR."""
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pycwr.io import read_auto, read_SAB, read_WSR98D


@unittest.skipUnless(os.getenv("PYCWR_SAMPLE_DIR"), "set PYCWR_SAMPLE_DIR for archived volumes")
class ArchiveTests(unittest.TestCase):
    def check_volume(self, filename, reader, sweeps, rays, cr_count, cr_max):
        path = Path(os.environ["PYCWR_SAMPLE_DIR"]) / filename
        self.assertTrue(path.is_file(), str(path))
        radar = read_auto(path)
        self.assertEqual((radar.nsweeps, radar.nrays), (sweeps, rays))
        direct = reader(path)
        for i in range(sweeps):
            np.testing.assert_equal(
                radar.get_sweep_field(i, "dBZ").values, direct.get_sweep_field(i, "dBZ").values
            )
        del direct
        axis = np.arange(-150000.0, 150001.0, 2000.0)
        radar.add_product_CR_xy(axis, axis)
        cr = radar.product["CR_native"].values
        self.assertEqual(np.isfinite(cr).sum(), cr_count)
        self.assertAlmostEqual(float(np.nanmax(cr)), cr_max, places=4)
        radar.add_product_CAPPI_3d_xy(axis, axis, np.array([1000.0, 2000.0, 3000.0]))
        cappi = radar.product["CAPPI_3D_native"].values
        self.assertEqual(cappi.shape, (3, 151, 151))
        self.assertTrue(np.isfinite(cappi).any(axis=(1, 2)).all())
        with tempfile.TemporaryDirectory() as directory:
            copy = Path(directory) / "volume.bin"
            radar.to_wsr98d(copy, field_names=["dBZ"])
            restored = read_auto(copy)
            self.assertEqual((restored.nsweeps, restored.nrays), (sweeps, rays))
            np.testing.assert_allclose(restored.scan_info.unambiguous_range, radar.scan_info.unambiguous_range)
            for i in range(sweeps):
                original = radar.get_sweep_field(i, "dBZ")
                actual = restored.get_sweep_field(i, "dBZ")
                np.testing.assert_equal(original.range.values, actual.range.values)
                np.testing.assert_allclose(original.values, actual.values, atol=0.25, rtol=0)
        return radar

    def test_guangzhou(self):
        self.check_volume(
            "Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin", read_SAB, 9, 3309, 21907, 59.414217
        )

    def test_nanjing(self):
        self.check_volume("Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin", read_SAB, 9, 3313, 22600, 58.5)

    def test_zg170_dualpol(self):
        from pycwr.qc import apply_dualpol_qc

        radar = self.check_volume(
            "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2", read_WSR98D, 5, 1815, 937, 49.422094
        )
        qc = apply_dualpol_qc(radar, sweeps=[0], band="X")
        self.assertNotIn("Zc", radar.fields[0])
        sweep = qc.fields[0]
        self.assertTrue(np.isfinite(sweep.Zc.values).any())
        accepted = sweep.QC_MASK.values.astype(bool)
        corrected = accepted & np.isfinite(sweep.KDP.values)
        fallback = accepted & ~corrected
        self.assertTrue(corrected.any() and fallback.any())
        np.testing.assert_array_equal(np.isfinite(sweep.PIA.values), corrected)
        np.testing.assert_array_equal(np.isfinite(sweep.Zc.values), accepted)
        np.testing.assert_equal(sweep.Zc.values[fallback], sweep.dBZ.values[fallback])
        np.testing.assert_allclose(
            sweep.Zc.values[corrected], (sweep.dBZ.values + sweep.PIA.values)[corrected], atol=1e-5
        )
