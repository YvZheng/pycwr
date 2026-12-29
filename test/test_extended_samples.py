"""Optional archive checks.

    python scripts/ci_fetch_samples.py /tmp/pycwr-extended --extended
    PYCWR_EXTENDED_SAMPLE_DIR=/tmp/pycwr-extended python -m unittest discover -s test -p test_extended_samples.py
"""
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pycwr.io import iter_sweeps, read_array, read_auto
from pycwr.io.util import radar_format


# Independently decoded source records and nearest-azimuth pairing.
# Station/time, physical rays, paired rays, code 0, code 1, native field sums.
SB = (
    ("Z9377_20130502075700", 4034, 3302, 4246756, 14554, (4287979.5, 141266, 1842813)),
    ("Z9398_20120717041200", 4034, 3302, 4629410, 36, (449683, 99783.5, 774473)),
    ("Z9398_20120724103900", 4034, 3302, 4231518, 21976, (1758923, 1128853.5, 1350968.5)),
    ("Z9398_20130429040700", 4034, 3302, 3588118, 64102, (1910968, -81007, 2021907.5)),
    ("Z9398_20140704080600", 4044, 3312, 4609249, 19486, (222264.5, 231028.5, 1256356.5)),
)
XIAN = (
    ("Z9290_20230816035137", 3890, 3176, 18992443, 4158, (6369200, 355094.5, 180327.5, 2268021, 10121975.5)),
    ("Z9290_20230816040338", 3891, 3177, 18998614, 4864, (6387829, 423391, 172123, 2260264, 10142421)),
)
# The SB records require station lookup. Xi'an has coordinates in its file header.
SITES = {
    "Z9377": (33.0, 112.49, 146),
    "Z9398": (34.68, 111.13, 755),
    "Z9290": (34.444721, 108.972221, 458),
}


@unittest.skipUnless(os.getenv("PYCWR_EXTENDED_SAMPLE_DIR"), "set PYCWR_EXTENDED_SAMPLE_DIR for extra volumes")
class ExtendedArchiveTests(unittest.TestCase):
    def check_volume(self, filename, wire, fields, physical_rays, paired_rays, low, folded, sums):
        path = Path(os.environ["PYCWR_EXTENDED_SAMPLE_DIR"]) / filename
        self.assertEqual(radar_format(path), wire)
        rays = []
        for cut in iter_sweeps(path):
            if not rays:
                subset = read_array(path, "dBZ", sweep=0, max_range_km=30)
                gates = 30 if wire == "SAB" else 200
                np.testing.assert_equal(subset, cut["dBZ"][:, :gates])
            rays.append(next(iter(cut.values())).shape[0])
        self.assertEqual((len(rays), sum(rays)), (11, physical_rays))

        volume = read_auto(path)
        self.assertEqual((volume.nsweeps, volume.nrays), (9, paired_rays))
        if wire == "WSR98D":
            # The first two Xi'an split scans have twice the Doppler range.
            for i, width in enumerate((2666, 2666, 2200)):
                native = volume.get_sweep_field(i, "dBZ", range_mode="native")
                aligned = volume.get_sweep_field(i, "dBZ", range_mode="aligned")
                self.assertEqual(native.shape[1], width)
                self.assertEqual(aligned.shape[1], 1333 if i < 2 else width)
                np.testing.assert_equal(native.values[:, :aligned.shape[1]], aligned.values)
                if i < 2:
                    self.assertTrue(np.isfinite(native.values[:, 1333:]).any())
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / filename
            if wire == "SAB":
                target = target.with_suffix(".bin.bz2")
                volume.to_sab(target, radar_type="SB", compresslevel=1)
            else:
                volume.to_wsr98d(target, compresslevel=1)
            with target.open("rb") as stream:
                self.assertEqual(stream.read(4), b"BZh1")
            self.assertEqual(radar_format(target), wire)
            restored = read_auto(target)
        self.assertEqual((restored.nsweeps, restored.nrays), (9, paired_rays))
        self.assertEqual(restored.sitename, volume.sitename)
        station = filename.split("_")[3]
        for radar in (volume, restored):
            self.assertEqual(radar.metadata["site_code"], station)
            site = radar.summary()["site"]
            np.testing.assert_allclose(
                [site["latitude"], site["longitude"], site["altitude"]], SITES[station], atol=1e-5, rtol=0
            )
        counts = [0, 0]
        totals = np.zeros(len(fields))
        for i in range(volume.nsweeps):
            self.assertEqual(set(volume.fields[i].data_vars), set(fields))
            for j, name in enumerate(fields):
                original = volume.get_sweep_field(i, name, range_mode="native")
                actual = restored.get_sweep_field(i, name, range_mode="native")
                totals[j] += np.nansum(original.values, dtype=np.float64)
                np.testing.assert_equal(actual.values, original.values)
                for axis in ("range", "time", "azimuth", "elevation"):
                    np.testing.assert_equal(actual[axis].values, original[axis].values)
                for code in (0, 1):
                    mask = volume.get_gate_mask(i, name, code, range_mode="native")
                    counts[code] += np.count_nonzero(mask)
                    np.testing.assert_equal(mask, restored.get_gate_mask(i, name, code, range_mode="native"))
        self.assertEqual(counts, [low, folded])
        np.testing.assert_equal(totals, sums)

    def test_legacy_sb(self):
        for prefix, *expected in SB:
            with self.subTest(volume=prefix):
                filename = f"Z_RADR_I_{prefix}_O_DOR_SB_CAP.bin"
                self.check_volume(filename, "SAB", ("dBZ", "V", "W"), *expected)

    def test_xian_cb_station_wsr98d(self):
        for prefix, *expected in XIAN:
            with self.subTest(volume=prefix):
                filename = f"Z_RADR_I_{prefix}_O_DOR_CB_CAP_FMT.bin.bz2"
                self.check_volume(filename, "WSR98D", ("dBT", "dBZ", "V", "W", "SNRH"), *expected)
