"""WSR-98D grid, acquisition and encoding contracts for small PPI volumes."""
import io
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from pycwr.io import iter_sweeps, read_array, read_auto
from pycwr.io.BaseDataProtocol.WSR98DProtocol import dtype_98D as p
from pycwr.io.WSR98DFile import WSR98D2NRadar, WSR98DBaseData
from test_public_io_contracts import _packed, wsr98d_fixture


def _volume(*sweeps, log=250, doppler=250):
    """Build two rays per cut with independently sized moments and known gate values."""
    header = wsr98d_fixture()[:p.TaskConfigurationBlockPos]
    task = _packed(p.BaseDataHeader["TaskConfigurationBlock"], CutNumber=len(sweeps), ScanType=0)
    cuts = np.zeros(len(sweeps), dtype=p.BaseDataHeader["CutConfigurationBlock"])
    cuts["Elevation"] = np.arange(len(sweeps)) + 0.5
    cuts["LogResolution"], cuts["DopplerResolution"] = log, doppler
    cuts["MaximumRange"], cuts["NyquistSpeed"] = 150000, 15
    types = {name: kind for kind, name in p.flag2Product.items()}
    rays = bytearray()
    for i, counts in enumerate(sweeps):
        payload = bytearray()
        for name, count in counts.items():
            kind = types[name]
            cuts["MomentsMask"][i] |= 1 << kind
            payload += _packed(p.RadialData(), DataType=kind, Scale=2, Offset=66, BinLength=1, Length=count)
            payload += bytes(66 + 2 * gate for gate in range(count))
        for ray, state in enumerate((3 if i == 0 else 0, 4 if i == len(sweeps) - 1 else 2)):
            rays += _packed(p.RadialHeader(), RadialState=state, SequenceNumber=2 * i + ray + 1,
                            RadialNumber=ray + 1, ElevationNumber=i + 1, Azimuth=180 * ray,
                            Elevation=cuts["Elevation"][i], Seconds=1700000000 + 2 * i + ray,
                            MomentNumber=len(counts), LengthOfData=len(payload))
            rays += payload
    return bytearray(header + task + cuts.tobytes() + rays)


def _cuts(data, count):
    return np.frombuffer(data, p.BaseDataHeader["CutConfigurationBlock"], count, p.CutConfigurationBlockPos)


class WSR98DGridTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "volume.bin"

    def test_reflectivity_only_cut_honors_its_explicit_start(self):
        data = _volume({"dBZ": 8}, log=1000, doppler=250)
        _cuts(data, 1)["StartRange"] = 250
        self.path.write_bytes(data)
        for source in (self.path, io.BytesIO(data)):
            self.assertEqual(read_array(source, max_range_km=.75).shape, (2, 1))
            np.testing.assert_equal(read_auto(source).fields[0].range.values, 250 + np.arange(8) * 1000)

    def test_each_cut_retains_its_origin_and_acquisition_parameters(self):
        data = _volume({"V": 8}, {"V": 8})
        cuts = _cuts(data, 2)
        cuts["StartRange"] = [1250, 1750]
        cuts["PRF_1"], cuts["PRF_2"] = [1200, 1995], [900, 1330]
        cuts["Sample_1"], cuts["Sample_2"] = [64, 90], [64, 60]
        cuts["MaximumRange2"] = [100050, 73000]
        radar = read_auto(io.BytesIO(data))
        radar.to_wsr98d(self.path)
        saved = _cuts(self.path.read_bytes(), 2)
        for key in ("StartRange", "PRF_1", "PRF_2", "Sample_1", "Sample_2", "MaximumRange2"):
            np.testing.assert_array_equal(saved[key], cuts[key])
        for i, gates in enumerate((4, 2)):
            self.assertEqual(radar.fields[i].range.values[0], cuts["StartRange"][i])
            for source in (self.path, io.BytesIO(data)):
                self.assertEqual(read_array(source, "V", sweep=i, max_range_km=2).shape, (2, gates))

    def test_native_moments_keep_independent_gate_counts_on_both_read_paths(self):
        data = _volume({"dBZ": 10, "dBT": 10, "Zc": 10, "ZDR": 10, "PhiDP": 10, "V": 8},
                       {"V": 8, "W": 10, "KDP": 6}, log=[1000, 250])
        expected = list(iter_sweeps(io.BytesIO(data)))
        editable = WSR98D2NRadar(WSR98DBaseData(io.BytesIO(data))).to_prd()
        for radar in (read_auto(io.BytesIO(data)), editable):
            radar.to_wsr98d(self.path, compression="bz2", overwrite=True)
            saved = list(iter_sweeps(self.path))
            self.assertEqual(len(saved), len(expected))
            for i, fields in enumerate(expected):
                self.assertEqual(set(saved[i]), set(fields))
                for name, values in fields.items():
                    native = radar.get_sweep_field(i, name, range_mode="native")
                    step = 1000 if i == 0 and name != "V" else 250
                    np.testing.assert_array_equal(native.range.values, step * np.arange(1, values.shape[1] + 1))
                    np.testing.assert_array_equal(native.values, values)
                    np.testing.assert_array_equal(saved[i][name], values)

    def test_default_origins_and_single_field_exports(self):
        fractional = 32768 + 6250  # Vendor representation of 62.5 m.
        for log, doppler in ((fractional, fractional), (1000, 250), (250, 1000)):
            radar = read_auto(io.BytesIO(_volume({"dBZ": 10, "V": 8}, log=log, doppler=doppler)))
            for names in (["dBZ", "V"], ["V"], ["dBZ"]):
                with self.subTest(log=log, doppler=doppler, fields=names):
                    radar.to_wsr98d(self.path, field_names=names, overwrite=True)
                    restored = read_auto(self.path)
                    self.assertEqual(set(restored.available_fields()), set(names))
                    for name in names:
                        original = radar.get_sweep_field(0, name, range_mode="native")
                        result = restored.get_sweep_field(0, name, range_mode="native")
                        resolution = doppler if name == "V" else log
                        step = 62.5 if resolution == fractional else resolution
                        np.testing.assert_array_equal(result.range.values, step * np.arange(1, original.shape[1] + 1))
                        np.testing.assert_array_equal(result.values, original.values)
                    if len(names) == 2:
                        np.testing.assert_array_equal(restored.fields[0].dBZ.values, radar.fields[0].dBZ.values)

    def test_split_cuts_with_distinct_origins_stay_separate(self):
        data = bytearray(wsr98d_fixture(split=True))
        _cuts(data, 2)["StartRange"] = [1250, 250]
        radar = read_auto(io.BytesIO(data))
        self.assertEqual(radar.nsweeps, 2)
        self.assertEqual([field.range.values[0] for field in radar.fields], [1250, 250])
        # A recorded all-missing moment is distinct from padding for a missing moment.
        radar.fields[0].dBZ.values[:] = np.nan
        radar.to_wsr98d(self.path)
        first, second = iter_sweeps(self.path)
        self.assertEqual(set(first), {"dBZ"})
        self.assertTrue(np.isnan(first["dBZ"]).all())
        self.assertEqual(set(second), {"V", "W"})

    def test_conflicting_log_grids_require_explicit_alignment(self):
        radar = read_auto(io.BytesIO(_volume({"dBZ": 10, "ZDR": 10, "V": 8}, log=1000)))
        zdr = radar.extended_fields["ZDR"][0]
        zdr["range"] = zdr["range"] * 2
        with self.assertRaisesRegex(ValueError, "range_mode='aligned'"):
            radar.to_wsr98d(self.path)
        self.assertFalse(self.path.exists())
        radar.to_wsr98d(self.path, range_mode="aligned")
        saved, = iter_sweeps(self.path)
        self.assertEqual(set(saved), {"dBZ", "ZDR", "V"})
        for name, values in saved.items():
            np.testing.assert_array_equal(values, radar.fields[0][name].values)

    def test_quantization_respects_reserved_codes_and_offset_bounds(self):
        radar = read_auto(io.BytesIO(_volume({"PhiDP": 2, "dBZ": 2})))
        radar.fields[0].PhiDP.values[:] = [655.0, 655.2]
        # Premature float32 rounding at -30.75 produces the reserved code 4.
        radar.fields[0].dBZ.values[0] = [-30.7499999, np.nan]
        radar.to_wsr98d(self.path, field_names=["PhiDP", "dBZ"])
        start = p.CutConfigurationBlockPos + p.CutConfigurationBlockSize + p.RadialHeaderBlockSize
        kind, scale, offset = struct.unpack_from("<iii", self.path.read_bytes(), start)
        self.assertEqual((kind, scale), (10, 100))
        self.assertTrue(0 <= offset <= 32768)
        np.testing.assert_array_equal(read_array(self.path, "dBZ")[0], [-30.5, np.nan])
        np.testing.assert_array_equal(read_array(self.path, "PhiDP")[0], np.array([655., 655.2], dtype="f4"))
