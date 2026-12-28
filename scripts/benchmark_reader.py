"""Measure one read_auto input per fresh process on Linux. Run outside the source tree."""
import argparse
import bz2
import gc
import hashlib
import json
from pathlib import Path
import resource
import statistics
import tempfile
import time

import numpy as np
import pycwr
from pycwr.io import read_auto


def digest(radar):
    """Include aligned observations, coordinates, scan metadata and native fields."""
    checksum = hashlib.sha256()

    def update(key, values):
        array = np.asarray(values)
        checksum.update(repr((key, array.shape, array.dtype.str)).encode())
        if array.dtype.hasobject:
            checksum.update(repr(array.tolist()).encode())
        else:
            checksum.update(np.ascontiguousarray(array).tobytes())

    for dataset in [radar.scan_info, *radar.fields]:
        for name in sorted(dataset.variables):
            update(name, dataset[name].values)
    for field, sweeps in sorted(radar.extended_fields.items()):
        for sweep, native in sorted(sweeps.items()):
            for name, values in sorted(native.items()):
                update((field, sweep, name), values)
    return checksum.hexdigest()


def benchmark_export(radar, suffix, repeats):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / ("volume.bin" + suffix)
        elapsed = []
        for index in range(repeats + 1):
            gc.collect()
            start = time.perf_counter()
            radar.to_wsr98d(path, overwrite=True)
            duration = time.perf_counter() - start
            if index:
                elapsed.append(round(duration * 1000, 3))
        content = bz2.decompress(path.read_bytes()) if suffix else path.read_bytes()
        return dict(median_ms=statistics.median(elapsed), elapsed_ms=elapsed,
                    size=path.stat().st_size, sha256=hashlib.sha256(content).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--export", action="store_true", help="time three uncompressed exports")
    parser.add_argument("--bz2", action="store_true", help="also compare a bzip2 export (1.1.0+)")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    elapsed = []
    for index in range(args.repeat + 1):
        gc.collect()
        start = time.perf_counter()
        radar = read_auto(args.path)
        duration = time.perf_counter() - start
        if index:
            elapsed.append(round(duration * 1000, 3))
        if index < args.repeat:
            del radar
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = dict(file=args.path.name, source=pycwr.__file__, sweeps=radar.nsweeps,
                  rays=radar.nrays, median_ms=statistics.median(elapsed),
                  elapsed_ms=elapsed, peak_kib=peak, digest=digest(radar))
    if args.export or args.bz2:
        result["plain"] = benchmark_export(radar, "", 3)
    if args.bz2:
        result["bz2"] = benchmark_export(radar, ".bz2", 1)
        if result["plain"]["sha256"] != result["bz2"]["sha256"]:
            raise ValueError("Decompressed WSR-98D records differ from plain export")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
