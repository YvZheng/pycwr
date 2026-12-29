"""Measure one read_auto input per fresh process and optionally time export. Run outside the source tree."""
import argparse
import bz2
import gc
import hashlib
import json
from pathlib import Path
import os
import sys
try:
    import resource
except ImportError:  # Windows
    resource = None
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
            checksum.update(np.ascontiguousarray(array).view("u1"))

    for dataset in [radar.scan_info, *radar.fields]:
        for name in sorted(dataset.variables):
            update(name, dataset[name].values)
    for field, sweeps in sorted(radar.extended_fields.items()):
        for sweep, native in sorted(sweeps.items()):
            for name, values in sorted(native.items()):
                update((field, sweep, name), values)
    # The physical fields use NaN for several distinct source codes. Include
    # their packed masks when present, without altering the 1.0.9 checksum.
    for code, fields in sorted(getattr(radar, "gate_flags", {}).items()):
        for field, sweeps in sorted(fields.items()):
            for sweep, grids in sorted(sweeps.items()):
                for grid, bits in sorted(grids.items()):
                    update(("gate_flags", code, field, sweep, grid), bits)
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
    elapsed, cpu = [], []
    for index in range(args.repeat + 1):
        gc.collect()
        cpu_start = time.process_time()
        start = time.perf_counter()
        radar = read_auto(args.path)
        wall_ms = round((time.perf_counter() - start) * 1000, 3)
        cpu_ms = round((time.process_time() - cpu_start) * 1000, 3)
        if index:
            elapsed.append(wall_ms)
            cpu.append(cpu_ms)
        else:
            first_ms = wall_ms
        if index < args.repeat:
            del radar
    peak = None
    if resource is not None:
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform == "darwin":
            peak /= 1024
    # Check outputs only after measuring both time and peak resident memory.
    for sweep in radar.fields:
        for key in (*sweep.data_vars, "x", "y", "z", "lon", "lat"):
            if not isinstance(sweep[key].data, np.ndarray):
                raise TypeError(f"{key} was not materialized by read_auto")
    result = dict(file=args.path.name, source=pycwr.__file__, version=pycwr.__version__,
                  sweeps=int(radar.nsweeps), rays=int(radar.nrays), first_ms=first_ms,
                  median_ms=statistics.median(elapsed), p90_ms=round(float(np.percentile(elapsed, 90)), 3),
                  elapsed_ms=elapsed, cpu_ms=cpu, peak_kib=peak, digest=digest(radar),
                  threads=os.environ.get("PYCWR_NUM_THREADS", "auto"),
                  indexed_bzip2=getattr(sys.modules.get("indexed_bzip2"), "__version__", None))
    if args.export or args.bz2:
        result["plain"] = benchmark_export(radar, "", 3)
    if args.bz2:
        result["bz2"] = benchmark_export(radar, ".bz2", 3)
        if result["plain"]["sha256"] != result["bz2"]["sha256"]:
            raise ValueError("Decompressed WSR-98D records differ from plain export")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
