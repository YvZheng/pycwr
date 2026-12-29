"""Time native sweep access using either pycwr 1.0.9 or the development APIs.

Run once per file in each installation, outside the source directory. The
baseline takes the calibrated fields from the raw decoder before PRD alignment.
"""
import argparse
import gc
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time

import numpy as np
import pycwr


def raw_arrays(path, first):
    from pycwr.io import radar_format

    family = radar_format(path)
    if family == "SAB":
        from pycwr.io.SABFile import SABBaseData
        reader = SABBaseData(path)
        spacing = reader.radial[0]["GateSizeOfReflectivity"]
    elif family == "WSR98D":
        from pycwr.io.WSR98DFile import WSR98DBaseData
        reader = WSR98DBaseData(path)
        spacing = int(reader.header["CutConfig"]["LogResolution"][0])
        if spacing >= 32768:
            spacing = (spacing - 32768) / 100.0
    else:
        raise ValueError(f"Unsupported array benchmark format {family!r}")
    for start, end in zip(reader.sweep_start_ray_index, reader.sweep_end_ray_index):
        rays = reader.radial[start:end + 1]
        if first:
            n = int(40000 / spacing)
            yield {"dBZ": np.stack([ray["fields"]["dBZ"][:n] for ray in rays])}
            return
        # The pinned volumes have a consistent encoding within each sweep.
        names = dict.fromkeys(k for ray in rays for k, data in ray["fields"].items() if data.size)
        yield {name: np.stack([ray["fields"][name] for ray in rays]) for name in names}


def pycwr_arrays(path, first):
    from pycwr import iter_sweeps, read_array

    if first:
        yield {"dBZ": read_array(path, max_range_km=40)}
    else:
        yield from iter_sweeps(path)


def measure(reader, path, first, repeats):
    # Warm up and check the calibrated output outside the timed region.
    digest = hashlib.sha256()
    matrices = gates = rays = 0
    for index, sweep in enumerate(reader(path, first)):
        rays += next(iter(sweep.values())).shape[0]
        for name, array in sorted(sweep.items()):
            if array.dtype != np.float32:
                raise TypeError(f"Unexpected dtype {array.dtype} for {name}")
            digest.update(repr((index, name, array.shape, array.dtype.str)).encode())
            digest.update(np.ascontiguousarray(array).view("u1"))
            matrices += 1
            gates += array.size
    if not matrices:
        raise ValueError("No decoded fields")
    del sweep, array
    elapsed, cpu = [], []
    for _ in range(repeats):
        gc.collect()
        cpu_start = time.process_time()
        start = time.perf_counter()
        count = sum(len(fields) for fields in reader(path, first))
        wall_ms = (time.perf_counter() - start) * 1000
        cpu_ms = (time.process_time() - cpu_start) * 1000
        elapsed.append(round(wall_ms, 6))
        cpu.append(round(cpu_ms, 6))
        if count != matrices:
            raise ValueError("Inconsistent field count")
    peak = None
    if os.name == "posix":
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform == "darwin":
            peak /= 1024
    return dict(median_ms=statistics.median(elapsed), elapsed_ms=elapsed, cpu_ms=cpu, peak_kib=peak,
                indexed_bzip2=getattr(sys.modules.get("indexed_bzip2"), "__version__", None), gates=gates,
                sweeps=index + 1, rays=rays, matrices=matrices, sha256=digest.hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--reader", choices=("1.0.9", "pycwr"), default="pycwr")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--task", choices=("first40", "volume"), help="measure one task only")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    if args.reader == "1.0.9" and pycwr.__version__ != "1.0.9":
        parser.error("Use the pycwr 1.0.9 installation for --reader 1.0.9")
    reader = raw_arrays if args.reader == "1.0.9" else pycwr_arrays
    result = dict(file=args.path.name, reader=args.reader, source=pycwr.__file__,
                  version=pycwr.__version__, threads=os.environ.get("PYCWR_NUM_THREADS", "auto"))
    if args.task is None:
        # ru_maxrss cannot be reset. Use a separate process for the limited
        # request so the two peaks include only their own warm-up and trials.
        command = [sys.executable, __file__, "--reader", args.reader, "--repeat", str(args.repeat),
                   "--task", "first40", "--", str(args.path)]
        first = json.loads(subprocess.check_output(command))
        if any(first[key] != value for key, value in result.items()):
            raise RuntimeError("The two benchmark processes used different configurations")
        result["first40"] = first["first40"]
    if args.task == "first40":
        result["first40"] = measure(reader, args.path, True, args.repeat)
    else:
        result["volume"] = measure(reader, args.path, False, args.repeat)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
