#!/usr/bin/env python3
"""Smoke-check that an installed pycwr package imports and runs."""

from __future__ import annotations

import argparse
import importlib.machinery
import pkgutil
import sys
from pathlib import Path


EXPECTED_SUBMODULES = [
    "GraphicalInterface",
    "configure",
    "core",
    "draw",
    "interp",
    "io",
    "qc",
    "retrieve",
]


def _sanitize_sys_path(repo_root: Path | None) -> None:
    blocked = set()
    if repo_root is not None:
        blocked.add(str(repo_root.resolve()))
        blocked.add(str((repo_root / "scripts").resolve()))
    blocked.add(str(Path.cwd().resolve()))
    sys.path[:] = [entry for entry in sys.path if entry and str(Path(entry).resolve()) not in blocked]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", default=None, help="Source-tree root to exclude from sys.path")
    parser.add_argument("--sample", default=None, help="Optional radar sample file for a tiny runtime smoke test")
    parser.add_argument("--require-compiled", action="store_true", help="Fail if the Cython extension falls back to Python")
    args = parser.parse_args()

    repo_root = Path(args.repo_root).resolve() if args.repo_root else None
    _sanitize_sys_path(repo_root)

    import numpy as np
    import pycwr
    import pycwr.GraphicalInterface
    import pycwr.configure
    import pycwr.core
    import pycwr.draw
    import pycwr.interp
    import pycwr.io
    import pycwr.qc
    import pycwr.retrieve
    from pycwr.io import read_auto

    module_file = Path(pycwr.__file__).resolve()
    if repo_root is not None and module_file.is_relative_to(repo_root):
        raise RuntimeError(f"pycwr imported from source tree instead of site-packages: {module_file}")

    discovered = sorted(module.name for module in pkgutil.iter_modules(pycwr.__path__))
    missing = sorted(set(EXPECTED_SUBMODULES) - set(discovered))
    if missing:
        raise RuntimeError(f"installed package is missing top-level submodules: {missing}")

    result = {
        "version": pycwr.__version__,
        "module_file": str(module_file),
        "submodules": discovered,
    }

    if args.require_compiled:
        from pycwr.core import RadarGrid, RadarGridC
        from pycwr.io import _codes

        decoder_path = str(_codes.__file__)
        if not any(decoder_path.endswith(suffix) for suffix in importlib.machinery.EXTENSION_SUFFIXES):
            raise RuntimeError(f"Expected compiled decoder extension, got: {decoder_path}")
        encoded = np.array([[0, 0, 1, 2, 255, 255]], dtype=np.uint8)
        values = np.empty((1, 3), dtype=np.float64)
        _codes.decode(encoded, np.arange(65536, dtype=np.float64), values)
        np.testing.assert_equal(values, [[0, 513, 65535]])
        result["compiled_decoder"] = decoder_path

        extension_path = str(RadarGridC.__file__)
        if not any(extension_path.endswith(suffix) for suffix in importlib.machinery.EXTENSION_SUFFIXES):
            raise RuntimeError(f"Expected compiled RadarGridC extension, got: {extension_path}")
        x = np.array([1000.0, -1000.0, -1000.0, 1000.0])
        y = np.array([1000.0, 1000.0, -1000.0, -1000.0])
        for px, py in zip(x, y):
            actual = RadarGridC.cartesian_to_antenna(float(px), float(py), 1000.0, 100.0)
            expected = RadarGrid.cartesian_to_antenna(float(px), float(py), 1000.0, 100.0)
            np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-5)
        result["compiled_extension"] = extension_path

    if args.sample:
        sample = Path(args.sample).resolve()
        radar = read_auto(str(sample))
        x = np.array([-10_000.0, 0.0, 10_000.0], dtype=np.float64)
        y = np.array([-10_000.0, 0.0, 10_000.0], dtype=np.float64)
        radar.add_product_CR_xy(x, y)
        result["sample_nsweeps"] = int(radar.nsweeps)
        result["has_cr_native"] = "CR_native" in radar.product

    print(result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
