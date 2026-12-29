#!/usr/bin/env python3
"""Run the wheel test suite without shell glob expansion or source imports."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import unittest

def main():
    from ci_import_smoke import _sanitize_sys_path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--core", action="store_true", help="Run tests requiring only core dependencies")
    args = parser.parse_args()
    root = args.repo_root.resolve()
    _sanitize_sys_path(root)

    import pycwr

    module_path = Path(pycwr.__file__).resolve()
    if module_path.is_relative_to(root):
        raise RuntimeError(f"Tests must exercise the installed wheel: {module_path}")
    tests = root / "test"
    if args.core:
        sys.path.insert(0, str(tests))
        suite = unittest.defaultTestLoader.loadTestsFromNames([
            "test_public_io_contracts", "test_public_science_contracts", "test_public_interop_contracts",
            "test_regression_grid", "test_regression_geometry", "test_regression_science",
            "test_regression_security.ReaderSecurityTests", "test_reader_alignment", "test_real_volumes",
            "test_interop_roundtrip", "test_array_reader", "test_volume_io", "test_nexrad_integrity",
            "test_nadpa_arrays", "test_sc_spec", "test_pa_spec",
            "test_network_locations", "test_rhi_nodes", "test_qc_native", "test_vvp_sparse", "test_vwp_gaps",
            "test_sab_standard", "test_sab_export", "test_wsr98d_flags", "test_compressed_streams",
            "test_wsr98d_compression", "test_wsr98d_grids", "test_wsr98d_metadata",
            "test_wsr98d_rhi", "test_wsr98d_precision", "test_extended_samples",
        ])
    else:
        suite = unittest.defaultTestLoader.discover(str(tests), pattern="test_*.py")
    count = suite.countTestCases()
    minimum = 116 if args.core else 322
    if count < minimum:
        raise RuntimeError(f"Incomplete discovery: expected at least {minimum} tests, found {count}")
    print(f"Discovered {count} tests against {module_path}", flush=True)
    result = unittest.TextTestRunner(verbosity=1).run(suite)
    if os.getenv("GITHUB_ACTIONS"):
        for case, trace in result.errors + result.failures:
            detail = trace.strip().splitlines()[-1].replace("%", "%25")
            print(f"::error::{case.id()} - {detail}")
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
