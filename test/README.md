# Testing pycwr

Run the commands from the repository root in a separate Python environment. Tests use `unittest`. Discovery runs `test_*.py` only. See [the validation report](../docs/releases/1.1.0-validation-cn.md) for the tested platforms, data and skip counts.

## Choose one test profile

**Core dependencies only.** Install the local source and test the installed package. This checks both compiled extensions. A fresh core install uses the SciPy backend for NetCDF3. For the NetCDF4 backend alone, install `".[netcdf]"` in place of `.`. The full profile includes netCDF4.

```bash
python -m pip install .
python scripts/ci_import_smoke.py --repo-root . --require-compiled
python scripts/ci_run_tests.py --repo-root . --core
```

**Full suite.** This profile also covers plotting, the web viewer and optional exchanges. YAML configuration tests use PyYAML. Python 3.9 omits Py-ART and xradar.

```bash
python -m pip install ".[full]" PyYAML
python scripts/ci_run_tests.py --repo-root .
```

**Working tree.** To check uninstalled edits after setting up the full environment, use discovery. This can load local Python fallbacks. Rebuild modified Cython modules before checking accelerated paths.

```bash
python -m unittest discover -s test -p 'test_*.py' -v
python -m unittest discover -s test -p 'test_radar_colors.py' -v
```

## Building from source

`python -m pip install .` compiles the extensions in an isolated build environment. After editing `RadarGridC.pyx` or `_codes.pyx`, reinstall for the installed-package checks. To rebuild in place for working-tree tests, install the [build dependencies](../pyproject.toml) in the active environment and run `python setup.py build_ext --inplace`. If Linux selects a missing compiler and GCC is available, use `CC=gcc python -m pip install .`.

To build a source distribution and a wheel locally, install `build` and run `python -m build`. Check the installed wheel from outside the source tree.

## Public radar volumes

The [download script](../scripts/ci_fetch_samples.py) checks SHA-256 before saving each file. Without flags it fetches three volumes. `--benchmark` fetches those three and three more. `--extended` fetches a separate set of seven observations. Use separate directories to reproduce the six-file benchmark against pycwr 1.0.9.

```bash
python scripts/ci_fetch_samples.py samples --benchmark
python scripts/ci_fetch_samples.py extended --extended
```

Set these variables before running either profile. On Bash or Zsh use the following commands.

```bash
export PYCWR_SAMPLE_DIR="$PWD/samples"
export PYCWR_EXTENDED_SAMPLE_DIR="$PWD/extended"
export MPLBACKEND=Agg
```

On Windows PowerShell use the following commands.

```powershell
$env:PYCWR_SAMPLE_DIR = (Resolve-Path samples).Path
$env:PYCWR_EXTENDED_SAMPLE_DIR = (Resolve-Path extended).Path
$env:MPLBACKEND = "Agg"
```

The extended set contains five SB volumes and two WSR-98D volumes from a CB station in Xi’an. The 4,132-byte legacy CB layout is tested with constructed records.

## Optional historical archives

Some regressions require an exact file, scan time and station. These files are separate from the two public sets. Use `-v` to see the missing paths. Leave the variables for public samples unset if you have not downloaded those samples.

- `PYCWR_ARCHIVE_DIR` selects the root of the historical archive. The default remains the directory containing the repository. Preserve the relative paths in [_archive_samples.py](_archive_samples.py) and [test_regression_io.py](test_regression_io.py), including the station subdirectories.
- `PYCWR_RUN_SLOW_SAMPLE_TESTS=1` additionally enables the two-station test in [test_examples_public_api.py](test_examples_public_api.py). It needs the specified Z9046 and Z9047 scans. The switch alone cannot supply those files.
- A missing historical fixture skips the affected test. Do not rename a different observation to satisfy an expected filename.

## Where to start

| Task | Examples and regression tests |
| --- | --- |
| Check the public API without external files | [I/O](test_public_io_contracts.py), [science](test_public_science_contracts.py), [interop](test_public_interop_contracts.py) |
| Read a volume or a single field | [PRD](test_examples_public_api.py), [array readers](test_array_reader.py), [streams](test_compressed_streams.py) |
| Check a site or distance grid | [Sites](test_network_locations.py), [alignment](test_reader_alignment.py), [public scans](test_real_volumes.py), [extended set](test_extended_samples.py) |
| Export and read back | [SAB](test_sab_export.py), [WSR-98D](test_wsr98d_compression.py), [NEXRAD](test_nexrad_integrity.py), [Py-ART and xradar](test_interop_roundtrip.py) |
| Plot data and flags | [Color scales](test_radar_colors.py), [sections](test_section_flags.py), [viewer](test_viewer_geometry.py) |
| QC, classification and wind | [QC](test_examples_qc.py), [X band](test_examples_xband.py), [classification](test_examples_hid.py), [wind](test_examples_wind.py) |
| Grid or combine volumes | [Gridding](test_regression_grid.py), [compositing](test_examples_interp.py) |

The optional command `python test/plot_draw_compare.py` writes a synthetic layout comparison to `test/artifacts/draw_compare.png`. It uses an explicit `CN_ref` palette. For the default scales on actual observations, see the [plotting guide](../docs/draw_quickstart.md).

## Coverage

Run against the working tree with the full dependencies. The configuration records a separate context for each test function. The report identifies code that was executed and lines that were missed.

```bash
python -m pip install coverage
python -m coverage run -m unittest discover -s test -p 'test_*.py'
python -m coverage combine
python -m coverage json --show-contexts -o coverage.json
python scripts/audit_public_api.py coverage.json --output public-api-coverage.json
```
