# pycwr

[中文说明](README_CN.md) · [API reference](docs/api_reference.md) · [Plotting](docs/draw_quickstart.md) · [Radar networks](docs/radar_network_quickstart_en.md) · [Tests](test/README.md)

Read Chinese weather radar volumes, compute products, plot observations and export data. Supported input families are WSR-98D, SAB, CC, SC and PA. The readers expect radar base data. They do not decode derived product files.

**[Stable release on PyPI · 1.0.10](https://pypi.org/project/pycwr/1.0.10/)** · [Platforms and units](docs/releases/1.0.10.md) · [Native build checks in Chinese](docs/releases/1.0.10-review-cn.md)

**This branch contains [1.1.0 in development](docs/releases/1.1.0.md).** The package reports `1.1.0` and is awaiting publication. Use a separate environment to try the local source.

## Installation

Choose one command. Run source installs from the repository root with a C compiler available.

| Workflow | Stable PyPI release | Local development version |
| --- | --- | --- |
| I/O, QC, classification, wind retrieval, compositing and NetCDF | `python -m pip install pycwr` | `python -m pip install .` |
| Add NetCDF4, groups or compression | Included | `python -m pip install ".[netcdf]"` |
| Also plot Cartesian scans and sections | `python -m pip install pycwr matplotlib` | `python -m pip install . matplotlib` |
| Include maps, the web viewer and exchange dependencies | `python -m pip install "pycwr[full]"` | `python -m pip install ".[full]"` |

- Published wheels cover CPython 3.9–3.14, starting at 3.11 on Windows ARM64. The `full` extra includes Py-ART and xradar on Python 3.10 and later. On ARM64, start with the core package and add available dependencies as needed.
- The development package lets pip resolve pandas against Python, xarray and other installed dependencies. Testing on Linux x86-64 covers pandas 2 and 3 and CPython 3.9–3.15. A full installation may require HDF5 headers and local builds of h5py and Py-ART.
- A clean development install uses SciPy for NetCDF3. The `netcdf` and `full` extras include netCDF4. If other backends are present, xarray follows its configured engine order.
- The standard library handles bzip2. For optional decompression acceleration, install the development version with `python -m pip install ".[fast]"` or combine extras with `".[full,fast]"`.

## 5-minute quickstart

From the repository root, download three public volumes, verify their SHA-256 checksums and enter the sample directory.

```bash
python scripts/ci_fetch_samples.py samples
cd samples
```

If you installed just the Python package, download the [ZG170 sample](https://raw.githubusercontent.com/Nameless-Fan/CINRAD2NEXRAD/e2e84ff12438ed4db7fbdad668aae8ac1ce446f9/Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2), keep its filename and start Python in the download directory. Use the same session for the examples below.

### Read one volume

```python
from pycwr.io import read_auto

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
radar = read_auto(path)
print(radar.nsweeps, radar.nrays)
print(radar.available_fields(sweep=0))
dbz = radar.get_sweep_field(0, "dBZ")
print(dbz.shape)
```

ZG170 has 5 sweeps and 1,815 rays. The first reflectivity field has shape `(363, 973)`. The returned `PRD` stores site and scan metadata in `radar.scan_info`, aligned sweeps in `radar.fields[i]` and computed products in `radar.product`.

### Compute composite reflectivity

This 1 km grid extends 50 km from the radar in each direction. The axes use metres and the result has shape `(101, 101)`.

```python
import numpy as np

x = np.arange(-50_000.0, 50_001.0, 1_000.0)
radar.add_product_CR_xy(x, x.copy())
print(radar.product["CR_native"].shape)
```

### Save a reflectivity image

With Matplotlib installed you can save a PNG. The [plotting guide](docs/draw_quickstart.md) also covers offline maps and vertical sections.

```python
from pycwr.draw import plot_ppi

plot_ppi(radar, field="dBZ", sweep=0, save="ppi.png")
```

## 1.1.0 development version

### Read only the data you need

`pycwr.read_auto` and `pycwr.io.read_auto` are equivalent. To get numerical data directly from fixed-record SAB or WSR-98D PPI volumes, use the NumPy readers. This example extracts the first 40 km of reflectivity and then iterates over reflectivity and velocity.

```python
from pycwr import iter_sweeps, read_array

near = read_array(path, "dBZ", sweep=0, max_range_km=40)
print(near.shape, near.dtype)

for i, fields in enumerate(iter_sweeps(path, fields=["dBZ", "V"])):
    print(i, {name: values.shape for name, values in fields.items()})
```

ZG170 returns `(363, 533) float32`. Array readers use zero-based sweeps in acquisition order. A sweep can omit a requested field, so check the dictionary keys. The PRD pairs split reflectivity and Doppler scans, which can change sweep numbering.

### Sites and range grids

- Legacy SAB records lack coordinates. Keep the station ID, such as `Z9200`, in the filename. Missing, conflicting or unknown IDs trigger a warning when the site is incomplete. Unspecified coordinates remain `NaN`. After verifying the site, reread with `read_auto(path, station_lon=lon_deg, station_lat=lat_deg, station_alt=alt_m)`.
- `get_sweep_field` prefers native ranges for `dBZ` and `Zc`. Pass `range_mode="aligned"` for both fields when comparing reflectivity and velocity gate by gate. Use `"native"` to retain distant reflectivity gates.
- When migrating from 1.0.9, remove manual multiplication by 1000 on `PRD.scan_info.unambiguous_range`. It already uses metres. The raw SAB method `get_unambiguous_range()` still returns kilometres.

### Radial velocity and backgrounds

The default velocity scale uses the RGB values in QX/T 836—2026 table 3 with signed operational intervals. **All velocities from −1 through +1 m/s are gray (`#E0E0E0`), including both endpoints.** Missing and low-signal gates default to white. Range folding (RF) defaults to purple. To give all three the same background, use black as below or set `bg = "white"`. See the [color guide with real scans](docs/radar_colors_cn.md).

```python
bg = "black"
plot_ppi(radar, field="V", missing_color=bg, under_color=bg,
         folded_color=bg, save="velocity.png")
```

### Export and interop

A `.bz2` suffix enables compression for PPI output. Existing files are protected by default.

```python
out = radar.to_wsr98d("volume.bin.bz2", compresslevel=5)
restored = read_auto(out)
print(restored.nsweeps)
```

Use `radar.to_sab(...)` to write legacy SA, SB and CB records when the target layout can represent the original grids and values. The radar model alone does not determine the file layout. See the [base data guide](docs/radar_data_cn.md).

## Common workflows

| Task | API and examples |
| --- | --- |
| Composite reflectivity, CAPPI, VIL and echo tops | [Single-radar products](docs/api_reference.md#product-generation) |
| Dual-polarization QC and hydrometeor classification | [`apply_dualpol_qc`](docs/api_reference.md#pycwrqc) and [`classify_hydrometeors`](docs/api_reference.md#pycwrretrieve) |
| VAD, VVP, VWP and gridded horizontal winds | [Wind retrieval](docs/api_reference.md#wind-retrieval) |
| Radar compositing and NetCDF | [`run_radar_network_3d`](docs/radar_network_quickstart_en.md) |
| Py-ART, xradar and NEXRAD Level II | [Data exchange](docs/api_reference.md#export-and-interop) and [writers](docs/api_reference.md#writers) |
| Local web viewer | Install `full` and run `python scripts/LaunchGUI.py` from the repository root |

## Validation and development

The [validation report](docs/releases/1.1.0-validation-cn.md) covers 13 public observations and lists remaining gaps. The [volume I/O](docs/releases/1.1.0-io-cn.md) and [array](docs/releases/1.1.0-array-performance-cn.md) reports use **pycwr 1.0.9** as the numerical and performance baseline. These reports are in Chinese. See the [test guide](test/README.md) for commands and [Read the Docs](https://pycwr.readthedocs.io/en/latest/) for additional tutorials.
