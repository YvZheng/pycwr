# Radar network quickstart

[中文](radar_network_quickstart.md) · [API reference](api_reference.md#pycwrinterp) · [Testing](../test/README.md)

Start with one public volume to check the grid, time and NetCDF output. Then substitute data from your own stations. Follow the [README](../README.md#5-minute-quickstart) to install the core package from source, fetch ZG170 and enter the sample directory.

The examples require the **1.1.0 development version**. They rely on the WSR-98D file header to locate ZG170. Earlier network code could pick an incorrect location for an unlisted station and leave the entire target grid empty.

## From a volume to NetCDF

```python
from pycwr.interp import run_radar_network_3d

dataset = run_radar_network_3d(
    target_time="2026-03-29T06:48:00",
    radar_dirs=["."], pattern="*ZG170*.bin.bz2",
    lon_min=112.8, lon_max=113.3, lat_min=22.9, lat_max=23.4,
    lon_res_deg=0.01, lat_res_deg=0.01,
    level_heights=[1000.0, 3000.0, 5000.0, 7000.0],
    field_names=["dBZ"], output_products=["CR", "VIL", "ET"],
    parallel=False, plot=False, output_path="network.nc",
)
print(dataset["dBZ"].shape, dataset["CR"].shape)
print(int(dataset["CR"].count()))
print(dataset.attrs["radar_count"], dataset.attrs["radar_files"])
```

Expect shapes `(4, 51, 51)` and `(51, 51)`, one station and 1,635 non-missing `CR` cells for this ZG170 file. Check the cell count and station location together. The result is an `xarray.Dataset`. Use a writable directory and preserve any existing file named `network.nc` before running.

```python
import xarray as xr

with xr.open_dataset("network.nc") as saved:
    print(saved["dBZ"].isel(z=0).shape)
    print(saved.attrs["target_time"])
```

| Data | Interpretation |
| --- | --- |
| `dBZ(z, lat, lon)` | Reflectivity volume. Heights are metres above mean sea level. The first slice is at 1,000 m |
| `CR`, `VIL`, `ET` | Composite reflectivity, vertically integrated liquid water and echo top height, each on `(lat, lon)` |
| `coverage_count`, `blind_mask` | Number of radars able to observe each cell. A blind mask of 1 means no coverage |
| `dataset.attrs` | Inspect `radar_files`, `radar_count`, `actual_max_range_km_by_field` and `qc_applied_by_radar` |

## Add stations

**Use one directory per station.** The selector picks the closest scan within the time window from each directory. Mixing several stations in a directory selects only one file. Keep the site ID and 14-digit UTC timestamp in the filename.

```python
from pycwr.interp import discover_radar_files, select_radar_files

dirs = ["."]
pattern = "*ZG170*.bin.bz2"
print(discover_radar_files(dirs, pattern=pattern))
selected = select_radar_files(
    dirs, target_time="2026-03-29T14:48:00+08:00",
    tolerance_minutes=10, pattern=pattern,
)
for item in selected:
    print(item["path"], item["scan_time"], item["delta_seconds"])
```

This Beijing time represents the same instant as the UTC time in the first example. The offset from the scan is zero seconds. Times without a time zone are interpreted as UTC.

1. Replace `dirs` with the actual station directories, for example `["/data/Z9046", "/data/Z9047"]`. Set `pattern="*.bin*"` to match both stations and choose the observation time.
2. Inspect the selected files and offsets. The time window is `tolerance_minutes` in `select_radar_files` and `time_tolerance_minutes` in `run_radar_network_3d`. Both default to 10 minutes. A station without a match is omitted. If no station matches, selection raises an error.
3. Pass the same `radar_dirs=dirs`, `pattern=pattern` and `target_time` to the first example. Adjust the bounds and destination. The development version rejects missing locations. Check the site ID, station table and the coordinates and altitude in the file header.

## Common settings

| Goal | Options |
| --- | --- |
| Select fields and products | `field_names` selects volumes. `output_products` selects 2D products. Use `output_products=[]` for volumes alone. Products automatically add `dBZ`. Radial velocity mosaics are unsupported |
| Set grid and range | Grid steps are in degrees. `dBZ` uses native range by default. Other fields use aligned range. Override with `field_range_mode={"dBZ": "aligned"}`. Use `max_range_km` to limit range |
| Apply QC | `use_qc=False` by default. For dual-pol QC, set `qc_band` to the actual band. The default is `"C"`. Check which radars received QC because `qc_fallback="original"` by default. The built-in composite method is `"quality_weighted"` |
| Limit memory | Start with smaller bounds, fewer fields and heights, and `parallel=False`. For multiprocessing, limit `max_workers` and guard the script entry point with `if __name__ == "__main__":` |
| Control output | Omit `output_path` and leave `output_dir` unset to skip NetCDF. To save later, call `pycwr.interp.radar_network_3d_to_netcdf(dataset, "saved.nc")`. A configured `output_dir` enables automatic filenames |
| Disable plots | Use `plot=False` in the development version. `plot_overview=False` only hides the coverage overview. Supplying a destination can enable plots when dependencies are available. Use a 0.01° grid for the reference style |

## Reuse a grid

Save the JSON below as `network.json` in the working directory. Use `file_pattern` in the file and `pattern` in Python. Explicit arguments take precedence. TOML requires `tomllib`, included with Python 3.11 and later. For YAML install `PyYAML`.

```json
{
  "network": {
    "radar_dirs": ["."],
    "file_pattern": "*ZG170*.bin.bz2",
    "field_names": ["dBZ"],
    "lon_min": 112.8, "lon_max": 113.3,
    "lat_min": 22.9, "lat_max": 23.4,
    "lon_res_deg": 0.01, "lat_res_deg": 0.01,
    "level_heights": [1000, 3000, 5000, 7000],
    "output_products": ["CR", "VIL", "ET"],
    "parallel": false
  }
}
```

```python
from pycwr.interp import run_radar_network_3d

result = run_radar_network_3d(
    target_time="2026-03-29T06:48:00Z", config_path="network.json", plot=False,
)
print(result.attrs["radar_files"])
```

Inspect the file with `pycwr.interp.load_network_config("network.json")`. Relative paths resolve from the working directory.
