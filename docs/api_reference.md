# pycwr API Reference

This guide covers the published pycwr 1.0.10 APIs and marks features in development for 1.1.0. Follow the [quickstart](../README.md#5-minute-quickstart) to download the ZG170 sample and run the examples in its directory. See also [tests by workflow](../test/README.md).

See the [validation report in Chinese](releases/1.1.0-validation-cn.md) for changes to sweep pairing, range coordinates and unknown sites relative to pycwr 1.0.9.

## Package layout

| Module | Main purpose | Recommended entry points |
| --- | --- | --- |
| `pycwr.io` | Read and write radar base data | `read_auto`, `read_array`, `iter_sweeps`, `read_WSR98D`, `read_SAB`, `read_CC`, `read_SC`, `read_PA` |
| `pycwr.core` | Central volume object, geometry, export helpers | `PRD`, `radar.summary()`, `radar.get_sweep_field()` |
| `pycwr.draw` | Plotting and quick-look figures | `plot_ppi`, `plot_ppi_map`, `plot_rhi`, `plot_section`, `plot_vvp`, `plot_wind_profile` |
| `pycwr.qc` | Dual-pol quality control | `apply_dualpol_qc`, `run_dualpol_qc` |
| `pycwr.retrieve` | Hydrometeor and wind retrieval | `classify_hydrometeors`, `retrieve_vad`, `retrieve_vvp`, `retrieve_vwp`, `retrieve_wind_volume_xy`, `retrieve_wind_volume_lonlat` |
| `pycwr.interp` | Multi-radar compositing | `run_radar_network_3d`, `radar_network_3d_to_netcdf` |
| `pycwr.GraphicalInterface` | Local web viewer | `create_app`, `launch` |

## Cross-cutting conventions

### Units

- distance and height: meters
- internal trigonometric calculations: radians
- public azimuth, elevation, and fixed-angle values: degrees
- lon/lat input and output: degrees

Some historical plotting interfaces still accept kilometers because that was
the historical public behavior.

### `range_mode`

Fields in `radar.fields[i]` share an aligned range grid. With `range_mode=None`, the default for `get_sweep_field`, `dBZ` and `Zc` use their own native ranges when available. All other fields use the aligned grid. If a native field is unavailable the method returns its aligned version.

- Pass `"aligned"` for gate-by-gate comparisons across fields or to reproduce historical products.
- Pass `"native"` for full reflectivity coverage. Inspect the last gate with `field.range[-1].item()` in metres.
- A PRD has already paired split sweeps and matched azimuths. Here `native` describes the range axis. To preserve physical sweep order and ray counts, use the development array readers.

### Optional dependencies

The base package supports readers, geometry, interpolation, QC, classification, wind retrieval and NetCDF product export. In a clean 1.1.0 development install, xarray uses SciPy to write NetCDF3. Install `".[netcdf]"` for NetCDF4, compression, groups or variables that require 64-bit integer storage. The `full` extra includes this backend. For plotting, mapping, the web viewer or external Py-ART and xradar integration, see [Installation](../README.md#installation).

**1.1.0 development version.** Run `python -m pip install ".[fast]"` from the repository root to add optional `indexed-bzip2` acceleration for full volumes. The base installation also supports bzip2. Volume reads use at most four worker threads by default. Set the environment variable `PYCWR_NUM_THREADS` to a positive integer to choose the limit, for example `1` when processing several files concurrently. Wind and network workflows have separate process settings.

## `pycwr.io`

### Recommended reader `read_auto`

In the 1.1.0 development version, `pycwr.read_auto` and `pycwr.io.read_auto` refer to the same function. The [timing and validation report](releases/1.1.0-io-cn.md) uses pycwr 1.0.9 as the baseline.

`read_auto(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None)` detects the file family and returns a `pycwr.core.NRadar.PRD`.

```python
from pycwr.io import read_auto

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
radar = read_auto(path)
print(radar.summary())
```

Use degrees for longitude and latitude overrides, metres for altitude and effective Earth radius. Keep the station ID in SAB filenames because SAB lacks site coordinates. In the 1.1.0 development version an unknown or missing ID produces an `Unknown` site, with `NaN` for the frequency and unspecified site values. The reader warns when location is incomplete. Before geographic operations, reread the file with verified `station_lon`, `station_lat` and `station_alt`.

### Native NumPy arrays (1.1.0 development version)

These functions support fixed-record SAB and standard WSR-98D PPI base data. Import them from `pycwr` or `pycwr.io`.

```python
import pycwr

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
dbz = pycwr.read_array(path, "dBZ", sweep=0, max_range_km=40)
for index, fields in enumerate(pycwr.iter_sweeps(path, fields=["dBZ", "V"])):
    for name, data in fields.items():
        print(index, name, data.shape)
```

- The sweep index starts at zero and follows acquisition order. In the split
  Z9200 sample, sweep 0 holds reflectivity only. Sweep 1 has velocity and spectrum width.
  Use `read_auto` for aligned PRD sweeps, geolocation, plotting and export.
- Arrays have shape `(rays, gates)`, with calibrated values and NaN for
  missing gates. The default is `float32`. Pass `dtype="float64"` for double
  precision. Each field retains its own gate spacing. The optional
  `max_range_km` keeps observed gates whose centres lie within the limit,
  accounting for each field’s first gate and spacing.
- `read_array` defaults to the first sweep and `"dBZ"`. It raises `KeyError`
  for an absent field and `IndexError` for a missing sweep. Early reads can
  finish without checking the rest of the file.
- `iter_sweeps` yields a dictionary per sweep. Omit `fields` for all
  recognized fields. Missing fields are omitted, so a dictionary can be
  empty. Close the iterator when stopping early.
- Paths and seekable binary streams accept plain files, gzip, bzip2 or
  single-file ZIP archives. On close the reader restores the stream cursor. Compressed SAB requires full decompression.

### Sites and source flags (1.1.0 development version)

Check `radar.metadata["original_container"]` for `CINRAD/SAB` or `WSR98D`. Legacy SA and SB records contain 2432 bytes per ray. Legacy CB records contain 4132. A CB radar can also produce WSR-98D files, as in the public Xi’an samples. Z9240 has `SC` in its filename and uses 3132-byte SAB records. Use `read_auto` to distinguish this layout from SC/CD 1.0. See the [base data guide](radar_data_cn.md).

`radar.get_gate_mask(sweep, field_name, code, range_mode=None, sort_by_azimuth=False)` returns a boolean array on the grid of the corresponding `get_sweep_field` call. Codes 0 and 1 denote low signal and range folding, also accessible with `get_below_threshold` and `get_range_folded`. WSR-98D retains codes 2 (unscanned) and 4 (reserved). Unrecorded flags return an all-false array. Flagged gates decode to NaN. The non-mutating `ordered_az()` view uses the aligned grid in azimuth order.

### Format-specific readers

```python
read_WSR98D(...)
read_SAB(...)
read_CC(...)
read_SC(...)
read_PA(...)
```

Use these when you already know the file family.
They return the same `PRD` object type as `read_auto`.

### Writers

`radar.to_wsr98d(filename)` exports a PPI volume as WSR-98D base data. The **1.1.0 development version** enables compression with a `.bz2` suffix or `compression="bz2"`. Set `compresslevel` from 1 to 9 (default 9). Existing files are protected by default. For an unlisted SAB site supply its location when reading. Pass `frequency` in GHz when the frequency is unknown. Provide `site_code` to avoid writing the fallback `Z0000` for a missing site ID.

The development writer defaults to `range_mode="native"` and uses the selected fields to determine each sweep’s gate spacing. WSR-98D stores one log spacing and one Doppler spacing per sweep. If fields in the same group have incompatible grids, write them separately or pass `range_mode="aligned"`. The latter omits observations outside the aligned range. Corrected fields retain their own range axes and masks.

```python
radar.to_wsr98d("volume.bin.bz2", compresslevel=5)
restored = read_auto("volume.bin.bz2")
print(restored.available_fields())
```

In the **1.1.0 development version**, call `radar.to_sab(path, radar_type="SB")` or `pycwr.io.write_sab(radar, path, radar_type="SB")` for legacy SA, SB and CB records. Select reflectivity, the velocity and width pair, or all three from a PPI volume. The layout must represent the native gate spacing and values exactly. Missing data become code 0 and folded gates retain code 1. Codes 2 and 4 raise an error. A `.bz2` suffix enables compression. Keep the site code in the output filename.

NEXRAD Level II is export-only. Prefer MSG31. MSG1 requires `dBZ`, `V` and `W` and cannot store site coordinates. When the data exceed the fixed MSG1 record size, the development version warns about truncated gates. To preserve coverage, use MSG31 and check the result. This example reads the archive with external Py-ART.

```python
import pyart

radar.to_nexrad_level2_msg31("volume.ar2v", field_names=["dBZ", "V", "W"])
received = pyart.io.read_nexrad_archive("volume.ar2v")
print(received.nsweeps, received.nrays)
```

The equivalent `pycwr.io` functions are `write_wsr98d`, `write_nexrad_level2_msg31` and `write_nexrad_level2_msg1`. Pass `radar`, the filename and optional keyword arguments.

### Supported input formats

`read_auto` accepts WSR-98D, SAB, CC, SC and PA base data. RSTM type 2 contains a product and cannot be read as radar base data.

## `pycwr.core.NRadar.PRD`

`PRD` is the central object in `pycwr`. Almost all user workflows start by
reading a file into a `PRD`.

### Core attributes

- `fields`: list of sweep-level `xarray.Dataset`
- `scan_info`: volume metadata as an `xarray.Dataset`
- `extended_fields`: sidecar storage for native-range fields
- `product`: computed product dataset
- `sitename`: site name
- `nsweeps`: number of sweeps
- `nrays`: number of rays
- `effective_earth_radius`: geometry radius used by this volume

### Sweep data model

`fields[sweep]` is usually the best place to inspect one sweep.

Typical coordinates:

- `time`
- `range`
- `azimuth`
- `elevation`
- `x`, `y`, `z`
- `lon`, `lat`

Typical variables:

- `dBZ`
- `V`
- `W`
- `ZDR`
- `CC`
- `PhiDP`
- `KDP`
- corrected fields such as `Zc`, `ZDRc`, `PhiDP_smooth`, `KDPc` when QC has run

### Inspection helpers

```python
radar.summary()
radar.available_fields(sweep=None, range_mode=None)
radar.sweep_summary()
radar.get_sweep_field(sweep, field_name, range_mode=None, sort_by_azimuth=False)
radar.get_native_sweep_field(sweep, field_name)
radar.has_extended_field(sweep, field_name)
radar.ordered_az(inplace=False)
```

#### `summary()`

Returns a lightweight `dict` with:

- site information
- scan type
- number of sweeps and rays
- field list
- per-sweep summaries

Use this first when opening an unfamiliar file.

#### `available_fields(sweep=None, range_mode=None)`

Returns:

- all visible field names for the full volume if `sweep is None`
- field names for one sweep if `sweep` is specified

With `range_mode="native"`, native sidecar fields are included when present.

#### `sweep_summary()`

Returns one summary row per sweep. Common keys include:

- `sweep`
- `fixed_angle`
- `rays`
- `aligned_fields`
- `native_fields`
- `aligned_max_range_m`
- `native_max_range_m_by_field`

#### `get_sweep_field(...)`

```python
radar.get_sweep_field(
    sweep,
    field_name,
    range_mode=None,
    sort_by_azimuth=False,
)
```

Returns one `xarray.DataArray`.

Use this when you want:

- one field only
- explicit `aligned` or `native` control
- optional azimuth sorting

#### `get_native_sweep_field(sweep, field_name)`

Returns the native-range field when an extended sidecar exists.
If no native sidecar exists, it falls back to the aligned field.

#### `has_extended_field(sweep, field_name)`

Returns `True` or `False`.
Useful when you want to branch between aligned and native workflows explicitly.

#### `ordered_az(inplace=False)`

Returns or applies an azimuth-sorted view.

- `inplace=False`: return a sorted view
- `inplace=True`: mutate the current object

### Aligned and native reflectivity

`radar.fields[i]` contains fields on a common Doppler grid. Use that grid to pair reflectivity with velocity gate by gate or reproduce historical products. By default `get_sweep_field(i, "dBZ")` and reflectivity products use native reflectivity ranges where available.

In the **1.1.0 development version**, a coarser reflectivity grid can extend farther even when it contains fewer gates. In the [Z9200 sample](https://raw.githubusercontent.com/eastwind2000/radar_analysis/a251c222b6fa28ac482da3c795808934bf511320/data/Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin), the lowest PRD sweep reaches 460 km at 1 km spacing for native reflectivity and 230 km at 250 m spacing for velocity. Compare the final range coordinates in metres.



```python
sab = read_auto("Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin")
aligned = sab.get_sweep_field(0, "dBZ", range_mode="aligned")
native = sab.get_sweep_field(0, "dBZ", range_mode="native")
print(aligned.range[-1].item(), native.range[-1].item())
```

### Product generation

Public product builders on `PRD` include:

```python
radar.add_product_CR_xy(XRange, YRange, range_mode=None)
radar.add_product_CAPPI_xy(XRange, YRange, level_height, range_mode=None)
radar.add_product_CAPPI_3d_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_VIL_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_ET_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_CR_lonlat(XLon, YLat, range_mode=None)
radar.add_product_CAPPI_lonlat(XLon, YLat, level_height, range_mode=None)
radar.add_product_VIL_lonlat(XLon, YLat, level_heights, range_mode=None)
radar.add_product_ET_lonlat(XLon, YLat, level_heights, range_mode=None)
radar.add_product_VWP(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
```

Units:

- Cartesian grids: meters
- geographic grids: degrees
- heights: meters

Results are written into `radar.product`. For example, the default composite reflectivity is `CR_native`. With `range_mode="aligned"` the key is `CR`.

### Section extraction

```python
radar.extract_section(
    start,
    end,
    field_name="dBZ",
    point_units="km",
    interpolation="linear",
    range_mode=None,
    sample_spacing=None,
)
radar.extract_section_lonlat(
    start_lonlat,
    end_lonlat,
    field_name="dBZ",
    interpolation="linear",
    range_mode=None,
    sample_spacing=None,
)
radar.get_RHI_data(...)
radar.get_vcs_data(...)
```

Use these for vertical sections, lon/lat sections, and RHI-style extraction.

### Wind retrieval on `PRD`

```python
radar.retrieve_vad(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_vvp(sweep, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_vwp(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_wind_volume_xy(XRange, YRange, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_wind_volume_lonlat(XLon, YLat, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_VWP(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_WIND_VOLUME_xy(XRange, YRange, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_WIND_VOLUME_lonlat(XLon, YLat, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
```

Behavior:

- `retrieve_vad(...)`: returns ring-wise `xarray.Dataset` results
- `retrieve_vvp(...)`: returns local wind analysis on one sweep
- `retrieve_vwp(...)`: returns a vertical wind profile `xarray.Dataset`
- `retrieve_wind_volume_xy(...)`: returns a gridded Cartesian `u/v` wind volume
- `retrieve_wind_volume_lonlat(...)`: returns a gridded lon/lat `u/v` wind volume
- `add_product_VWP(...)`: stores the profile in `radar.product` as `VWP_*`
- `add_product_WIND_VOLUME_xy(...)`: stores the Cartesian wind volume in `radar.product`
- `add_product_WIND_VOLUME_lonlat(...)`: stores the lon/lat wind volume in `radar.product`

### Export and interop

Common object methods:

- `radar.to_pyart_radar(...)`
- `radar.to_xradar(...)`
- `radar.to_wsr98d(...)`
- `radar.to_sab(...)` (1.1.0 development version)
- `radar.to_nexrad_level2_msg31(...)`
- `radar.to_nexrad_level2_msg1(...)`
- `radar.product.to_netcdf("products.nc")`

The Py-ART and xradar exporters use the aligned grid by default for mixed fields. A reflectivity-only selection prefers native range. Save the DataTree with `radar.to_xradar().to_netcdf("volume.nc")` to retain `nyquist_velocity` and `unambiguous_range`. The xradar 0.13.0 `to_cfradial2` writer can omit these optional variables.

## `pycwr.draw`

See the [plotting guide](draw_quickstart.md) for installation, saving PNGs and offline maps.

Recommended public plotting APIs:

```python
from pycwr.draw import (
    plot,
    plot_ppi,
    plot_ppi_map,
    plot_rhi,
    plot_section,
    plot_section_lonlat,
    plot_vvp,
    plot_wind_profile,
)
```

### Return type

The easy plotting functions return an `EasyPlotResult` with:

- `fig`: matplotlib figure
- `ax`: target axis or axes
- `artist`: main plotted artist

### Common plotting entry points

- `plot_ppi(radar, field="dBZ", sweep=0, ...)`
- `plot_ppi_map(radar, field="dBZ", sweep=0, ...)`
- `plot_rhi(radar, azimuth=None, field="dBZ", ...)`
- `plot_section(radar, start=..., end=..., field="dBZ", ...)`
- `plot_section_lonlat(radar, start_lonlat=..., end_lonlat=..., field="dBZ", ...)`
- `plot_vvp(radar_or_retrieval, sweep=None, ..., field=None, **kwargs)`
- `plot_wind_profile(radar_or_profile, ..., field=None, **kwargs)`

For `plot_ppi_map`, pass `extent=(west, east, south, north)` in degrees. The legacy keyword `extend` remains valid on its own. For an observed RHI, omit the azimuth. For a section reconstructed from a PPI volume, specify the azimuth in degrees or use one of the two endpoint functions. Both endpoint functions accept `sample_spacing` in metres. Continuous fields use linear interpolation. Classes and flags use the nearest neighbour.

For a new wind retrieval, select `field="V"` or `field="Vc"`. VVP defaults to sweep 0. With `plot_vvp(radar, retrieval=result, background_field="dBZ")` the background follows `result.attrs["sweep"]`. An explicit conflicting sweep raises a warning. Supplying a retrieval or profile skips the fit.

### Color scales and flags (1.1.0 development version)

`pycwr.draw.get_color_scale("V")` returns an independent scale. Use its `cmap` and `norm` together, or call `rgba(values, below_threshold=low, range_folded=rf, bytes=True)` for per-gate RGBA. Boolean masks must match the data shape.

Plots accept `missing_color`, `under_color` and `folded_color` for missing data, low signal and range folding. Defaults are white, white and purple. Use `"black"`, `"transparent"` or a Matplotlib color. The `transparent` option controls the saved canvas. Signed velocities use table 3 RGB values, with gray from −1 through +1 m/s, inclusive. Use `velocity_mode="table"` for the nonnegative printed domain. See [scale definitions](radar_colors_cn.md).

## `pycwr.qc`

ZG170 is an X-band example. Set `band` according to the radar used for QC and classification. The temperature profile in the classification example is illustrative.

### Main QC workflow

```python
from pycwr.qc import apply_dualpol_qc, run_dualpol_qc
```

Typical usage:

```python
qc_radar = apply_dualpol_qc(radar, sweeps=[0], band="X", inplace=False, clear_air_mode="mask")
```

Purpose:

- despeckle or suppress non-meteorological signals
- generate corrected polarimetric fields
- emit mask fields used by later workflows

Typical output fields include:

- `Zc`
- `ZDRc`
- `PhiDP_smooth`
- `KDPc`
- `QC_MASK`
- `CLEAR_AIR_MASK`

Use `inplace=False` when you want to preserve the raw input volume.

## `pycwr.retrieve`

This module contains two public families of retrieval tools:

- hydrometeor classification
- single-radar wind retrieval

### Hydrometeor classification

Public helpers:

```python
from pycwr.retrieve import (
    apply_hydrometeor_classification,
    classify_hydrometeors,
    interpolate_temperature_profile,
)
```

Typical object workflow:

```python
hcl_radar = radar.classify_hydrometeors(
    sweeps=[0],
    inplace=False,
    band="X",
    profile_height=[0.0, 2000.0, 4000.0, 8000.0],
    profile_temperature=[24.0, 12.0, 2.0, -16.0],
    confidence_field="HCL_CONF",
)
```

Use cases:

- classify hydrometeors directly from arrays
- interpolate a temperature profile to gate heights
- write `HCL` and confidence fields back into a `PRD`

### Wind retrieval

Public helpers:

```python
from pycwr.retrieve import retrieve_vad, retrieve_vvp, retrieve_vwp, retrieve_wind_volume_xy
```

The main algorithms are:

- `VAD`: harmonic fit on one or more sweeps
- `VVP`: local least-squares horizontal wind retrieval on one sweep
- `VWP`: robust vertical profile built from multiple VAD layers
- `WIND_VOLUME`: fixed-height gridded horizontal wind volume built from multiple VVP sweeps

Typical usage:

```python
import numpy as np

vad = radar.retrieve_vad(sweeps=[0, 1, 2], max_range_km=40.0, gate_step=4)
vvp = radar.retrieve_vvp(0, max_range_km=20.0, az_num=91, bin_num=5)
vwp = radar.retrieve_vwp(sweeps=[0, 1, 2], max_range_km=40.0, height_step=500.0)
wind = retrieve_wind_volume_xy(
    radar,
    XRange=np.arange(-20_000.0, 20_001.0, 10_000.0),
    YRange=np.arange(-20_000.0, 20_001.0, 10_000.0),
    level_heights=np.array([500.0, 1000.0, 1500.0]),
    sweeps=[0, 1, 2],
    max_range_km=30.0,
)
```

Outputs are `xarray.Dataset` objects containing variables such as:

- `u`
- `v`
- `wind_speed`
- `wind_direction`
- `source_sweep_count`
- `fit_rmse`
- coverage or sample-count metrics depending on the algorithm

Important behavior:

- velocity-field selection prefers `Vc` when present, then falls back to `V`
- retrievals are designed to tolerate missing data and partial azimuth coverage
- `attrs` record the method, the actual velocity field used, and references

Method references included in the module:

- Browning and Wexler (1968), VAD
- Waldteufel and Corbin (1979), VVP
- Holleman (2003, 2005), operational radar wind-profile quality control and verification

#### Horizontal winds at fixed heights

- `retrieve_wind_volume_xy` and `retrieve_wind_volume_lonlat` retrieve the horizontal components `u` and `v` at each height. Leave `sweeps=None` for automatic selection or pass a list of sweep indices.
- Start with a small `max_range_km`. Larger `azimuth_step` and `range_step` reduce the number of fits. `vertical_tolerance_m` limits nearest-level matches and `max_vertical_gap_m` limits the gap for interpolation.
- Check `fit_rmse` and `source_sweep_count` alongside `quality_flag`. Values 0, 1, 2 and 3 mean invalid, low confidence, usable and high confidence.
- The default is `workers=1`. In a script, guard multiprocessing calls with `if __name__ == "__main__":`.

VWP fills internal gaps of up to two levels by default. Filled levels keep a sample count of zero. Set `interpolate_gaps=False` to preserve all gaps.

## `pycwr.interp`

The [network quickstart](radar_network_quickstart_en.md) uses a public sample to check time selection, grid dimensions and NetCDF output.

Recommended high-level network entry points:

```python
from pycwr.interp import (
    parse_radar_time_from_filename,
    discover_radar_files,
    select_radar_files,
    build_latlon_grid,
    load_network_config,
    run_radar_network_3d,
    radar_network_3d_to_netcdf,
)
```

Typical use:

1. discover or select input radar files
2. build a lon/lat grid
3. run `run_radar_network_3d(...)`
4. optionally write NetCDF

Outputs commonly include:

- network `CR`
- network `CAPPI`
- 3D reflectivity volumes
- per-radar metadata and range summaries

## `pycwr.GraphicalInterface`

Public entry points:

```python
from pycwr.GraphicalInterface import create_app, launch
```

Typical use:

```python
launch()
```

Or run the script:

```bash
python scripts/LaunchGUI.py
```

`launch()` binds to loopback and protects the API with a token. By default the viewer can browse files accessible to the local user. To restrict an embedded viewer, use `create_app(allowed_roots=["/data/radar"])` and serve the returned app. Calling `launch()` creates a separate app.

## Common workflow recipes

### Read, inspect, and plot

```python
from pycwr.io import read_auto
from pycwr.draw import plot_ppi

radar = read_auto("Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2")
print(radar.summary())
plot_ppi(radar, field="dBZ", sweep=0, save="ppi.png")
```

### Use native low-level reflectivity

```python
native_dBZ = radar.get_sweep_field(0, "dBZ", range_mode="native")
```

### Run QC and plot corrected reflectivity

```python
qc_radar = radar.apply_dualpol_qc(sweeps=[0], band="X", inplace=False)
plot_ppi(qc_radar, field="Zc", sweep=0, show=True)
```

### Build a wind profile and plot it

```python
from pycwr.draw import plot_wind_profile

profile = radar.retrieve_vwp(sweeps=[0, 1, 2], max_range_km=40.0, height_step=500.0)
plot_wind_profile(profile, show=True)
```

### Network data export (1.1.0 development version)

This example exercises the network API with one ZG170 file. To add radars, pass one directory per station in `radar_dirs` and choose a filename `pattern` that matches all stations. Set `plot=False` to save data only. The `plot_overview=False` setting disables just the coverage overview.

```python
from pathlib import Path
from pycwr.interp import run_radar_network_3d

network = run_radar_network_3d(
    target_time="2026-03-29T06:48:00",
    radar_dirs=[str(Path.cwd())], pattern="*ZG170*.bin.bz2",
    lon_min=112.8, lon_max=113.3, lat_min=22.9, lat_max=23.4,
    lon_res_deg=0.01, lat_res_deg=0.01,
    level_heights=[1000.0, 3000.0, 5000.0, 7000.0],
    field_names=["dBZ"], output_products=["CR"],
    output_path="network.nc", plot=False, parallel=False,
)
print(network["CR"].shape)
```

## What to read next

- [../README.md](../README.md): project overview
- [../test/README.md](../test/README.md): runnable examples
- [radar_network_quickstart_en.md](radar_network_quickstart_en.md): beginner-friendly radar-network workflow
- [draw_quickstart.md](draw_quickstart.md): plotting entry points
- [Read the Docs](https://pycwr.readthedocs.io/en/latest/): hosted documentation site
- Web viewer: launch it locally with `python scripts/LaunchGUI.py`
