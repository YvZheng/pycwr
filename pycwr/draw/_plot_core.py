from dataclasses import dataclass, field
from importlib import import_module
import math
import warnings
from typing import Any, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.ticker import MaxNLocator, MultipleLocator

from .colors import (
    _GateBoundaryNorm, _GateNormalize, _RadarColormap, _active_gate_mask,
    _rgba, _with_extremes, get_color_scale,
)
from ..configure._color_tables import NAME_MAP
from ..configure.default_config import (
    CINRAD_COLORMAP,
    CINRAD_field_bins,
    CINRAD_field_mapping,
    CINRAD_field_normvar,
    DEFAULT_METADATA,
)
from ..core.transforms import (
    antenna_to_cartesian_cwr,
    antenna_vectors_to_cartesian_cwr,
    cartesian_to_geographic_aeqd,
    geographic_to_cartesian_aeqd,
)

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    from cartopy.mpl.geoaxes import GeoAxes
    from cartopy.mpl.ticker import LatitudeFormatter, LongitudeFormatter

    from ..configure.location_config import get_cn_shp_info
except ImportError:
    ccrs = None
    cfeature = None
    GeoAxes = None
    get_cn_shp_info = None
    LatitudeFormatter = None
    LongitudeFormatter = None


@dataclass
class ColorbarOptions:
    visible: bool = True
    orientation: str = "vertical"
    label: Optional[str] = None
    ticks: Optional[Sequence[float]] = None
    ticklabels: Optional[Sequence[str]] = None
    cax: Optional[Axes] = None


@dataclass
class PlotStyle:
    cmap: Any
    value_range: Optional[Tuple[float, float]] = None
    bins: Optional[int] = None
    levels: Optional[Sequence[float]] = None
    norm: Any = None
    continuous: bool = False
    colorbar: ColorbarOptions = field(default_factory=ColorbarOptions)
    gate_flags: Optional[dict] = None


@dataclass
class CartesianReferenceOptions:
    visible: bool = True
    ring_spacing_km: Optional[float] = None
    ring_color: str = "#6A6A6A"
    ring_linewidth: float = 0.6
    ring_linestyle: str = "-"
    spoke_count: int = 12
    spoke_color: str = "#6A6A6A"
    spoke_linewidth: float = 0.6
    spoke_linestyle: str = "-"


@dataclass
class MapOptions:
    data_crs: Any = None
    feature_scale: str = "50m"
    tick_step_degrees: Optional[float] = None
    add_ocean: bool = True
    add_land: bool = True
    add_lakes: bool = True
    add_rivers: bool = True
    add_province_outline: bool = True
    province_linewidth: float = 0.5
    province_alpha: float = 0.8
    province_color: Optional[str] = None


def require_mpl_axes(ax):
    if not isinstance(ax, Axes):
        raise TypeError("ax should be a matplotlib Axes instance")
    if GeoAxes is not None and isinstance(ax, GeoAxes):
        raise TypeError("ax should be a Cartesian matplotlib Axes, not a cartopy GeoAxes")


def require_cartopy_axes(ax):
    if GeoAxes is None or cfeature is None or get_cn_shp_info is None or ccrs is None:
        raise ImportError(
            "Map plotting requires the full optional stack. "
            "Install it with `pip install \"pycwr[full]\"`."
        )
    get_cn_shp_info()
    if not isinstance(ax, GeoAxes):
        raise TypeError("ax should be a cartopy GeoAxes instance")


def as_numpy(value):
    if value is None:
        return None
    if hasattr(value, "values"):
        value = value.values
    if np.ma.isMaskedArray(value):
        dtype = value.dtype if value.dtype.kind == "f" else np.float64
        return np.ma.asarray(value, dtype=dtype).filled(np.nan)
    return np.asarray(value)


def as_scalar(value):
    array = as_numpy(value)
    if array is None:
        return None
    if array.shape == ():
        return array.item()
    return array


def ensure_ppi_scan(radar):
    scan_type = as_scalar(radar.scan_info.scan_type)
    if scan_type != "ppi":
        raise ValueError("Only ppi scan plotting is supported by this interface.")


def resolve_field_data(radar, sweep_index, field_name, range_mode=None):
    sweep = radar.fields[sweep_index]
    if field_name in sweep.data_vars:
        field_key = field_name
    else:
        for candidate, mapped_name in CINRAD_field_mapping.items():
            if mapped_name == field_name and candidate in sweep.data_vars:
                field_key = candidate
                break
        else:
            raise KeyError("field %s not found in sweep %s" % (field_name, sweep_index))
    if hasattr(radar, "get_sweep_field"):
        if hasattr(radar, "_resolve_field_range_mode"):
            range_mode = radar._resolve_field_range_mode(field_key, range_mode=range_mode)
        return radar.get_sweep_field(sweep_index, field_key, range_mode=range_mode), field_key
    return sweep[field_key], field_key


def resolve_field_metadata_name(field_key):
    return CINRAD_field_mapping.get(field_key, field_key)


def default_colorbar_label(field_key):
    metadata_name = resolve_field_metadata_name(field_key)
    if field_key == "HCL" or metadata_name == "hydro_class":
        return "Hydrometeor Class / 水凝物分类"
    metadata = DEFAULT_METADATA.get(metadata_name, {})
    units = metadata.get("units")
    if units:
        return "%s (%s)" % (metadata_name, units)
    return metadata_name


def _sweep_timestamp(radar, sweep_index):
    return pd.to_datetime(radar.fields[sweep_index].time[0].item()).strftime("UTC %Y-%m-%d %H:%M:%S")


def default_sweep_title(radar, sweep_index):
    timestamp = _sweep_timestamp(radar, sweep_index)
    fixed_angle = float(as_scalar(radar.scan_info.fixed_angle[sweep_index]))
    if as_scalar(getattr(radar.scan_info, "scan_type", None)) == "rhi":
        return "%s RHI at %.1f deg azimuth" % (timestamp, fixed_angle)
    return "%s Elevation: %.1f deg" % (timestamp, fixed_angle)


def section_source_sweep(section):
    """Use the chosen native RHI for field metadata, colour and acquisition time."""
    if section.attrs.get("scan_type") == "rhi" and "source_sweep" in section:
        return int(section.source_sweep.values[0])
    return 0


def _rhi_plot_data(radar, azimuth, requested, range_mode):
    """Use the extracted field for styling and disclose a fallback to another moment."""
    section = radar.extract_rhi(azimuth=azimuth, field_name=requested, range_mode=range_mode)
    actual = section.attrs["field_name"]
    if requested not in (actual, CINRAD_field_mapping.get(actual)):
        warnings.warn(
            f"RHI requested field {requested!r} is unavailable. Plotting {actual!r} instead.",
            UserWarning, stacklevel=3,
        )
    sweep = section_source_sweep(section)
    field, key = resolve_field_data(radar, sweep, actual, range_mode=range_mode)
    return section, sweep, field, key


def default_section_title(radar, section):
    """Describe the whole vertical section and its target azimuth, if specified."""
    timestamp = _sweep_timestamp(radar, section_source_sweep(section))
    if section.attrs.get("section_type") == "rhi":
        angle = section.attrs.get("target_azimuth")
        if angle is None:
            return "%s RHI" % timestamp
        return "%s RHI at %.1f deg azimuth" % (timestamp, angle)
    return "%s Vertical section" % timestamp


def resolve_field_range(radar, sweep_index, field_key, field_data, value_range=None):
    if value_range is not None:
        vmin, vmax = value_range
    else:
        metadata_name = resolve_field_metadata_name(field_key)
        if field_key == "V" and radar is not None:
            vmax = float(as_scalar(radar.scan_info.nyquist_velocity[sweep_index]))
            vmin = -1.0 * vmax
        else:
            configured_range = CINRAD_field_normvar.get(metadata_name, -1)
            if configured_range == -1:
                data = as_numpy(field_data).astype(float)
                finite = data[np.isfinite(data)]
                if finite.size == 0:
                    return 0.0, 1.0
                vmin = float(finite.min())
                vmax = float(finite.max())
            else:
                vmin, vmax = configured_range
    if not np.isfinite(vmin) or not np.isfinite(vmax):
        return 0.0, 1.0
    if vmin == vmax:
        delta = max(abs(vmin) * 0.05, 1.0)
        return vmin - delta, vmax + delta
    return float(vmin), float(vmax)


def color_options(kwargs):
    """Separate radar colour options from Matplotlib artist keywords."""
    names = ("missing_color", "under_color", "folded_color", "reflectivity_mode", "velocity_mode", "hcl_mode")
    return {name: kwargs.pop(name) for name in names if name in kwargs}


def _reflectivity_mode(radar, sweep):
    metadata = getattr(radar, "metadata", {})
    cuts = metadata.get("sab_cuts", ())
    if cuts and cuts[sweep].get("VcpNumber") in (31, 32):
        return "clear_air"
    task = str(metadata.get("task_name", "")).strip().upper().replace(" ", "")
    return "clear_air" if task in ("VCP31", "VCP32") else "precipitation"


def _gate_flags(cmap, radar, sweep, field_key, data, range_mode):
    """Attach only source flags on this mesh and avoid decoding invisible masks."""
    if sweep < 0:
        sweep += len(radar.fields)
    masks = {}
    flags = getattr(radar, "gate_flags", {})
    for code in (0, 1):
        if code == 0 and np.array_equal(cmap(-1), cmap(np.nan)):
            continue
        if sweep in flags.get(code, {}).get(field_key, {}):
            mask = radar.get_gate_mask(sweep, field_key, code, range_mode)
            # The viewer may display just the first N range gates.
            masks[code] = mask[:, :data.shape[1]]
    return masks


def custom_gate_colors(style, radar, sweep, field_key, data, range_mode, source_gates, options):
    """Apply source flags to user palettes without changing finite-value limits."""
    # A user-selected palette with no gate options keeps its original
    # treatment of masked data, including a user-defined bad colour.
    if not any(k in options for k in ("missing_color", "under_color", "folded_color")):
        return style
    original = _resolve_matplotlib_cmap(style.cmap)
    style.cmap = _with_extremes(
        _RadarColormap(original(np.arange(original.N)), name=original.name),
        bad=_rgba(options.get("missing_color", original(np.nan))),
        under=_rgba(options.get("under_color", "white")),
        over=_rgba(options.get("folded_color", "#7c007c")),
    )
    style.gate_flags = _gate_flags(style.cmap, radar, sweep, field_key, data, range_mode) if source_gates else {}
    return style


def resolve_field_style(
    radar,
    sweep_index,
    field_key,
    field_data,
    value_range=None,
    cmap=None,
    bins=None,
    continuous=False,
    colorbar_visible=True,
    colorbar_orientation="vertical",
    colorbar_ticks=None,
    colorbar_ticklabels=None,
    colorbar_label=None,
    colorbar_cax=None,
    *,
    source_gates=False,
    range_mode=None,
    reflectivity_mode=None,
    **scale_options,
):
    metadata_name = resolve_field_metadata_name(field_key)
    table = NAME_MAP.get(str(field_key).casefold())
    if table == "hcl" or (table and cmap is None and value_range is None and bins is None and not continuous):
        mode = _reflectivity_mode(radar, sweep_index) if reflectivity_mode is None else reflectivity_mode
        scale = get_color_scale(field_key, reflectivity_mode=mode, **scale_options)
        palette = scale.cmap
        if cmap is not None:
            # HCL is categorical even when a user supplies another palette.
            original = _resolve_matplotlib_cmap(cmap)
            palette = _with_extremes(
                _RadarColormap(original(np.linspace(0, 1, palette.N)), name=original.name),
                bad=palette(np.nan), under=palette(-1), over=palette(palette.N),
            )
        if source_gates:
            scale.norm.flags = _gate_flags(palette, radar, sweep_index, field_key, field_data, range_mode)
            source = getattr(radar, "metadata", {}).get("original_container")
            scale.norm.source_float32 = source in ("WSR98D", "CINRAD/SAB")
        elif radar is None and hasattr(field_data, "coords"):
            scale.norm.source_float32 = True
        ticks = scale.ticks if colorbar_ticks is None else colorbar_ticks
        labels = colorbar_ticklabels
        if labels is None and colorbar_ticks is None:
            labels = scale.ticklabels
        if colorbar_label is None:
            colorbar_label = str(field_key)
            if scale.units and scale.units != colorbar_label:
                colorbar_label += f" ({scale.units})"
            if scale.name == "velocity" and scale.norm.signed:
                colorbar_label += "  ·  pycwr (− toward, + away)"
            elif scale.name == "hcl":
                colorbar_label = default_colorbar_label(field_key)
        return PlotStyle(
            cmap=palette, norm=scale.norm, value_range=(scale.norm.vmin, scale.norm.vmax),
            colorbar=ColorbarOptions(
                visible=colorbar_visible, orientation=colorbar_orientation, cax=colorbar_cax,
                label=colorbar_label, ticks=ticks, ticklabels=labels,
            ),
        )
    style = PlotStyle(
        cmap=cmap if cmap is not None else CINRAD_COLORMAP.get(metadata_name, "viridis"),
        value_range=resolve_field_range(radar, sweep_index, field_key, field_data, value_range=value_range),
        bins=bins if bins is not None else CINRAD_field_bins.get(metadata_name, 16),
        continuous=continuous,
        colorbar=ColorbarOptions(
            visible=colorbar_visible,
            orientation=colorbar_orientation,
            label=colorbar_label if colorbar_label is not None else default_colorbar_label(field_key),
            ticks=colorbar_ticks,
            ticklabels=colorbar_ticklabels,
            cax=colorbar_cax,
        ),
    )
    return custom_gate_colors(style, radar, sweep_index, field_key, field_data, range_mode, source_gates, scale_options)


def array_field_name(data, kwargs):
    """Prefer an explicit field, then a name shared by all xarray panels."""
    if "field_name" in kwargs:
        return kwargs.pop("field_name")
    name = getattr(data, "name", None)
    if isinstance(data, (list, tuple)) and data:
        name = getattr(data[0], "name", None)
        if name is not None and any(getattr(panel, "name", None) != name for panel in data):
            return "dBZ"
    return name if str(name).casefold() in NAME_MAP else "dBZ"


def array_style(data, cmap, normvar, bins, continuous, orientation, label, cax, kwargs):
    """Style legacy array input, preserving explicit palettes and ranges."""
    field_key = array_field_name(data, kwargs)
    options = color_options(kwargs)
    if (NAME_MAP.get(str(field_key).casefold()) == "hcl"
            or (not continuous and cmap is None and normvar is None and bins in (None, 16))):
        return resolve_field_style(
            None, 0, field_key, data, cmap=cmap, colorbar_orientation=orientation,
            colorbar_label=label, colorbar_cax=cax, **options,
        )
    cmap = cmap or "viridis"
    if "missing_color" in options:
        cmap = _with_extremes(_resolve_matplotlib_cmap(cmap), bad=_rgba(options["missing_color"]))
    return PlotStyle(
        cmap=cmap, value_range=normvar, bins=bins, continuous=continuous,
        colorbar=ColorbarOptions(orientation=orientation, label=label, cax=cax),
    )


def normalize_style(style, data=None):
    if style.value_range is None:
        if data is None:
            style.value_range = (0.0, 1.0)
        else:
            array = as_numpy(data).astype(float)
            finite = array[np.isfinite(array)]
            vmin = float(finite.min()) if finite.size else 0.0
            vmax = float(finite.max()) if finite.size else 1.0
            if vmin == vmax:
                delta = max(abs(vmin) * 0.05, 1.0)
                style.value_range = (vmin - delta, vmax + delta)
            else:
                style.value_range = (vmin, vmax)
    if style.bins is None:
        style.bins = 16
    return style


def _format_ticks(ticks):
    ticks = np.asarray(ticks)
    if np.allclose(ticks, np.round(ticks), equal_nan=False):
        return ["%2.f" % tick for tick in ticks]
    return ["%.2f" % tick for tick in ticks]


def _resolve_matplotlib_cmap(cmap_spec):
    try:
        return plt.get_cmap(cmap_spec)
    except ValueError:
        # Legacy plotting entry points may bypass pycwr.draw.__getattr__,
        # so ensure pycwr's named colormaps are registered before retrying.
        if isinstance(cmap_spec, str):
            import_module(".colormap", __package__)
            # Bundled Py-ART palettes use an isolated prefix to avoid clashes
            # when the optional Py-ART package is imported in the same process.
            # Accept the historical names used by the default field styles.
            if cmap_spec.startswith("pyart_") and "copy_" + cmap_spec in plt.colormaps():
                return plt.get_cmap("copy_" + cmap_spec)
            return plt.get_cmap(cmap_spec)
        raise


def build_colormap(style, data=None):
    style = normalize_style(style, data=data)
    cmap = _resolve_matplotlib_cmap(style.cmap)
    ticks = list(style.colorbar.ticks) if style.colorbar.ticks is not None else None
    labels = style.colorbar.ticklabels
    if style.levels is None and style.norm is not None:
        norm = style.norm
    elif style.levels is None and style.continuous:
        norm_type = _GateNormalize if style.gate_flags is not None else Normalize
        norm = norm_type(*style.value_range, clip=True)
    else:
        levels = (np.asarray(style.levels, dtype=float) if style.levels is not None
                  else MaxNLocator(nbins=style.bins).tick_values(*style.value_range))
        norm_type = _GateBoundaryNorm if style.gate_flags is not None else BoundaryNorm
        norm = norm_type(levels, ncolors=cmap.N, clip=True)
        if ticks is None:
            ticks = levels
        if labels is None:
            labels = _format_ticks(ticks)
    if style.gate_flags is not None:
        norm.flags = style.gate_flags
    return cmap, norm, ticks, labels


def create_standard_axes(fig=None, orientation="vertical", projection=None):
    if fig is None:
        fig = plt.figure()
    if orientation == "horizontal":
        ax = fig.add_axes([0.08, 0.22, 0.84, 0.68], projection=projection)
        cax = fig.add_axes([0.08, 0.10, 0.84, 0.05])
    else:
        ax = fig.add_axes([0.08, 0.10, 0.76, 0.82], projection=projection)
        cax = fig.add_axes([0.86, 0.10, 0.03, 0.82])
    cax._pycwr_auto_layout = True
    return fig, ax, cax


def _edges_from_centers_1d(values):
    values = as_numpy(values).astype(float)
    if values.ndim != 1:
        raise ValueError("values must be 1-D")
    if values.size == 1:
        delta = 0.5
        return np.array([values[0] - delta, values[0] + delta], dtype=float)
    edges = np.empty(values.size + 1, dtype=float)
    edges[1:-1] = 0.5 * (values[:-1] + values[1:])
    edges[0] = values[0] - 0.5 * (values[1] - values[0])
    edges[-1] = values[-1] + 0.5 * (values[-1] - values[-2])
    return edges


def _linear_pad_2d(values):
    values = as_numpy(values).astype(float)
    if values.ndim != 2:
        raise ValueError("values must be 2-D")
    nrows, ncols = values.shape
    padded = np.empty((nrows + 2, ncols + 2), dtype=float)
    padded[1:-1, 1:-1] = values
    padded[0, 1:-1] = values[0, :] if nrows == 1 else 2.0 * values[0, :] - values[1, :]
    padded[-1, 1:-1] = values[-1, :] if nrows == 1 else 2.0 * values[-1, :] - values[-2, :]
    padded[1:-1, 0] = values[:, 0] if ncols == 1 else 2.0 * values[:, 0] - values[:, 1]
    padded[1:-1, -1] = values[:, -1] if ncols == 1 else 2.0 * values[:, -1] - values[:, -2]
    padded[0, 0] = padded[1, 0] + padded[0, 1] - padded[1, 1]
    padded[0, -1] = padded[1, -1] + padded[0, -2] - padded[1, -2]
    padded[-1, 0] = padded[-2, 0] + padded[-1, 1] - padded[-2, 1]
    padded[-1, -1] = padded[-2, -1] + padded[-1, -2] - padded[-2, -2]
    return padded


def _edges_from_centers_2d(values):
    padded = _linear_pad_2d(values)
    return 0.25 * (
        padded[:-1, :-1]
        + padded[1:, :-1]
        + padded[:-1, 1:]
        + padded[1:, 1:]
    )


def pcolormesh_coordinates(x_coords, y_coords, data):
    x_coords = as_numpy(x_coords)
    y_coords = as_numpy(y_coords)
    data = as_numpy(data)
    if data.ndim != 2:
        return x_coords, y_coords
    if x_coords.ndim == 1 and y_coords.ndim == 1:
        # Matplotlib's columns follow x, while its rows follow y.
        if x_coords.size == data.shape[1] and y_coords.size == data.shape[0]:
            return _edges_from_centers_1d(x_coords), _edges_from_centers_1d(y_coords)
        return x_coords, y_coords
    if x_coords.ndim == 2 and y_coords.ndim == 2 and x_coords.shape == data.shape and y_coords.shape == data.shape:
        return _edges_from_centers_2d(x_coords), _edges_from_centers_2d(y_coords)
    return x_coords, y_coords


def ensure_cartesian_coordinates(
    radar_data=None,
    x=None,
    y=None,
    ranges=None,
    azimuth=None,
    elevation=None,
    altitude_m=0.0,
    effective_earth_radius=None,
):
    if x is not None and y is not None:
        return as_numpy(x), as_numpy(y)
    if radar_data is not None and hasattr(radar_data, "x") and hasattr(radar_data, "y"):
        return as_numpy(radar_data.x), as_numpy(radar_data.y)
    if ranges is None or azimuth is None or elevation is None:
        raise ValueError("x/y or range/azimuth/elevation coordinates are required.")
    x, y, _ = antenna_vectors_to_cartesian_cwr(
        as_numpy(ranges),
        as_numpy(azimuth),
        as_numpy(elevation),
        h=altitude_m,
        effective_earth_radius=effective_earth_radius,
    )
    return x, y


def ensure_geographic_coordinates(
    radar_data=None,
    lon=None,
    lat=None,
    x=None,
    y=None,
    ranges=None,
    azimuth=None,
    elevation=None,
    station_lonlat=None,
    altitude_m=0.0,
    effective_earth_radius=None,
):
    if lon is not None and lat is not None:
        return as_numpy(lon), as_numpy(lat)
    if radar_data is not None and hasattr(radar_data, "lon") and hasattr(radar_data, "lat"):
        return as_numpy(radar_data.lon), as_numpy(radar_data.lat)
    if station_lonlat is None:
        raise ValueError("station_lonlat=(lon, lat) is required when lon/lat coordinates are unavailable.")
    x, y = ensure_cartesian_coordinates(
        radar_data=radar_data,
        x=x,
        y=y,
        ranges=ranges,
        azimuth=azimuth,
        elevation=elevation,
        altitude_m=altitude_m,
        effective_earth_radius=effective_earth_radius,
    )
    station_lon, station_lat = station_lonlat
    lon, lat = cartesian_to_geographic_aeqd(x, y, station_lon, station_lat)
    return lon, lat


def _max_cartesian_radius_km(x_m, y_m):
    x_m, y_m = as_numpy(x_m), as_numpy(y_m)
    if x_m.ndim == 1 and y_m.ndim == 1:
        return float(np.hypot(np.nanmax(np.abs(x_m)), np.nanmax(np.abs(y_m))) / 1000.0)
    return float(np.nanmax(np.hypot(x_m, y_m)) / 1000.0)


def cartesian_extent_from_xy(x_m, y_m, extent_km=None):
    if extent_km is not None:
        return extent_km
    max_radius_km = _max_cartesian_radius_km(x_m, y_m)
    return (-max_radius_km, max_radius_km, -max_radius_km, max_radius_km)


def geographic_extent_from_lonlat(lon, lat, extent=None):
    if extent is not None:
        return extent
    return (
        float(np.nanmin(as_numpy(lon))),
        float(np.nanmax(as_numpy(lon))),
        float(np.nanmin(as_numpy(lat))),
        float(np.nanmax(as_numpy(lat))),
    )


def normalize_geographic_extent(extent, min_span_degrees=0.1):
    lon_min, lon_max, lat_min, lat_max = [float(value) for value in extent]
    min_span = float(min_span_degrees)
    lon_span = lon_max - lon_min
    lat_span = lat_max - lat_min
    if lon_span < min_span:
        center = 0.5 * (lon_min + lon_max)
        half_span = 0.5 * min_span
        lon_min = center - half_span
        lon_max = center + half_span
    if lat_span < min_span:
        center = 0.5 * (lat_min + lat_max)
        half_span = 0.5 * min_span
        lat_min = center - half_span
        lat_max = center + half_span
    return lon_min, lon_max, lat_min, lat_max


def nice_step(max_value, target_steps=5):
    if max_value <= 0:
        return 1.0
    rough_step = float(max_value) / float(max(target_steps, 1))
    exponent = math.floor(math.log10(rough_step))
    base = 10 ** exponent
    for factor in (1.0, 2.0, 5.0, 10.0):
        step = factor * base
        if step >= rough_step:
            return step
    return 10.0 * base


def apply_cartesian_axes(ax, extent_km, title=None, labels=None):
    min_x, max_x, min_y, max_y = extent_km
    if labels is None:
        labels = ("East of radar (km)", "North of radar (km)")
    ax.set_aspect("equal")
    ax.set_xlim([min_x, max_x])
    ax.set_ylim([min_y, max_y])
    ax.set_xlabel(labels[0])
    ax.set_ylabel(labels[1])
    ax.set_title(title or "")
    # A zoomed view can be a long way from the radar. Use its visible width.
    for axis, span in ((ax.xaxis, max_x - min_x), (ax.yaxis, max_y - min_y)):
        step = nice_step(abs(span), target_steps=8)
        axis.set_major_locator(MultipleLocator(step))
        axis.set_minor_locator(MultipleLocator(step / 5.0))
    ax.tick_params(axis="both", which="major", direction="in")
    ax.tick_params(axis="both", which="minor", direction="in")


def add_cartesian_reference(ax, extent_km, reference_options=None):
    reference_options = reference_options or CartesianReferenceOptions()
    if not reference_options.visible:
        return
    max_extent = max(abs(extent_km[0]), abs(extent_km[1]), abs(extent_km[2]), abs(extent_km[3]))
    ring_spacing_km = reference_options.ring_spacing_km or nice_step(max_extent, target_steps=5)
    theta = np.linspace(0.0, 2.0 * np.pi, 256)
    rings = np.arange(ring_spacing_km, max_extent + 0.5 * ring_spacing_km, ring_spacing_km)
    for radius in rings:
        x0 = radius * np.cos(theta)
        y0 = radius * np.sin(theta)
        ax.plot(
            x0,
            y0,
            color=reference_options.ring_color,
            linewidth=reference_options.ring_linewidth,
            linestyle=reference_options.ring_linestyle,
            zorder=2,
        )
    if rings.size == 0:
        return
    spoke_angles = np.linspace(0.0, np.pi, reference_options.spoke_count, endpoint=False)
    max_radius = rings[-1]
    for angle in spoke_angles:
        ax.plot(
            [-1.0 * max_radius * np.sin(angle), max_radius * np.sin(angle)],
            [-1.0 * max_radius * np.cos(angle), max_radius * np.cos(angle)],
            color=reference_options.spoke_color,
            linewidth=reference_options.spoke_linewidth,
            linestyle=reference_options.spoke_linestyle,
            zorder=2,
        )


def cjk_font_name():
    """Find a local font without changing Matplotlib's global settings."""
    from matplotlib import font_manager

    available = {font.name for font in font_manager.fontManager.ttflist}
    candidates = ("Noto Sans CJK SC", "Noto Sans CJK JP", "Source Han Sans SC",
                  "SimHei", "Microsoft YaHei", "PingFang SC", "WenQuanYi Zen Hei", "Arial Unicode MS")
    return next((name for name in candidates if name in available), None)


def _category_labels(table, labels, title, horizontal):
    """Fit the default class names without modifying custom tick labels."""
    family = cjk_font_name()
    font = {"fontfamily": family} if family else {}
    if not family and title == default_colorbar_label("HCL"):
        title = "Hydrometeor class"
    if labels is not None and tuple(labels) == table.categories:
        if not family:
            if table.levels[0] == 1:
                names = ("Drizzle", "Rain", "Ice", "Dry snow aggr.", "Wet snow", "Vertical ice",
                         "Light graupel", "Dense graupel", "Hail", "Big drops")
                labels = [f"{i} {name}" for i, name in enumerate(names, 1)]
            else:
                labels = ("Light rain", "Heavy rain", "Big drops", "Clear air", "Clutter",
                          "Dry snow", "Wet snow", "Ice", "Graupel", "Unknown")
        if horizontal:
            font["fontsize"] = 8
            labels = [label.replace(" ", "\n").replace("干雪聚合体", "干雪\n聚合体") for label in labels]
    return labels, title, font


def add_colorbar(ax, mappable, style, fig=None):
    if not style.colorbar.visible:
        return None
    fig = fig if fig is not None else ax.figure
    _, _, ticks, ticklabels = build_colormap(style)
    cmap, norm = mappable.cmap, mappable.norm
    horizontal = style.colorbar.orientation == "horizontal"
    category = getattr(getattr(norm, "table", None), "number", None) == 15
    cax = style.colorbar.cax
    if category and getattr(cax, "_pycwr_auto_layout", False):
        # The fixed legacy axes leave room only for numeric ticks. Respect
        # explicit user layouts and Matplotlib's automatic subplot sizing.
        if horizontal:
            ax.set_position([0.08, 0.30, 0.84, 0.60])
            cax.set_position([0.08, 0.18, 0.84, 0.05])
        else:
            ax.set_position([0.08, 0.10, 0.61, 0.82])
            cax.set_position([0.71, 0.10, 0.03, 0.82])
    colorbar = fig.colorbar(
        mappable=mappable,
        ax=ax,
        cax=style.colorbar.cax,
        orientation=style.colorbar.orientation,
        ticks=ticks,
    )
    label, font = style.colorbar.label, {}
    if category:
        ticklabels, label, font = _category_labels(norm.table, ticklabels, label, horizontal)
    if ticklabels is not None and ticks is not None:
        if style.colorbar.orientation == "vertical":
            colorbar.ax.set_yticklabels(ticklabels, **font)
        else:
            colorbar.ax.set_xticklabels(ticklabels, **font)
    if label:
        colorbar.set_label(label, **font)
    folded = getattr(norm, "flags", {}).get(1)
    if folded is not None:
        folded = _active_gate_mask(np.ma.getdata(mappable.get_array()), folded)
    if folded is not None and folded.any() and cmap(cmap.N)[3] > 0:
        # The fold marker is not a measurement or a high-end velocity bin.
        vertical = style.colorbar.orientation == "vertical"
        color = cmap(cmap.N)
        colorbar.ax.text(
            0.5 if vertical else 1.04, 1.02 if vertical else 0.5, "RF",
            transform=colorbar.ax.transAxes, ha="center", va="bottom" if vertical else "center",
            fontsize=8, color="black" if np.mean(color[:3]) > 0.55 else "white",
            bbox={"facecolor": color, "edgecolor": "none", "pad": 2},
        )
    mappable.pycwr_colorbar = colorbar
    return colorbar


def plot_cartesian(
    ax,
    x_m,
    y_m,
    data,
    style,
    fig=None,
    extent_km=None,
    title=None,
    labels=None,
    reference_options=None,
    **kwargs
):
    require_mpl_axes(ax)
    cmap, norm, _, _ = build_colormap(style, data=data)
    mesh_x, mesh_y = pcolormesh_coordinates(as_numpy(x_m) / 1000.0, as_numpy(y_m) / 1000.0, data)
    mesh = ax.pcolormesh(
        mesh_x,
        mesh_y,
        as_numpy(data),
        cmap=cmap,
        norm=norm,
        shading="auto",
        **kwargs
    )
    extent_km = cartesian_extent_from_xy(x_m, y_m, extent_km=extent_km)
    add_cartesian_reference(ax, extent_km, reference_options=reference_options)
    apply_cartesian_axes(ax, extent_km, title=title, labels=labels)
    add_colorbar(ax, mesh, style, fig=fig)
    ax.pycwr_last_mappable = mesh
    return mesh


def _default_map_options(map_options):
    map_options = map_options or MapOptions()
    if map_options.data_crs is None:
        map_options.data_crs = ccrs.PlateCarree() if ccrs is not None else None
    return map_options


def _auto_tick_step(extent):
    lon_span = max(abs(extent[1] - extent[0]), 0.1)
    lat_span = max(abs(extent[3] - extent[2]), 0.1)
    return max(nice_step(max(lon_span, lat_span), target_steps=5), 0.1)


def apply_map_axes(ax, extent, map_options, title=None, *, cmap=None):
    map_options = _default_map_options(map_options)
    data_crs = map_options.data_crs
    extent = normalize_geographic_extent(extent)
    ax.set_extent([extent[0], extent[1], extent[2], extent[3]], crs=data_crs)
    if map_options.add_ocean:
        ax.add_feature(cfeature.OCEAN.with_scale(map_options.feature_scale), zorder=0)
    if map_options.add_land:
        ax.add_feature(
            cfeature.NaturalEarthFeature(
                "physical",
                "land",
                map_options.feature_scale,
                edgecolor="none",
                facecolor="white",
            ),
            zorder=1,
        )
    if map_options.add_lakes:
        ax.add_feature(cfeature.LAKES.with_scale(map_options.feature_scale), zorder=2)
    if map_options.add_rivers:
        ax.add_feature(cfeature.RIVERS.with_scale(map_options.feature_scale), zorder=3)
    if map_options.add_province_outline:
        shp_info = get_cn_shp_info()
        color = getattr(map_options, "province_color", None)
        if color is None:
            # A transparent gate exposes the axes background. Use mid-grey
            # when the two gate masks have opposing backgrounds.
            background = ax.get_facecolor()
            masks = (cmap(np.nan), cmap(-1)) if cmap is not None else (background,)
            dark = [np.mean(c[:3] if c[3] else background[:3]) < 0.5 for c in masks]
            color = "#dddddd" if all(dark) else "#777777" if any(dark) else "black"
        ax.add_feature(
            cfeature.ShapelyFeature(
                shp_info.geometries(),
                data_crs,
                edgecolor=color,
                facecolor="none",
            ),
            linewidth=map_options.province_linewidth,
            linestyle="-",
            zorder=19.5,
            alpha=map_options.province_alpha,
        )
    ax.set_title(title or "", fontsize=14)
    tick_step = map_options.tick_step_degrees or _auto_tick_step(extent)
    meridians = np.arange(math.ceil(extent[0] / tick_step) * tick_step, extent[1] + tick_step * 1e-9, tick_step)
    parallels = np.arange(math.ceil(extent[2] / tick_step) * tick_step, extent[3] + tick_step * 1e-9, tick_step)
    if isinstance(ax.projection, (ccrs.PlateCarree, ccrs.Mercator)):
        ax.set_xticks(meridians, crs=data_crs)
        ax.set_yticks(parallels, crs=data_crs)
        ax.xaxis.set_major_formatter(LongitudeFormatter())
        ax.yaxis.set_major_formatter(LatitudeFormatter())
    else:
        # Non-rectangular projections place geographic labels on gridlines.
        gridliner = ax.gridlines(crs=data_crs, draw_labels=True, xlocs=meridians, ylocs=parallels)
        gridliner.top_labels = False
        gridliner.right_labels = False
    # Setting ticks may expand Matplotlib's view limits; preserve the requested map.
    ax.set_extent([extent[0], extent[1], extent[2], extent[3]], crs=data_crs)


def plot_map(
    ax,
    lon,
    lat,
    data,
    style,
    fig=None,
    extent=None,
    map_options=None,
    **kwargs
):
    require_cartopy_axes(ax)
    map_options = _default_map_options(map_options)
    cmap, norm, _, _ = build_colormap(style, data=data)
    extent = geographic_extent_from_lonlat(lon, lat, extent=extent)
    apply_map_axes(ax, extent, map_options=map_options, cmap=cmap)
    mesh_lon, mesh_lat = pcolormesh_coordinates(lon, lat, data)
    # Province outlines must remain visible above opaque gates and below
    # the section lines drawn by GraphMap.add_lines_map at zorder 20.
    kwargs.setdefault("zorder", 19)
    mesh = ax.pcolormesh(
        mesh_lon,
        mesh_lat,
        as_numpy(data),
        cmap=cmap,
        norm=norm,
        transform=map_options.data_crs,
        shading="auto",
        **kwargs
    )
    add_colorbar(ax, mesh, style, fig=fig)
    ax.pycwr_last_mappable = mesh
    return mesh


def _trim_section_data(mesh_x, mesh_z, section_data):
    mesh_shape = as_numpy(mesh_x).shape
    array = as_numpy(section_data)
    if array.ndim != 2:
        raise ValueError("section data must be 2-D")
    candidates = [array]
    if array.shape[1] > 1:
        candidates.append(array[:, :-1])
    if array.shape[0] > 1:
        candidates.append(array[:-1, :])
    if array.shape[0] > 1 and array.shape[1] > 1:
        candidates.append(array[:-1, :-1])
    for candidate in candidates:
        if candidate.shape == mesh_shape:
            return candidate
        if candidate.shape[0] + 1 == mesh_shape[0] and candidate.shape[1] + 1 == mesh_shape[1]:
            return candidate
    raise ValueError("section mesh and field shapes do not align")


def _sanitize_section_panel(x_coords, z_coords, section_data):
    """Drop non-finite padded rows/columns before plotting a section panel."""
    x_array = as_numpy(x_coords).astype(float)
    z_array = as_numpy(z_coords).astype(float)
    # Keep float32 observations at their original precision for colour breaks.
    section_array = as_numpy(section_data)
    if x_array.shape != section_array.shape or z_array.shape != section_array.shape:
        return x_array, z_array, section_array
    finite = np.isfinite(x_array) & np.isfinite(z_array)
    if not np.any(finite):
        return x_array[:0, :0], z_array[:0, :0], section_array[:0, :0]
    valid_rows = np.any(finite, axis=1)
    valid_cols = np.all(finite[valid_rows, :], axis=0)
    if not np.any(valid_cols):
        valid_cols = np.any(finite[valid_rows, :], axis=0)
    x_array = x_array[valid_rows][:, valid_cols]
    z_array = z_array[valid_rows][:, valid_cols]
    section_array = section_array[valid_rows][:, valid_cols]
    return x_array, z_array, section_array


def section_dataset_to_arrays(section, field_name=None):
    """Normalize a section dataset into plotting arrays."""
    if field_name is None:
        field_name = section.attrs.get("field_name")
    if not field_name or field_name not in section.data_vars:
        raise KeyError("field_name must reference a data variable in the section dataset")
    # A transect follows its starting point. Using the magnitude of (x, y)
    # would fold both sides of the radar onto the same axis.
    along_line = section.attrs.get("section_type") == "section"
    if "distance" in section.coords and (along_line or "distance_ground" not in section):
        mesh_x = np.broadcast_to(as_numpy(section["distance"]), as_numpy(section[field_name]).shape)
    elif "distance_ground" in section:
        mesh_x = as_numpy(section["distance_ground"])
    else:
        raise KeyError("section dataset must provide distance information")
    return mesh_x, as_numpy(section["z"]), as_numpy(section[field_name]), field_name


def _rhi_mesh_coordinates(section, distance, height):
    """Give masked padding finite mesh coordinates without changing the observations."""
    missing = ~np.isfinite(distance) | ~np.isfinite(height)
    if "range" in section:
        missing &= ~np.isfinite(as_numpy(section["range"]))
    if not missing.any() or missing.all():
        return distance, height

    # Matplotlib requires a rectangular mesh, including for masked gates.
    # Continue each shorter beam at its own gate spacing. Copying the longest
    # row's ranges can make the mesh turn back on itself for mixed resolutions.
    distance, height = distance.copy(), height.copy()
    altitude = section.attrs.get("radar_altitude_m")
    if altitude is not None and "range" in section and "elevation" in section:
        ranges = as_numpy(section["range"])
        rows, cols = np.nonzero(missing)
        last = np.isfinite(ranges).sum(axis=1)[rows] - 1
        end = ranges[rows, last]
        step = end - np.where(last > 0, ranges[rows, last - 1], 0.0)
        extrapolated = end + (cols - last) * step
        x, y, z = antenna_to_cartesian_cwr(
            extrapolated, 0.0, as_numpy(section["elevation"])[rows, 0], altitude,
            effective_earth_radius=section.attrs.get("effective_earth_radius_m"),
        )
        distance[missing] = np.hypot(x, y)
        height[missing] = z
    else:
        # Older extracted sections have no projection metadata. Extend the
        # last segment of the coordinate mesh only, leaving field gaps masked.
        for row in np.flatnonzero(missing.any(axis=1)):
            valid = np.flatnonzero(~missing[row])
            if not valid.size:
                continue
            last = valid[-1]
            cols = np.arange(last + 1, distance.shape[1])
            for grid in (distance, height):
                step = grid[row, last] - grid[row, last - 1] if last else 0.0
                grid[row, cols] = grid[row, last] + (cols - last) * step
    return distance, height


def _section_panels(mesh_xy, mesh_z, field_data):
    if hasattr(mesh_xy, "data_vars"):
        dataset_mesh_x, dataset_mesh_z, dataset_field, _ = section_dataset_to_arrays(mesh_xy, field_name=mesh_z)
        return [(dataset_mesh_x, dataset_mesh_z, dataset_field)]
    if isinstance(mesh_xy, (list, tuple)):
        return list(zip(mesh_xy, mesh_z, field_data))
    return [(mesh_xy, mesh_z, field_data)]


def plot_vertical_section(
    ax,
    mesh_xy,
    mesh_z,
    field_data,
    style,
    fig=None,
    height_km=(0.0, 18.0),
    title=None,
    labels=None,
    **kwargs
):
    from .colors import _RadarNorm

    require_mpl_axes(ax)
    section_type = getattr(mesh_xy, "attrs", {}).get("section_type")
    if labels is None:
        xlabel = "Ground distance from radar (km)" if section_type == "rhi" else "Distance from section start (km)"
        labels = (xlabel, "Height (km)")
    last_mesh = None
    height_limit = height_km
    panels = _section_panels(mesh_xy, mesh_z, field_data)
    if not panels:
        raise ValueError("field_data is empty")
    if style.value_range is None and style.norm is None and style.levels is None:
        normalize_style(style, data=np.concatenate([as_numpy(panel[2]).ravel() for panel in panels]))
    cmap, norm, _, _ = build_colormap(style)
    gate_codes = None
    if hasattr(norm, "flags") and hasattr(mesh_xy, "data_vars"):
        if isinstance(norm, _RadarNorm) and mesh_xy.attrs.get("original_container") in ("WSR98D", "CINRAD/SAB"):
            norm.source_float32 = True
        if "gate_code" in mesh_xy.coords:
            gate_codes = as_numpy(mesh_xy.coords["gate_code"])
    flagged = gate_codes is not None or bool(getattr(norm, "flags", {}))
    if height_limit is None:
        max_height = 0.0
        for _, z_coords, section in panels:
            array = as_numpy(section).astype(float)
            if array.size == 0 or (not flagged and np.isnan(array).all()):
                continue
            max_height = max(max_height, float(np.nanmax(as_numpy(z_coords)) / 1000.0))
        headroom = 0.5 if max_height <= 0.0 else max(0.5, max_height * 0.05)
        height_limit = (0.0, max_height + headroom)
    for x_coords, z_coords, section in panels:
        array = as_numpy(section).astype(float)
        if array.size == 0 or (not flagged and np.isnan(array).all()):
            continue
        if section_type == "rhi":
            x_coords, z_coords = _rhi_mesh_coordinates(mesh_xy, x_coords, z_coords)
        panel_x, panel_z, panel_section = _sanitize_section_panel(x_coords, z_coords, section)
        if panel_section.size == 0 or (not flagged and np.isnan(panel_section).all()):
            continue
        trimmed = _trim_section_data(panel_x, panel_z, panel_section)
        if gate_codes is not None:
            codes = gate_codes
            if codes.shape != panel_section.shape:
                _, _, codes = _sanitize_section_panel(x_coords, z_coords, codes)
            codes = _trim_section_data(panel_x, panel_z, codes)
            norm.flags = {code: codes == code for code in (0, 1) if np.any(codes == code)}
        mesh_x, mesh_z_coords = pcolormesh_coordinates(panel_x / 1000.0, panel_z / 1000.0, trimmed)
        last_mesh = ax.pcolormesh(
            mesh_x,
            mesh_z_coords,
            trimmed,
            cmap=cmap,
            norm=norm,
            shading="auto",
            **kwargs
        )
    if last_mesh is None:
        raise ValueError("field_data is empty")
    ax.set_xlabel(labels[0], fontsize=13)
    ax.set_ylabel(labels[1], fontsize=13)
    ax.set_title(title or "", fontsize=15)
    ax.set_ylim(list(height_limit))
    if section_type == "rhi" and "distance_ground" in mesh_xy:
        # The masked continuation must never enlarge the displayed coverage.
        distances = as_numpy(mesh_xy["distance_ground"])
        extent = distances[np.isfinite(distances)].max(initial=0.0)
        if extent > 0.0:
            ax.set_xlim(0.0, extent / 1000.0)
    elif section_type == "section" and "distance" in mesh_xy.coords:
        distance = as_numpy(mesh_xy["distance"])
        if distance.size > 1 and np.isfinite(distance[[0, -1]]).all() and distance[0] != distance[-1]:
            ax.set_xlim(distance[0] / 1000.0, distance[-1] / 1000.0)
    ax.tick_params(axis="both", which="major", labelsize=11, direction="in")
    ax.grid(True, linestyle=":", linewidth=0.7, alpha=0.5)
    add_colorbar(ax, last_mesh, style, fig=fig)
    ax.pycwr_last_mappable = last_mesh
    return last_mesh


def lonlat_section_points(start_xy_km, end_xy_km, distance_from_start_km, radar_lon, radar_lat):
    x_points_km, y_points_km = interpolate_points_along_line(start_xy_km, end_xy_km, distance_from_start_km)
    lon, lat = cartesian_to_geographic_aeqd(
        x_points_km * 1000.0,
        y_points_km * 1000.0,
        lon_0=radar_lon,
        lat_0=radar_lat,
    )
    return lon, lat


def geographic_line_to_cartesian(start_lonlat, end_lonlat, radar_lon, radar_lat):
    start_x, start_y = geographic_to_cartesian_aeqd(
        lat=start_lonlat[1],
        lon=start_lonlat[0],
        lat_0=radar_lat,
        lon_0=radar_lon,
    )
    end_x, end_y = geographic_to_cartesian_aeqd(
        lat=end_lonlat[1],
        lon=end_lonlat[0],
        lat_0=radar_lat,
        lon_0=radar_lon,
    )
    return (
        (float(np.asarray(start_x).item()), float(np.asarray(start_y).item())),
        (float(np.asarray(end_x).item()), float(np.asarray(end_y).item())),
    )


def interpolate_points_along_line(start_points, end_points, distance_from_start):
    start_x, start_y = start_points
    end_x, end_y = end_points
    distance_from_start = as_numpy(distance_from_start)
    line_length = np.sqrt((start_x - end_x) ** 2 + (start_y - end_y) ** 2)
    if not np.isfinite(line_length) or line_length == 0.0:
        raise ValueError("start_points and end_points must be distinct finite points")
    return (
        distance_from_start / line_length * (end_x - start_x) + start_x,
        distance_from_start / line_length * (end_y - start_y) + start_y,
    )
