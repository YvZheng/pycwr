# -*- coding: utf-8 -*-
"""Shared radar scales and optional contrast presets for the viewer."""

from dataclasses import dataclass

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

from ..configure._color_tables import NAME_MAP
from ..configure.default_config import (
    HYDROMETEOR_CLASS_COLORS as HYDROMETEOR_CLASS_COLORS,
    HYDROMETEOR_CLASS_SHORT_LABELS_ZH as HYDROMETEOR_CLASS_SHORT_LABELS_ZH,
)
from ..draw.colors import _GatePowerNorm, get_color_scale
from ..draw._plot_core import (ColorbarOptions, PlotStyle, custom_gate_colors, default_colorbar_label,
                               resolve_field_style)


SPECIAL_COLORS = {
    "Text1": "#ffffff",
    "Text2": "#ffffff",
    "Axis": "#c0c0c0",
    "Ring": "#ffa07a",
    "Symbol": "#ffffff",
    "SymbolUT": "#0000ff",
    "Background1": "#000000",
    "Background2": "#000000",
    "Wind": "#ffffff",
    "WindUT": "#0000ff",
    "RF": "#7c007c",
    "ND": "#ffffff",
}


@dataclass(frozen=True)
class FieldPalette:
    levels: tuple
    labels: tuple
    colors: tuple

    def boundaries(self):
        levels = np.asarray(self.levels, dtype=float)
        if levels.size == 1:
            return np.array([levels[0] - 0.5, levels[0] + 0.5], dtype=float)
        step = levels[-1] - levels[-2]
        if step == 0:
            step = 1.0
        return np.concatenate([levels, [levels[-1] + step]])

    def discrete_cmap(self, field_name):
        return ListedColormap(list(self.colors), name="pycwr_web_%s" % field_name)

    def continuous_cmap(self, field_name):
        return LinearSegmentedColormap.from_list("pycwr_web_linear_%s" % field_name, list(self.colors))


def _field_palette(field_name):
    scale = get_color_scale(field_name)
    labels = scale.ticklabels if len(scale.levels) == len(scale.ticklabels) else tuple(
        f"{v:g}" for v in scale.levels
    )
    return FieldPalette(scale.levels, labels, scale.colors)


# Preserve the viewer's continuous/custom API. The standard discrete path
# below uses the same gate classifications and exact boundaries as Python.
PALETTES = {
    key: _field_palette(key)
    for key in ("dBZ", "dBT", "V", "W", "RR", "ZDR", "LDR", "CC", "PhiDP", "KDP", "HCL",
                "Zc", "Vc", "Wc", "KDPc", "ZDRc", "ET", "VIL", "CR", "CS", "VWP")
}
PALETTES.update({
    "SNRH": FieldPalette(
        levels=(-5, 0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65),
        labels=("-5", "0", "5", "10", "15", "20", "25", "30", "35", "40", "45", "50", "55", "60", "65"),
        colors=(
            "#00aca4", "#c0c0fe", "#7a72ee", "#1e26d0", "#a6fca8",
            "#00ea00", "#10921a", "#fcf464", "#c8c802", "#8c8c00",
            "#feacac", "#fe6454", "#ee0230", "#d48efe", "#aa24fa",
        ),
    ),
    "SNRV": FieldPalette(
        levels=(-5, 0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65),
        labels=("-5", "0", "5", "10", "15", "20", "25", "30", "35", "40", "45", "50", "55", "60", "65"),
        colors=(
            "#00aca4", "#c0c0fe", "#7a72ee", "#1e26d0", "#a6fca8",
            "#00ea00", "#10921a", "#fcf464", "#c8c802", "#8c8c00",
            "#feacac", "#fe6454", "#ee0230", "#d48efe", "#aa24fa",
        ),
    ),
    "SQI": FieldPalette(
        levels=(0, 0.06, 0.13, 0.19, 0.25, 0.31, 0.38, 0.44, 0.5, 0.56, 0.62, 0.69, 0.75, 0.81, 0.87, 0.94),
        labels=("0", "0.06", "0.13", "0.19", "0.25", "0.31", "0.38", "0.44", "0.5", "0.56", "0.62", "0.69", "0.75", "0.81", "0.87", "0.94"),
        colors=(
            "#003cff", "#00efef", "#00babf", "#00837d", "#008938", "#00b729",
            "#00da0d", "#00ff00", "#ffff3b", "#fff000", "#ffc600", "#ffa500",
            "#ff7200", "#ff1f00", "#c10000", "#d400aa",
        ),
    ),
})


def get_palette(field_name):
    palette = PALETTES.get(field_name)
    if palette is None and str(field_name).casefold() in NAME_MAP:
        return _field_palette(field_name)
    return palette


def _finite_values(field_data):
    values = np.asarray(getattr(field_data, "values", field_data), dtype=float)
    finite = values[np.isfinite(values)]
    return finite


def _bounded_range(raw_range, lower, upper):
    vmin = max(float(raw_range[0]), float(lower))
    vmax = min(float(raw_range[1]), float(upper))
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmin >= vmax:
        return float(lower), float(upper)
    return vmin, vmax


def _percentile_range(field_data, low, high, fallback):
    finite = _finite_values(field_data)
    if finite.size == 0:
        return fallback
    vmin = float(np.nanpercentile(finite, low))
    vmax = float(np.nanpercentile(finite, high))
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmin >= vmax:
        return fallback
    return vmin, vmax


def _preset_range(field_key, field_data, palette, preset):
    palette_range = None
    if palette is not None:
        palette_range = (float(palette.levels[0]), float(palette.levels[-1]))
    if preset == "weak_echo":
        if field_key in ("dBZ", "dBT", "SNRH", "SNRV"):
            return _bounded_range((-5.0, 30.0), *(palette_range or (-5.0, 30.0)))
        if field_key == "RR":
            return _bounded_range((0.05, 50.0), *(palette_range or (0.05, 50.0)))
    detail_range = _percentile_range(field_data, 1.0, 99.0, palette_range or (0.0, 1.0))
    if palette_range is None:
        return detail_range
    return _bounded_range(detail_range, *palette_range)


def build_web_style(
    radar,
    sweep,
    field_key,
    field_data,
    *,
    continuous=False,
    preset="standard",
    clabel=None,
    colorbar_visible=True,
    colorbar_orientation="vertical",
    range_mode=None,
    source_gates=False,
    **color_options,
):
    palette = get_palette(field_key)
    preset = (preset or "standard").strip().lower()
    if preset not in ("standard", "fine_detail", "weak_echo"):
        preset = "standard"
    if str(field_key).casefold() in NAME_MAP:
        # Percentile stretching can move the zero of a velocity palette
        # or even colour negative velocities as outbound.
        if ((preset == "standard" and not continuous)
                or NAME_MAP[field_key.casefold()] in ("hcl", "velocity")):
            return resolve_field_style(
                radar, sweep, field_key, field_data, colorbar_visible=colorbar_visible,
                colorbar_orientation=colorbar_orientation, colorbar_label=clabel,
                source_gates=source_gates, range_mode=range_mode, **color_options,
            )
        if NAME_MAP[field_key.casefold()] == "reflectivity" and (
                preset == "weak_echo" or color_options.get("reflectivity_mode") == "clear_air"):
            palette = _field_palette("clear_air")
    if palette is None:
        limits = _preset_range(field_key, field_data, None, preset) if preset != "standard" else None
        style = resolve_field_style(
            radar, sweep, field_key, field_data, value_range=limits,
            continuous=continuous or preset != "standard", colorbar_visible=colorbar_visible,
            colorbar_orientation=colorbar_orientation, colorbar_label=clabel,
            source_gates=source_gates, range_mode=range_mode, **color_options,
        )
    else:
        limits = _preset_range(field_key, field_data, palette, preset) if preset != "standard" else (
            float(palette.levels[0]), float(palette.levels[-1]))
        continuous = continuous or preset != "standard"
        style = PlotStyle(
            cmap=palette.continuous_cmap(field_key) if continuous else palette.discrete_cmap(field_key),
            value_range=limits, continuous=continuous,
            levels=None if continuous else palette.boundaries(),
            colorbar=ColorbarOptions(
                visible=colorbar_visible, orientation=colorbar_orientation,
                label=clabel or default_colorbar_label(field_key),
                ticks=list(palette.levels), ticklabels=list(palette.labels),
            ),
        )
        custom_gate_colors(style, radar, sweep, field_key, field_data, range_mode, source_gates, color_options)
    if preset != "standard":
        gamma = 0.82 if preset == "fine_detail" else 0.72
        style.norm = _GatePowerNorm(gamma, *limits, clip=True)
    return style
