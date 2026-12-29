"""Discrete QX/T 836—2026 scales for plots and standalone arrays."""
from copy import copy
from dataclasses import dataclass

import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize, PowerNorm, to_rgba

from ..configure._color_tables import NAME_MAP, TABLES
from ..configure.default_config import HYDROMETEOR_CLASS_COLORS, HYDROMETEOR_CLASS_SHORT_LABELS_ZH


# Section 6 calls for a scale centred on zero. Printed table 3 repeats
# the nonnegative spectrum width intervals. Use the signed operational
# speed breaks with RGB values indexed by the printed table 3 grades.
_SPEED_BREAKS = (1, 5, 10, 15, 20, 27)
_NEGATIVE = tuple(-v for v in reversed(_SPEED_BREAKS))
# The operational legend has two grey swatches, meeting at the 0 tick.
# Both endpoints of [-1, 1] are neutral. RF is independent of speed.
_VELOCITY_GRADES = (3, 4, 5, 6, 7, 8, 2, 2, 16, 13, 12, 11, 10, 9)
_VELOCITY_COLORS = tuple(TABLES["velocity"].colors[grade - 2] for grade in _VELOCITY_GRADES)


def _rgba(color):
    return to_rgba("none" if isinstance(color, str) and color.lower() == "transparent" else color)


def _with_extremes(cmap, *, bad, under=None, over=None):
    """Set special colours on a copy, including on Matplotlib 3.3."""
    if hasattr(cmap, "with_extremes"):
        return cmap.with_extremes(bad=bad, under=under, over=over)
    result = copy(cmap)
    result.set_bad(bad)
    if under is not None:
        result.set_under(under)
    if over is not None:
        result.set_over(over)
    return result


class _RadarColormap(ListedColormap):
    """Keep transparent gate colours transparent when an overlay sets alpha."""

    def __call__(self, X, alpha=None, bytes=False):
        # Matplotlib replaces even the alpha of an invisible 'under' colour.
        # Compose opacity once after lookup, including array-valued mesh alpha.
        colors = super().__call__(X, bytes=bytes)
        if alpha is None:
            return colors
        rgba = np.asarray(colors)
        opacity = np.clip(alpha, 0, 1)
        if np.shape(opacity) not in ((), rgba.shape[:-1]):
            raise ValueError("alpha must be scalar or match the shape of the observations")
        channel = rgba[..., 3]
        np.multiply(channel, opacity, out=channel, casting="unsafe")
        return tuple(rgba) if rgba.ndim == 1 else rgba


class _RadarNorm(BoundaryNorm):
    """Classify left-closed intervals without interpolating the input data."""

    def __init__(self, table, *, signed=False):
        self.table = table
        self.signed = signed
        self.flags = {}
        self.source_float32 = False
        levels = np.asarray(table.levels, dtype=float)
        if signed:
            # The outermost colours extend beyond these finite display edges.
            boundaries = (-30, *_NEGATIVE, 0, *_SPEED_BREAKS, 30)
        elif table.categories:
            boundaries = np.append(levels - 0.5, levels[-1] + 0.5)
        else:
            # Colorbars require a finite edge. Only table 12 has an actual
            # upper limit. All other last colours extend indefinitely.
            stop = table.stop if table.stop is not None else 2 * levels[-1] - levels[-2]
            boundaries = np.append(levels, stop)
        super().__init__(boundaries, len(levels), clip=False)

    def __call__(self, value, clip=None):
        values = np.asanyarray(value)
        raw = np.ma.getdata(values)
        invalid = np.logical_or(~np.isfinite(raw), np.ma.getmask(values))
        if self.signed:
            # Avoid overflow on abs(minimum signed integer), e.g. int8(-128).
            speed = np.abs(raw.astype(float) if raw.dtype.kind == "i" else raw)
            bins = np.searchsorted(_SPEED_BREAKS[1:], speed, side="right").astype(np.int16)
            bins += speed > _SPEED_BREAKS[0]
            indices = self.Ncmap // 2 + np.where(raw < 0, -1 - bins, bins)
        else:
            edges = self.boundaries[:-1]
            if raw.dtype == np.float32:
                edges = edges.astype(np.float32)
            indices = np.searchsorted(edges, raw, side="right").astype(np.int16) - 1
            if self.source_float32 and raw.dtype == np.float64:
                # Decoded float32 gates are promoted to float64. Correct only
                # an exact, rounded-down boundary (e.g. 0.7f). Edits made at
                # double precision must still use the true printed edges.
                rounded = self.boundaries.astype(np.float32)
                indices += (indices < self.Ncmap - 1) & (raw == rounded[indices + 1])
            if self.table.number == 3 and np.any((raw < 0) & ~invalid):
                raise ValueError("Table 3 has no negative velocities. Use velocity_mode='signed'.")
        if self.table.stop is not None:
            invalid |= (raw < edges[0]) | (raw >= self.table.stop)
        if self.table.categories:
            # Only the printed HCL grade 1 denotes low signal. Other unknown
            # class IDs must not look like a genuine low-signal observation.
            low = 1 if self.table.number == 15 and self.table.levels[0] == 2 else self.table.levels[0]
            invalid |= (raw < low) | (raw >= self.boundaries[-1]) | (raw != np.floor(raw))
        return _gate_indices(raw, indices, invalid, self.flags, self.Ncmap)


def _active_gate_mask(raw, mask):
    """Ignore source flags on gates that now contain a measurement."""
    if mask.shape != raw.shape:
        # Older Matplotlib versions flatten QuadMesh arrays.
        if raw.ndim != 1 or mask.size != raw.size:
            return None
        mask = mask.ravel()
    return mask & np.isnan(raw)


def _gate_indices(raw, indices, invalid, flags, over):
    """Use the under/over slots for source flags on this particular mesh."""
    for code, mask in flags.items():
        active = _active_gate_mask(raw, mask)
        if active is None:
            continue
        indices = np.where(active, -1 if code == 0 else over, indices)
        invalid = invalid & ~active
    result = np.ma.array(indices, mask=invalid, copy=False)
    return result[()] if raw.ndim == 0 else result


class _GateFlags:
    """Preserve the original numeric normalization of a custom palette."""

    def __call__(self, value, clip=None):
        result = super().__call__(value, clip)
        if not getattr(self, "flags", None) or np.ndim(value) == 0:
            return result
        over = getattr(self, "Ncmap", 2.)
        return _gate_indices(np.ma.getdata(value), np.ma.getdata(result),
                             np.ma.getmask(result), self.flags, over)


class _GateNormalize(_GateFlags, Normalize):
    pass


class _GateBoundaryNorm(_GateFlags, BoundaryNorm):
    pass


class _GatePowerNorm(_GateFlags, PowerNorm):
    pass


@dataclass(frozen=True)
class ColorScale:
    """A fresh, independently configurable Matplotlib colour scale."""

    name: str
    table_number: int
    units: str
    levels: tuple
    colors: tuple
    ticks: tuple
    ticklabels: tuple
    cmap: ListedColormap
    norm: BoundaryNorm

    def rgba(self, values, *, below_threshold=None, range_folded=None, bytes=False):
        """Map observations to RGBA. Source flags apply only to NaN gates."""
        rgba = self.cmap(self.norm(values), bytes=bytes)
        if below_threshold is None and range_folded is None:
            return rgba
        rgba = np.asarray(rgba)
        missing = np.isnan(np.ma.getdata(values))
        for flags, index in ((below_threshold, -1), (range_folded, self.cmap.N)):
            if flags is not None:
                if np.shape(flags) != np.shape(values):
                    raise ValueError("gate masks must match the shape of values")
                rgba[np.asarray(flags, dtype=bool) & missing] = self.cmap(index, bytes=bytes)
        return tuple(rgba) if rgba.ndim == 1 else rgba


def get_color_scale(field, *, reflectivity_mode="precipitation", missing_color="white",
                    under_color="white", folded_color="#7c007c", velocity_mode="signed",
                    hcl_mode="pycwr", units=None):
    """Return the QX/T 836—2026 scale for a radar field or product code.

    Use the returned cmap and norm together. Each call has independent
    missing, low-signal and folded colours. Missing and low-signal gates
    default to white. Set both to "black" for the printed first level or
    "transparent" to leave the background visible.

    Reflectivity supports "precipitation" and "clear_air". Table 3 omits
    negative velocities, so "signed" uses pycwr's symmetric inbound green,
    near-zero grey and outbound red scale. The closed interval [-1, 1] m/s
    uses table 3 grey (224, 224, 224), distinct from missing and RF gates.
    Levels are representative values. Ticks show the speed breaks.
    "table" accepts only the printed domain. Table 15 can use pycwr HID
    IDs ("pycwr") or the printed level numbers ("table").
    ET defaults to km and CS to units of 10^-4 s^-1. Use units="m" or
    units="s^-1" for metre heights or SI shear, respectively.
    """
    name = NAME_MAP.get(str(field).casefold())
    if name is None:
        raise KeyError(f"No QX/T 836 colour scale for {field!r}")
    if reflectivity_mode not in ("precipitation", "clear_air"):
        raise ValueError("reflectivity_mode must be 'precipitation' or 'clear_air'")
    if velocity_mode not in ("signed", "table") or hcl_mode not in ("pycwr", "table"):
        raise ValueError("velocity_mode must be 'signed' or 'table', hcl_mode must be 'pycwr' or 'table'")
    if name == "reflectivity" and reflectivity_mode == "clear_air":
        name = "clear_air"
    table = TABLES[name]
    signed = name == "velocity" and velocity_mode == "signed"
    if signed:
        table = table._replace(levels=(*_NEGATIVE[:-1], -2, -0.5, 0.5, 2, *_SPEED_BREAKS[1:]), colors=_VELOCITY_COLORS)
    if name == "hcl" and hcl_mode == "pycwr":
        table = table._replace(levels=tuple(range(1, 11)), categories=HYDROMETEOR_CLASS_SHORT_LABELS_ZH,
                               colors=HYDROMETEOR_CLASS_COLORS)
    if units is not None and units != table.units:
        if name == "echo_top" and units in ("m", "meters", "metres"):
            table = table._replace(levels=tuple(v * 1000 for v in table.levels), units="m")
        elif name == "shear" and units in ("s^-1", "s⁻¹", "1/s", "s-1"):
            table = table._replace(levels=tuple(v / 10000 for v in table.levels), units="s⁻¹")
        else:
            raise ValueError(f"Unsupported units for {field}: {units!r}")
    cmap = _with_extremes(
        _RadarColormap(table.colors, name="pycwr_" + name),
        bad=_rgba(missing_color), under=_rgba(under_color), over=_rgba(folded_color),
    )
    norm = _RadarNorm(table, signed=signed)
    ticks = table.levels
    if signed:
        ticks = (*_NEGATIVE, 0, *_SPEED_BREAKS)
        labels = tuple(f"{v:g}" for v in ticks)
        labels = ("≤" + labels[0], *labels[1:-1], "≥" + labels[-1])
    elif table.categories:
        labels = table.categories
    else:
        labels = tuple(f"{v:g}" for v in ticks)
        if table.stop is not None:
            ticks += (table.stop,)
            labels += (f"{table.stop:g}",)
        else:
            labels = (*labels[:-1], "≥" + labels[-1])
    return ColorScale(name, table.number, table.units, table.levels, table.colors,
                      ticks, labels, cmap, norm)
