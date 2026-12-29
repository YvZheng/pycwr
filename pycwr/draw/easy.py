from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt

from .RadarPlot import Graph, GraphMap
from ._plot_core import (
    _rhi_plot_data, color_options,
    ccrs, default_section_title, default_sweep_title as default_sweep_title,
    plot_vertical_section, resolve_field_style,
)


@dataclass
class EasyPlotResult:
    fig: object
    ax: object
    artist: object


def _finalize_plot(fig, ax, artist, show=False, save=None, dpi=150, transparent=None):
    if save is not None:
        save_path = Path(save)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=dpi, bbox_inches="tight", transparent=transparent)
    if show:
        plt.show()
    return EasyPlotResult(fig=fig, ax=ax, artist=artist)


@contextmanager
def _plot_axes(ax, figsize, projection=None):
    """Close a failed figure only when we created it."""
    if ax is not None:
        yield ax.figure, ax
        return
    fig = plt.figure(figsize=figsize)
    try:
        yield fig, fig.add_subplot(111, projection=projection)
    except BaseException:
        plt.close(fig)
        raise


def plot_ppi(
    radar,
    field="dBZ",
    sweep=0,
    ax=None,
    figsize=(8, 8),
    show=False,
    save=None,
    title=None,
    *,
    transparent=None,
    **kwargs
):
    """Draw a Cartesian PPI with discrete radar colours.

    Missing and low-signal gates default to white. Set missing_color
    and under_color independently, e.g. to "transparent" or "black". Use
    reflectivity_mode="clear_air" for weak echoes. Set transparent=True
    for a transparent figure background when saving.
    """
    if hasattr(radar, "_require_altitude"):
        radar._require_altitude()
    with _plot_axes(ax, figsize) as (fig, ax):
        artist = Graph(radar).plot_ppi(ax, sweep, field, title=title, **kwargs)
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot_ppi_map(
    radar,
    field="dBZ",
    sweep=0,
    ax=None,
    figsize=(8, 8),
    projection=None,
    data_crs=None,
    show=False,
    save=None,
    title=None,
    *,
    transparent=None,
    extent=None,
    **kwargs
):
    """Plot a PPI with optional (west, east, south, north) limits in degrees."""
    from ..io.util import _require_site_coordinates

    _require_site_coordinates(radar)
    projection = projection or (ccrs.PlateCarree() if ccrs is not None else None)
    with _plot_axes(ax, figsize, projection) as (fig, ax):
        transform = data_crs or (ccrs.PlateCarree() if ccrs is not None else None)
        GraphMap(radar, transform).plot_ppi_map(ax, sweep, field, title=title, extent=extent, **kwargs)
        artist = getattr(ax, "pycwr_last_mappable", None)
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot_section(
    radar,
    start=(-50.0, 0.0),
    end=(50.0, 0.0),
    field="dBZ",
    ax=None,
    figsize=(10, 5),
    show=False,
    save=None,
    title=None,
    point_units="km",
    *,
    transparent=None,
    interpolation="linear",
    sample_spacing=None,
    **kwargs
):
    """Plot a Cartesian section. Sample spacing is in metres regardless of point_units."""
    with _plot_axes(ax, figsize) as (fig, ax):
        artist = Graph(radar).plot_vcs(
            ax,
            start,
            end,
            field,
            title=title,
            interpolation=interpolation,
            sample_spacing=sample_spacing,
            point_units=point_units,
            **kwargs
        )
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot_section_lonlat(
    radar,
    start_lonlat,
    end_lonlat,
    field="dBZ",
    ax=None,
    figsize=(10, 5),
    show=False,
    save=None,
    title=None,
    *,
    transparent=None,
    interpolation="linear",
    sample_spacing=None,
    **kwargs
):
    """Plot a geographic section with optional sample spacing in metres."""
    with _plot_axes(ax, figsize) as (fig, ax):
        artist = GraphMap(radar, ccrs.PlateCarree() if ccrs is not None else None).plot_vcs_map(
            ax,
            start_lonlat,
            end_lonlat,
            field,
            title=title,
            interpolation=interpolation,
            sample_spacing=sample_spacing,
            **kwargs
        )
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot_rhi(
    radar,
    azimuth=None,
    field="dBZ",
    ax=None,
    figsize=(10, 5),
    show=False,
    save=None,
    title=None,
    range_mode=None,
    *,
    transparent=None,
    **kwargs
):
    """Beginner-friendly RHI-style vertical plot at a target azimuth."""
    min_max = kwargs.pop("min_max", None)
    cmap = kwargs.pop("cmap", None)
    cmap_bins = kwargs.pop("cmap_bins", None)
    cbar = kwargs.pop("cbar", True)
    orientation = kwargs.pop("orientation", "vertical")
    cbar_ticks = kwargs.pop("cbar_ticks", None)
    cbar_ticklabels = kwargs.pop("cbar_ticklabels", None)
    clabel = kwargs.pop("clabel", None)
    continuously = kwargs.pop("continuously", False)
    height_km = kwargs.pop("height_km", None)
    labels = kwargs.pop("labels", None)
    section, sweep, field_data, field_key = _rhi_plot_data(radar, azimuth, field, range_mode)
    style = resolve_field_style(
        radar,
        sweep,
        field_key,
        field_data,
        value_range=min_max,
        cmap=cmap,
        bins=cmap_bins,
        continuous=continuously,
        colorbar_visible=cbar,
        colorbar_orientation=orientation,
        colorbar_ticks=cbar_ticks,
        colorbar_ticklabels=cbar_ticklabels,
        colorbar_label=clabel,
        **color_options(kwargs),
    )
    with _plot_axes(ax, figsize) as (fig, ax):
        artist = plot_vertical_section(
            ax,
            section,
            None,
            None,
            style,
            fig=fig,
            height_km=height_km,
            title=default_section_title(radar, section) if title is None else title,
            labels=labels,
            **kwargs
        )
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def _wind_options(field, options):
    """Select the velocity for a new retrieval, leaving supplied products alone."""
    if field is None or options.get("retrieval") is not None or options.get("profile") is not None:
        return options
    if field not in ("V", "Vc", "velocity", "corrected_velocity"):
        raise ValueError("Wind plots require a velocity field. Use field_name for a custom velocity field.")
    if options.get("field_name") not in (None, field):
        raise ValueError("field and field_name must specify the same velocity field.")
    options["field_name"] = field
    return options


def plot_wind_profile(
    radar_or_profile,
    ax=None,
    figsize=(6, 8),
    show=False,
    save=None,
    title=None,
    *,
    transparent=None,
    field=None,
    **kwargs
):
    """Plot a profile or retrieve one from a selected velocity field (V or Vc)."""
    with _plot_axes(ax, figsize) as (fig, ax):
        if hasattr(radar_or_profile, "retrieve_vwp"):
            artist = Graph(radar_or_profile).plot_wind_profile(
                ax, title=title, **_wind_options(field, kwargs)
            )
        else:
            artist = Graph(None).plot_wind_profile(ax, profile=radar_or_profile, title=title, **kwargs)
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot_vvp(
    radar_or_retrieval,
    sweep=None,
    ax=None,
    figsize=(8, 8),
    show=False,
    save=None,
    title=None,
    *,
    transparent=None,
    field=None,
    **kwargs
):
    """Plot VVP winds or retrieve them from a velocity field (V or Vc).

    A new retrieval defaults to sweep 0. For a supplied retrieval, a radar
    background follows its sweep metadata unless explicitly overridden.
    """
    with _plot_axes(ax, figsize) as (fig, ax):
        if hasattr(radar_or_retrieval, "retrieve_vvp"):
            artist = Graph(radar_or_retrieval).plot_vvp(
                ax, sweep=sweep, title=title, **_wind_options(field, kwargs)
            )
        else:
            artist = Graph(None).plot_vvp(ax, sweep=sweep, retrieval=radar_or_retrieval, title=title, **kwargs)
        return _finalize_plot(fig, ax, artist, show=show, save=save, transparent=transparent)


def plot(
    radar,
    kind="ppi",
    field="dBZ",
    sweep=None,
    show=False,
    save=None,
    **kwargs
):
    """Single beginner entry point.

    Select a PPI, map, section, RHI, wind profile or VVP display. For wind
    retrievals the default field selects velocity automatically. Use V or Vc
    for an explicit choice, or field_name for a custom radial velocity field.
    """
    if kind in ("vvp", "wind_profile") and field != "dBZ":
        kwargs["field"] = field
    if sweep is None and kind in ("ppi", "ppi_map"):
        sweep = 0
    if kind == "ppi":
        return plot_ppi(radar, field=field, sweep=sweep, show=show, save=save, **kwargs)
    if kind == "ppi_map":
        return plot_ppi_map(radar, field=field, sweep=sweep, show=show, save=save, **kwargs)
    if kind == "section":
        return plot_section(radar, field=field, show=show, save=save, **kwargs)
    if kind == "section_lonlat":
        return plot_section_lonlat(radar, field=field, show=show, save=save, **kwargs)
    if kind == "rhi":
        return plot_rhi(radar, field=field, show=show, save=save, **kwargs)
    if kind == "wind_profile":
        return plot_wind_profile(radar, show=show, save=save, **kwargs)
    if kind == "vvp":
        return plot_vvp(radar, sweep=sweep, show=show, save=save, **kwargs)
    raise ValueError("unsupported kind: %s" % kind)


class EasyRadarPlotter(object):
    """Small wrapper for users who want `plotter.ppi()` style calls."""

    def __init__(self, radar):
        self.radar = radar

    def ppi(self, **kwargs):
        return plot_ppi(self.radar, **kwargs)

    def ppi_map(self, **kwargs):
        return plot_ppi_map(self.radar, **kwargs)

    def section(self, **kwargs):
        return plot_section(self.radar, **kwargs)

    def section_lonlat(self, **kwargs):
        return plot_section_lonlat(self.radar, **kwargs)

    def rhi(self, **kwargs):
        return plot_rhi(self.radar, **kwargs)

    def wind_profile(self, **kwargs):
        return plot_wind_profile(self.radar, **kwargs)

    def vvp(self, **kwargs):
        return plot_vvp(self.radar, **kwargs)

    def quicklook(self, **kwargs):
        return plot(self.radar, **kwargs)
