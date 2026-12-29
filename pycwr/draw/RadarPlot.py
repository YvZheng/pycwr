from dataclasses import replace
import warnings

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

# Historical module-level imports used by older plotting scripts.
from ..configure.default_config import (
    CINRAD_COLORMAP as CINRAD_COLORMAP,
    CINRAD_field_bins as CINRAD_field_bins,
    CINRAD_field_mapping as CINRAD_field_mapping,
    CINRAD_field_normvar as CINRAD_field_normvar,
)
from ..core.transforms import antenna_vectors_to_cartesian, cartesian_to_geographic_aeqd
from ._plot_core import (
    add_colorbar,
    array_field_name,
    custom_gate_colors,
    build_colormap,
    color_options,
    CartesianReferenceOptions,
    ColorbarOptions,
    MapOptions,
    PlotStyle,
    add_cartesian_reference,
    as_numpy,
    as_scalar,
    default_colorbar_label as default_colorbar_label,
    default_section_title,
    default_sweep_title,
    geographic_line_to_cartesian,
    lonlat_section_points,
    plot_cartesian,
    plot_map,
    plot_vertical_section,
    require_cartopy_axes,
    require_mpl_axes,
    resolve_field_data,
    resolve_field_style,
)


def _require_mpl_axes(ax):
    require_mpl_axes(ax)


def _require_cartopy_axes(ax):
    require_cartopy_axes(ax)


def _section_options(interpolation, sample_spacing):
    # Older radar objects may implement only the original extraction signature.
    options = {}
    if interpolation != "linear":
        options["interpolation"] = interpolation
    if sample_spacing is not None:
        options["sample_spacing"] = sample_spacing
    return options


def _map_extent(extend, extent):
    if extend is not None and extent is not None:
        raise ValueError("Specify only one of extent and extend.")
    return extent if extent is not None else extend


def _vvp_background_sweep(retrieval, sweep, count):
    """Match a radar background to its VVP retrieval unless explicitly overridden."""
    source = getattr(retrieval, "attrs", {}).get("sweep")
    if isinstance(source, (int, np.integer)) and not isinstance(source, bool) and -count <= source < count:
        if sweep is None:
            return int(source)
        if isinstance(sweep, (int, np.integer)) and int(sweep) % count != int(source) % count:
            warnings.warn(
                f"VVP retrieval uses sweep {source}. The requested background uses sweep {sweep}.",
                UserWarning, stacklevel=3,
            )
    elif sweep is None:
        warnings.warn(
            "Cannot verify the VVP retrieval sweep. Using sweep 0 for the background. "
            "Set sweep explicitly to select a background.",
            UserWarning, stacklevel=3,
        )
        return 0
    return sweep


def _vvp_background(ax, field, style, max_range_km, alpha):
    """Keep missing markers behind measurements in the VVP scatter plot."""
    x = np.asarray(field["x"].values, dtype=float) / 1000.0
    y = np.asarray(field["y"].values, dtype=float) / 1000.0
    data = np.asarray(field.values)
    cmap, norm, _, _ = build_colormap(style, data=field)
    valid = np.isfinite(x) & np.isfinite(y)
    if max_range_km is not None:
        valid &= np.hypot(x, y) <= float(max_range_km)
    flags = getattr(norm, "flags", {})
    # Adjacent markers often overlap. Draw the background first, then
    # folds and finally observations, preserving acquisition order per group.
    observed = np.isfinite(data)
    if getattr(norm, "table", None) is not None:
        observed &= np.ma.filled(norm(data), -1) >= 0
    folded = ~observed & flags[1] if 1 in flags else False
    points = np.concatenate((
        np.flatnonzero(valid & ~(observed | folded)),
        np.flatnonzero(valid & folded),
        np.flatnonzero(valid & observed),
    ))
    if flags:
        norm.flags = {code: mask.ravel()[points] for code, mask in flags.items()}
    return ax.scatter(x.ravel()[points], y.ravel()[points], c=data.ravel()[points],
                      s=8, cmap=cmap, norm=norm, linewidths=0.0, alpha=alpha, plotnonfinite=True)


class Graph(object):
    """Recommended Cartesian plotting interface with unit-explicit options."""

    def __init__(self, NRadar):
        self.Radar = NRadar

    def _field_style(
        self,
        sweep_num,
        field_name,
        field_data,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        continuously=False,
        **options,
    ):
        return resolve_field_style(
            self.Radar,
            sweep_num,
            field_name,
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
            **options,
        )

    def plot_ppi(
        self,
        ax,
        sweep_num,
        field_name,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        extent_km=None,
        labels=None,
        reference_options=None,
        continuously=False,
        **kwargs
    ):
        _require_mpl_axes(ax)
        field, field_key = resolve_field_data(self.Radar, sweep_num, field_name, range_mode=range_mode)
        style = self._field_style(
            sweep_num,
            field_key,
            field,
            cmap=cmap,
            min_max=min_max,
            cmap_bins=cmap_bins,
            cbar=cbar,
            orientation=orientation,
            cbar_ticks=cbar_ticks,
            cbar_ticklabels=cbar_ticklabels,
            clabel=clabel,
            continuously=continuously,
            source_gates=True, range_mode=range_mode, **color_options(kwargs),
        )
        if title is None:
            title = default_sweep_title(self.Radar, sweep_num)
        return plot_cartesian(
            ax,
            field.x,
            field.y,
            field,
            style,
            fig=ax.figure,
            extent_km=extent_km,
            title=title,
            labels=labels,
            reference_options=reference_options,
            **kwargs
        )

    def plot_rhi(
        self,
        ax,
        sweep_num,
        field_name,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        height_km=None,
        labels=None,
        continuously=False,
        **kwargs
    ):
        _require_mpl_axes(ax)
        field, field_key = resolve_field_data(self.Radar, sweep_num, field_name, range_mode=range_mode)
        scan = getattr(self.Radar, "scan_info", None)
        if as_scalar(getattr(scan, "scan_type", None)) == "ppi":
            warnings.warn(
                "Graph.plot_rhi displays one PPI sweep. For a vertical section, use "
                "draw.plot_rhi(..., azimuth=...) or Graph.plot_vcs(...).",
                UserWarning, stacklevel=2,
            )
        style = self._field_style(
            sweep_num,
            field_key,
            field,
            cmap=cmap,
            min_max=min_max,
            cmap_bins=cmap_bins,
            cbar=cbar,
            orientation=orientation,
            cbar_ticks=cbar_ticks,
            cbar_ticklabels=cbar_ticklabels,
            clabel=clabel,
            continuously=continuously,
            source_gates=True, range_mode=range_mode, **color_options(kwargs),
        )
        if title is None:
            title = default_sweep_title(self.Radar, sweep_num)
        mesh_xy = np.hypot(as_numpy(field.x), as_numpy(field.y))
        mesh_z = as_numpy(field.z)
        if height_km is None:
            height_km = (0.0, float(np.nanmax(mesh_z) / 1000.0))
        return plot_vertical_section(
            ax,
            [mesh_xy],
            [mesh_z],
            [field],
            style,
            fig=ax.figure,
            height_km=height_km,
            title=title,
            labels=labels,
            **kwargs
        )

    def plot_vcs(
        self,
        ax,
        start_xy,
        end_xy,
        field_name,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        height_km=(0, 18),
        labels=None,
        continuously=False,
        point_units="km",
        *,
        interpolation="linear",
        sample_spacing=None,
        **kwargs
    ):
        _require_mpl_axes(ax)
        field, field_key = resolve_field_data(self.Radar, 0, field_name, range_mode=range_mode)
        style = self._field_style(
            0,
            field_key,
            field,
            cmap=cmap,
            min_max=min_max,
            cmap_bins=cmap_bins,
            cbar=cbar,
            orientation=orientation,
            cbar_ticks=cbar_ticks,
            cbar_ticklabels=cbar_ticklabels,
            clabel=clabel,
            continuously=continuously,
            **color_options(kwargs),
        )
        section = self.Radar.extract_section(
            start_xy,
            end_xy,
            field_name=field_key,
            point_units=point_units,
            range_mode=range_mode,
            **_section_options(interpolation, sample_spacing),
        )
        if title is None:
            title = default_section_title(self.Radar, section)
        return plot_vertical_section(
            ax,
            section,
            None,
            None,
            style,
            fig=ax.figure,
            height_km=height_km,
            title=title,
            labels=labels,
            **kwargs
        )

    def plot_crf(
        self,
        ax,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title="Composite Reflectivity",
        extent_km=None,
        labels=None,
        reference_options=None,
        continuously=False,
        **kwargs
    ):
        _require_mpl_axes(ax)
        reference_field = self.Radar.get_sweep_field(0, "dBZ", range_mode=range_mode)
        max_range = int(reference_field.range.max().values)
        x_range = np.arange(-1 * max_range, max_range + 1, 1000.0)
        y_range = x_range
        self.Radar.add_product_CR_xy(x_range, y_range, range_mode=range_mode)
        product_name = "CR" if range_mode == "aligned" else "CR_native"
        radar_data = self.Radar.product[product_name].values
        x, y = np.meshgrid(self.Radar.product[product_name].x_cr.values, self.Radar.product[product_name].y_cr.values, indexing="ij")
        style = resolve_field_style(
            self.Radar, 0, "dBZ", radar_data, cmap=cmap, value_range=min_max,
            bins=cmap_bins, continuous=continuously, colorbar_visible=cbar,
            colorbar_orientation=orientation, colorbar_label=clabel or "CR (dBZ)",
            colorbar_ticks=cbar_ticks, colorbar_ticklabels=cbar_ticklabels,
            **color_options(kwargs),
        )
        return plot_cartesian(
            ax,
            x,
            y,
            radar_data,
            style,
            fig=ax.figure,
            extent_km=extent_km,
            title=title,
            labels=labels,
            reference_options=reference_options,
            **kwargs
        )

    def plot_cappi(
        self,
        ax,
        level_height=3000,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        extent_km=None,
        labels=None,
        reference_options=None,
        continuously=False,
        **kwargs
    ):
        _require_mpl_axes(ax)
        reference_field = self.Radar.get_sweep_field(0, "dBZ", range_mode=range_mode)
        max_range = int(reference_field.range.max().values)
        x_range = np.arange(-1 * max_range, max_range + 1, 1000.0)
        y_range = x_range
        self.Radar.add_product_CAPPI_xy(x_range, y_range, level_height, range_mode=range_mode)
        product_name = "CAPPI_%d" % level_height if range_mode == "aligned" else "CAPPI_%d_native" % level_height
        radar_data = self.Radar.product[product_name].values
        x, y = np.meshgrid(
            self.Radar.product[product_name]["x_cappi_%d" % level_height].values,
            self.Radar.product[product_name]["y_cappi_%d" % level_height].values,
            indexing="ij",
        )
        if title is None:
            title = "CAPPI %dm" % level_height
        style = resolve_field_style(
            self.Radar, 0, "dBZ", radar_data, cmap=cmap, value_range=min_max,
            bins=cmap_bins, continuous=continuously, colorbar_visible=cbar,
            colorbar_orientation=orientation, colorbar_label=clabel or "CAPPI (dBZ)",
            colorbar_ticks=cbar_ticks, colorbar_ticklabels=cbar_ticklabels,
            **color_options(kwargs),
        )
        return plot_cartesian(
            ax,
            x,
            y,
            radar_data,
            style,
            fig=ax.figure,
            extent_km=extent_km,
            title=title,
            labels=labels,
            reference_options=reference_options,
            **kwargs
        )

    def plot_wind_profile(
        self,
        ax,
        profile=None,
        sweeps=None,
        field_name=None,
        range_mode="aligned",
        title=None,
        color="C0",
        marker="o",
        linewidth=1.5,
        show_barbs=True,
        barb_color="0.2",
        annotate_samples=True,
        *,
        cbar=True,
        **kwargs
    ):
        _require_mpl_axes(ax)
        options = color_options(kwargs)
        if profile is None:
            profile = self.Radar.retrieve_vwp(sweeps=sweeps, field_name=field_name, range_mode=range_mode, **kwargs)
        height_km = np.asarray(profile["height"].values, dtype=np.float64) / 1000.0
        speed = np.asarray(profile["wind_speed"].values, dtype=np.float64)
        u = np.asarray(profile["u"].values, dtype=np.float64)
        v = np.asarray(profile["v"].values, dtype=np.float64)
        sample_count = np.asarray(profile["sample_count"].values, dtype=np.float64) if "sample_count" in profile else None
        line = ax.plot(speed, height_km, color=color, marker=marker, linewidth=linewidth)
        ax.set_xlabel("Wind Speed (m/s)")
        ax.set_ylabel("Height (km)")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)
        ax.set_facecolor("#f7f8fa")
        if title is None:
            title = "Vertical Wind Profile"
        ax.set_title(title)
        if "fit_rmse" in profile:
            # Appendix A.1 maps the VWP to the fit error, not wind speed.
            error = np.asarray(profile["fit_rmse"].values, dtype=float)
            valid = np.isfinite(speed) & np.isfinite(height_km) & np.isfinite(error)
            style = resolve_field_style(None, 0, "VWP", error, colorbar_visible=cbar,
                                        colorbar_label="Fit RMSE (m/s)", **options)
            points = ax.scatter(
                speed[valid], height_km[valid], c=error[valid], s=45, cmap=style.cmap,
                norm=style.norm, edgecolors="#45515d", linewidths=0.6, zorder=3,
            )
            add_colorbar(ax, points, style)
            ax.pycwr_last_mappable = points
        elif sample_count is not None:
            finite_speed = np.isfinite(speed) & np.isfinite(height_km) & np.isfinite(sample_count)
            if np.any(finite_speed):
                ax.scatter(
                    speed[finite_speed],
                    height_km[finite_speed],
                    c=sample_count[finite_speed],
                    s=40,
                    cmap="plasma",
                    edgecolors="white",
                    linewidths=0.6,
                    zorder=3,
                )
        if show_barbs:
            barb_ax = ax.twiny()
            barb_ax.set_xlim(-1.0, 1.0)
            barb_ax.set_xticks([])
            barb_ax.patch.set_alpha(0.0)
            valid = np.isfinite(u) & np.isfinite(v) & np.isfinite(height_km)
            barbs = barb_ax.barbs(
                np.zeros(int(valid.sum()), dtype=np.float64),
                height_km[valid],
                u[valid],
                v[valid],
                length=5.5,
                barbcolor=barb_color,
                flagcolor=barb_color,
            )
            if annotate_samples and sample_count is not None:
                for height_value, count_value in zip(height_km[valid], sample_count[valid]):
                    if np.isfinite(count_value):
                        barb_ax.text(0.12, height_value, str(int(count_value)), fontsize=8, color=barb_color, va="center")
            ax._pycwr_barb_axes = barb_ax
            return barbs
        return line[0]

    def plot_vvp(
        self,
        ax,
        sweep,
        retrieval=None,
        field_name=None,
        range_mode="aligned",
        title=None,
        background="speed",
        background_field=None,
        background_alpha=0.8,
        background_cmap=None,
        background_min_max=None,
        background_cmap_bins=None,
        cbar=True,
        quiver_color="black",
        quiver_scale=None,
        extent_km=None,
        **kwargs
    ):
        _require_mpl_axes(ax)
        options = color_options(kwargs)
        if retrieval is None:
            if sweep is None:
                sweep = 0
            retrieval = self.Radar.retrieve_vvp(sweep, field_name=field_name, range_mode=range_mode, **kwargs)
        elif background_field is not None:
            if self.Radar is None:
                raise ValueError(
                    "background_field requires radar data. Use plot_vvp(radar, retrieval=result, background_field=...)."
                )
            sweep = _vvp_background_sweep(retrieval, sweep, len(self.Radar.fields))
        x_km = np.asarray(retrieval["x"].values, dtype=np.float64) / 1000.0
        y_km = np.asarray(retrieval["y"].values, dtype=np.float64) / 1000.0
        u = np.asarray(retrieval["u"].values, dtype=np.float64)
        v = np.asarray(retrieval["v"].values, dtype=np.float64)
        speed = np.asarray(retrieval["wind_speed"].values, dtype=np.float64)
        artist = None
        if background_field is not None:
            background_data, background_key = resolve_field_data(
                self.Radar,
                sweep,
                background_field,
                range_mode=range_mode,
            )
            style = self._field_style(
                sweep,
                background_key,
                background_data,
                cmap=background_cmap,
                min_max=background_min_max,
                cmap_bins=background_cmap_bins,
                cbar=cbar, source_gates=True, range_mode=range_mode, **options,
            )
            artist = _vvp_background(ax, background_data, style, kwargs.get("max_range_km"), background_alpha)
            add_colorbar(ax, artist, style)
        elif background == "speed":
            finite_speed = np.isfinite(speed) & np.isfinite(x_km) & np.isfinite(y_km)
            artist = ax.scatter(
                x_km[finite_speed],
                y_km[finite_speed],
                c=speed[finite_speed],
                s=18,
                cmap="viridis",
                linewidths=0.0,
            )
            if cbar:
                ax.figure.colorbar(artist, ax=ax, label="Wind Speed (m/s)")
        valid = np.isfinite(u) & np.isfinite(v) & np.isfinite(x_km) & np.isfinite(y_km)
        if quiver_scale is None and not np.any(np.hypot(u[valid], v[valid]) > 0.0):
            # Matplotlib's autoscaling divides by zero for calm or empty winds.
            quiver_scale = 1.0
        quiver = ax.quiver(
            x_km[valid],
            y_km[valid],
            u[valid],
            v[valid],
            angles="xy",
            scale_units="xy",
            scale=quiver_scale,
            color=quiver_color,
        )
        if title is None:
            title = "Local VVP Wind Field"
        ax.set_title(title)
        ax.set_xlabel("East Distance (km)")
        ax.set_ylabel("North Distance (km)")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)
        ax.set_facecolor("#f7f8fa")
        if extent_km is not None:
            ax.set_xlim(extent_km[0], extent_km[1])
            ax.set_ylim(extent_km[2], extent_km[3])
        else:
            # A scan along a cardinal axis may span only round-off on the
            # other axis. Equal aspect would give Quiver a singular transform.
            xlim, ylim = ax.get_xlim(), ax.get_ylim()
            dx, dy = np.ptp(xlim), np.ptp(ylim)
            if dx < 1e-9 * dy:
                ax.set_xlim(np.mean(xlim) + np.array([-0.5, 0.5]) * dy)
            elif dy < 1e-9 * dx:
                ax.set_ylim(np.mean(ylim) + np.array([-0.5, 0.5]) * dx)
        ax._pycwr_last_mappable = artist
        return quiver

    def add_rings(self, ax, rings, color="#5B5B5B", linestyle="-", linewidth=0.6, **kwargs):
        if len(rings) == 0:
            return ax
        theta = np.linspace(0, 2 * np.pi, 200)
        for radius in rings:
            x0 = radius * np.cos(theta)
            y0 = radius * np.sin(theta)
            ax.plot(x0, y0, linestyle=linestyle, linewidth=linewidth, color=color, **kwargs)
        for rad in np.arange(0, np.pi, np.pi / 6):
            ax.plot(
                [-1 * rings[-1] * np.sin(rad), rings[-1] * np.sin(rad)],
                [-1 * rings[-1] * np.cos(rad), rings[-1] * np.cos(rad)],
                linestyle=linestyle,
                linewidth=linewidth,
                color=color,
                **kwargs
            )
        return ax

    def add_lines(self, ax, start_xy, end_xy, color="red", marker="x", markersize=12, **kwargs):
        line_x = [start_xy[0], end_xy[0]]
        line_y = [start_xy[1], end_xy[1]]
        return ax.plot(line_x, line_y, color=color, marker=marker, markersize=markersize, **kwargs)


class GraphMap(object):
    """Recommended mapped plotting interface with explicit CRS handling."""

    def __init__(self, NRadar, transform):
        self.Radar = NRadar
        self.transform = transform

    def _map_options(self, options):
        if options is None:
            return MapOptions(data_crs=self.transform)
        if options.data_crs is None:
            return replace(options, data_crs=self.transform)
        return options

    def plot_ppi_map(
        self,
        ax,
        sweep_num,
        field_name,
        range_mode=None,
        extend=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        continuously=False,
        map_options=None,
        *,
        extent=None,
        **kwargs
    ):
        _require_cartopy_axes(ax)
        extend = _map_extent(extend, extent)
        field, field_key = resolve_field_data(self.Radar, sweep_num, field_name, range_mode=range_mode)
        style = resolve_field_style(
            self.Radar,
            sweep_num,
            field_key,
            field,
            value_range=min_max,
            cmap=cmap,
            bins=cmap_bins,
            continuous=continuously,
            colorbar_visible=cbar,
            colorbar_orientation=orientation,
            colorbar_ticks=cbar_ticks,
            colorbar_ticklabels=cbar_ticklabels,
            colorbar_label=clabel,
            source_gates=True, range_mode=range_mode, **color_options(kwargs),
        )
        mesh = plot_map(
            ax,
            field.lon,
            field.lat,
            field,
            style,
            fig=ax.figure,
            extent=extend,
            map_options=self._map_options(map_options),
            **kwargs
        )
        ax.set_title(default_sweep_title(self.Radar, sweep_num) if title is None else title, fontsize=14)
        return ax

    def plot_cappi_map(
        self,
        ax,
        level_height,
        range_mode=None,
        extend=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        continuously=False,
        map_options=None,
        *,
        extent=None,
        **kwargs
    ):
        _require_cartopy_axes(ax)
        extend = _map_extent(extend, extent)
        if extend is None:
            reference_field = self.Radar.get_sweep_field(0, "dBZ", range_mode=range_mode)
            extend = (
                float(np.min(reference_field.lon)),
                float(np.max(reference_field.lon)),
                float(np.min(reference_field.lat)),
                float(np.max(reference_field.lat)),
            )
        x_lon = np.arange(extend[0], extend[1], 0.01)
        y_lat = np.arange(extend[2], extend[3], 0.01)
        self.Radar.add_product_CAPPI_lonlat(x_lon, y_lat, level_height, range_mode=range_mode)
        product_name = "CAPPI_geo_%d" % level_height if range_mode == "aligned" else "CAPPI_geo_%d_native" % level_height
        radar_data = self.Radar.product[product_name].values
        lon, lat = np.meshgrid(x_lon, y_lat, indexing="ij")
        style = resolve_field_style(
            self.Radar, 0, "dBZ", radar_data, cmap=cmap, value_range=min_max,
            bins=cmap_bins, continuous=continuously, colorbar_visible=cbar,
            colorbar_orientation=orientation, colorbar_label=clabel or "CAPPI (dBZ)",
            colorbar_ticks=cbar_ticks, colorbar_ticklabels=cbar_ticklabels,
            **color_options(kwargs),
        )
        plot_map(
            ax,
            lon,
            lat,
            radar_data,
            style,
            fig=ax.figure,
            extent=extend,
            map_options=self._map_options(map_options),
            **kwargs
        )
        ax.set_title("CAPPI %dm" % level_height if title is None else title, fontsize=14)
        return ax

    def plot_crf_map(
        self,
        ax,
        range_mode=None,
        extend=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title="Composite Reflectivity",
        continuously=False,
        map_options=None,
        *,
        extent=None,
        **kwargs
    ):
        _require_cartopy_axes(ax)
        extend = _map_extent(extend, extent)
        if extend is None:
            reference_field = self.Radar.get_sweep_field(0, "dBZ", range_mode=range_mode)
            extend = (
                float(np.min(reference_field.lon)),
                float(np.max(reference_field.lon)),
                float(np.min(reference_field.lat)),
                float(np.max(reference_field.lat)),
            )
        x_lon = np.arange(extend[0], extend[1], 0.01)
        y_lat = np.arange(extend[2], extend[3], 0.01)
        self.Radar.add_product_CR_lonlat(x_lon, y_lat, range_mode=range_mode)
        product_name = "CR_geo" if range_mode == "aligned" else "CR_geo_native"
        radar_data = self.Radar.product[product_name].values
        lon, lat = np.meshgrid(x_lon, y_lat, indexing="ij")
        style = resolve_field_style(
            self.Radar, 0, "dBZ", radar_data, cmap=cmap, value_range=min_max,
            bins=cmap_bins, continuous=continuously, colorbar_visible=cbar,
            colorbar_orientation=orientation, colorbar_label=clabel or "CR (dBZ)",
            colorbar_ticks=cbar_ticks, colorbar_ticklabels=cbar_ticklabels,
            **color_options(kwargs),
        )
        plot_map(
            ax,
            lon,
            lat,
            radar_data,
            style,
            fig=ax.figure,
            extent=extend,
            map_options=self._map_options(map_options),
            **kwargs
        )
        ax.set_title(title, fontsize=14)
        return ax

    def plot_vcs_map(
        self,
        ax,
        start_lonlat,
        end_lonlat,
        field_name,
        range_mode=None,
        cmap=None,
        min_max=None,
        cmap_bins=None,
        cbar=True,
        orientation="vertical",
        cbar_ticks=None,
        cbar_ticklabels=None,
        clabel=None,
        title=None,
        height_km=(0, 18),
        labels=None,
        continuously=False,
        *,
        interpolation="linear",
        sample_spacing=None,
        **kwargs
    ):
        _require_mpl_axes(ax)
        field, field_key = resolve_field_data(self.Radar, 0, field_name, range_mode=range_mode)
        style = resolve_field_style(
            self.Radar,
            0,
            field_key,
            field,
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
        radar_lon = float(as_numpy(self.Radar.scan_info.longitude))
        radar_lat = float(as_numpy(self.Radar.scan_info.latitude))
        start_xy, end_xy = geographic_line_to_cartesian(start_lonlat, end_lonlat, radar_lon, radar_lat)
        section = self.Radar.extract_section_lonlat(
            start_lonlat,
            end_lonlat,
            field_name=field_key,
            range_mode=range_mode,
            **_section_options(interpolation, sample_spacing),
        )
        if labels is None:
            labels = ("(Longitude, Latitude) (degrees)", "Height (km)")
        gci = plot_vertical_section(
            ax,
            section,
            None,
            None,
            style,
            fig=ax.figure,
            height_km=height_km,
            title=default_section_title(self.Radar, section) if title is None else title,
            labels=labels,
            **kwargs
        )
        start_xy_km = (start_xy[0] / 1000.0, start_xy[1] / 1000.0)
        end_xy_km = (end_xy[0] / 1000.0, end_xy[1] / 1000.0)

        def format_lonlat(distance_km, position):
            lon, lat = lonlat_section_points(
                start_xy_km, end_xy_km, distance_km, radar_lon, radar_lat
            )
            return "(%.2f, %.2f)" % (float(np.asarray(lon).item()), float(np.asarray(lat).item()))

        ax.xaxis.set_major_formatter(FuncFormatter(format_lonlat))
        ax.tick_params(axis="x", labelrotation=15, labelsize=10)
        return gci

    def add_lines_map(self, ax, start_lonlat, end_lonlat, color="red", marker="x", **kwargs):
        line_lon = [start_lonlat[0], end_lonlat[0]]
        line_lat = [start_lonlat[1], end_lonlat[1]]
        return ax.plot(line_lon, line_lat, color=color, marker=marker, transform=self.transform, zorder=20, **kwargs)


class RadarDisplay(Graph):
    """Alias of Graph kept as the recommended user-facing display class."""


class RadarMapDisplay(GraphMap):
    """Alias of GraphMap kept as the recommended user-facing map display class."""


def plot_xy(
    ax,
    x,
    y,
    data,
    cmap=None,
    bounds=None,
    cbar=True,
    orientation="vertical",
    cbar_ticks=None,
    cbar_ticklabels=None,
    clabel=None,
    extent_km=None,
    labels=None,
    reference_options=None,
    **kwargs
):
    _require_mpl_axes(ax)
    options = color_options(kwargs)
    field = array_field_name(data, kwargs)
    if cmap is None and bounds is None:
        style = resolve_field_style(
            None, 0, field, data, colorbar_visible=cbar, colorbar_orientation=orientation,
            colorbar_label=clabel, colorbar_ticks=cbar_ticks,
            colorbar_ticklabels=cbar_ticklabels, **options,
        )
    else:
        style = PlotStyle(
            cmap="CN_ref" if cmap is None else cmap,
            levels=np.arange(-5, 76, 5) if bounds is None else bounds,
            colorbar=ColorbarOptions(
                visible=cbar, orientation=orientation, label=clabel,
                ticks=cbar_ticks, ticklabels=cbar_ticklabels,
            ),
        )
        custom_gate_colors(style, None, 0, field, data, None, False, options)
    return plot_cartesian(
        ax,
        x,
        y,
        data,
        style,
        fig=ax.figure,
        extent_km=extent_km,
        labels=labels,
        reference_options=reference_options,
        **kwargs
    )


def add_rings(ax, rings, color="#5B5B5B", linestyle="-", linewidth=0.6, **kwargs):
    if len(rings) == 0:
        return ax
    theta = np.linspace(0, 2 * np.pi, 200)
    for radius in rings:
        x0 = radius * np.cos(theta)
        y0 = radius * np.sin(theta)
        ax.plot(x0, y0, linestyle=linestyle, linewidth=linewidth, color=color, **kwargs)
    for rad in np.arange(0, np.pi, np.pi / 6):
        ax.plot(
            [-1 * rings[-1] * np.sin(rad), rings[-1] * np.sin(rad)],
            [-1 * rings[-1] * np.cos(rad), rings[-1] * np.cos(rad)],
            linestyle=linestyle,
            linewidth=linewidth,
            color=color,
            **kwargs
        )
    return ax


def plot_az_ranges(
    ax,
    _range,
    azimuth,
    elevation,
    data,
    cmap=None,
    bounds=None,
    cbar=True,
    orientation="vertical",
    cbar_ticks=None,
    cbar_ticklabels=None,
    clabel=None,
    extent_km=None,
    labels=None,
    reference_options=None,
    **kwargs
):
    _require_mpl_axes(ax)
    x, y, _ = antenna_vectors_to_cartesian(
        as_numpy(_range), as_numpy(azimuth), as_numpy(elevation), edges=True
    )
    return plot_xy(
        ax,
        x,
        y,
        data,
        cmap=cmap,
        bounds=bounds,
        cbar=cbar,
        orientation=orientation,
        cbar_ticks=cbar_ticks,
        cbar_ticklabels=cbar_ticklabels,
        clabel=clabel,
        extent_km=extent_km,
        labels=labels,
        reference_options=reference_options,
        **kwargs
    )
