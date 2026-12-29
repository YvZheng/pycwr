"""
Pure-Python mirror of the ``RadarGridC`` Cython module.

When the compiled extension is unavailable, importing ``pycwr.core.RadarGridC``
will fall back to this source module and preserve the same public API.
"""

from .RadarGrid import (
    antenna_to_cartesian,
    cartesian_to_antenna,
    get_CAPPI_3d,
    get_CAPPI_xy,
    get_CR_xy,
    get_mosaic_CAPPI_3d,
    interp_azimuth,
    interp_ppi,
    ppi_to_grid,
    xy_to_azimuth,
    xye_to_antenna,
)


__all__ = [
    "antenna_to_cartesian",
    "xye_to_antenna",
    "cartesian_to_antenna",
    "xy_to_azimuth",
    "interp_ppi",
    "ppi_to_grid",
    "get_CAPPI_xy",
    "get_CAPPI_3d",
    "get_mosaic_CAPPI_3d",
    "interp_azimuth",
    "get_CR_xy",
]
