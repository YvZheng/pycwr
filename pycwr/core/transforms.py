"""
this code is from pyart.core.transforms by Helmus, J.J. & Collis, S.M.
# https://github.com/ARM-DOE/pyart
=====================

Transformations between coordinate systems. Routines for converting between
Cartesian/Cartographic (x, y, z), Geographic (latitude, longitude, altitude)
and antenna (azimuth, elevation, range) coordinate systems.

.. autosummary::
    :toctree: generated/

    antenna_to_cartesian
    antenna_vectors_to_cartesian
    antenna_to_cartesian_track_relative
    antenna_to_cartesian_earth_relative
    antenna_to_cartesian_aircraft_relative

    cartesian_to_geographic
    cartesian_vectors_to_geographic
    geographic_to_cartesian
    cartesian_to_geographic_aeqd
    geographic_to_cartesian_aeqd

    _interpolate_axes_edges
    _interpolate_azimuth_edges
    _interpolate_elevation_edges
    _interpolate_range_edges
    _half_angle_complex


"""

# the code for transforms in this file were adapted from pyart by Helmus, J.J. & Collis, S.M.
# https://github.com/ARM-DOE/pyart

import warnings

import numpy as np
try:
    import pyproj
    _PYPROJ_AVAILABLE = True
except ImportError:
    _PYPROJ_AVAILABLE = False

PI = np.pi
DEFAULT_EFFECTIVE_EARTH_RADIUS = 6371.0 * 1000.0 * 4.0 / 3.0


def resolve_effective_earth_radius(effective_earth_radius=None):
    """Return a validated effective earth radius in meters."""
    if effective_earth_radius is None:
        return DEFAULT_EFFECTIVE_EARTH_RADIUS
    radius = float(effective_earth_radius)
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("effective_earth_radius must be finite and positive")
    return radius


def _deg2rad_sin_cos(values):
    """Return sine and cosine of degree-valued angles."""
    radians = np.deg2rad(np.asarray(values))
    return np.sin(radians), np.cos(radians)


def _earth_precision(value):
    """Use double precision before adding metre offsets to the Earth radius."""
    if getattr(value, "dtype", None) in (np.float16, np.float32):
        return value.astype(np.float64)
    return value


def _beam_arc_height(r, sin_e, cos_e, h, radius):
    dtype = np.result_type(r, sin_e, h, 1.)
    r = _earth_precision(r)
    radial = r * cos_e
    gate_radius = np.sqrt(radial * radial + (radius + _earth_precision(h) + r * sin_e) ** 2)
    arc = radius * np.arcsin(np.clip(radial / gate_radius, -1., 1.))
    return arc.astype(dtype, copy=False), (gate_radius - radius).astype(dtype, copy=False)


def _antenna_vectors_to_cartesian_impl(
    ranges,
    azimuths,
    elevations,
    h=0.0,
    effective_earth_radius=None,
):
    """Vectorized high-precision antenna-to-Cartesian transform."""
    ranges = np.asarray(ranges)
    azimuths = np.asarray(azimuths)
    elevations = np.asarray(elevations)

    r = ranges[np.newaxis, :]
    sin_a, cos_a = _deg2rad_sin_cos(azimuths)
    sin_e, cos_e = _deg2rad_sin_cos(elevations)
    sin_a = sin_a[:, np.newaxis]
    cos_a = cos_a[:, np.newaxis]
    sin_e = sin_e[:, np.newaxis]
    cos_e = cos_e[:, np.newaxis]

    R = resolve_effective_earth_radius(effective_earth_radius)
    # A PPI often contains hundreds of rays at just a few encoded elevations.
    # Compute the range-dependent part once per distinct angle, without binning.
    inverse = None
    if (r.size >= 64 and elevations.ndim == 1 and elevations.size >= 64
            and np.ndim(h) == 0 and np.isfinite(elevations).all()):
        _, positions, indices = np.unique(elevations, return_index=True, return_inverse=True)
        if positions.size * 2 < elevations.size:
            sin_e, cos_e = sin_e[positions], cos_e[positions]
            inverse = indices.reshape(-1)
    s, z = _beam_arc_height(r, sin_e, cos_e, h, R)
    if inverse is not None:
        z = z[inverse]
        s = s[inverse]
    x = s * sin_a
    y = s * cos_a
    return x, y, z


def antenna_to_cartesian(ranges, azimuths, elevations, effective_earth_radius=None):
    """
    Return Cartesian coordinates from antenna coordinates.

    Parameters
    ----------
    ranges : array
        Distances to the center of the radar gates (bins) in meters.
    azimuths : array
        Azimuth angle of the radar in degrees.
    elevations : array
        Elevation angle of the radar in degrees.

    Returns
    -------
    x, y, z : array
        Cartesian coordinates in meters from the radar.

    Notes
    -----
    The calculation for Cartesian coordinate is adapted from equations
    2.28(b) and 2.28(c) of Doviak and Zrnic [1]_ assuming a
    standard atmosphere (4/3 Earth's radius model).

    .. math::

        z = \\sqrt{r^2+R^2+2*r*R*sin(\\theta_e)} - R

        s = R * arcsin(\\frac{r*cos(\\theta_e)}{R+z})

        x = s * sin(\\theta_a)

        y = s * cos(\\theta_a)

    Where r is the distance from the radar to the center of the gate,
    :math:`\\theta_a` is the azimuth angle, :math:`\\theta_e` is the
    elevation angle, s is the arc length, and R is the effective radius
    of the earth, taken to be 4/3 the mean radius of earth (6371 km).

    References
    ----------
    .. [1] Doviak and Zrnic, Doppler Radar and Weather Observations, Second
        Edition, 1993, p. 21.

    """
    return antenna_to_cartesian_cwr(
        ranges,
        azimuths,
        elevations,
        0.0,
        effective_earth_radius=effective_earth_radius,
    )

def antenna_to_cartesian_cwr(ranges, azimuths, elevations, h, effective_earth_radius=None):
    """
        Return Cartesian coordinates from antenna coordinates.
        Parameters
        ----------
        ranges : array
            Distances to the center of the radar gates (bins) in meters.
        azimuths : array
            Azimuth angle of the radar in degrees.
        elevations : array
            Elevation angle of the radar in degrees.
        h : constant
            Altitude of the instrument, above sea level, units:m.
        Returns
        -------
        x, y, z : array
            Cartesian coordinates in meters from the radar.
        Notes
        -----
        The calculation for Cartesian coordinate is adapted from equations
        2.28(b) and 2.28(c) of Doviak and Zrnic [1]_ assuming a
        standard atmosphere (4/3 Earth's radius model).
        .. math::
            z = \\sqrt{r^2+R^2+2*r*R*sin(\\theta_e)} - R
            s = R * arcsin(\\frac{r*cos(\\theta_e)}{R+z})
            x = s * sin(\\theta_a)
            y = s * cos(\\theta_a)
        Where r is the distance from the radar to the center of the gate,
        :math:`\\theta_a` is the azimuth angle, :math:`\\theta_e` is the
        elevation angle, s is the arc length, and R is the effective radius
        of the earth, taken to be 4/3 the mean radius of earth (6371 km).
        References
        ----------
        .. [1] Doviak and Zrnic, Doppler Radar and Weather Observations, Second
            Edition, 1993, p. 21.
    """
    sin_e, cos_e = _deg2rad_sin_cos(elevations)
    sin_a, cos_a = _deg2rad_sin_cos(azimuths)
    R = resolve_effective_earth_radius(effective_earth_radius)
    r = np.asarray(ranges) * 1.0  # distances to gates in meters.

    s, z = _beam_arc_height(r, sin_e, cos_e, h, R)
    x = s * sin_a
    y = s * cos_a

    return x, y, z

def cartesian_xyz_to_antenna(x, y, z, h, effective_earth_radius=None):
    """
    Invert Cartesian coordinates back to antenna coordinates.
    x, units: meters
    y, units: meters
    z, units: meters
    h, units: meters
    return azimuth, ranges, elevation
    """
    R = resolve_effective_earth_radius(effective_earth_radius)
    s = np.hypot(x, y)
    dtype = np.result_type(s, z, h, 1.)
    # Promote before subtracting integer heights. Directly above the radar,
    # identical input heights should still describe the same point.
    dz = np.subtract(z, h, dtype=np.result_type(dtype, np.float64))
    vertical = s == 0
    if np.any(vertical):
        dz = np.where(vertical, np.subtract(z, h, dtype=dtype), dz)[()]

    # The half-angle form of 1 - cos(s/R) preserves sub-metre separations.
    diameter = 2 * (R + _earth_precision(z))
    drop = diameter * np.sin(_earth_precision(s) / (2 * R)) ** 2
    ranges = np.sqrt(dz * dz + 2 * (R + _earth_precision(h)) * drop)
    along = np.sqrt(np.maximum(drop * (diameter - drop), 0.))
    with np.errstate(invalid="ignore", divide="ignore"):
        elevation = np.rad2deg(np.arctan((dz - drop) / along))

    azimuth = _azimuth(x, y)
    return azimuth, ranges.astype(dtype, copy=False), elevation.astype(dtype, copy=False)

def cartesian_xy_elevation_to_range_z(x, y, elevation, h, effective_earth_radius=None):
    """Invert planar coordinates and elevation back to slant range and height.

    Given planar distance ``s = sqrt(x^2 + y^2)`` and elevation ``el``, this
    uses the same 4/3-earth-radius model as :func:`antenna_to_cartesian_cwr`.
    """
    R = resolve_effective_earth_radius(effective_earth_radius)
    s = np.hypot(x, y)
    dtype = np.result_type(s, np.asarray(elevation), h, 1.)
    el = np.deg2rad(_earth_precision(elevation))
    phi = _earth_precision(s) / R
    sin_phi = np.sin(phi)
    rise = sin_phi * np.tan(el)
    denom = np.cos(phi) - rise
    radar_radius = R + _earth_precision(h)
    with np.errstate(invalid="ignore", divide="ignore"):
        Rp = np.divide(radar_radius, denom)
    z = Rp - R
    ranges = np.abs(Rp) * np.sqrt(sin_phi * sin_phi + rise * rise)
    az = _azimuth(x, y)
    return az, ranges.astype(dtype, copy=False), z.astype(dtype, copy=False)


cartesian_to_antenna_cwr = cartesian_xy_elevation_to_range_z

def _azimuth(x, y):
    """Compute azimuth from Cartesian x/y offsets relative to the radar."""
    az = np.pi / 2 - np.arctan2(y, x)
    # atan2 limits the interval to [-pi/2, 3*pi/2]. Only one turn is needed.
    if type(az) is np.ndarray:
        np.add(az, 2 * np.pi, out=az, where=az < 0)
    else:
        az = np.mod(az, 2 * np.pi)
    return np.rad2deg(az)

def antenna_vectors_to_cartesian_cwr(ranges, azimuths, elevations, h=0, edges=False,
                                     effective_earth_radius=None):
    """
    Calculate Cartesian coordinate for gates from antenna coordinate vectors.
    Calculates the Cartesian coordinates for the gate centers or edges for
    all gates from antenna coordinate vectors assuming a standard atmosphere
    (4/3 Earth's radius model). See :py:func:`pyart.util.antenna_to_cartesian`
    for details.
    Parameters
    ----------
    ranges : array, 1D.
        Distances to the center of the radar gates (bins) in meters.
    azimuths : array, 1D.
        Azimuth angles of the rays in degrees.
    elevations : array, 1D.
        Elevation angles of the rays in degrees.
    edges : bool, optional
        True to calculate the coordinates of the gate edges by interpolating
        between gates and extrapolating at the boundaries.  False to
        calculate the gate centers.
    Returns
    -------
    x, y, z : array, 2D
        Cartesian coordinates in meters from the center of the radar to the
        gate centers or edges.
    """
    ranges = np.asarray(ranges)
    azimuths = np.asarray(azimuths)
    elevations = np.asarray(elevations)
    if edges:
        if len(ranges) != 1:
            ranges = _interpolate_range_edges(ranges)
        if len(elevations) != 1:
            elevations = _interpolate_elevation_edges(elevations)
        if len(azimuths) != 1:
            azimuths = _interpolate_azimuth_edges(azimuths)
    return _antenna_vectors_to_cartesian_impl(
        ranges,
        azimuths,
        elevations,
        h,
        effective_earth_radius=effective_earth_radius,
    )


def antenna_vectors_to_cartesian(ranges, azimuths, elevations, edges=False,
                                 effective_earth_radius=None):
    """
    Calculate Cartesian coordinate for gates from antenna coordinate vectors.

    Calculates the Cartesian coordinates for the gate centers or edges for
    all gates from antenna coordinate vectors assuming a standard atmosphere
    (4/3 Earth's radius model). See :py:func:`pyart.util.antenna_to_cartesian`
    for details.

    Parameters
    ----------
    ranges : array, 1D.
        Distances to the center of the radar gates (bins) in meters.
    azimuths : array, 1D.
        Azimuth angles of the rays in degrees.
    elevations : array, 1D.
        Elevation angles of the rays in degrees.
    edges : bool, optional
        True to calculate the coordinates of the gate edges by interpolating
        between gates and extrapolating at the boundaries. False to
        calculate the gate centers.

    Returns
    -------
    x, y, z : array, 2D
        Cartesian coordinates in meters from the center of the radar to the
        gate centers or edges.

    """
    return antenna_vectors_to_cartesian_cwr(
        ranges,
        azimuths,
        elevations,
        h=0.0,
        edges=edges,
        effective_earth_radius=effective_earth_radius,
    )

def antenna_vectors_to_cartesian_rhi(ranges, azimuths, elevations, h, BeamWidth=1,
                                     effective_earth_radius=None):
    """
    Build an RHI Cartesian coordinate system while accounting for beam width.
    :param ranges: gate-center ranges.
    :param azimuths: sweep azimuth.
    :param elevations: sweep elevation samples.
    :param BeamWidth: beam width in degrees.
    :param h: radar altitude.
    """
    assert elevations.size == 1, "not rhi, check!"
    assert azimuths.size == 1, "not rhi, check!"
    ranges = np.asarray(ranges)
    azimuths = np.asarray(azimuths)
    elevs = np.asarray([elevations - BeamWidth / 2.0, elevations + BeamWidth / 2.0]).reshape(-1)
    rg = np.broadcast_to(ranges, (elevs.size, ranges.size))
    azg = np.broadcast_to(azimuths.reshape(1, -1)[0:1], (elevs.size, ranges.size))
    eleg = np.broadcast_to(elevs[:, None], rg.shape)
    return antenna_to_cartesian_cwr(
        rg,
        azg,
        eleg,
        h,
        effective_earth_radius=effective_earth_radius,
    )

def antenna_vectors_to_cartesian_vcs(ranges, azimuths, elevations, h, BeamWidth=1,
                                     effective_earth_radius=None):
    """
    Build a vertical cross-section coordinate system while accounting for beam width.
    :param ranges: gate-center ranges.
    :param azimuths: azimuth samples.
    :param elevations: elevation samples.
    :param BeamWidth: beam width in degrees.
    :param h: radar altitude.
    """
    assert elevations.ndim == 1, "check ,may input data is not right!"
    assert azimuths.ndim == 1, "check ,may input data is not right!"
    assert ranges.ndim == 1, "check ,may input data is not right!"

    eleg = np.stack([elevations-BeamWidth/2., elevations+BeamWidth/2.], axis=0)
    rg = np.stack([ranges, ranges], axis=0)
    azg = np.stack([azimuths, azimuths], axis=0)
    return antenna_to_cartesian_cwr(
        rg,
        azg,
        eleg,
        h,
        effective_earth_radius=effective_earth_radius,
    )


def _interpolate_range_edges(ranges):
    """ Interpolate the edges of the range gates from their centers. """
    edges = np.empty((ranges.shape[0] + 1, ), dtype=ranges.dtype)
    edges[1:-1] = (ranges[:-1] + ranges[1:]) / 2.
    edges[0] = ranges[0] - (ranges[1] - ranges[0]) / 2.
    edges[-1] = ranges[-1] + (ranges[-1] - ranges[-2]) / 2.
    edges[edges < 0] = 0    # do not allow range to become negative
    return edges


def _interpolate_elevation_edges(elevations):
    """ Interpolate the edges of the elevation angles from their centers. """
    edges = np.empty((elevations.shape[0]+1, ), dtype=elevations.dtype)
    edges[1:-1] = (elevations[:-1] + elevations[1:]) / 2.
    edges[0] = elevations[0] - (elevations[1] - elevations[0]) / 2.
    edges[-1] = elevations[-1] + (elevations[-1] - elevations[-2]) / 2.
    edges[edges > 180] = 180.   # prevent angles from going below horizon
    edges[edges < 0] = 0.
    return edges


def _interpolate_azimuth_edges(azimuths):
    """ Interpolate the edges of the azimuth angles from their centers. """
    edges = np.empty((azimuths.shape[0]+1, ), dtype=azimuths.dtype)
    # perform interpolation and extrapolation in complex plane to
    # account for periodic nature of azimuth angle.
    azimuths = np.exp(1.j*np.deg2rad(azimuths))

    edges[1:-1] = np.angle(azimuths[1:] + azimuths[:-1], deg=True)

    half_angle = _half_angle_complex(azimuths[0], azimuths[1])
    edges[0] = (np.angle(azimuths[0], deg=True) - half_angle) % 360.

    half_angle = _half_angle_complex(azimuths[-1], azimuths[-2])
    edges[-1] = (np.angle(azimuths[-1], deg=True) + half_angle) % 360.

    edges[edges < 0] += 360     # range from [-180, 180] to [0, 360]
    return edges


def _half_angle_complex(complex_angle1, complex_angle2):
    """
    Return half the angle between complex numbers on the unit circle.

    Parameters
    ----------
    complex_angle1, complex_angle2 : complex
        Complex numbers representing unit vectors on the unit circle

    Returns
    -------
    half_angle : float
        Half the angle between the unit vectors in degrees.

    """
    dot_product = np.real(complex_angle1 * np.conj(complex_angle2))
    if dot_product > 1:
        warnings.warn("dot_product is larger than one.")
        dot_product = 1.
    full_angle_rad = np.arccos(dot_product)
    half_angle_rad = full_angle_rad / 2.
    half_angle_deg = np.rad2deg(half_angle_rad)
    return half_angle_deg


def _interpolate_axes_edges(axes):
    """ Interpolate the edges of the axes gates from their centers. """
    edges = np.empty((axes.shape[0] + 1, ), dtype=axes.dtype)
    edges[1:-1] = (axes[:-1] + axes[1:]) / 2.
    edges[0] = axes[0] - (axes[1] - axes[0]) / 2.
    edges[-1] = axes[-1] - (axes[-2] - axes[-1]) / 2.
    return edges


def antenna_to_cartesian_track_relative(ranges, rot, roll, drift, tilt, pitch):
    """
    Calculate track-relative Cartesian coordinates from radar coordinates.

    Parameters
    ----------
    ranges : array
        Distances to the center of the radar gates (bins) in kilometers.
    rot : array
        Rotation angle of the radar in degrees.
    roll : array
        Roll angle of the radar in degrees.
    drift : array
        Drift angle of the radar in degrees.
    tilt : array
        Tilt angle of the radar in degrees.
    pitch : array
        Pitch angle of the radar in degrees.

    Returns
    -------
    x, y, z : array
        Cartesian coordinates in meters from the radar.

    Notes
    -----
    Project native (polar) coordinate radar sweep data onto
    track-relative Cartesian coordinate grid.

    References
    ----------
    .. [1] Lee et al. (1994) Journal of Atmospheric and Oceanic Technology.

    """
    rot = np.radians(rot)               # rotation angle in radians.
    roll = np.radians(roll)             # roll angle in radians.
    drift = np.radians(drift)           # drift angle in radians.
    tilt = np.radians(tilt)             # tilt angle in radians.
    pitch = np.radians(pitch)           # pitch angle in radians.
    r = ranges * 1000.0                 # distances to gates in meters.

    x = r * (np.cos(rot + roll) * np.sin(drift) * np.cos(tilt) *
             np.sin(pitch) + np.cos(drift) * np.sin(rot + roll) *
             np.cos(tilt) - np.sin(drift) * np.cos(pitch) * np.sin(tilt))
    y = r * (-1. * np.cos(rot + roll) * np.cos(drift) * np.cos(tilt) *
             np.sin(pitch) + np.sin(drift) * np.sin(rot + roll) *
             np.cos(tilt) + np.cos(drift) * np.cos(pitch) * np.sin(tilt))
    z = r * (np.cos(pitch) * np.cos(tilt) * np.cos(rot + roll) +
             np.sin(pitch) * np.sin(tilt))
    return x, y, z


def antenna_to_cartesian_earth_relative(
        ranges, rot, roll, heading, tilt, pitch):
    """
    Calculate earth-relative Cartesian coordinates from radar coordinates

    Parameters
    ----------
    ranges : array
        Distances to the center of the radar gates (bins) in kilometers.
    rot : array
        Rotation angle of the radar in degrees.
    roll : array
        Roll angle of the radar in degrees.
    heading : array
        Heading (compass) angle of the radar in degrees clockwise from north.
    tilt : array
        Tilt angle of the radar in degrees.
    pitch : array
        Pitch angle of the radar in degrees.

    Returns
    -------
    x, y, z : array
        Cartesian coordinates in meters from the radar.

    Notes
    -----
    Project native (polar) coordinate radar sweep data onto
    earth-relative Cartesian coordinate grid.

    References
    ----------
    .. [1] Lee et al. (1994) Journal of Atmospheric and Oceanic Technology.

    """
    rot = np.radians(rot)               # rotation angle in radians.
    roll = np.radians(roll)             # roll angle in radians.
    heading = np.radians(heading)       # drift angle in radians.
    tilt = np.radians(tilt)             # tilt angle in radians.
    pitch = np.radians(pitch)           # pitch angle in radians.
    r = ranges * 1000.0                 # distances to gates in meters.

    x = r * (-1. * np.cos(rot + roll) * np.sin(heading) * np.cos(tilt) *
             np.sin(pitch) + np.cos(heading) * np.sin(rot + roll) *
             np.cos(tilt) + np.sin(heading) * np.cos(pitch) * np.sin(tilt))
    y = r * (-1. * np.cos(rot + roll) * np.cos(heading) * np.cos(tilt) *
             np.sin(pitch) - np.sin(heading) * np.sin(rot + roll) *
             np.cos(tilt) + np.cos(heading) * np.cos(pitch) * np.sin(tilt))
    z = r * (np.cos(pitch) * np.cos(tilt) * np.cos(rot + roll) +
             np.sin(pitch) * np.sin(tilt))
    return x, y, z


def antenna_to_cartesian_aircraft_relative(ranges, rot, tilt):
    """
    Calculate aircraft-relative Cartesian coordinates from radar coordinates.

    Parameters
    ----------
    ranges : array
        Distances to the center of the radar gates (bins) in kilometers.
    rot : array
        Rotation angle of the radar in degrees.
    tilt : array
        Tilt angle of the radar in degrees.

    Returns
    -------
    X, Y, Z : array
        Cartesian coordinates in meters from the radar.

    Notes
    -----
    Project native (polar) coordinate radar sweep data onto
    earth-relative Cartesian coordinate grid.

    References
    ----------
    .. [1] Lee et al. (1994) Journal of Atmospheric and Oceanic Technology.

    """
    rot = np.radians(rot)               # rotation angle in radians.
    tilt = np.radians(tilt)             # tilt angle in radians.
    r = ranges * 1000.0                 # distances to gates in meters.
    x = r * np.cos(tilt) * np.sin(rot)
    y = r * np.sin(tilt)
    z = r * np.cos(rot) * np.cos(tilt)
    return x, y, z


def geographic_to_cartesian(lon, lat, projparams):
    """
    Geographic to Cartesian coordinate transform.

    Transform a set of Geographic coordinate (lat, lon) to a
    Cartesian/Cartographic coordinate (x, y) using pyproj or a build in
    Azimuthal equidistant projection.

    Parameters
    ----------
    lon, lat : array-like
        Geographic coordinates in degrees.
    projparams : dict or str
        Projection parameters passed to pyproj.Proj. If this parameter is a
        dictionary with a 'proj' key equal to 'pyart_aeqd' then a azimuthal
        equidistant projection will be used that is native to Py-ART and
        does not require pyproj to be installed. In this case a non-default
        value of R can be specified by setting the 'R' key to the desired
        value.

    Returns
    -------
    x, y : array-like
        Cartesian coordinates in meters unless projparams defines a value for R
        in different units.

    """
    if isinstance(projparams, dict) and projparams.get('proj') == 'pyart_aeqd':
        # Use Py-ART's Azimuthal equidistance projection
        lon_0 = projparams['lon_0']
        lat_0 = projparams['lat_0']
        if 'R' in projparams:
            R = projparams['R']
            x, y = geographic_to_cartesian_aeqd(lon, lat, lon_0, lat_0, R)
        else:
            x, y = geographic_to_cartesian_aeqd(lon, lat, lon_0, lat_0)
    else:
        # Use pyproj for the projection
        # check that pyproj is available
        if not _PYPROJ_AVAILABLE:
            raise Exception(
                "PyProj is required to use geographic_to_cartesian "
                "with a projection other than pyart_aeqd but it is not "
                "installed")
        proj = pyproj.Proj(projparams)
        x, y = proj(lon, lat, inverse=False)
    return x, y


def geographic_to_cartesian_aeqd(lon, lat, lon_0, lat_0, R=6370997.):
    """
    Azimuthal equidistant geographic to Cartesian coordinate transform.

    Transform a set of geographic coordinates (lat, lon) to
    Cartesian/Cartographic coordinates (x, y) using a azimuthal equidistant
    map projection [1].

    .. math::

        x = R * k * \\cos(lat) * \\sin(lon - lon_0)

        y = R * k * [\\cos(lat_0) * \\sin(lat) -
                     \\sin(lat_0) * \\cos(lat) * \\cos(lon - lon_0)]

        k = c / \\sin(c)

        c = \\arccos(\\sin(lat_0) * \\sin(lat) +
                     \\cos(lat_0) * \\cos(lat) * \\cos(lon - lon_0))

    Where x, y are the Cartesian position from the center of projection;
    lat, lon the corresponding latitude and longitude; lat_0, lon_0 are the
    latitude and longitude of the center of the projection; R is the radius of
    the earth (defaults to ~6371 km).

    Parameters
    ----------
    lon, lat : array-like
        Longitude and latitude coordinates in degrees.
    lon_0, lat_0 : float
        Longitude and latitude, in degrees, of the center of the projection.
    R : float, optional
        Earth radius in the same units as x and y. The default value is in
        units of meters.

    Returns
    -------
    x, y : array
        Cartesian coordinates in the same units as R, typically meters.

    References
    ----------
    .. [1] Snyder, J. P. Map Projections--A Working Manual. U. S. Geological
        Survey Professional Paper 1395, 1987, pp. 191-202.

    """
    lon = np.asarray(lon)
    lat = np.asarray(lat)

    lon_rad = np.deg2rad(lon)
    lat_rad = np.deg2rad(lat)

    lat_0_rad = np.deg2rad(lat_0)
    lon_0_rad = np.deg2rad(lon_0)
    sin_lat_0 = np.sin(lat_0_rad)
    cos_lat_0 = np.cos(lat_0_rad)
    sin_lat = np.sin(lat_rad)
    cos_lat = np.cos(lat_rad)

    lon_diff_rad = lon_rad - lon_0_rad

    arg_arccos = np.clip(
        sin_lat_0 * sin_lat + cos_lat_0 * cos_lat * np.cos(lon_diff_rad),
        -1.0,
        1.0,
    )
    c = np.arccos(arg_arccos)
    sin_c = np.sin(c)
    k = np.divide(c, sin_c, out=np.ones_like(c, dtype=np.result_type(c, float)), where=sin_c != 0)

    x = R * k * cos_lat * np.sin(lon_diff_rad)
    y = R * k * (cos_lat_0 * sin_lat - sin_lat_0 * cos_lat * np.cos(lon_diff_rad))
    return x, y


def cartesian_to_geographic(x, y, projparams):
    """
    Cartesian to Geographic coordinate transform.

    Transform a set of Cartesian/Cartographic coordinates (x, y) to a
    geographic coordinate system (lat, lon) using pyproj or a build in
    Azimuthal equidistant projection.

    Parameters
    ----------
    x, y : array-like
        Cartesian coordinates in meters unless R is defined in different units
        in the projparams parameter.
    projparams : dict or str
        Projection parameters passed to pyproj.Proj. If this parameter is a
        dictionary with a 'proj' key equal to 'pyart_aeqd' then a azimuthal
        equidistant projection will be used that is native to Py-ART and
        does not require pyproj to be installed. In this case a non-default
        value of R can be specified by setting the 'R' key to the desired
        value.

    Returns
    -------
    lon, lat : array
        Longitude and latitude of the Cartesian coordinates in degrees.

    """
    if isinstance(projparams, dict) and projparams.get('proj') == 'pyart_aeqd':
        # Use Py-ART's Azimuthal equidistance projection
        lon_0 = projparams['lon_0']
        lat_0 = projparams['lat_0']
        if 'R' in projparams:
            R = projparams['R']
            lon, lat = cartesian_to_geographic_aeqd(x, y, lon_0, lat_0, R)
        else:
            lon, lat = cartesian_to_geographic_aeqd(x, y, lon_0, lat_0)
    else:
        # Use pyproj for the projection
        # check that pyproj is available
        if not _PYPROJ_AVAILABLE:
            raise Exception(
                "PyProj is required to use cartesian_to_geographic "
                "with a projection other than pyart_aeqd but it is not "
                "installed")
        proj = pyproj.Proj(projparams)
        lon, lat = proj(x, y, inverse=True)
    return lon, lat


def cartesian_vectors_to_geographic(x, y, projparams, edges=False):
    """
    Cartesian vectors to Geographic coordinate transform.

    Transform a set of Cartesian/Cartographic coordinate vectors (x, y) to a
    geographic coordinate system (lat, lon) using pyproj or a build in
    Azimuthal equidistant projection finding the coordinates edges in
    Cartesian space if requested.

    Parameters
    ----------
    x, y : array 1D.
        Cartesian coordinate vectors in meters unless R is defined in
        different units in the projparams parameter.
    projparams : dict or str
        Projection parameters passed to pyproj.Proj. If this parameter is a
        dictionary with a 'proj' key equal to 'pyart_aeqd' then a azimuthal
        equidistant projection will be used that is native to Py-ART and
        does not require pyproj to be installed. In this case a
        non-default value of R can be specified by setting the 'R' key to the
        desired value.
    edges : bool, optional
        True to calculate the coordinates of the geographic edges by
        interpolating between Cartesian points and extrapolating at the
        boundaries. False to calculate the coordinate centers.

    Returns
    -------
    lon, lat : array
        Longitude and latitude of the Cartesian coordinates in degrees.

    """
    if edges:
        if len(x) > 1:
            x = _interpolate_axes_edges(x)
        if len(y) > 1:
            y = _interpolate_axes_edges(y)
    x, y = np.meshgrid(x, y)
    return cartesian_to_geographic(x, y, projparams)


def cartesian_to_geographic_aeqd(x, y, lon_0, lat_0, R=6370997.):
    """
    Azimuthal equidistant Cartesian to geographic coordinate transform.

    Transform a set of Cartesian/Cartographic coordinates (x, y) to
    geographic coordinate system (lat, lon) using a azimuthal equidistant
    map projection [1].

    .. math::

        lat = \\arcsin(\\cos(c) * \\sin(lat_0) +
                       (y * \\sin(c) * \\cos(lat_0) / \\rho))

        lon = lon_0 + \\arctan2(
            x * \\sin(c),
            \\rho * \\cos(lat_0) * \\cos(c) - y * \\sin(lat_0) * \\sin(c))

        \\rho = \\sqrt(x^2 + y^2)

        c = \\rho / R

    Where x, y are the Cartesian position from the center of projection;
    lat, lon the corresponding latitude and longitude; lat_0, lon_0 are the
    latitude and longitude of the center of the projection; R is the radius of
    the earth (defaults to ~6371 km). lon is adjusted to be between -180 and
    180.

    Parameters
    ----------
    x, y : array-like
        Cartesian coordinates in the same units as R, typically meters.
    lon_0, lat_0 : float
        Longitude and latitude, in degrees, of the center of the projection.
    R : float, optional
        Earth radius in the same units as x and y. The default value is in
        units of meters.

    Returns
    -------
    lon, lat : array
        Longitude and latitude of Cartesian coordinates in degrees.

    References
    ----------
    .. [1] Snyder, J. P. Map Projections--A Working Manual. U. S. Geological
        Survey Professional Paper 1395, 1987, pp. 191-202.

    """
    x = np.asarray(x)
    y = np.asarray(y)

    lat_0_rad = np.deg2rad(lat_0)
    lon_0_rad = np.deg2rad(lon_0)
    sin_lat_0 = np.sin(lat_0_rad)
    cos_lat_0 = np.cos(lat_0_rad)

    def project(x, y):
        rho = np.hypot(x, y)
        c = rho / R
        sin_c = np.sin(c)
        cos_c = np.cos(c)
        with np.errstate(invalid="ignore", divide="ignore"):
            arcsin_arg = cos_c * sin_lat_0 + np.divide(y * sin_c * cos_lat_0, rho)
        lat_rad = np.arcsin(np.clip(arcsin_arg, -1.0, 1.0))
        lat_rad = np.where(rho == 0, lat_0_rad, lat_rad)
        lat_deg = np.rad2deg(lat_rad)

        x1 = x * sin_c
        x2 = rho * cos_lat_0 * cos_c - y * sin_lat_0 * sin_c
        lon_rad = lon_0_rad + np.arctan2(x1, x2)
        lon_deg = np.rad2deg(lon_rad)
        shifted = lon_deg + 180.0
        if np.any(shifted >= 360.0) or np.any(shifted < 0.0):
            shifted = shifted % 360.0
        lon_deg = shifted - 180.0

        return lon_deg, lat_deg

    # Bound temporary arrays for full sweeps. Preserve the general broadcasting
    # path for scalar points, coordinate vectors and variable projection origins.
    if (x.ndim != 2 or x.shape != y.shape or x.size <= 32768
            or np.ndim(lon_0) or np.ndim(lat_0) or np.ndim(R)):
        return project(x, y)

    if (x.dtype == y.dtype == np.float64 and np.asarray(sin_lat_0).dtype == np.float64
            and np.asarray(lon_0_rad).dtype == np.float64 and np.asarray(R).dtype == np.float64):
        return _project_gates(x, y, lon_0_rad, lat_0_rad, sin_lat_0, cos_lat_0, R)
    rows = max(1, 16384 // x.shape[1])
    for start in range(0, x.shape[0], rows):
        block = slice(start, start + rows)
        lon, lat = project(x[block], y[block])
        if start == 0:
            longitude = np.empty(x.shape, dtype=lon.dtype)
            latitude = np.empty(x.shape, dtype=lat.dtype)
        longitude[block], latitude[block] = lon, lat
    return longitude, latitude


def _project_gates(x, y, lon0, lat0, sin_lat, cos_lat, radius):
    """Evaluate the same AEQD equations with bounded scratch space per sweep."""
    longitude = np.empty_like(x)
    latitude = np.empty_like(y)
    degrees_per_radian = 180.0 / np.pi
    rows = max(1, 65536 // x.shape[1])
    scratch = np.empty((3, min(rows, len(x)), x.shape[1]), dtype=x.dtype)
    for start in range(0, len(x), rows):
        part = slice(start, start + rows)
        xx, yy = x[part], y[part]
        lon, lat = longitude[part], latitude[part]
        rho, sin_c, cos_c = scratch[:, :len(xx)]
        np.hypot(xx, yy, out=rho)
        np.divide(rho, radius, out=lon)
        np.cos(lon, out=cos_c)
        np.sin(lon, out=sin_c)

        np.multiply(yy, sin_c, out=lat)
        lat *= cos_lat
        with np.errstate(invalid="ignore", divide="ignore"):
            lat /= rho
        np.multiply(cos_c, sin_lat, out=lon)
        lat += lon
        np.clip(lat, -1.0, 1.0, out=lat)
        np.arcsin(lat, out=lat)
        np.copyto(lat, lat0, where=rho == 0)
        lat *= degrees_per_radian

        np.multiply(yy, sin_lat, out=lon)
        lon *= sin_c
        rho *= cos_lat
        rho *= cos_c
        rho -= lon
        np.multiply(xx, sin_c, out=lon)
        np.arctan2(lon, rho, out=lon)
        lon += lon0
        lon *= degrees_per_radian
        lon += 180.0
        if np.any(lon >= 360.0) or np.any(lon < 0):
            lon %= 360.0
        lon -= 180.0
    return longitude, latitude
