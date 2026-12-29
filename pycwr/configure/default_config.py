# -*- coding: utf-8 -*-
"""
Configuration file for the PRD Object , modified from Py-art
注意：距离单位统一到m
"""

from ._color_tables import TABLES as _COLOR_TABLES

FILL_VALUE = -9999.0
_LIGHT_SPEED = 2.99792458e8
HYDROMETEOR_CLASS_NAMES_ZH = (
    "毛毛雨",
    "雨",
    "冰晶",
    "干雪聚合体",
    "湿雪",
    "竖直冰晶",
    "低密度霰",
    "高密度霰",
    "冰雹",
    "大水滴",
)
HYDROMETEOR_CLASS_SHORT_LABELS_ZH = tuple(
    "%d %s" % (index + 1, name) for index, name in enumerate(HYDROMETEOR_CLASS_NAMES_ZH)
)
# Table 15 indexes categories differently from pycwr HID. Both ice
# orientations and graupel densities share colours. Hail has no specific
# entry and takes the "unknown" swatch without changing its class ID.
HYDROMETEOR_CLASS_COLORS = tuple(
    _COLOR_TABLES["hcl"].colors[level - 2] for level in (2, 3, 9, 7, 8, 9, 10, 10, 11, 4)
)

DEFAULT_METADATA = {
    # Metadata for radar attributes. These closely follow the CF/Radial
    # standard

    'azimuth': {
        'units': 'degrees',
        'standard_name': 'beam_azimuth_angle',
        'long_name': 'azimuth_angle_from_true_north',
        'axis': 'radial_azimuth_coordinate',
        'comment': 'Azimuth of antenna relative to true north'},

    'elevation': {
        'units': 'degrees',
        'standard_name': 'beam_elevation_angle',
        'long_name': 'elevation_angle_from_horizontal_plane',
        'axis': 'radial_elevation_coordinate',
        'comment': 'Elevation of antenna relative to the horizontal plane'},

    'range': {
        'units': 'meters',
        'standard_name': 'projection_range_coordinate',
        'long_name': 'range_to_measurement_volume',
        'axis': 'radial_range_coordinate',
        'spacing_is_constant': 'true',
        'comment': (
            'Coordinate variable for range. Range to center of each bin.')},

    'time': {
        'standard_name': 'time',
        'long_name': 'time_in_seconds_since_volume_start',
        'calendar': 'gregorian',
        'comment': ('Coordinate variable for time. '
                    'Time at the center of each ray, in fractional seconds '
                    'since the global variable time_coverage_start')},
    'start_time': {
        'standard_name': 'start_time',
        'long_name': 'UTC_time_at_volume_start',
        'calendar': 'gregorian',
        'comment': ('Coordinate variable for time. '
                    'Time at the center of each ray, in fractional seconds '
                    'since the global variable time_coverage_start')},
    'end_time': {
        'standard_name': 'end_time',
        'long_name': 'UTC_time_at_volume_end',
        'calendar': 'gregorian',
        'comment': ('Coordinate variable for time. '
                    'Time at the center of each ray, in fractional seconds '
                    'since the global variable time_coverage_start')},

    'fixed_angle': {
        'long_name': 'Target angle for sweep',
        'units': 'degrees',
        'standard_name': 'target_fixed_angle'},

    'rays_per_sweep': {
        'long_name': 'Number of rays in each sweep',
        'units': 'count'},

    'latitude': {
        'long_name': 'Latitude',
        'standard_name': 'Latitude',
        'units': 'degrees_north'},
    'lat': {
        'long_name': 'Latitude',
        'standard_name': 'Latitude',
        'units': 'degrees_north'},
    'y': {
        'long_name': 'distance from radar in north',
        'standard_name': 'distance in y',
        'units': 'meters'},

    'longitude': {
        'long_name': 'Longitude',
        'standard_name': 'Longitude',
        'units': 'degrees_east'},

    'lon': {
        'long_name': 'Longitude',
        'standard_name': 'Longitude',
        'units': 'degrees_east'},

    'x': {
        'long_name': 'distance from radar in east',
        'standard_name': 'distance in x',
        'units': 'meters'},

    'altitude': {
        'long_name': 'Altitude',
        'standard_name': 'Altitude',
        'units': 'meters',
        'positive': 'up'},
    'z': {
        'long_name': 'sea surface level',
        'standard_name': 'altitude in z',
        'positive': 'up',
        'units': 'meters'},

    'nyquist_velocity': {
        'units': 'meters_per_second',
        'comments': "Unambiguous velocity",
        'meta_group': 'instrument_parameters',
        'long_name': 'Nyquist velocity'},

    'unambiguous_range': {
        'units': 'meters',
        'comments': 'Unambiguous range',
        'meta_group': 'instrument_parameters',
        'long_name': 'Unambiguous range'},
    'frequency': {
        'units': 'GHZ',
        'meta_group': 'instrument_parameters',
        'long_name': 'Radiation frequency'},

    # Reflectivity fields
    'reflectivity': {
        'units': 'dBZ',
        'standard_name': 'equivalent_reflectivity_factor',
        'long_name': 'Reflectivity',
        'valid_max': 80.0,
        'valid_min': -30.0,
        'coordinates': 'elevation azimuth range'},
    "corrected_reflectivity": {
        'units': 'dBZ',
        'standard_name': 'corrected_equivalent_reflectivity_factor',
        'long_name': 'Corrected reflectivity',
        'valid_max': 80.0,
        'valid_min': -30.0,
        'coordinates': 'elevation azimuth range'},
    'scan_type':{
        'units': "string",
        'standard_name':"radar scan type",
        'long_name':"Type of scan, one of 'ppi', 'rhi', 'sector' or 'other'"
    },
    'total_power': {
        'units': 'dBZ',
        'standard_name': 'equivalent_reflectivity_factor',
        'long_name': 'Total power',
        'valid_max': 80.0,
        'valid_min': -30.0,
        'coordinates': 'elevation azimuth range'},

    # Velocity fields
    'velocity': {
        'units': 'meters_per_second',
        'standard_name': 'radial_velocity_of_scatterers_away_from_instrument',
        'long_name': 'Mean dopper velocity',
        'valid_max': 50.0,
        'valid_min': -50.0,
        'coordinates': 'elevation azimuth range'},

    "corrected_velocity": {
        'units': 'meters_per_second',
        'standard_name': 'corrected_radial_velocity_of_scatterers_away_from_instrument',
        'valid_max': 50.0,
        'valid_min': -50.0,
        'long_name': 'Corrected mean doppler velocity',
        'coordinates': 'elevation azimuth range'},

    # Spectrum width fields
    'spectrum_width': {
        'units': 'meters_per_second',
        'standard_name': 'doppler_spectrum_width',
        'long_name': 'Doppler spectrum width',
        'valid_max': 30.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},

    'spectrum_width_corrected': {
        'units': 'meters_per_second',
        'standard_name': 'corrected_doppler_spectrum_width',
        'long_name': 'Corrected Doppler spectrum width',
        'valid_max': 30.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},

    # Dual-polarization fields
    'differential_reflectivity': {
        'units': 'dB',
        'standard_name': 'log_differential_reflectivity_hv',
        'long_name': 'Differential reflectivity',
        'valid_max': 8.0,
        'valid_min': -2.0,
        'coordinates': 'elevation azimuth range'},
    'corrected_differential_reflectivity': {
        'units': 'dB',
        'standard_name': 'corrected_log_differential_reflectivity_hv',
        'long_name': 'Corrected Differential reflectivity',
        'valid_max': 8.0,
        'valid_min': -2.0,
        'coordinates': 'elevation azimuth range'},

    'cross_correlation_ratio': {
        'units': 'ratio',
        'standard_name': 'cross_correlation_ratio_hv',
        'long_name': 'Cross correlation ratio (RHOHV)',
        'valid_max': 1.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},

    'normalized_coherent_power': {
        'units': 'ratio',
        'standard_name': 'normalized_coherent_power',
        'long_name': 'Normalized coherent power',
        'valid_max': 1.0,
        'valid_min': 0.0,
        'comment': 'Also know as signal quality index (SQI)',
        'coordinates': 'elevation azimuth range'},

    'differential_phase': {
        'units': 'degrees',
        'standard_name': 'differential_phase_hv',
        'long_name': 'Differential phase (PhiDP)',
        'valid_max': 360.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},
    'specific_differential_phase': {
        'units': 'degrees/km',
        'standard_name': 'specific_differential_phase_hv',
        'long_name': 'Specific differential phase (KDP)',
        'valid_max': 5,
        'valid_min': -2,
        'coordinates': 'elevation azimuth range'},
    'corrected_specific_differential_phase': {
        'units': 'degrees/km',
        'standard_name': 'corrected_specific_differential_phase_hv',
        'long_name': 'Quality-controlled specific differential phase (KDP)',
        'valid_max': 5,
        'valid_min': -2,
        'coordinates': 'elevation azimuth range'},
    'smoothed_differential_phase': {
        'units': 'degrees',
        'standard_name': 'smoothed_differential_phase_hv',
        'long_name': 'Smoothed differential phase (PhiDP)',
        'valid_max': 360.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},
    'differential_phase_texture': {
        'units': 'degrees',
        'standard_name': 'differential_phase_texture',
        'long_name': 'Differential phase texture',
        'valid_max': 180.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},
    'path_integrated_attenuation': {
        'units': 'dB',
        'standard_name': 'path_integrated_attenuation',
        'long_name': 'Path integrated attenuation',
        'coordinates': 'elevation azimuth range'},
    'path_integrated_differential_attenuation': {
        'units': 'dB',
        'standard_name': 'path_integrated_differential_attenuation',
        'long_name': 'Path integrated differential attenuation',
        'coordinates': 'elevation azimuth range'},
    'meteorological_echo_mask': {
        'units': 'unitless',
        'standard_name': 'meteorological_echo_mask',
        'long_name': 'Meteorological echo mask',
        'flag_values': [0, 1],
        'flag_meanings': 'non_meteorological meteorological',
        'coordinates': 'elevation azimuth range'},
    'quality_control_mask': {
        'units': 'unitless',
        'standard_name': 'quality_control_mask',
        'long_name': 'Quality control mask after despeckling',
        'flag_values': [0, 1],
        'flag_meanings': 'rejected accepted',
        'coordinates': 'elevation azimuth range'},
    'clear_air_echo_mask': {
        'units': 'unitless',
        'standard_name': 'clear_air_echo_mask',
        'long_name': 'Likely clear-air echo mask',
        'flag_values': [0, 1],
        'flag_meanings': 'other_echo likely_clear_air_echo',
        'coordinates': 'elevation azimuth range'},
    'clutter_flag':{
        'standard_name': 'clutter_flag',
    },
    'hydro_class':{
        'standard_name': 'hydro_class',
        'long_name': 'Hydrometeor classification',
        'units': 'class_id',
        'flag_values': list(range(1, len(HYDROMETEOR_CLASS_NAMES_ZH) + 1)),
        'flag_meanings': 'drizzle rain ice_crystals dry_aggregates_snow wet_snow vertical_ice low_density_graupel high_density_graupel hail big_drops',
        'hydrometeor_class_names_zh': ", ".join(HYDROMETEOR_CLASS_NAMES_ZH),
    },
    "horizontal_signal_noise_ratio":{
        'units': 'dB',
        'standard_name': 'horizontal signal noise ratio',
    },
    "vertical_signal_noise_ratio":{
        'units': 'dB',
        'standard_name': 'vertical signal noise_ratio',
    },
    "flag_of_rpv_data":{
        'standard_name': 'flag of rpv data',
    },
    # Depolarization ratio fields
    'linear_depolarization_ratio': {
        'units': 'dB',
        'standard_name': 'log_linear_depolarization_ratio_hv',
        'long_name': 'Linear depolarization ratio',
        'valid_max': 0,
        'valid_min': -40.0,
        'coordinates': 'elevation azimuth range'},
    "clutter_phase_alignment":{
        'units': 'ratio',
        'standard_name': 'clutter_phase_alignment',
        'long_name': 'clutter phase alignment',
        'valid_max': 1.0,
        'valid_min': 0.0,
        'coordinates': 'elevation azimuth range'},
    "beam_width":{
        'units': 'degrees',
        'long_name': 'Nominal angular spacing for a full azimuth sweep',
        'comment': 'Estimated as 360 degrees divided by rays per sweep. The antenna beam width may differ.',
        'coordinates': 'sweep'},
}

# CINRAD files
CINRAD_field_mapping = {
    # moment: radar field name
    'dBT':'total_power',
    'dBZ': "reflectivity",
    'V': "velocity",
    'W': "spectrum_width",
    'SQI':'normalized_coherent_power',
    'CPA': 'clutter_phase_alignment',
    'ZDR': "differential_reflectivity",
    'LDR': "linear_depolarization_ratio",
    'CC': "cross_correlation_ratio",
    'PhiDP': "differential_phase",
    'KDP': "specific_differential_phase",
    'KDPc': "corrected_specific_differential_phase",
    'CP': "clutter_probability",
    'Flag': "flag_of_rpv_data",
    'HCL': "hydro_class",
    'CF': "clutter_flag",
    'PhiDP_smooth': "smoothed_differential_phase",
    'PhiDP_texture': "differential_phase_texture",
    'PIA': "path_integrated_attenuation",
    'PIA_ZDR': "path_integrated_differential_attenuation",
    'METEO_MASK': "meteorological_echo_mask",
    'CLEAR_AIR_MASK': "clear_air_echo_mask",
    'QC_MASK': "quality_control_mask",
    'Zc': "corrected_reflectivity",
    'Vc': "corrected_velocity",
    'Wc': "spectrum_width_corrected",
    'SNRH': "horizontal_signal_noise_ratio",
    'SNRV': "vertical_signal_noise_ratio",
    'ZDRc': "corrected_differential_reflectivity"
}


def _moment_metadata(name):
    """Copy field attributes without treating nominal limits as missing-data rules."""
    key = CINRAD_field_mapping.get(name, name)
    attrs = DEFAULT_METADATA.get(key, {}).copy()
    # NetCDF readers mask real observations and QC results outside these limits.
    if key in ("reflectivity", "total_power", "cross_correlation_ratio",
               "differential_reflectivity", "corrected_differential_reflectivity",
               "specific_differential_phase", "corrected_specific_differential_phase"):
        attrs.pop("valid_min", None)
        attrs.pop("valid_max", None)
    return attrs


CINRAD_COLORMAP = {
    "reflectivity": 'CN_ref',
    "corrected_reflectivity": 'CN_ref',
    "total_power": 'CN_ref',
    "signal_to_noise_ratio": 'pyart_Carbone17',
    "velocity": 'CN_vel',
    "corrected_velocity": 'pyart_BuDRd18',
    "simulated_velocity": 'pyart_BuDRd18',
    "eastward_wind_component": 'pyart_BuDRd18',
    "northward_wind_component": 'pyart_BuDRd18',
    "vertical_wind_component": 'pyart_BuDRd18',
    "spectrum_width": 'pyart_NWS_SPW',
    "spectrum_width_corrected": 'pyart_NWS_SPW',
    "normalized_coherent_power": 'pyart_Carbone17',
    "differential_reflectivity": 'pyart_RefDiff',
    "corrected_differential_reflectivity": 'pyart_RefDiff',
    "cross_correlation_ratio": 'pyart_RefDiff',
    "differential_phase": 'pyart_RefDiff',
    "unfolded_differential_phase": 'pyart_Wild25',
    "corrected_differential_phase": 'pyart_Wild25',
    "specific_differential_phase": 'pyart_RefDiff',
    "corrected_specific_differential_phase": 'pyart_Theodore16',
    "linear_depolarization_ratio": 'pyart_SCook18',
    "linear_depolarization_ratio_h": 'pyart_SCook18',
    "linear_depolarization_ratio_v": 'pyart_SCook18',
    "rain_rate": 'pyart_RRate11',
    "radar_estimated_rain_rate": 'pyart_RRate11',
    "radar_echo_classification": 'pyart_LangRainbow12',
    "specific_attenuation": 'pyart_Carbone17',
    "differential_phase_texture": 'pyart_BlueBrown11',
    "height": 'pyart_SCook18',
    "interpolated_profile": 'pyart_SCook18',
}

CINRAD_field_bins = {
    # moment: radar field name
    'total_power':16,
    "reflectivity":16,
    "velocity":17,
    "spectrum_width":16,
    "spectrum_width_corrected":16,
    'normalized_coherent_power':16,
    "differential_reflectivity":16,
    "linear_depolarization_ratio":16,
    "cross_correlation_ratio":16,
    "differential_phase":12,
    "specific_differential_phase":12,
    "clutter_flag":16,
    "corrected_reflectivity":16,
    "corrected_velocity":17,
    "signal_to_noise_ratio": 16,
    "simulated_velocity": 16,
    "eastward_wind_component": 16,
    "northward_wind_component": 16,
    "vertical_wind_component": 16,
    "corrected_differential_reflectivity": 16,
    "unfolded_differential_phase": 16,
    "corrected_differential_phase": 16,
    "corrected_specific_differential_phase": 16,
    "linear_depolarization_ratio_h": 16,
    "linear_depolarization_ratio_v": 16,
    "rain_rate": 16,
    "radar_estimated_rain_rate": 16,
    "radar_echo_classification": 16,
    "specific_attenuation": 16,
    "differential_phase_texture": 16,
    "height": 16,
    "interpolated_profile": 16,
}

CINRAD_field_normvar = {
    # moment: radar field name
    'total_power':(-5,75),
    "reflectivity":(-5,75),
    "velocity":(-28,28),
    "spectrum_width":(0,16),
    "spectrum_width_corrected":(0,16),
    'normalized_coherent_power':-1,
    "differential_reflectivity":(-2,8),
    "linear_depolarization_ratio":-1,
    "cross_correlation_ratio":(0,1),
    "differential_phase":(0,180),
    "specific_differential_phase":(-1,6),
    "clutter_flag":-1,
    "corrected_reflectivity":(-5,75),
    "corrected_velocity":(-28, 28),
    "signal_to_noise_ratio": -1,
    "simulated_velocity": -1,
    "eastward_wind_component": -1,
    "northward_wind_component": -1,
    "vertical_wind_component": -1,
    "corrected_differential_reflectivity": -1,
    "unfolded_differential_phase": -1,
    "corrected_differential_phase": -1,
    "corrected_specific_differential_phase": -1,
    "linear_depolarization_ratio_h": -1,
    "linear_depolarization_ratio_v": -1,
    "rain_rate": -1,
    "radar_estimated_rain_rate": -1,
    "radar_echo_classification": -1,
    "specific_attenuation": -1,
    "differential_phase_texture": -1,
    "height": -1,
    "interpolated_profile": -1,
}
