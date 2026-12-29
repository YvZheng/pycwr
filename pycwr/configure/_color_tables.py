"""QX/T 836—2026 numerical colour tables, independent of Matplotlib.

The first row (low signal) is black in each printed table. Store the
remaining left-inclusive thresholds and RGB triplets, in printed order.
A bounded final interval or categorical labels are specified explicitly.
"""
from typing import NamedTuple, Optional


class ColorTable(NamedTuple):
    number: int
    units: str
    levels: tuple
    colors: tuple
    stop: Optional[float] = None
    categories: tuple = ()


def _rgb(values):
    return tuple("#" + value for value in values.split())


# Tables 3 and 4 are identical in the first printing. Section 6 also
# describes a signed velocity scale. Its negative half is not tabulated.
_SPEED_RGB = _rgb("e0e0e0 7ce0e0 00e0e0 00b0b0 00fefe 00c400 008000 fefe00 "
                  "fed200 fe7c00 feb0b0 af5858 800000 bc0000 ff0000")

TABLES = {
    "reflectivity": ColorTable(
        1, "dBZ", (5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75),
        _rgb("9c9c9c c0c0fe 7a72ee 1e26d0 a6fca8 00ea00 10921a fcf464 "
             "c8c802 8c8c00 feacac fe6454 ee0230 9854c8 e700ff"),
    ),
    "clear_air": ColorTable(
        2, "dBZ", (-32, -25, -20, -15, -10, -5, 0, 5, 10, 15, 20, 25, 30, 35, 40),
        _rgb("2c2c2c 3c3c3c 4c4c4c 5c5c5c 6c6c6c 7c7c7c 8c8c8c 9c9c9c "
             "c0c0fe 7a72ee 1e26d0 a6fca8 00ea00 10921a fcf464"),
    ),
    "velocity": ColorTable(
        3, "m/s", (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
        _SPEED_RGB,
    ),
    "spectrum_width": ColorTable(
        4, "m/s", (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
        _SPEED_RGB,
    ),
    "echo_top": ColorTable(
        5, "km", (0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15, 17, 18, 20, 21),
        _rgb("b4b4b4 767676 00e0ff 00b0ff 0090cc 320096 00fb90 00bb00 "
             "00ef00 febf00 ffff00 800000 ae0000 ff0000 e700ff"),
    ),
    "vil": ColorTable(
        6, "kg/m²", (1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70),
        _rgb("9c9c9c 767676 000080 0000ff 00fb90 00bb00 ffff70 d0d060 "
             "faaaaa ee8c8c c97070 ff6060 da0000 ae0000 e700ff"),
    ),
    "shear": ColorTable(
        7, "10⁻⁴ s⁻¹", (0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 150, 200, 250),
        _rgb("767676 aaaaaa 320096 0080fe 00fefe 008e00 00ba00 00fe00 "
             "cb6400 feaa00 fefe00 ae0000 fe0000 fe7c7c ffffff"),
    ),
    "accumulation": ColorTable(
        8, "mm", (0, 2.5, 5, 10, 20, 25, 30, 35, 40, 50, 60, 70, 100, 150, 250),
        _rgb("aaaaaa 767676 00ffff 00afaf 00ff00 008f00 ff00ff af327d "
             "0000ff 320096 ffff00 ffaa00 ff0000 ae0000 ffffff"),
    ),
    "zdr": ColorTable(
        9, "dB", (-4, -3, -2, -1, 0, 0.2, 0.5, 0.8, 1, 1.5, 2, 2.5, 3, 4, 5),
        _rgb("464646 6e6e6e 969696 c8c8c8 dcf0dc 00c027 00e80a 24ff24 "
             "ffff1e ffe600 ffbc00 ff5e00 f20f00 bb003a ff00ff"),
    ),
    # Table 10 has two misprints. The 2 dB spacing fixes [-22,-20) and [-6,-4).
    "ldr": ColorTable(
        10, "dB", (-28, -26, -24, -22, -20, -18, -16, -14, -12, -10, -8, -6, -4, -2, 0),
        _rgb("00efef 00babf 00837d 008938 00b729 00da0d 00ff00 ffff3b "
             "fff000 ffc600 ffa500 ff7200 ff1f00 c10000 d400aa"),
    ),
    "correlation": ColorTable(
        11, "", (0, 0.3, 0.6, 0.7, 0.8, 0.85, 0.9, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1),
        _rgb("00efef 00837d 008938 00b729 00da0d 00ff00 ffff3b fff000 "
             "ffc600 ffa500 ff7200 ff1f00 c10000 d400aa 7c007c"),
    ),
    "phase": ColorTable(
        12, "°", (0, 24, 48, 72, 96, 120, 144, 168, 192, 216, 240, 264, 288, 312, 336),
        _rgb("003cff 00efef 00babf 00837d 008938 00b729 00da0d 00ff00 "
             "ffff3b fff000 ffc600 ffa500 ff7200 ff1f00 c10000"),
        stop=360,
    ),
    "kdp": ColorTable(
        13, "°/km", (-0.8, -0.4, -0.1, 0.1, 0.15, 0.22, 0.33, 0.5, 0.75, 1.1, 1.7, 2.4, 3.1, 7, 20),
        _rgb("00ffff 00a8ac b4b4b4 b4b4b4 00c027 00e80a 24ff24 ffff1e "
             "ffe600 ffbc00 ff9800 ff5e00 f20f00 bb003a ff00ff"),
    ),
    # Use the numeric RGB (255,255,0) for [80,100), not the swatch.
    "rain_rate": ColorTable(
        14, "mm/h", (0.1, 0.2, 0.5, 0.8, 1, 2, 5, 8, 10, 20, 50, 80, 100, 200, 500),
        _rgb("003cff 00efef 00babf 00837d 008938 00b729 00da0d 00ff00 "
             "ffff3b fff000 ffc600 ffff00 ff7200 ff1f00 c10000"),
    ),
    "hcl": ColorTable(
        15, "", (2, 3, 4, 5, 6, 7, 8, 9, 10, 11),
        _rgb("00fb90 00bb00 ff0000 9c9c9c 767676 00ffff 0090ff ffb0b0 "
             "d28484 e700ff"),
        categories=("小雨", "大雨", "大雨滴", "晴空回波", "地物", "干雪", "湿雪", "冰晶", "霰", "未知"),
    ),
    "rms": ColorTable(
        16, "m/s", (0, 2, 4, 6, 8, 10),
        _rgb("00fe00 fefe00 fe0000 00eefe fe70fe fefefe"),
    ),
    # Section 20 covers graphic symbols, not measured intensities.
    "symbol": ColorTable(0, "", (1,), ("#ffffff",), categories=("Symbol",)),
}


# Appendix A.1 plus pycwr field names, corrected moments and CF aliases.
_ALIASES = {
    "reflectivity": "dBZ dBT Zc R HSR CR SWR RCS WER LRA LRM CAR CAPPI DBZH DBZ corrected_reflectivity total_power",
    "velocity": "V Vc SWV VCS SRR SRM CAV VRAD VRADH corrected_velocity",
    "spectrum_width": "W Wc SW SWW SCS CAS WRADH spectrum_width_corrected",
    "echo_top": "ET echo_top_height",
    "vil": "vertically_integrated_liquid",
    "shear": "CS SWS combined_shear",
    "accumulation": "USP OHP THP STP rainfall_accumulation",
    "zdr": "ZDRc differential_reflectivity corrected_differential_reflectivity",
    "ldr": "linear_depolarization_ratio linear_depolarization_ratio_h linear_depolarization_ratio_v",
    "correlation": "CC RhoHV cross_correlation_ratio",
    "phase": "PhiDP ΦDP PhiDP_smooth differential_phase smoothed_differential_phase corrected_differential_phase",
    "kdp": "KDPc specific_differential_phase corrected_specific_differential_phase",
    "rain_rate": "RR QPE radar_estimated_rain_rate",
    "hcl": "hydro_class",
    "rms": "VWP RMSE root_mean_square_error",
    "symbol": "CRC ETC SWP STI HI M TVS SS UAM VAD CSC ML FTM SPD",
}
NAME_MAP = {name.casefold(): key for key in TABLES
            for name in (key, *_ALIASES.get(key, "").split())}
