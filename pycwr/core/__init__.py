import importlib
import sys
import warnings

from . import RadarGrid

_ABI_WARNINGS = ("numpy.ndarray size changed", "numpy.dtype size changed", "numpy.ufunc size changed")


def _load_radargrid_backend(import_module=None):
    """Load the optional C backend, falling back safely on ABI issues."""
    importer = import_module or importlib.import_module
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            module = importer(".RadarGridC", __name__)
    except ImportError:
        return RadarGrid
    except Exception as exc:
        warnings.warn(
            f"Falling back to pycwr.core.RadarGrid because RadarGridC could not be imported: {exc}",
            RuntimeWarning,
            stacklevel=2,
        )
        return RadarGrid

    if any(fragment in str(item.message) for item in caught for fragment in _ABI_WARNINGS):
        warnings.warn(
            "Falling back to pycwr.core.RadarGrid because RadarGridC appears incompatible with the current NumPy/Python ABI.",
            RuntimeWarning,
            stacklevel=2,
        )
        return RadarGrid

    for warning_message in caught:
        warnings.warn(
            str(warning_message.message),
            warning_message.category,
            stacklevel=2,
        )
    return module


# Select the backend before any consumers bind functions from RadarGridC.
RadarGridC = _load_radargrid_backend()
if RadarGridC is RadarGrid:
    sys.modules[f"{__name__}.RadarGridC"] = RadarGrid

from . import NRadar, PyartRadar, transforms, interop, RadarProduct

__all__ = ["NRadar", "PyartRadar", "transforms", "RadarGrid", "RadarGridC", "RadarProduct", "interop"]
