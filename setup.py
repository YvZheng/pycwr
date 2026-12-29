# -*- coding: utf-8 -*-
import os
from pathlib import Path
import sys

from setuptools import Extension, find_namespace_packages, setup

ROOT = Path(__file__).resolve().parent
EXTENSION_MODULES = ("pycwr.core.RadarGridC", "pycwr.io._codes")

DISTNAME = "pycwr"
AUTHOR = "pycwr developers"
AUTHOR_EMAIL = "YuZheng1206@outlook.com"
URL = "https://github.com/YvZheng/pycwr"
LICENSE = "PolyForm-Noncommercial-1.0.0"
PYTHON_REQUIRES = ">=3.9"


def _requirements(filename):
    # The full pip file includes the base requirements, already in install_requires.
    lines = (ROOT / filename).read_text(encoding="utf-8").splitlines()
    return [line for line in lines if line and not line.startswith(("#", "-r "))]


INSTALL_REQUIRES = _requirements("requirements-core.txt")
EXTRAS_REQUIRE = {
    "netcdf": ["netCDF4"],
    "fast": ["indexed-bzip2>=2.1,<3"],
    "full": _requirements("requirements-full.txt"),
}
DESCRIPTION = "Chinese weather radar I/O, geometry, QC, plotting and compositing"
LONG_DESCRIPTION = (ROOT / "README.md").read_text(encoding="utf-8")
PLATFORMS = ["Linux", "Mac OS-X", "Windows"]
CLASSIFIERS = [
    "Development Status :: 5 - Production/Stable",
    "Intended Audience :: Science/Research",
    "Intended Audience :: Developers",
    "Programming Language :: Python",
    "Programming Language :: Python :: 3",
    "Programming Language :: Python :: 3.9",
    "Programming Language :: Python :: 3.10",
    "Programming Language :: Python :: 3.11",
    "Programming Language :: Python :: 3.12",
    "Programming Language :: Python :: 3.13",
    "Programming Language :: Python :: 3.14",
    "Programming Language :: Python :: 3.15",
    "Topic :: Scientific/Engineering",
    "Topic :: Scientific/Engineering :: Atmospheric Science",
    "Operating System :: OS Independent",
]


def _build_extensions():
    import numpy

    include_dirs = [numpy.get_include()]
    try:
        from Cython.Build import cythonize
    except ImportError:
        cythonize = None

    # Strip local symbols only for default Linux builds. Keep custom debug flags.
    compact = sys.platform.startswith("linux") and not (os.getenv("CFLAGS") or os.getenv("LDFLAGS"))
    extensions = []
    for name in EXTENSION_MODULES:
        base = Path(*name.split("."))
        pyx, source = base.with_suffix(".pyx"), base.with_suffix(".c")
        if cythonize is not None and (ROOT / pyx).exists():
            source = pyx
        elif not (ROOT / source).exists() or (
            (ROOT / pyx).exists() and (ROOT / source).stat().st_mtime_ns < (ROOT / pyx).stat().st_mtime_ns
        ):
            raise RuntimeError(f"Install Cython to regenerate {source} from {pyx}.")
        extensions.append(Extension(name, [str(source)], include_dirs=include_dirs,
                                    extra_compile_args=["-g0"] if compact else [],
                                    extra_link_args=["-s"] if compact else []))

    if cythonize is not None:
        extensions = cythonize(extensions, force=True, compiler_directives={"language_level": "3"})
    return extensions


setup(
    name=DISTNAME,
    version="1.0.10",
    author=AUTHOR,
    license=LICENSE,
    author_email=AUTHOR_EMAIL,
    description=DESCRIPTION,
    long_description=LONG_DESCRIPTION,
    long_description_content_type="text/markdown",
    python_requires=PYTHON_REQUIRES,
    install_requires=INSTALL_REQUIRES,
    extras_require=EXTRAS_REQUIRE,
    url=URL,
    platforms=PLATFORMS,
    classifiers=CLASSIFIERS,
    include_package_data=True,
    # MANIFEST.in includes both sources for rebuilding from the sdist.
    exclude_package_data={"": ["*.c", "*.pyx"]},
    package_data={
        "pycwr": [
            "data/*",
            "draw/colormap/balance-rgb.txt",
            "GraphicalInterface/templates/*.html",
            "GraphicalInterface/static/*",
        ],
    },
    packages=find_namespace_packages(include=["pycwr", "pycwr.*"]),
    ext_modules=_build_extensions(),
    zip_safe=False,
)
