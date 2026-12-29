"""Check all native distribution tags before any release or upload."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import zipfile

from packaging.utils import parse_sdist_filename, parse_wheel_filename
from packaging.version import Version


def expected_targets():
    interpreters = ("cp39", "cp310", "cp311", "cp312", "cp313", "cp314", "cp315")
    platforms = ("manylinux_x86_64", "manylinux_aarch64", "macosx_x86_64", "macosx_arm64",
                 "win_amd64", "win_arm64")
    return {
        (py, platform) for py in interpreters for platform in platforms
        if platform != "win_arm64" or py not in {"cp39", "cp310"}
    }


def platform_family(tag):
    if tag in {"win_amd64", "win_arm64"}:
        return tag
    for prefix, archs in (("manylinux", ("x86_64", "aarch64")), ("macosx_", ("x86_64", "arm64"))):
        for arch in archs:
            if tag.startswith(prefix) and tag.endswith("_" + arch):
                return prefix.rstrip("_") + "_" + arch
    raise ValueError(f"Unexpected platform tag {tag}")


def verify(directory, release_version, *, defer_macos_arm64=False):
    paths = sorted(directory.iterdir())
    expected = expected_targets()
    if defer_macos_arm64:
        if release_version != "1.1.0":
            raise ValueError("Staged Apple silicon uploads apply only to 1.1.0")
        expected = {target for target in expected if target[1] != "macosx_arm64"}
    seen = set()
    sources = []
    extensions = ["pycwr/core/RadarGridC"]
    if Version(release_version).release[:2] >= (1, 1):
        extensions.append("pycwr/io/_codes")
    for path in paths:
        if path.name.endswith(".tar.gz"):
            sources.append(parse_sdist_filename(path.name))
            continue
        name, version, _, tags = parse_wheel_filename(path.name)
        if name != "pycwr" or str(version) != release_version:
            raise ValueError(f"Unexpected project or version in {path.name}")
        targets = {(tag.interpreter, platform_family(tag.platform)) for tag in tags}
        if len(targets) != 1 or any(tag.abi != tag.interpreter for tag in tags):
            raise ValueError(f"Ambiguous platform or ABI in {path.name}")
        target = targets.pop()
        if target in seen or target not in expected:
            raise ValueError(f"Duplicate or unexpected wheel for {target}")
        seen.add(target)
        suffix = ".pyd" if target[1].startswith("win_") else ".so"
        with zipfile.ZipFile(path) as archive:
            for module in extensions:
                if not any(entry.startswith(module + ".") and entry.endswith(suffix)
                           for entry in archive.namelist()):
                    raise ValueError(f"Missing compiled {module} extension in {path.name}")
    if len(sources) != 1 or sources[0][0] != "pycwr" or str(sources[0][1]) != release_version:
        raise ValueError(f"Expected exactly one source distribution for {release_version}")
    if seen != expected:
        raise ValueError(f"Missing wheels for {sorted(expected - seen)}")
    manifest = "".join(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n" for path in paths)
    (directory / "SHA256SUMS").write_text(manifest, encoding="ascii")
    print(f"Verified {len(seen)} compiled wheels and one source distribution")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("release_version")
    parser.add_argument("--defer-macos-arm64", action="store_true")
    verify(**vars(parser.parse_args()))
