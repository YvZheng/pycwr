"""Offline structural audit of the 1.0.10 candidate, independent of publishing."""
import base64
import csv
from email.parser import BytesParser
import hashlib
import io
from pathlib import Path
import struct
import sys
import tarfile
import zipfile

from packaging.tags import parse_tag
from packaging.utils import parse_wheel_filename


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_metadata(raw):
    meta = BytesParser().parsebytes(raw)
    require((meta["Name"], meta["Version"], meta["Requires-Python"]) ==
            ("pycwr", "1.0.10", ">=3.9"), "Unexpected release metadata")
    return sorted(meta.get_all("Requires-Dist", []))


def check_sources(read, tracked):
    for path, data in tracked.items():
        actual = read(path)
        if path.endswith((".py", ".pyx", ".json", ".prj", ".html", ".js", ".css", ".txt")):
            actual = actual.replace(b"\r\n", b"\n")
            data = data.replace(b"\r\n", b"\n")
        require(actual == data, f"Source mismatch: {path}")


def check_machine(data, family):
    if family.startswith("win_"):
        pe = struct.unpack_from("<I", data, 60)[0]
        require(data[pe:pe+4] == b"PE\0\0", "Missing PE header")
        expected = 0xaa64 if family == "win_arm64" else 0x8664
        require(struct.unpack_from("<H", data, pe+4)[0] == expected, "Wrong PE architecture")
    elif family.startswith("manylinux_"):
        require(data[:6] == b"\x7fELF\x02\x01", "Expected little-endian ELF64")
        expected = 183 if family.endswith("aarch64") else 62
        require(struct.unpack_from("<H", data, 18)[0] == expected, "Wrong ELF architecture")
    elif family.startswith("macosx_"):
        expected = 0x0100000c if family.endswith("arm64") else 0x01000007
        require(struct.unpack_from("<II", data) == (0xfeedfacf, expected), "Wrong Mach-O architecture")
    else:
        raise ValueError(f"Unknown target {family}")


def check_wheel(path, tracked, platform_family):
    name, version, build, tags = parse_wheel_filename(path.name)
    require((name, str(version), build) == ("pycwr", "1.0.10", ()), path.name)
    require(all(t.interpreter == t.abi for t in tags), "Wrong ABI")
    target, = {(t.interpreter, platform_family(t.platform)) for t in tags}
    info = "pycwr-1.0.10.dist-info/"
    with zipfile.ZipFile(path) as archive:
        files = [p for p in archive.namelist() if not p.endswith("/")]
        require(len(files) == len(set(files)), "Duplicate archive members")
        header = BytesParser().parsebytes(archive.read(info + "WHEEL"))
        require({t for k in header.get_all("Tag") for t in parse_tag(k)} == tags, "WHEEL tags differ")
        require(header["Root-Is-Purelib"].lower() == "false", "Unexpected pure wheel")
        record = info + "RECORD"
        listed = set()
        for filename, digest, size in csv.reader(io.StringIO(archive.read(record).decode("utf-8"))):
            require(filename not in listed, "Duplicate RECORD entries")
            listed.add(filename)
            if filename == record:
                require(not digest and not size, "Unexpected self hash")
                continue
            data = archive.read(filename)
            actual = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
            require(digest == "sha256=" + actual and size == str(len(data)), f"Invalid RECORD: {filename}")
        require(listed == set(files), "Incomplete RECORD")
        extension, = [p for p in files if p.startswith("pycwr/core/RadarGridC.") and p.endswith((".pyd", ".so"))]
        check_machine(archive.read(extension), target[1])
        check_sources(archive.read, tracked)
        deps = check_metadata(archive.read(info + "METADATA"))
    return target, deps


def audit(root, directory):
    sys.path.insert(0, str(root / "scripts"))
    from verify_release import expected_targets, platform_family
    tracked = {p.relative_to(root).as_posix(): p.read_bytes() for p in (root / "pycwr").rglob("*")
               if p.is_file() and p.name != "radar_network_3d.example.json" and p.suffix not in {".c", ".pyc", ".so", ".pyd"}}
    source = directory / "pycwr-1.0.10.tar.gz"
    with tarfile.open(source) as archive:
        def read(path):
            return archive.extractfile("pycwr-1.0.10/" + path).read()
        deps = check_metadata(read("PKG-INFO"))
        check_sources(read, tracked)
        for filename in ("pyproject.toml", "setup.py", "MANIFEST.in", "requirements-core.txt", "requirements-full.txt"):
            require(read(filename) == (root / filename).read_bytes(), f"Wrong sdist file: {filename}")
    expected = {key for key in expected_targets() if key[1] != "macosx_arm64"}
    checked = set()
    for path in sorted(directory.glob("*.whl")):
        try:
            target, wheel_deps = check_wheel(path, tracked, platform_family)
            require(wheel_deps == deps, "Dependency metadata differs")
            require(target not in checked and target in expected, "Unexpected or duplicate target")
            checked.add(target)
        except Exception as exc:
            print(f"::error::{path.name} - {type(exc).__name__} - {exc}")
            raise
    require(checked == expected, f"Missing targets {expected - checked}")
    print(f"::notice::Verified {len(checked)} non-Apple-silicon wheels and one sdist, {len(tracked)} source files per distribution")
    paths = [source, *sorted(directory.glob("*.whl"))]
    (directory / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in paths), encoding="ascii")


if __name__ == "__main__":
    audit(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
