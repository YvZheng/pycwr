#!/usr/bin/env python3
"""Native Apple silicon release checks for the pinned pycwr candidate. Run with Python 3.9+."""
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

ROOT = Path(__file__).resolve().parent
REVISION = "52e917a98b8a677fa4f203fbc24cf73c225ad976"
SOURCE_SHA = "eba56ed68bf000ee5381f64df8973e8463691cbf73ec596a9503a2ecc8d789dd"
VERSIONS = ("3.12", "3.9", "3.10", "3.11", "3.13", "3.14")
UV_URL = ("https://files.pythonhosted.org/packages/f3/a7/a8d7b074798c7fb3b26b37584b8fe2e29df2ccdc24ce7902caab2a53edbf/"
          "uv-0.13.9-py3-none-macosx_11_0_arm64.whl")
UV_SHA = "66c512266d633bef48384a1f53003f41f2a8e7b36fe6e7fbfd3e0fd52d96fa63"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def copy_candidate(destination):
    files = ["README.md", "README_CN.md", "setup.py", "pyproject.toml", "MANIFEST.in",
             "requirements-core.txt", "requirements-full.txt", "LICENSE.txt", ".coveragerc"]
    for folder in ["pycwr", "scripts", "test", "docs"]:
        for p in (ROOT / folder).rglob("*"):
            if p.is_file() and "__pycache__" not in p.parts and not p.name.startswith((".DS_Store", "._")):
                files.append(p.relative_to(ROOT).as_posix())
    digest = hashlib.sha256()
    for name in sorted(files):
        item = destination / name
        item.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(ROOT / name, item)
        digest.update(name.encode() + b"\0" + bytes.fromhex(sha(item)))
    if digest.hexdigest() != SOURCE_SHA:
        raise RuntimeError("源码与候选提交不匹配，请使用新解压的原始目录。")


def bootstrap(folder):
    archive = folder / "uv.whl"
    binary = folder / "uv"
    if not archive.exists() or sha(archive) != UV_SHA:
        subprocess.run(["/usr/bin/curl", "--fail", "--location", "--retry", "3", "--max-time", "180",
                        "--output", str(archive), UV_URL], check=True)
    if sha(archive) != UV_SHA:
        raise RuntimeError("uv 下载校验失败，已停止。")
    with zipfile.ZipFile(archive) as z:
        binary.write_bytes(z.read("uv-0.13.9.data/scripts/uv"))
    binary.chmod(0o700)
    return binary


def environment(folder):
    env = dict(os.environ)
    for key in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV", "CONDA_PREFIX", "ARCHFLAGS",
                "PIP_USER", "PIP_TARGET", "UV_PYTHON", "UV_PYTHON_DOWNLOADS", "PYCWR_SAMPLE_DIR"):
        env.pop(key, None)
    env.update(PYTHONNOUSERSITE="1", PYART_QUIET="1", MPLBACKEND="Agg",
               MPLCONFIGDIR=str(folder / "matplotlib"), PYCWR_RUN_SLOW_SAMPLE_TESTS="0",
               UV_PYTHON_INSTALL_DIR=str(folder / "interpreters"), UV_CACHE_DIR=str(folder / "cache"),
               PIP_CACHE_DIR=str(folder / "pip-cache"), PIP_DISABLE_PIP_VERSION_CHECK="1")
    return env


def checked_suite(output, minimum, no_skips=False):
    count = re.search(r"^Ran (\d+) tests? in ", output, re.MULTILINE)
    result = re.search(r"^OK(?: \(skipped=(\d+)\))?\s*$", output, re.MULTILINE)
    if not count or not result or int(count[1]) < minimum:
        raise RuntimeError("测试发现不完整，详见本地日志。")
    skipped = int(result[1] or 0)
    if no_skips and skipped:
        raise RuntimeError("关键测试出现跳过，详见本地日志。")
    return {"total": int(count[1]), "passed": int(count[1]) - skipped, "skipped": skipped}


def test_version(version, source, output, uv, record, workspace, env):
    target = output / version
    target.mkdir()
    logfile = target / "test.log"
    venv = workspace / "venv"
    py = venv / "bin/python"
    scripts = source / "scripts"
    env = dict(env)
    env["PATH"] = str(venv / "bin") + os.pathsep + env["PATH"]

    def run(stage, *args):
        record["stage"] = stage
        print(f"  {version}  {stage}", flush=True)
        with logfile.open("a", encoding="utf-8") as f:
            f.write(f"\n--- {stage} ---\n")
            f.flush()
            result = subprocess.run(args, cwd=workspace, env=env, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, errors="replace")
            f.write(result.stdout)
        if result.returncode:
            raise RuntimeError(f"{stage} 退出码 {result.returncode}，详见 {version}/test.log")
        return result.stdout.strip()

    run("创建隔离环境", uv, "venv", "--no-project", "--no-config", "--managed-python",
        "--seed", "--python", "cpython-" + version, venv)
    runtime = json.loads(run("检查 Python 架构", py, "-c",
                             "import json,platform,sys;print(json.dumps([sys.platform,platform.machine(),platform.python_version()]))"))
    record["runtime"] = runtime
    if runtime[:2] != ["darwin", "arm64"] or not runtime[2].startswith(version + "."):
        raise RuntimeError("需要原生 ARM64 CPython。")
    run("安装完整依赖", uv, "pip", "install", "--no-config", "--python", py,
        "-r", source / "requirements-full.txt", "PyYAML", "build")
    artifacts = workspace / "dist"
    src = workspace / "src"
    shutil.copytree(source, src, ignore=shutil.ignore_patterns("__pycache__"))
    run("构建源码包和 wheel", py, "-m", "build", "--outdir", artifacts, src)
    abi = "cp" + version.replace(".", "")
    wheel, = artifacts.glob(f"pycwr-1.0.10-{abi}-{abi}-macosx_*_arm64.whl")
    sdist = artifacts / "pycwr-1.0.10.tar.gz"
    for package in (wheel, sdist):
        shutil.copyfile(package, target / package.name)
        record.setdefault("sha256", {})[package.name] = sha(package)
    run("安装 wheel", py, "-m", "pip", "install", "--no-deps", wheel)
    run("依赖一致性", py, "-m", "pip", "check")

    def check_extension(label):
        run(label + " 导入与数值测试", py, scripts / "ci_import_smoke.py",
            "--repo-root", source, "--require-compiled")
        path = Path(run(label + " 扩展路径", py, "-c",
                        "from pycwr.core import RadarGridC;print(RadarGridC.__file__)").splitlines()[-1])
        if venv.resolve() not in path.resolve().parents:
            raise RuntimeError("扩展未从隔离环境加载。")
        arch = run(label + " 二进制架构", "/usr/bin/lipo", "-archs", path)
        if arch != "arm64":
            raise RuntimeError("扩展不是原生 ARM64。")
        record[label] = {"arch": arch, "module": path.name}

    check_extension("wheel")
    if version == "3.12":
        samples = workspace / "radar"
        run("下载并校验三份体扫", py, scripts / "ci_fetch_samples.py", samples)
        env["PYCWR_SAMPLE_DIR"] = str(samples)
        record["samples"] = {p.name: sha(p) for p in samples.glob("*.bin*")}
        if len(record["samples"]) != 3:
            raise RuntimeError("样本数量异常。")
        record["real_volumes"] = checked_suite(run("三份真实体扫", py, "-m", "unittest", "discover",
            "-s", source / "test", "-p", "test_real_volumes.py"), 3, no_skips=True)
    if version != "3.9":
        record["interop"] = checked_suite(run("Py-ART 与 xradar", py, "-m", "unittest", "discover",
            "-s", source / "test", "-p", "test_interop_roundtrip.py"), 8, no_skips=True)
    record["tests"] = checked_suite(run("完整测试", py, scripts / "ci_run_tests.py",
                                        "--repo-root", source), 322)
    dependencies = ["numpy", "pandas", "xarray"] + ([] if version == "3.9" else ["arm_pyart", "xradar"])
    record["dependencies"] = json.loads(run("记录版本", py, "-c", "import json,importlib.metadata as m;"
        f"print(json.dumps({{k:m.version(k) for k in {dependencies!r}}}))"))
    run("移除隔离环境内的 wheel", py, "-m", "pip", "uninstall", "-y", "pycwr")
    run("从源码包重装", py, "-m", "pip", "install", "--no-deps", "--no-cache-dir", sdist)
    check_extension("sdist")
    record.update(status="passed", stage="完成")


def main():
    if sys.platform != "darwin" or platform.machine() != "arm64":
        raise SystemExit("请在 Apple 芯片 Mac 上用原生终端运行，请关闭 Rosetta。")
    if sys.version_info < (3, 9):
        raise SystemExit("请使用 Python 3.9 或更高版本启动。")
    if subprocess.run(["/usr/bin/xcrun", "--find", "clang"], capture_output=True).returncode:
        raise SystemExit("请先运行 xcode-select --install 并等待安装完成。")
    cache = ROOT / ".local-mac"
    cache.mkdir(exist_ok=True)
    output = ROOT / ("mac-results-" + time.strftime("%Y%m%d-%H%M%S"))
    output.mkdir()
    report = {"candidate": REVISION, "macOS": platform.mac_ver()[0], "architecture": platform.machine(),
              "status": "incomplete", "versions": {}}
    path = output / "report.json"

    def save():
        path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("本机验收报告", path, flush=True)
    save()
    try:
        with tempfile.TemporaryDirectory(prefix="pycwr-mac-") as td:
            source = Path(td) / "candidate"
            copy_candidate(source)
            report["source_sha256"] = SOURCE_SHA
            uv = bootstrap(cache)
            env = environment(cache)
            for version in VERSIONS:
                record = report["versions"][version] = {"status": "incomplete"}
                save()
                try:
                    with tempfile.TemporaryDirectory(prefix="pycwr-test-") as testdir:
                        test_version(version, source, output, uv, record, Path(testdir), env)
                except Exception as exc:
                    record.update(status="failed", error_type=type(exc).__name__)
                    print(f"  {version} 失败  {exc}", flush=True)
                save()
            report["status"] = "passed" if all(v["status"] == "passed" for v in report["versions"].values()) else "failed"
    except Exception as exc:
        report.update(status="failed", error_type=type(exc).__name__)
        print(f"准备阶段失败  {exc}", flush=True)
    finally:
        save()
        print("请只回传报告文件", path)
    print("验收结果", report["status"])
    return int(report["status"] != "passed")


if __name__ == "__main__":
    sys.exit(main())
