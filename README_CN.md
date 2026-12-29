# pycwr

[English](README.md) · [接口参考](docs/api_reference_cn.md) · [绘图](docs/draw_quickstart.md) · [组网](docs/radar_network_quickstart.md) · [测试](test/README.md)

pycwr 用于读取中国天气雷达基数据、生成雷达产品、绘图和导出。支持 WSR-98D、SAB、CC、SC 和 PA。输入应为雷达基数据，已生成的业务产品文件不在读取范围内。

**[PyCWR 1.1.0](https://pypi.org/project/pycwr/1.1.0/)** · [更新说明](docs/releases/1.1.0.md) · [使用手册](https://pycwr.readthedocs.io/en/latest/)

## 安装

按需要选一条命令。从源码安装时，请在仓库根目录执行命令，需要 C 编译器。

| 用途 | PyPI 正式版 | 本地源码 |
| --- | --- | --- |
| 基数据、质控、分类、风场、组网和 NetCDF | `python -m pip install pycwr` | `python -m pip install .` |
| 另需 NetCDF4、分组或压缩 | `python -m pip install "pycwr[netcdf]"` | `python -m pip install ".[netcdf]"` |
| 另加平面图和剖面 | `python -m pip install pycwr matplotlib` | `python -m pip install . matplotlib` |
| 另加地图、Web 查看器和交换依赖 | `python -m pip install "pycwr[full]"` | `python -m pip install ".[full]"` |

- PyCWR 1.1.0 提供 40 个 wheel。Linux（x86-64 和 ARM64）、macOS（Intel 和 Apple 芯片）及 Windows x64 支持 CPython 3.9–3.15，Windows ARM64 支持 CPython 3.11–3.15。无匹配包时 pip 需要 C 编译器从源码构建。`full` 在 Python 3.10 及以上才包含 Py-ART 和 xradar。ARM64 用户可先安装核心包，再按平台添加可选依赖。
- 1.1.0 不再限制 pandas 的主版本。pip 会结合 Python、xarray 和其他依赖选择兼容版本。已在 Linux x86-64 测试 pandas 2 和 3、CPython 3.9–3.15。完整安装在部分平台需要编译 h5py 和 Py-ART 并准备 HDF5 开发文件。
- 核心安装通过 SciPy 读写 NetCDF3。`netcdf` 和 `full` 均包含 netCDF4。已有其他后端时，xarray 仍按自身配置选择。
- bzip2 读写使用标准库即可。可选 `python -m pip install "pycwr[fast]"` 加速解压，或用 `"pycwr[full,fast]"` 同时安装完整依赖。

## 5 分钟上手

在仓库根目录下载三份公开样本并校验 SHA-256，然后进入样本目录。

```bash
python scripts/ci_fetch_samples.py samples
cd samples
```

只安装了 Python 包时，直接下载 [ZG170 基数据](https://raw.githubusercontent.com/Nameless-Fan/CINRAD2NEXRAD/e2e84ff12438ed4db7fbdad668aae8ac1ce446f9/Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2)，保留文件名，在下载目录打开 Python。下文沿用同一个 Python 会话。

### 读取一份基数据

```python
from pycwr.io import read_auto

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
radar = read_auto(path)
print(radar.nsweeps, radar.nrays)
print(radar.available_fields(sweep=0))
dbz = radar.get_sweep_field(0, "dBZ")
print(dbz.shape)
```

ZG170 有 5 层、1,815 条径向，首层反射率形状为 `(363, 973)`。`read_auto` 返回体扫对象 `PRD`。`radar.scan_info` 保存站点和扫描参数，`radar.fields[i]` 保存第 `i` 层的对齐数据，`radar.product` 保存计算结果。

### 计算组合反射率

以雷达为中心建立间隔 1 千米的网格，坐标用米。结果形状为 `(101, 101)`。

```python
import numpy as np

x = np.arange(-50_000.0, 50_001.0, 1_000.0)
radar.add_product_CR_xy(x, x.copy())
print(radar.product["CR_native"].shape)
```

### 保存首层反射率图

安装 Matplotlib 后即可保存 PNG。地图和垂直剖面示例见[绘图快速上手](docs/draw_quickstart.md)。

```python
from pycwr.draw import plot_ppi

plot_ppi(radar, field="dBZ", sweep=0, save="ppi.png")
```

## 1.1.0 新功能

### 按需读取

`pycwr.read_auto` 与 `pycwr.io.read_auto` 等价。只需数值时，固定记录 SAB 和 WSR-98D 的 PPI 基数据还可直接读成 NumPy 数组。下例先取首层 40 千米以内的反射率，再逐层读取反射率和速度。

```python
from pycwr import iter_sweeps, read_array

near = read_array(path, "dBZ", sweep=0, max_range_km=40)
print(near.shape, near.dtype)

for i, fields in enumerate(iter_sweeps(path, fields=["dBZ", "V"])):
    print(i, {name: values.shape for name, values in fields.items()})
```

ZG170 返回 `(363, 533) float32`。数组层号从 0 开始，按文件采集顺序计数。反射率和速度可能分开扫描，缺少的字段不会出现在该层字典中。PRD 会配对分离扫描，因此两个入口的层号可能不同。

### 站址和距离网格

- 旧式 SAB 不含经纬度。请保留文件名中的站号，如 `Z9200`。站号缺失、冲突或查不到时，读取器会警告，未提供的位置保留 `NaN`。确认站址后，用 `read_auto(path, station_lon=lon_deg, station_lat=lat_deg, station_alt=alt_m)` 重读。
- `get_sweep_field` 对 `dBZ` 和 `Zc` 优先使用原生距离库。逐库对照反射率和速度时，给两个字段都传 `range_mode="aligned"`。保留反射率远端覆盖时使用 `"native"`。
- 从 1.0.9 迁移时，`PRD.scan_info.unambiguous_range` 已用米表示，无需再乘 1000。SAB 底层方法 `get_unambiguous_range()` 仍返回千米。

### 径向速度与背景

默认色标采用 QX/T 836—2026 表 3 的 RGB 和业务图的双向速度分档。**−1 至 +1 m/s 含端点全部为灰色 `#E0E0E0`**。缺测和低信号默认白色，距离折叠（RF）默认紫色。下例将三者统一成黑色，白底用 `bg = "white"`。详见[雷达色标与实测图](docs/radar_colors_cn.md)。

```python
bg = "black"
plot_ppi(radar, field="V", missing_color=bg, under_color=bg,
         folded_color=bg, save="velocity.png")
```

### 导出与互操作

写出 PPI 体扫时，`.bz2` 后缀会启用压缩。默认保护已有文件。

```python
out = radar.to_wsr98d("volume.bin.bz2", compresslevel=5)
restored = read_auto(out)
print(restored.nsweeps)
```

旧式 SA、SB、CB 可用 `radar.to_sab(...)` 写出，要求原生网格和数值能按目标格式表示。站点型号与文件布局可能不同。详见[基数据读写指南](docs/radar_data_cn.md)。

## 常见工作流

| 任务 | 接口与说明 |
| --- | --- |
| 组合反射率、CAPPI、VIL、回波顶高 | [单站产品](docs/api_reference_cn.md#产品计算) |
| 双偏振质控和水凝物分类 | [`apply_dualpol_qc`](docs/api_reference_cn.md#pycwrqc)、[`classify_hydrometeors`](docs/api_reference_cn.md#pycwrretrieve) |
| VAD、VVP、VWP 和定高水平风场 | [风场反演](docs/api_reference_cn.md#风场反演) |
| 多雷达组网和 NetCDF | [`run_radar_network_3d`](docs/radar_network_quickstart.md) |
| Py-ART、xradar 和 NEXRAD Level II | [数据交换](docs/api_reference_cn.md#导出与互操作)和[写出接口](docs/api_reference_cn.md#写出接口) |
| 本地 Web 查看器 | 安装 `full` 后，在仓库根目录运行 `python scripts/LaunchGUI.py` |

## 验证与开发

[开发版验收记录](docs/releases/1.1.0-validation-cn.md)列出 13 份公开基数据的验证范围和限制。[整卷读写](docs/releases/1.1.0-io-cn.md)和[数组读取](docs/releases/1.1.0-array-performance-cn.md)的数值与性能对照均以 **pycwr 1.0.9** 为基线。测试命令见[测试指南](test/README.md)，其他教程见 [Read the Docs](https://pycwr.readthedocs.io/en/latest/)。
