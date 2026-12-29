# pycwr 接口参考

本文覆盖 pycwr 1.0.10 的常用接口，并单独标出 1.1.0 开发版的功能。可从[快速上手](../README_CN.md#5-分钟上手)下载 ZG170 样本，在样本目录运行示例。另见[按功能整理的测试](../test/README.md)。

[开发版验证报告](releases/1.1.0-validation-cn.md)说明了与 pycwr 1.0.9 的差异，包括分离扫描配对、距离轴和未知站点的处理。

## 模块布局

| 模块 | 主要用途 | 推荐入口 |
| --- | --- | --- |
| `pycwr.io` | 读取和写出雷达基数据 | `read_auto`, `read_array`, `iter_sweeps`, `read_WSR98D`, `read_SAB`, `read_CC`, `read_SC`, `read_PA` |
| `pycwr.core` | 核心体扫对象、几何和导出辅助 | `PRD`, `radar.summary()`, `radar.get_sweep_field()` |
| `pycwr.draw` | 绘图和快速出图 | `plot_ppi`, `plot_ppi_map`, `plot_rhi`, `plot_section`, `plot_vvp`, `plot_wind_profile` |
| `pycwr.qc` | 双偏振质量控制 | `apply_dualpol_qc`, `run_dualpol_qc` |
| `pycwr.retrieve` | 水凝物分类和风场反演 | `classify_hydrometeors`, `retrieve_vad`, `retrieve_vvp`, `retrieve_vwp`, `retrieve_wind_volume_xy`, `retrieve_wind_volume_lonlat` |
| `pycwr.interp` | 多雷达组网插值 | `run_radar_network_3d`, `radar_network_3d_to_netcdf` |
| `pycwr.GraphicalInterface` | 本地 Web viewer | `create_app`, `launch` |

## 通用约定

### 单位

- 距离和高度：米
- 内部三角函数计算：弧度
- 对外 `azimuth`、`elevation`、`fixed_angle`：度
- 经纬度输入输出：度

部分历史绘图接口仍然接受千米，这是为了兼容旧行为。

### `range_mode`

`radar.fields[i]` 中各字段共用对齐后的距离库。`get_sweep_field` 的 `range_mode` 默认是 `None`，此时 `dBZ` 和 `Zc` 优先使用本字段的原生距离库，其余字段使用对齐距离库。若没有保留原生版本，返回对齐后的数据。

- 显式传入 `"aligned"` 可逐库比较不同字段，或复现历史格点产品。
- 显式传入 `"native"` 可查看完整反射率覆盖。建议核对 `field.range[-1].item()`，单位为米。
- PRD 已配对分离扫描并匹配方位角。`native` 仅描述距离轴。如需文件中的原始扫描顺序和径向数，请使用开发版数组接口。

### 可选依赖

基础安装支持读取、几何、插值、质控、分类、风场反演和 NetCDF 产品写出。全新安装 1.1.0 开发版核心包时，xarray 通过 SciPy 写出 NetCDF3。需要 NetCDF4、压缩、分组或 64 位整数存储时，请安装 `".[netcdf]"`。`full` 也包含此后端。绘图、地图、Web 查看器和外部 Py-ART、xradar 互操作请参考[安装说明](../README_CN.md#安装)。

**1.1.0 开发版**可在仓库根目录运行 `python -m pip install ".[fast]"`，安装可选的 `indexed-bzip2` 以加速整卷解压。基础安装也可以读取 bzip2 文件。单卷读取默认最多使用 4 个工作线程。可将环境变量 `PYCWR_NUM_THREADS` 设为正整数以指定上限，例如外层已并发处理多个文件时设为 `1`。风场与组网的进程数由各自的接口控制。

## `pycwr.io`

### 推荐入口 `read_auto`

1.1.0 开发版的 `pycwr.read_auto` 与 `pycwr.io.read_auto` 指向同一个函数。读取真实样本的[整卷耗时和数值核对](releases/1.1.0-io-cn.md)以 pycwr 1.0.9 为基线。

`read_auto(filename, station_lon=None, station_lat=None, station_alt=None, effective_earth_radius=None)` 识别文件格式并返回 `pycwr.core.NRadar.PRD`。

```python
from pycwr.io import read_auto

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
radar = read_auto(path)
print(radar.summary())
```

经纬度覆盖值用度，海拔和有效地球半径用米。SAB 文件没有站点坐标，请保留文件名中的站号。1.1.0 开发版中，缺失或未知站号会使站名显示为 `Unknown`，频率和未指定的位置参数为 `NaN`。位置不完整会触发警告。使用地理坐标前，请用核实后的 `station_lon`、`station_lat` 和 `station_alt` 重读文件。

### 原始扫描层数组（1.1.0 开发版）

以下接口支持固定记录 SAB 和标准 WSR-98D PPI 基数据，可从 `pycwr` 或 `pycwr.io` 导入。

```python
import pycwr

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
dbz = pycwr.read_array(path, "dBZ", sweep=0, max_range_km=40)
for index, fields in enumerate(pycwr.iter_sweeps(path, fields=["dBZ", "V"])):
    for name, data in fields.items():
        print(index, name, data.shape)
```

- 层号从 0 开始，按采集顺序排列。Z9200 样本第 0 层只有反射率，第 1 层才有速度和谱宽。PRD 会将这两层配对。
- 数组形状为 `(径向数, 距离库数)`，数值已经定标，缺测为 `NaN`。默认 `float32`，可指定 `dtype="float64"`。`max_range_km` 按各字段的首库距离和门距筛选，保留中心距离不超过上限的观测。
- `read_array` 默认读第 0 层 `dBZ`。缺少请求的字段会抛出 `KeyError`，层号越界会抛出 `IndexError`。读到前几层不代表文件尾部完整。
- `iter_sweeps` 每层返回一个字典。省略 `fields` 可读全部已识别字段。本层缺少的字段会被省略，可能得到空字典。提前结束时请关闭迭代器。
- 输入可以是路径或可定位的二进制流。两者都支持普通文件、gzip、bzip2 和单文件 ZIP。读取器关闭时会恢复传入流的原位置。压缩 SAB 需要完整解压。

### 站点与原始标志（1.1.0 开发版）

`radar.metadata["original_container"]` 可区分 `CINRAD/SAB` 和 `WSR98D`。固定记录的 SA、SB 为 2432 字节，CB 为 4132 字节。西安 CB 站的公开样本采用 WSR-98D。Z9240 文件名中有 `SC`，实际采用 3132 字节的 SAB 记录。用 `read_auto` 区分该布局和 SC/CD 1.0。详见[基数据读写指南](radar_data_cn.md)。

`radar.get_gate_mask(sweep, field_name, code, range_mode=None, sort_by_azimuth=False)` 返回与同参数 `get_sweep_field` 对应的布尔矩阵。码 0 和 1 分别表示低信号和距离折叠，可直接调用 `get_below_threshold` 和 `get_range_folded`。WSR-98D 还保留码 2（未扫描）和 4（保留）。没有对应原始标志时返回全假矩阵。上述位置在解码后为 NaN。非原地的 `ordered_az()` 返回已按方位角排序的对齐网格视图。

### 指定格式 reader

```python
read_WSR98D(...)
read_SAB(...)
read_CC(...)
read_SC(...)
read_PA(...)
```

只有在你已经明确知道文件格式时，才建议直接调用这些 reader。
它们返回的仍然是同一个 `PRD` 对象类型。

### 写出接口

`radar.to_wsr98d(filename)` 将 PPI 体扫写成 WSR-98D 基数据。**1.1.0 开发版**支持用 `.bz2` 后缀或 `compression="bz2"` 启用压缩，`compresslevel` 为 1–9，默认 9。已有文件默认受保护。对站表中没有的 SAB，请在读取时补全位置。若频率未知，导出时必须传入实际的 `frequency`（GHz）。建议同时提供 `site_code`，否则缺失的站号会写成 `Z0000`。

开发版 `to_wsr98d` 默认 `range_mode="native"`，按实际导出的字段确定每层门距。文件每层只能表示一组强度门距和一组多普勒门距。若同组字段网格冲突，分开写出或传入 `range_mode="aligned"`。后者会舍去对齐范围外的观测。订正场按其自身距离轴和缺测掩码写出。

```python
radar.to_wsr98d("volume.bin.bz2", compresslevel=5)
restored = read_auto("volume.bin.bz2")
print(restored.available_fields())
```

**1.1.0 开发版**可用 `radar.to_sab(path, radar_type="SB")` 或 `pycwr.io.write_sab(radar, path, radar_type="SB")` 写出 SA、SB 或 CB 固定记录。支持 PPI 的反射率、成对的速度与谱宽，或三者一起。原生库距和物理值必须能按目标布局准确编码。普通缺测写成码 0，距离折叠写成码 1，无法存入的码 2、4 会触发报错。支持 `.bz2`，输出文件名应保留站号。

NEXRAD Level II 仅支持导出。建议优先使用 MSG31。MSG1 需要 `dBZ`、`V` 和 `W`，无法记录完整的站点经纬高。数据超出 MSG1 固定记录容量时，开发版会警告并截断距离库。需保留完整探测距离时请改用 MSG31 并核对回读结果。下例使用外部 Py-ART 回读。

```python
import pyart

radar.to_nexrad_level2_msg31("volume.ar2v", field_names=["dBZ", "V", "W"])
received = pyart.io.read_nexrad_archive("volume.ar2v")
print(received.nsweeps, received.nrays)
```

也可以使用 `pycwr.io` 下的 `write_wsr98d`、`write_nexrad_level2_msg31` 和 `write_nexrad_level2_msg1`，依次传入 `radar`、文件名和可选参数。

### 可读取的格式

`read_auto` 支持 WSR-98D、SAB、CC、SC 和 PA 雷达基数据。RSTM 类型 2 是产品文件，不能作为基数据读取。

## `pycwr.core.NRadar.PRD`

`PRD` 是整个项目的中心对象。几乎所有用户工作流都会先得到一个 `PRD`。

### 核心属性

- `fields`：每层一个 `xarray.Dataset`
- `scan_info`：体扫元数据 `xarray.Dataset`
- `extended_fields`：按原生距离库单独保留的观测
- `product`：产品结果集
- `sitename`：站点名
- `nsweeps`：层数
- `nrays`：总射线数
- `effective_earth_radius`：几何计算使用的有效地球半径

### sweep 数据模型

`fields[sweep]` 往往是查看单层数据最直接的入口。

常见坐标：

- `time`
- `range`
- `azimuth`
- `elevation`
- `x`、`y`、`z`
- `lon`、`lat`

常见变量：

- `dBZ`
- `V`
- `W`
- `ZDR`
- `CC`
- `PhiDP`
- `KDP`
- 运行 QC 后生成的 `Zc`、`ZDRc`、`PhiDP_smooth`、`KDPc`

### 体扫查看接口

```python
radar.summary()
radar.available_fields(sweep=None, range_mode=None)
radar.sweep_summary()
radar.get_sweep_field(sweep, field_name, range_mode=None, sort_by_azimuth=False)
radar.get_native_sweep_field(sweep, field_name)
radar.has_extended_field(sweep, field_name)
radar.ordered_az(inplace=False)
```

#### `summary()`

返回一个轻量 `dict`，通常包含：

- 站点信息
- 扫描类型
- 层数和射线数
- 场列表
- 每层摘要

第一次打开陌生数据时，建议先看这个。

#### `available_fields(sweep=None, range_mode=None)`

返回：

- `sweep is None` 时，返回整个体扫可见场名
- 指定 `sweep` 时，返回某一层可见场名

如果 `range_mode="native"`，会把 sidecar 中可见的原生场也纳入结果。

#### `sweep_summary()`

按层返回摘要列表。常见字段包括：

- `sweep`
- `fixed_angle`
- `rays`
- `aligned_fields`
- `native_fields`
- `aligned_max_range_m`
- `native_max_range_m_by_field`

#### `get_sweep_field(...)`

```python
radar.get_sweep_field(
    sweep,
    field_name,
    range_mode=None,
    sort_by_azimuth=False,
)
```

返回一个 `xarray.DataArray`。

适合：

- 只取一个场
- 显式控制 `aligned` / `native`
- 顺手做按方位排序

#### `get_native_sweep_field(sweep, field_name)`

如果某层存在原生 sidecar，就返回原生距离库上的场；
如果没有，则自动回退到 aligned。

#### `has_extended_field(sweep, field_name)`

返回 `True` / `False`。
适合显式区分 aligned 与 native 路径。

#### `ordered_az(inplace=False)`

返回或应用“按 azimuth 排序后的视图”。

- `inplace=False`：返回排序视图
- `inplace=True`：直接修改当前对象

### 对齐距离库和原生距离库

`radar.fields[i]` 中的各字段使用同一套多普勒距离库。要逐库配对反射率和速度，或复现历史产品，选 `aligned`。默认的 `get_sweep_field(i, "dBZ")` 和反射率产品优先使用可用的原生距离库。

**1.1.0 开发版**会保留库数较少但覆盖更远的反射率。例如 [Z9200 样本](https://raw.githubusercontent.com/eastwind2000/radar_analysis/a251c222b6fa28ac482da3c795808934bf511320/data/Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin)的最低层原生反射率有 460 个 1 千米距离库，末端为 460 千米。速度有 920 个 250 米距离库，末端为 230 千米。可以直接核对两个字段最后一库的距离，单位为米。



```python
sab = read_auto("Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin")
aligned = sab.get_sweep_field(0, "dBZ", range_mode="aligned")
native = sab.get_sweep_field(0, "dBZ", range_mode="native")
print(aligned.range[-1].item(), native.range[-1].item())
```

### 产品计算

`PRD` 上的公开产品接口包括：

```python
radar.add_product_CR_xy(XRange, YRange, range_mode=None)
radar.add_product_CAPPI_xy(XRange, YRange, level_height, range_mode=None)
radar.add_product_CAPPI_3d_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_VIL_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_ET_xy(XRange, YRange, level_heights, range_mode=None)
radar.add_product_CR_lonlat(XLon, YLat, range_mode=None)
radar.add_product_CAPPI_lonlat(XLon, YLat, level_height, range_mode=None)
radar.add_product_VIL_lonlat(XLon, YLat, level_heights, range_mode=None)
radar.add_product_ET_lonlat(XLon, YLat, level_heights, range_mode=None)
radar.add_product_VWP(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
```

单位：

- 笛卡尔网格：米
- 经纬度网格：度
- 高度：米

结果会写回 `radar.product`。例如组合反射率默认键名为 `CR_native`，显式传入 `range_mode="aligned"` 时键名为 `CR`。

### 剖面提取

```python
radar.extract_section(
    start,
    end,
    field_name="dBZ",
    point_units="km",
    interpolation="linear",
    range_mode=None,
    sample_spacing=None,
)
radar.extract_section_lonlat(
    start_lonlat,
    end_lonlat,
    field_name="dBZ",
    interpolation="linear",
    range_mode=None,
    sample_spacing=None,
)
radar.get_RHI_data(...)
radar.get_vcs_data(...)
```

适合做垂直剖面、经纬度剖面和 RHI 风格提取。

### 在 `PRD` 上做风场反演

```python
radar.retrieve_vad(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_vvp(sweep, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_vwp(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_wind_volume_xy(XRange, YRange, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.retrieve_wind_volume_lonlat(XLon, YLat, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_VWP(sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_WIND_VOLUME_xy(XRange, YRange, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
radar.add_product_WIND_VOLUME_lonlat(XLon, YLat, level_heights, sweeps=None, field_name=None, range_mode="aligned", **kwargs)
```

行为：

- `retrieve_vad(...)`：返回环状风反演 `xarray.Dataset`
- `retrieve_vvp(...)`：返回单层局地水平风反演结果
- `retrieve_vwp(...)`：返回垂直风廓线 `xarray.Dataset`
- `retrieve_wind_volume_xy(...)`：返回规则 `xy` 格点上的 `u/v` 三维水平风场
- `retrieve_wind_volume_lonlat(...)`：返回规则经纬格点上的 `u/v` 三维水平风场
- `add_product_VWP(...)`：把廓线写入 `radar.product`，变量名是 `VWP_*`
- `add_product_WIND_VOLUME_xy(...)`：把 `xy` 三维水平风场写到 `radar.product`
- `add_product_WIND_VOLUME_lonlat(...)`：把经纬网格三维水平风场写到 `radar.product`

### 导出与互操作

常用对象方法：

- `radar.to_pyart_radar(...)`
- `radar.to_xradar(...)`
- `radar.to_wsr98d(...)`
- `radar.to_sab(...)`（1.1.0 开发版）
- `radar.to_nexrad_level2_msg31(...)`
- `radar.to_nexrad_level2_msg1(...)`
- `radar.product.to_netcdf("products.nc")`

将反射率和速度一起导出到 Py-ART 或 xradar 时，默认使用对齐距离库。只选反射率时默认优先原生距离库。使用 `radar.to_xradar().to_netcdf("volume.nc")` 保存 DataTree，可保留 `nyquist_velocity` 和 `unambiguous_range`。直接使用 xradar 0.13.0 的 `to_cfradial2` 时，这两个可选变量可能被省略。

## `pycwr.draw`

安装说明、保存 PNG 和离线地图示例见[绘图快速上手](draw_quickstart.md)。

推荐使用的公开绘图接口：

```python
from pycwr.draw import (
    plot,
    plot_ppi,
    plot_ppi_map,
    plot_rhi,
    plot_section,
    plot_section_lonlat,
    plot_vvp,
    plot_wind_profile,
)
```

### 返回值

easy 绘图函数统一返回 `EasyPlotResult`，其中包含：

- `fig`：matplotlib figure
- `ax`：目标轴或轴数组
- `artist`：主绘图对象

### 常用绘图入口

- `plot_ppi(radar, field="dBZ", sweep=0, ...)`
- `plot_ppi_map(radar, field="dBZ", sweep=0, ...)`
- `plot_rhi(radar, azimuth=None, field="dBZ", ...)`
- `plot_section(radar, start=..., end=..., field="dBZ", ...)`
- `plot_section_lonlat(radar, start_lonlat=..., end_lonlat=..., field="dBZ", ...)`
- `plot_vvp(radar_or_retrieval, sweep=None, ..., field=None, **kwargs)`
- `plot_wind_profile(radar_or_profile, ..., field=None, **kwargs)`

`plot_ppi_map` 用 `extent=(西, 东, 南, 北)` 指定经纬度范围，单位为度。旧参数 `extend` 可单独使用。绘制实测 RHI 时可省略方位角。从 PPI 体积扫描重建剖面时，需指定方位角（°）或用两种端点接口。端点接口接受沿线采样间距 `sample_spacing`（m）。连续量用线性插值，类别与标志取最近邻。

新反演可用 `field="V"` 或 `field="Vc"` 选择径向速度，VVP 默认取第 0 层。`plot_vvp(radar, retrieval=result, background_field="dBZ")` 按 `result.attrs["sweep"]` 选择背景层。显式指定不同层时会发出警告。传入已有风场或风廓线时不再拟合。

### 色标与缺测（1.1.0 开发版）

`pycwr.draw.get_color_scale("V")` 返回独立的色标对象。将 `cmap` 与 `norm` 配套使用，或用 `rgba(values, below_threshold=low, range_folded=rf, bytes=True)` 取得逐库 RGBA。传入的布尔掩码必须与数据同形。

绘图函数使用 `missing_color`、`under_color`、`folded_color` 分别控制缺测、低信号和距离折叠。默认依次为白色、白色、紫色。可选 `"black"`、`"transparent"` 或 Matplotlib 颜色。保存时的 `transparent` 只控制画布。速度分档使用表 3 的 RGB，闭区间 [−1, 1] m/s 为灰色。用 `velocity_mode="table"` 查询印刷表的非负值。详见[雷达色标](radar_colors_cn.md)。

## `pycwr.qc`

ZG170 样本使用 X 波段。质控与分类时请根据实际雷达设置 `band`。分类示例中的温度廓线仅供演示。

### 主 QC 工作流

```python
from pycwr.qc import apply_dualpol_qc, run_dualpol_qc
```

典型用法：

```python
qc_radar = apply_dualpol_qc(radar, sweeps=[0], band="X", inplace=False, clear_air_mode="mask")
```

作用：

- 去除或抑制非气象目标
- 生成订正后的极化场
- 输出后续流程可复用的掩码场

常见输出场：

- `Zc`
- `ZDRc`
- `PhiDP_smooth`
- `KDPc`
- `QC_MASK`
- `CLEAR_AIR_MASK`

如果你想保留原始体扫，建议用 `inplace=False`。

## `pycwr.retrieve`

这个模块包含两类公开反演能力：

- 水凝物分类
- 单雷达风场反演

### 水凝物分类

公开入口：

```python
from pycwr.retrieve import (
    apply_hydrometeor_classification,
    classify_hydrometeors,
    interpolate_temperature_profile,
)
```

典型对象式工作流：

```python
hcl_radar = radar.classify_hydrometeors(
    sweeps=[0],
    inplace=False,
    band="X",
    profile_height=[0.0, 2000.0, 4000.0, 8000.0],
    profile_temperature=[24.0, 12.0, 2.0, -16.0],
    confidence_field="HCL_CONF",
)
```

适用场景：

- 直接对数组做分类
- 把温度廓线插值到 gate 高度
- 把 `HCL` 和置信度场写回 `PRD`

### 风场反演

公开入口：

```python
from pycwr.retrieve import retrieve_vad, retrieve_vvp, retrieve_vwp, retrieve_wind_volume_xy
```

四条主算法：

- `VAD`：一个或多个 sweep 的谐波拟合
- `VVP`：单层 sweep 的局地最小二乘水平风反演
- `VWP`：由多层 VAD 聚合的稳健垂直风廓线
- `WIND_VOLUME`：由多个 sweep 的 VVP 结果重建到固定高度层后的规则格点三维水平风场

典型用法：

```python
import numpy as np

vad = radar.retrieve_vad(sweeps=[0, 1, 2], max_range_km=40.0, gate_step=4)
vvp = radar.retrieve_vvp(0, max_range_km=20.0, az_num=91, bin_num=5)
vwp = radar.retrieve_vwp(sweeps=[0, 1, 2], max_range_km=40.0, height_step=500.0)
wind = retrieve_wind_volume_xy(
    radar,
    XRange=np.arange(-20_000.0, 20_001.0, 10_000.0),
    YRange=np.arange(-20_000.0, 20_001.0, 10_000.0),
    level_heights=np.array([500.0, 1000.0, 1500.0]),
    sweeps=[0, 1, 2],
    max_range_km=30.0,
)
```

返回值都是 `xarray.Dataset`，常见变量包括：

- `u`
- `v`
- `wind_speed`
- `wind_direction`
- `source_sweep_count`
- `fit_rmse`
- 不同算法对应的覆盖率或样本数指标

重要行为：

- 速度场选择优先 `Vc`，没有时回退到 `V`
- 反演会尽量容忍缺测和不完整方位覆盖
- `attrs` 中会记录方法、实际使用的速度场和参考文献

模块中写入的主要参考文献：

- Browning and Wexler (1968), VAD
- Waldteufel and Corbin (1979), VVP
- Holleman (2003, 2005), 业务风廓线质量控制和检验

#### 定高水平风场

- `retrieve_wind_volume_xy` 和 `retrieve_wind_volume_lonlat` 只反演各高度层的水平分量 `u`、`v`。`sweeps=None` 自动选层，传入层号列表可指定要用的扫描层。
- 先用 `max_range_km` 限制距离，增大 `azimuth_step`、`range_step` 可减少拟合点。`vertical_tolerance_m` 和 `max_vertical_gap_m` 分别限制邻层匹配距离和插值层间距。
- 结合 `fit_rmse`、`source_sweep_count` 和 `quality_flag` 检查结果。质量标志 0、1、2、3 依次表示无效、低置信度、可用和高置信度。
- 默认 `workers=1`。脚本使用多进程时，把调用放在 `if __name__ == "__main__":` 内。

VWP 默认仅插补两端都有观测、连续缺失不超过两层的空档。插补层的样本数仍为零。设 `interpolate_gaps=False` 可保留全部缺层。

## `pycwr.interp`

[组网快速上手](radar_network_quickstart.md)用公开样本验证时间选择、格点尺寸和 NetCDF 输出。

推荐的高层组网入口：

```python
from pycwr.interp import (
    parse_radar_time_from_filename,
    discover_radar_files,
    select_radar_files,
    build_latlon_grid,
    load_network_config,
    run_radar_network_3d,
    radar_network_3d_to_netcdf,
)
```

典型流程：

1. 发现或筛选输入雷达文件
2. 构建经纬度网格
3. 执行 `run_radar_network_3d(...)`
4. 按需写 NetCDF

常见输出包括：

- 组网 `CR`
- 组网 `CAPPI`
- 3D 反射率体
- 每部雷达的元数据和距离摘要

## `pycwr.GraphicalInterface`

公开入口：

```python
from pycwr.GraphicalInterface import create_app, launch
```

典型使用：

```python
launch()
```

或者直接运行：

```bash
python scripts/LaunchGUI.py
```

`launch()` 只监听本机回环地址，API 使用令牌保护。默认可浏览当前用户有权访问的本地文件。嵌入应用时，使用 `create_app(allowed_roots=["/data/radar"])` 限制目录，并运行它返回的应用。`launch()` 会另建一个应用。

## 常见工作流配方

### 读数、查看、出一张图

```python
from pycwr.io import read_auto
from pycwr.draw import plot_ppi

radar = read_auto("Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2")
print(radar.summary())
plot_ppi(radar, field="dBZ", sweep=0, save="ppi.png")
```

### 使用低层原生反射率

```python
native_dBZ = radar.get_sweep_field(0, "dBZ", range_mode="native")
```

### 做 QC 后画订正反射率

```python
qc_radar = radar.apply_dualpol_qc(sweeps=[0], band="X", inplace=False)
plot_ppi(qc_radar, field="Zc", sweep=0, show=True)
```

### 生成风廓线并绘图

```python
from pycwr.draw import plot_wind_profile

profile = radar.retrieve_vwp(sweeps=[0, 1, 2], max_range_km=40.0, height_step=500.0)
plot_wind_profile(profile, show=True)
```

### 组网数据导出（1.1.0 开发版）

以下示例通过单个 ZG170 文件验证组网接口。多站使用时，在 `radar_dirs` 中为每部雷达分别指定目录，并将 `pattern` 换成适用于各站的文件名模式。设置 `plot=False` 仅保存数据。`plot_overview=False` 只关闭覆盖概览图。

```python
from pathlib import Path
from pycwr.interp import run_radar_network_3d

network = run_radar_network_3d(
    target_time="2026-03-29T06:48:00",
    radar_dirs=[str(Path.cwd())], pattern="*ZG170*.bin.bz2",
    lon_min=112.8, lon_max=113.3, lat_min=22.9, lat_max=23.4,
    lon_res_deg=0.01, lat_res_deg=0.01,
    level_heights=[1000.0, 3000.0, 5000.0, 7000.0],
    field_names=["dBZ"], output_products=["CR"],
    output_path="network.nc", plot=False, parallel=False,
)
print(network["CR"].shape)
```

## 接下来读什么

- [../README_CN.md](../README_CN.md)：项目总览
- [../test/README.md](../test/README.md)：可运行示例
- [radar_network_quickstart.md](radar_network_quickstart.md)：面向小白的组网快速上手
- [draw_quickstart.md](draw_quickstart.md)：绘图入口
- [Read the Docs 在线文档](https://pycwr.readthedocs.io/en/latest/)：持续更新的完整手册
- Web viewer：直接运行 `python scripts/LaunchGUI.py`
