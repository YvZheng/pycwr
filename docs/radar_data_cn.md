# 中国天气雷达基数据读写

适用于 pycwr 1.1.0 开发版。在仓库根目录用 `python -m pip install .` 安装本地源码，环境要求见[安装说明](../README_CN.md#安装)。以下 Python 示例都可以在仓库根目录单独运行。

| 要做的事 | 入口 | 返回内容 |
| --- | --- | --- |
| 看站点、画图、质控、组网或导出 | `read_auto(path)` | 带时间、坐标和观测字段的整卷 `PRD` |
| 只取某一层的一个物理量 | `read_array(path, "dBZ", sweep=0)` | 形状为（径向数，距离库数）的 NumPy 数组 |
| 逐层统计、保留采集顺序 | `iter_sweeps(path, fields=["dBZ", "V"])` | 每个原始扫描层一个字段字典 |

两个数组接口支持固定记录的 SAB 和标准 WSR-98D 的 PPI 扫描，跳过站表查询、坐标计算和分离扫描配对。读取 WSR-98D 的垂直扫描（RHI）请用 `read_auto`。三种入口都可从 `pycwr` 或 `pycwr.io` 导入，可直接读取普通文件、bzip2、gzip 和单文件 ZIP。

## 准备公开样本

第一条命令下载 6 份 SA 和 WSR-98D 样本，第二条把 7 份 SB 和西安 CB 站样本下载到单独的目录。两个目录的用途见[测试指南](../test/README.md)。[下载脚本](../scripts/ci_fetch_samples.py)会核对每个文件的 SHA-256。已有自己的基数据时，直接替换示例中的输入路径。

```bash
python scripts/ci_fetch_samples.py samples --benchmark
python scripts/ci_fetch_samples.py extended --extended
```

**先看文件结构，再选写出格式。** SA、SB、CB 描述设备型号。同一型号可以使用不同的文件结构。西安 Z9290 文件名里有 `CB`，实际采用 WSR-98D 格式。读入后用 `radar.metadata["original_container"]` 核实。标准格式中标记为气象产品的文件无法作为基数据读取。

| 文件结构 | 读取与写出范围 |
| --- | --- |
| 旧式 SA、SB | 每条径向 2432 字节。反射率最多 460 库、库长 1000 米，速度和谱宽各最多 920 库、库长 250 米 |
| 旧式 CB | 每条径向 4132 字节。反射率最多 800 库、库长 500 米，速度和谱宽各最多 1600 库、库长 125 米 |
| 3132 字节兼容记录 | Z9240 样本文件名中有 SC，使用 SAB 读取器，暂不支持写出该布局 |
| WSR-98D | 站头提供坐标，字段、距离库和定标参数随文件而异。写出仅支持 PPI |
| CINRAD-CC-D | 阿克苏样本按定长记录读取，可用 `read_auto` 或 `read_CC` |
| SC/CD 1.0 | 1024 字节文件头和 4000 字节径向记录，用 `read_SC`，按扫描层读取库距、仰角和速度编码 |
| 相控阵试用格式 | 2020 年 10 月 19 日版，RSTM 通用头类型为 16，用 `read_PA`，按扫描层编号整理交错采集的径向 |

Z9240 实测文件含 9 层，每层 360 条径向、1000 个距离库。旧式 CB、SC/CD 1.0 和相控阵试用格式仍以构造记录验证。西安样本只验证了 WSR-98D。

ZSE01 的 XAD 样本站码为 `NADPA`，RSTM 通用头类型为 1。其径向头所记长度与负载字节数不符。数组读取器只在匹配已核实的布局并校验各矩长度后按实际字节数解析。文件解压后超过 `read_auto` 的 1 GiB 限制。可用 `read_array(path, "dBZ", sweep=0, max_range_km=43.2)` 取首层，或用 `iter_sweeps` 处理 12 层。11 个矩中有 10 个已映射，类型 23 跳过。

FSM00 的 ETW 样本是 NetCDF4 文件，不能据文件名确认天线类型。可用 `netCDF4.Dataset` 检查维度、填充值与有效扫描层。`read_PA` 仅处理相应的二进制基数据。

## 为什么同一层会有不同的行数和列数

广州 Z9200 的低仰角先扫反射率，再扫多普勒速度。下面只取库中心距离不超过 40 千米的数据。层号从 0 开始。

```python
from pycwr import iter_sweeps, read_array

path = "samples/Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin"
dbz = read_array(path, "dBZ", sweep=0, max_range_km=40)
print(dbz.shape, dbz.dtype)

for i, fields in enumerate(iter_sweeps(path, fields=["dBZ", "V"], max_range_km=40)):
    print(i, {name: data.shape for name, data in fields.items()})
```

在选取的两个字段中，第 0 层只有 `dBZ`，形状为 `(366, 40)`。第 1 层只有 `V`，形状为 `(371, 160)`。若用 `read_array` 在第 0 层请求 `V`，会得到 `KeyError`。`iter_sweeps` 会省略本层缺少的字段，可能返回空字典。数组已经定标，默认 `float32`，可指定 `dtype="float64"`，缺测为 `NaN`。

需要逐库比较反射率与速度时，用 `read_auto` 配对。该样本的 11 个原始扫描层配成 9 个 PRD 层，首层反射率按最近方位匹配到 371 条速度径向。

```python
from pycwr import read_auto

radar = read_auto("samples/Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin")
print(radar.sitename, radar.nsweeps, radar.available_fields())
for mode in ("native", "aligned"):
    dbz = radar.get_sweep_field(0, "dBZ", range_mode=mode)
    print(mode, dbz.shape, dbz.range[-1].item() / 1000, "km")
```

`native` 保留反射率原有的距离轴，460 库覆盖到 460 千米。`aligned` 使用同层共享距离轴，920 库只覆盖到 230 千米。两者都已经配对。`get_sweep_field` 默认对 `dBZ`、`Zc` 优先使用原生距离轴。需要最初的 366 条反射率径向时用数组接口。

## 先核对站点，再使用地理坐标

WSR-98D 默认使用站头信息。旧式 SAB 不含经纬度，靠文件名中的站号查表，请保留 `_Z9200_` 这样的独立站码。pycwr 1.0.9 查不到站号时会套用南京站坐标。开发版遇到未知或冲突站号时，站名为 `Unknown`，频率与未提供的位置为 `NaN`。位置不全时发出警告，观测值仍可读。

查表只看文件名，忽略 Windows 和 POSIX 路径中的父目录。若文件名没有显式站码，仍兼容单独的四位数字站号。错误地重命名为其他有效站号会影响定位，请核实站号和观测时间。站表有坐标但缺少站名时，直接显示站号。

下面用无文件名的流模拟站号丢失，第一次读取会产生预期警告。**补录值只适用于这份 Z9200 样本。** 处理自己的数据时，先向数据来源核实站号、观测时的经纬度（度）、天线海拔（米）和工作频率（GHz）。

```python
from io import BytesIO
from math import isfinite
from pathlib import Path
from pycwr import read_auto

path = Path("samples/Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin")
stream = BytesIO(path.read_bytes())
site = read_auto(stream).summary()["site"]
print(site, all(isfinite(value) for value in site.values()))

radar = read_auto(stream, station_lon=113.36, station_lat=23.0, station_alt=108.3)
print(radar.summary()["site"])
radar.to_wsr98d("out/Z9200_wsr.bin", site_code="Z9200", site_name="GuangZhou", frequency=2.765)
```

补全位置后需重新读取，以便逐库重算坐标。无法确认位置时，仍可用数组接口统计物理量，暂缓地图绘制和组网。

手动补录位置不会补全站号或频率。写出 WSR-98D 时建议传入实际的 `site_code`。若原数据没有站号，也未指定站号，写出使用占位码 `Z0000`。频率未知时必须传入 `frequency`。该格式用整数米存储天线海拔，示例中的 108.3 米写出后为 108 米。

## 区分低信号、距离折叠和普通缺测

两种格式的原始码 0 表示低于信号门限，1 表示距离折叠（RF）。它们都解码为 `NaN`。需要区分原因时，用 PRD 读取对应的布尔掩码。字段和掩码要使用相同的距离模式与方位排序。

```python
from pycwr import read_auto

radar = read_auto("samples/Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin")
velocity = radar.get_sweep_field(0, "V", range_mode="native")
low = radar.get_below_threshold(0, "V", range_mode="native")
folded = radar.get_range_folded(0, "V", range_mode="native")
print(velocity.shape, low.sum(), folded.sum())
```

南京样本首层速度有 23,145 个低信号库、134,989 个距离折叠库。低信号码与绘图色标的最低分界含义不同，见[科研绘图与特殊颜色](radar_colors_cn.md)。

WSR-98D 还可用 `radar.get_gate_mask(0, "V", code=2, range_mode="native")` 查询未扫描的库，码 4 为保留码。码 3 表示未知，和补齐的空库一样没有独立掩码。若扫描层含 `spot_blank` 坐标，它标记整条径向的消隐状态，径向内仍可能有有效观测。

## 压缩导出并回读

两种写出接口都接受 `.bin` 和 `.bin.bz2`。用 `.bz2` 后缀或 `compression="bz2"` 启用压缩，`compresslevel` 可取 1 至 9，默认 9。已有目标文件会触发 `FileExistsError`，确认可以替换时才传 `overwrite=True`。

**SB 写回固定记录。** 请保留文件名中的站号，便于下一次定位。若已知源站号与输出文件名中的站号冲突，写出时会警告，文件仍会保存。SA 采用同一布局。写出旧式 CB 时指定 `radar_type="CB"`，并确保原生网格符合上表。

```python
from pycwr import read_auto

radar = read_auto("extended/Z_RADR_I_Z9377_20130502075700_O_DOR_SB_CAP.bin")
out = radar.to_sab("out/Z9377_SB.bin.bz2", radar_type="SB", compresslevel=5)
saved = read_auto(out)
print(saved.metadata["original_container"], saved.sitename, saved.nsweeps)
```

SAB 仅写 PPI 的 `dBZ` 和成对的 `V`、`W`。只保留反射率可传 `field_names=["dBZ"]`。门距、可表示的数值范围和量化步长均有限制。普通缺测写为码 0，距离折叠写为码 1。WSR-98D 的码 2、4 无法写入 SAB。

**西安 CB 站写回 WSR-98D。** 下面同时核对首层原生反射率和距离轴。

```python
import numpy as np
from pycwr import read_auto

radar = read_auto("extended/Z_RADR_I_Z9290_20230816035137_O_DOR_CB_CAP_FMT.bin.bz2")
print(radar.metadata["original_container"])
out = radar.to_wsr98d("out/Z9290_wsr.bin.bz2")
saved = read_auto(out)
before = radar.get_sweep_field(0, "dBZ", range_mode="native")
after = saved.get_sweep_field(0, "dBZ", range_mode="native")
np.testing.assert_array_equal(before.range.values, after.range.values)
np.testing.assert_array_equal(before.values, after.values)
print(saved.nsweeps, saved.nrays)
```

这个样本回读后为 9 层、3176 条径向。WSR-98D 默认按 `native` 写出，每层只能表示一组强度门距和一组多普勒门距。同组网格冲突时可分字段导出。选择 `range_mode="aligned"` 会舍去共享网格以外的观测。两种格式写出的都是当前 PRD，无法恢复配对前的原始分扫顺序。需要保留原始记录时请另外保存源文件。
