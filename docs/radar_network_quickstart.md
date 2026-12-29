# 雷达组网快速上手

[English](radar_network_quickstart_en.md) · [接口参考](api_reference_cn.md#pycwrinterp) · [基数据与站址](radar_data_cn.md)

先用一份真实体扫检查网格、时间和文件输出，再换成自己的多站资料。按 [README](../README_CN.md#5-分钟上手) 安装开发版核心包，下载 ZG170 并进入样本目录。示例需要 **1.1.0 开发版**。本例用 WSR-98D 文件头定位 ZG170。站号在站表中缺失时，旧版组网可能选错位置，造成目标区域全为空值。

## 从体扫得到 NetCDF

```python
from pycwr.interp import run_radar_network_3d

dataset = run_radar_network_3d(
    target_time="2026-03-29T06:48:00",
    radar_dirs=["."], pattern="*ZG170*.bin.bz2",
    lon_min=112.8, lon_max=113.3, lat_min=22.9, lat_max=23.4,
    lon_res_deg=0.01, lat_res_deg=0.01,
    level_heights=[1000.0, 3000.0, 5000.0, 7000.0],
    field_names=["dBZ"], output_products=["CR", "VIL", "ET"],
    parallel=False, plot=False, output_path="network.nc",
)
print(dataset["dBZ"].shape, dataset["CR"].shape)
print(int(dataset["CR"].count()))
print(dataset.attrs["radar_count"], dataset.attrs["radar_files"])
```

预期形状分别为 `(4, 51, 51)` 和 `(51, 51)`，选中 1 部雷达。ZG170 样本的 `CR` 有 1,635 个非缺测格点。请同时核对有效格点数和站址。`dataset` 是 `xarray.Dataset`。在有写入权限的目录运行，先确认没有需要保留的同名文件。

```python
import xarray as xr

with xr.open_dataset("network.nc") as saved:
    print(saved["dBZ"].isel(z=0).shape)
    print(saved.attrs["target_time"])
```

| 数据 | 含义 |
| --- | --- |
| `dBZ(z, lat, lon)` | 三维反射率。`z` 为海拔高度，单位米。首层是海拔 1000 米的水平切片 |
| `CR`、`VIL`、`ET` | 组合反射率、垂直积分液态水含量和回波顶高，维度均为 `(lat, lon)` |
| `coverage_count`、`blind_mask` | 各格点可观测的雷达数和盲区标记。`blind_mask=1` 表示没有雷达覆盖 |
| `dataset.attrs` | 检查 `radar_files`、`radar_count`、`actual_max_range_km_by_field` 和 `qc_applied_by_radar` |

## 换成自己的多站资料

**每站一个目录。** 每个目录独立选取时间容差内最接近的一份扫描。若不同站放在同一目录，最终只会选中一个文件。保留文件名中的站号及 14 位 UTC 时间。

```python
from pycwr.interp import discover_radar_files, select_radar_files

dirs = ["."]
pattern = "*ZG170*.bin.bz2"
print(discover_radar_files(dirs, pattern=pattern))
selected = select_radar_files(
    dirs, target_time="2026-03-29T14:48:00+08:00",
    tolerance_minutes=10, pattern=pattern,
)
for item in selected:
    print(item["path"], item["scan_time"], item["delta_seconds"])
```

示例中的北京时间与第一段的 UTC 时间相同，时间差为 0 秒。无时区的时间按 UTC 处理。

1. 把 `dirs` 换成自己的站点目录列表，例如 `["/data/Z9046", "/data/Z9047"]`，用 `pattern="*.bin*"` 匹配两站，填入实际观测时间。
2. 核对选中的文件和时间差。`select_radar_files` 用 `tolerance_minutes`，`run_radar_network_3d` 用 `time_tolerance_minutes`，默认均为 10 分钟。某站没有匹配文件时，该站不会参与。全部没有匹配时会报错。
3. 将相同的 `radar_dirs=dirs`、`pattern=pattern` 和 `target_time` 传给第一段调用，按实际覆盖范围修改经纬度边界和输出路径。若站址缺失，请先检查站号、站表和文件头中的经纬度、海拔。开发版会拒绝使用位置不明的输入组网。

## 常用设置

| 需求 | 做法 |
| --- | --- |
| 字段和产品 | `field_names` 选三维场，`output_products` 选二维产品。只做三维场时用 `output_products=[]`。二维产品需要 `dBZ`，程序会自动加入。暂不支持径向速度拼图 |
| 距离和网格 | 经度和纬度间隔用度。`dBZ` 默认使用原生距离库，其他字段默认对齐。可用 `field_range_mode={"dBZ": "aligned"}` 修改。`max_range_km` 限制参与计算的距离 |
| 质控和合成 | 默认 `use_qc=False`。开启双偏振质控时，按实际波段指定 `qc_band`，默认 `"C"`。默认 `qc_fallback="original"`，应检查哪些雷达实际完成了质控。内置合成方法默认为 `"quality_weighted"` |
| 减少内存 | 先缩小范围、减少高度层和字段，用 `parallel=False` 串行运行。启用多进程时限制 `max_workers`，脚本入口用 `if __name__ == "__main__":` 保护 |
| 文件和图片 | 省略 `output_path` 且未配置 `output_dir` 时不写 NetCDF。可稍后调用 `pycwr.interp.radar_network_3d_to_netcdf(dataset, "saved.nc")`。设置了 `output_dir` 时会自动生成文件名 |
| 仅输出数据 | 开发版用 `plot=False` 关闭全部出图。`plot_overview=False` 只关覆盖概览图。指定输出路径且绘图依赖齐全时可能自动出图。参考样式建议采用 0.01° 网格 |

## 复用网格配置

把下面的 JSON 保存为当前目录的 `network.json`。配置中匹配文件用 `file_pattern`，函数中用 `pattern`。显式传入的参数优先。也支持 TOML（Python 3.11 及以上提供 `tomllib`）和 YAML（另装 `PyYAML`）。

```json
{
  "network": {
    "radar_dirs": ["."],
    "file_pattern": "*ZG170*.bin.bz2",
    "field_names": ["dBZ"],
    "lon_min": 112.8, "lon_max": 113.3,
    "lat_min": 22.9, "lat_max": 23.4,
    "lon_res_deg": 0.01, "lat_res_deg": 0.01,
    "level_heights": [1000, 3000, 5000, 7000],
    "output_products": ["CR", "VIL", "ET"],
    "parallel": false
  }
}
```

```python
from pycwr.interp import run_radar_network_3d

result = run_radar_network_3d(
    target_time="2026-03-29T06:48:00Z", config_path="network.json", plot=False,
)
print(result.attrs["radar_files"])
```

需要复核配置时可用 `pycwr.interp.load_network_config("network.json")`。相对路径以运行程序的当前工作目录为准。
