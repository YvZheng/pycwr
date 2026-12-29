# 绘图快速上手 · Plotting quickstart

在 [中文快速上手](../README_CN.md#5-分钟上手)下载 ZG170 样本，进入样本目录后依次运行下面的 Python 示例。
Follow the [quickstart](../README.md#5-minute-quickstart) to download ZG170 and run the examples in the sample directory.

| 用途 · Workflow | 正式版 · Published package |
| --- | --- |
| 平面图和剖面 · Cartesian plots and sections | `python -m pip install pycwr matplotlib` |
| 地图 · Geographic plots | `python -m pip install pycwr matplotlib cartopy` |

开发版请在源码根目录执行 `python -m pip install . matplotlib`，绘制地图还需安装 `cartopy`。在无显示器的服务器上可将环境变量 `MPLBACKEND` 设为 `Agg`。
For the development version, run `python -m pip install . matplotlib` from the repository root. Install `cartopy` for maps. On a headless server, set `MPLBACKEND=Agg`.

## 首层平面图 · First-sweep PPI

```python
import matplotlib.pyplot as plt
from pycwr.draw import plot_ppi, plot_section
from pycwr.io import read_auto

path = "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2"
radar = read_auto(path)
print(radar.available_fields(sweep=0))

ppi = plot_ppi(radar, field="dBZ", sweep=0, save="figures/ppi.png")
plt.close(ppi.fig)
```

`save` 会创建父目录并保存图片。交互查看可用 `show=True`。若要比较同一套距离库上的反射率和速度，绘图时给两个场都传入 `range_mode="aligned"`。
The `save` argument creates parent directories and writes the image. Use `show=True` for interactive display. To compare reflectivity and velocity on the same range grid, pass `range_mode="aligned"` for both plots.

## 垂直剖面 · Vertical section

剖面从雷达以西 50 千米到以东 50 千米，坐标次序为向东、向北。
The section runs from 50 km west of the radar to 50 km east. Coordinates are east and north offsets.

```python
section = plot_section(
    radar, start=(-50, 0), end=(50, 0), point_units="km",
    field="dBZ", save="figures/section.png",
)
plt.close(section.fig)
```

## 离线地图 · Offline map

第一次使用默认地图时，Cartopy 可能需要联网下载 Natural Earth 图层。离线时关闭海洋、陆地、湖泊和河流，仍可显示包内省界。地图需要有效的雷达经纬度和海拔。

Cartopy may download Natural Earth layers on first use. The following options skip those downloads and keep the bundled province outlines. Verify the radar longitude, latitude and altitude before plotting a map.

```python
from pycwr.draw import plot_ppi_map
from pycwr.draw.RadarPlot import MapOptions

offline = MapOptions(
    add_ocean=False, add_land=False, add_lakes=False, add_rivers=False,
)
mapped = plot_ppi_map(
    radar, field="dBZ", sweep=0, map_options=offline,
    save="figures/map.png",
)
plt.close(mapped.fig)
```

1.1.0 开发版也可直接用 `from pycwr.draw import MapOptions`。
The 1.1.0 development version also supports `from pycwr.draw import MapOptions`.

## 径向速度与背景 · Radial velocity and background

在 1.1.0 开发版中，−1 至 +1 m/s（含两端）均用灰色。缺测和低信号默认白色，距离折叠（RF）为紫色。下面把缺测、低信号和 RF 都改为黑色，然后输出一张可叠加在底图上的透明图。详见[分档和实测对照](radar_colors_cn.md)。

In the 1.1.0 development version, velocities from −1 through +1 m/s use gray. Missing data and low signal default to white. Range folding (RF) is purple. This example switches all three categories to black and then saves a transparent overlay.

```python
black = plot_ppi(radar, field="V", missing_color="black", under_color="black",
                 folded_color="black", save="figures/velocity-black.png")
plt.close(black.fig)

overlay = plot_ppi(radar, field="V", missing_color="transparent",
                   under_color="transparent", folded_color="transparent",
                   transparent=True,
                   save="figures/velocity-overlay.png")
plt.close(overlay.fig)
```
