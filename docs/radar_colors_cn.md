# 雷达色标与科研绘图

适用于 pycwr 1.1.0 开发版。图中对照基线为 **pycwr 1.0.9**。所有观测取自同一份基数据、同一仰角和同一距离网格。调整色标只改变显示，保留原始物理值和缺测掩码。

## 先画一张速度图

在源码根目录执行 `python -m pip install . matplotlib`。用 `python scripts/ci_fetch_samples.py samples --benchmark` 下载示例数据。下面绘制南京站首层速度，隐藏紫色的距离折叠标记，保留原始的正负速度和零值。

```python
from pathlib import Path
from pycwr import read_auto
from pycwr.draw import plot_ppi

path = next(Path("samples").glob("*Z9250*.bin"))
radar = read_auto(path)
result = plot_ppi(radar, field="V", sweep=0, folded_color="transparent",
                  save="figures/velocity.png")
```

**负值朝向雷达，正值远离雷达。** 正负号只描述沿雷达视线的运动。单站一个库门的径向速度不足以确定水平风向。

![南京站同一组径向速度。图中保留紫色 RF 标记](images/qxt-velocity.png)

南京站 2016 年 7 月 1 日 00:10:37 UTC 的 0.5° 仰角含 105,089 个负速度门、1,319 个零速度门和 75,858 个正速度门。右图保留默认的紫色 RF，示例代码显式隐藏它。

QX/T 836—2026 第 6 节要求速度以零为中心，但所用印刷本的表 3 与表 4 相同，只给出非负值。**速度沿用表 3 的数字 RGB，分界取自实际业务图。** 这种重排属于 pycwr 的显示约定，不代表标准的正式勘误。谱宽独立使用表 4。**−1 到 +1 m/s 之间的所有有效观测均用不透明灰色，包括两个端点。** 零刻度位于灰色区间中央，其余分界归入绝对值较大的一档。

| 速度绝对值（m/s） | 负向，表 3 等级与颜色 | 正向，表 3 等级与颜色 |
| --- | --- | --- |
| [0, 1] | 2 · `#e0e0e0` | 2 · `#e0e0e0` |
| (1, 5) | 8 · `#008000` | 16 · `#ff0000` |
| [5, 10) | 7 · `#00c400` | 13 · `#af5858` |
| [10, 15) | 6 · `#00fefe` | 12 · `#feb0b0` |
| [15, 20) | 5 · `#00b0b0` | 11 · `#fe7c00` |
| [20, 27) | 4 · `#00e0e0` | 10 · `#fed200` |
| ≥27 | 3 · `#7ce0e0` | 9 · `#fefe00` |

![南京站同一组速度在白底和黑底上的表现](images/qxt-velocity-backgrounds.png)

该层共有 8,915 个灰色库门，包括 −1 m/s 的 2,549 个和 +1 m/s 的 2,093 个。切换缺测背景时，灰色始终为 RGB (224, 224, 224)。

为了匹配业务图的色序，正值采用由红到黄的六档，未使用表 3 的两档深红（14、15 级）。负值中 10 至 15 m/s 档按印刷的第 6 级数字取青色。实际业务图在这一档呈亮绿色。

`velocity_mode="table"` 可核对印刷表 3 的非负值。传入有效负速度会收到明确的 `ValueError`。谱宽 `W` 始终使用表 4 的非负分档。显式设置 `cmap`、`min_max`、`cmap_bins` 或 `continuously=True` 会启用自定义数值色标，近零分档不再由此表控制。

## 分开控制缺测、门限和距离折叠

| 参数 | 默认值 | 作用范围 |
| --- | --- | --- |
| `missing_color` | `"white"` | 普通缺测、未扫描、未覆盖的网格与无效值 |
| `under_color` | `"white"` | 基数据低信号码 0，以及色标规定的低值区间 |
| `folded_color` | `"#7c007c"` | 距离折叠码 1，图例标为 RF |
| `transparent` | `None` | 用 `save=` 输出时沿用 Matplotlib 的 `savefig.transparent` 设置，通常为不透明 |

默认把缺测和门限以下区域涂成白色。将两项设为 `"black"` 即可使用黑色。网页查看器也能分别设置这两项。要让底图透出来，选择 `"transparent"`。保存透明 PNG 时还要让画布透明。画布选项不改变库门颜色，图层 `alpha` 则与色标透明度相乘。

如果希望所有无有效观测的区域都使用同一底色，可将 `missing_color`、`under_color`、`folded_color` 同时设为 `"black"` 或 `"white"`。这样只改变显示，仍可从数据中区分距离折叠和低信号。有效的 −1 至 +1 m/s 始终为灰色。

```python
plot_ppi(radar, field="V", missing_color="black", under_color="black",
         folded_color="black", save="figures/velocity-black.png")
plot_ppi(radar, field="dBZ", missing_color="transparent", under_color="transparent",
         folded_color="transparent", transparent=True, save="figures/reflectivity-overlay.png")
```

![ZG170 相同反射率数据在三种底色设置下的效果](images/qxt-masks.png)

`get_below_threshold` 只读取原始低信号码。某个门的反射率为 4.5 dBZ 时，它仍是有效观测，即便在降水模式下与低信号显示为同一种颜色。用 `radar.get_range_folded` 识别距离折叠，使用与 `get_sweep_field` 一致的 `range_mode` 和 `sort_by_azimuth`。从别的格式或文件中读到普通 NaN 时，无法仅凭 NaN 恢复特殊码。

```python
from pycwr.draw import get_color_scale

field = radar.get_sweep_field(0, "V", range_mode="native")
low = radar.get_below_threshold(0, "V", range_mode="native")
folded = radar.get_range_folded(0, "V", range_mode="native")
scale = get_color_scale("V", under_color="white")
rgba = scale.rgba(field.values, below_threshold=low, range_folded=folded, bytes=True)
assert rgba.shape == field.shape + (4,)
```

将 `scale.cmap` 与 `scale.norm` 配套传给 Matplotlib。要区分不同来源的 NaN，可预先调用 `scale.rgba` 或直接用 PRD 绘图。速度的 `scale.levels` 列出每种颜色的代表值，`scale.ticks` 给出物理分界与零点。色条等宽显示各档，零点两侧的灰色块合起来表示闭区间 [−1, 1] m/s。

## 降水和晴空

降水模式首档有效反射率为 5 dBZ。晴空模式从 −32 dBZ 开始，在 40 dBZ 及以上使用最高一档。PRD 绘图从 VCP 31、32 识别晴空，其他情况默认降水。用 `reflectivity_mode="clear_air"` 或 `"precipitation"` 手动指定。独立数组缺少扫描策略，默认降水。

![盐城站同一仰角的反射率对照](images/qxt-reflectivity.png)

## 表格范围及解释

数值依据为 QX/T 836—2026《天气雷达观测产品色标要求》2026 年 6 月第 1 版。除已说明的展示调整及速度外，按表内数字 RGB 与各区间取色。保留旧的 `CN_ref`、`CN_vel` 等显式配色入口。没有相应标准表的物理量沿用原有配置。可选择的色标不代表库会计算或读取所有同名业务产品。

| 表 | 典型字段或产品 | 输入约定 |
| --- | --- | --- |
| 1、2 | dBZ、dBT、Zc、CR、CAPPI | dBZ，降水或晴空 |
| 3、4 | V、Vc、W、Wc | m/s，速度默认使用上文的双向方案 |
| 5、6 | ET、VIL | km 和 kg/m²。ET 输入为米时用 `units="m"`，组网图自动转换 |
| 7、8 | CS、SWS、OHP、STP | 切变按第 10 节以 10⁻⁴ s⁻¹ 为单位，SI 值可用 `units="s^-1"`。累积雨量为 mm，0 有效 |
| 9、10 | ZDR、LDR | dB。表 10 的两处印刷歧义按连续 2 dB 间隔取 [−22, −20)、[−6, −4) |
| 11、12 | CC、PhiDP | CC 无量纲。相移按 [0, 360) 度处理，超出范围显示为缺测 |
| 13、14 | KDP、RR | °/km 和 mm/h。保留相邻两个灰色区间，雨强 [80, 100) 按 RGB 列取黄色 |
| 15 | HCL | 默认按 pycwr 的分类语义着色。印刷表的等级 2 到 11 使用 `hcl_mode="table"` |
| 16 | VWP | m/s，绘制拟合均方根误差 `fit_rmse`。最高档是 (254, 254, 254) |

pycwr 的类别 1 到 10 依次对应表 15 的等级 2、3、9、7、8、9、10、10、11、4。冰晶和垂直冰晶共色，两种霰共色。表中没有单列冰雹，绘图借用“未知”色并保留原类名。分类剖面采用最近邻，避免线性插值制造中间类别。附录 A.1 中归于符号产品的图形按第 20 节采用纯白色。
