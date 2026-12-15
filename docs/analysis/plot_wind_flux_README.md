# 风场与输沙通量时间序列绘图

> 专题说明。当前 SCNet 提交命令和默认参数以 [V6.4 运行入口](../../README.md) 为准。

> V6.4 周期压力梯度及对照参数见 [V6.4 说明](../V64_PRESSURE_CN.md)。压力组的 `plots/plot_wind_flux.py` 默认显示计算得到的参考风速，`plots/analyze_mono_transport.py` 的相位参考为外部速度扰动。下文顶部周期摩阻风速的说明适用于剪切组。

脚本：`plots/plot_wind_flux.py`。读取原有输出，不修改算例数据或运行参数。

## 安装依赖

```bash
python3 -m pip install "numpy>=1.23" "matplotlib>=3.6"
```

支持 Python 3.8 及以上版本。不需要 pandas、LaTeX 或图形桌面，适合服务器和 tmux。Windows 可以将 `python3` 换为 `python`。

## 服务器上运行

脚本位于 `run_cases/plots/`。在 `run_cases` 下执行以下命令。

```bash
cd AeoLmp/run_cases
python3 plots/plot_wind_flux.py runs/mono200_sine
```

分散粒径算例使用：

```bash
python3 plots/plot_wind_flux.py runs/poly200_sine
```

默认上图是外加摩阻风速 `ustar_applied`，下图是 `Q_salt_fixed`，共用输运时间轴。后者是固定统计高度以上的水平质量通量，不能直接等同于按轨迹识别的跃移通量。

## 输出

默认写入输入算例自己的 `figures/` 文件夹：

```text
mono200_sine_wind_flux.pdf
mono200_sine_wind_flux.svg
mono200_sine_wind_flux.png
mono200_sine_wind_flux_metadata.json
mono200_sine_wind_flux_caption.txt
```

PDF/SVG 为矢量图，PNG 为 600 dpi，默认图宽 180 mm。英文坐标、SI 单位和面板编号，标注恒风阶段与周期风起点。恢复原配色：共享风场为深灰（#30343B），通量按算例顺序使用蓝色（#0072B2）、橙红（#D55E00）等颜色；叠加比较时同时使用不同线型。单独画任意一个算例时，通量默认使用蓝色。脚本生成英文图注草稿和来源记录；投稿时仍需按目标期刊核对字体、宽度和文件要求。

`metadata.json` 记录读取的数据快照哈希、原始输出窗口、已运行时长、通量定义和画图选项。重复运行相同命令会更新同名绘图文件，不会覆盖输入 CSV。

## 只画最后 5 秒

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine \
  --time-range 15 20 \
  --stem mono200_sine_last5s
```

## 风场与通量叠加到同一幅图

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine --layout overlay
python3 plots/plot_wind_flux.py runs/mono200_sine --layout overlay \
  --time-range 15 20 --stem mono200_sine_overlay_last5s
```

左轴是通量，右轴是摩阻风速或指定高度处的风速；风场使用灰色虚线，通量使用彩色曲线。两轴物理单位及尺度不同。默认文件名增加 `_overlay`，保留原来的上下分图。默认布局仍为 `--layout panels`。

## 画实际风速 U(z,t)

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine \
  --wind-height 0.01 \
  --stem mono200_sine_U10mm_flux
```

需要同目录下的 `transport_profiles.csv`。`0.01` 是相对计算域底面的固定高度，单位 m，不是床面以上 1 cm。脚本在相邻剖面层中心之间进行垂向线性插值，不作时间插值或范围外推。保存的剖面通常间隔 0.05 s，因此此模式的风速时间分辨率低于通量序列。摩阻风速 u* 和实际平均风速 U 是不同的量。

## 其他通量定义

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine --flux Q_all
python3 plots/plot_wind_flux.py runs/mono200_sine --flux Q_above_h0
```

- `Q_salt_fixed`：固定沉降床面统计高度以上，默认选项。
- `Q_above_h0`：当前动态床面高度以上。
- `Q_all`：全部可动颗粒。

纵轴为 10^-3 kg/(m·s)，显示值为 CSV 值乘以 1000。脚本保留负通量。

## 对比两个算例

先将两组算例数据放到同一台机器，再执行：

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine runs/poly200_sine \
  --stem mono_poly_comparison
```

默认保存在第一组算例的 `figures/` 中。通过 `--outdir` 可指定其他目录，通过 `--labels "Label A" "Label B"` 可自定义图例。

## 其他常用选项

```bash
python3 plots/plot_wind_flux.py runs/mono200_sine --show-prescribed
python3 plots/plot_wind_flux.py runs/mono200_sine --formats pdf svg png tiff
python3 plots/plot_wind_flux.py --help
```

`--show-prescribed` 叠加规定的摩阻风速，与实际使用值对比，不能和 `--wind-height` 混用。

绘图使用全部原始输出点，不额外平滑、抽稀或按百分位裁掉峰值。CSV 中的通量本身已经是原生采样窗口平均值。遇到重复时间步、缺失输出窗口、非有限值或风场与配置不一致会报错，不会静默排序或去重。可对尚在运行的算例绘制当前数据快照；如果读取时恰好遇到未写完的一行，请稍后重试。完整周期或部分数据的状态记录在 metadata 中。
