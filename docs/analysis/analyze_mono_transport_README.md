# 单一粒径风沙输运：周期、相位与高度分层分析

> 专题说明。当前 SCNet 提交命令和默认参数以 [V6.4 运行入口](../../README.md) 为准。

> V6.4 周期压力梯度及对照参数见 [V6.4 说明](../V64_PRESSURE_CN.md)。压力组的 `plots/plot_wind_flux.py` 默认显示计算得到的参考风速，`plots/analyze_mono_transport.py` 的相位参考为外部速度扰动。下文顶部周期摩阻风速的说明适用于剪切组。

脚本 `plots/analyze_mono_transport.py` 自包含，不依赖之前的绘图脚本。运行示例已写在脚本开头的注释中。原 `plots/plot_wind_flux.py` 保留。

## 快速运行

```bash
cd AeoLmp/run_cases
python3 -m pip install "numpy>=1.23" "matplotlib>=3.6"
python3 plots/analyze_mono_transport.py runs/mono200_sine
```

支持 Python 3.8 及以上，无需 SciPy、pandas、LaTeX 或图形桌面。Windows 将 `python3` 换成 `python`。

默认从案例读取 `config.json`、`transport.csv`、`transport_profiles.csv`、`grains.dump`，只接受单一粒径。数据保持不变，分析结果存到案例自己的 `mono_analysis/`。

## 功能一：外源摩阻风速与通量

`forcing_flux.pdf/svg/png` 为一张双纵轴图：左轴通量，右轴外源摩阻风速。采用原来的蓝色与深灰色，标记恒风与振荡切换时刻。

默认通量 `Q_salt_fixed` 为固定统计高度以上的质量通量，单位 kg/(m·s)。它是原始输出窗口平均值；图中将其放在**窗口中心**。外源驱动使用 `ustar_command`，同时核对 `ustar_applied` 是否符合规定函数。

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks global phase --flux Q_all
```

`--flux` 也可选择 `Q_above_h0`。本脚本不把固定高度筛选直接解释为轨迹判定的跃移。

## 功能二：周期和相位

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks phase --analysis-window 10 20
```

默认丢弃振荡开始后的前5个周期，用剩余完整周期；本例为10--20 s。至少需要3个完整周期。指定的时间窗口会向内截取为完整驱动周期边界，实际使用范围写入报告。

相位模型为：

`y(t) = c + trend*(t-t_mid) + A*sin[2*pi*(t-t0)/T + phi]`

- `t0` 是振荡开始时刻，`T` 是规定驱动周期。
- 风速相位约0°；通量相位为对上述正弦基准的相位。
- `lag = wrap(phi_wind - phi_flux)`，报告范围 [-180°,180°)，**正值表示通量滞后**。
- `lag_seconds = lag_degrees*T/360`，是模一个周期的主值，不能确定跨多个周期的绝对延迟。
- 通量拟合使用原始平均窗口的正弦/余弦积分基函数，包含窗口平均造成的幅值衰减，避免把窗口平均误当瞬时值。
- 风速和通量的主导谱周期分别由线性去趋势、Hann窗、单边FFT功率谱计算，不强制通量的主导谱周期等于驱动周期。频谱分辨率是1/分析时长，不通过补零或插值宣称更高物理分辨率。
- 若高次谐波主导，主导谱周期可能是驱动周期的分数；拟合相位仍明确指驱动频率下的相位。
- `R_squared` 反映含线性漂移的一阶谐波模型拟合程度，不是稳态证明。

输出：

| 文件 | 内容 |
|---|---|
| `period_phase_summary.txt` | 可直接阅读的周期、相位、滞后与频率分辨率 |
| `period_phase.json` | 完整分析窗口、约定和数值 |
| `cycle_statistics.csv` | 每个周期的平均通量、谐波幅值和相位滞后 |
| `phase_average.csv` | 周期相位、平均通量、周期之间的标准差、规定摩阻风速 |
| `flux_spectrum.csv` | 未归一化的通量单边PSD |
| `period_phase.pdf/svg/png` | 相位平均响应及通量功率谱 |

图中的阴影表示不同周期之间的标准差，不是置信区间。波形峰值之间的相位差与一阶谐波相位差可以不同；不能混为同一个量。

## 功能三：不同高度的风速、层通量和颗粒速度

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine \
  --heights-mm 0.5 1.5 3 5 --thickness-mm 0.5
```

默认使用沉降后固定床面p99为 `z_b`，相应高度为 `z-z_b`，单位mm。`z_b = saltation_zcut - dm/2`，本案例约为3.51906 mm。这是固定参考平面，不随动态床面移动，也不是每个位置的局部真实床面。

若希望相对计算域底面选择高度：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine \
  --height-reference domain --heights-mm 4 5 7 10 --thickness-mm 0.5 --rebuild-layers
```

对于每个中心高度，使用 `[中心-层厚/2, 中心+层厚/2)` 分层。默认层厚0.5 mm。层不能重叠、不能超出计算域。

风速来自同高度处的剖面垂向线性插值，不作高度范围外推。颗粒量来自该有限厚度层中的全部可动床颗粒与启动颗粒，排除固定底层，不自动分类蠕移/跃移。

`A=Lx*Ly`，层内量定义为：

- 层通量 `Q_j=sum(m_i*vx_i)/A`，单位kg/(m·s)，带符号。
- 局部通量密度 `q_x=Q_j/层厚`，单位kg/(m²·s)。
- 层质量 `M_j=sum(m_i)/A`，单位kg/m²。
- 质量加权顺风速度 `Vx=sum(m_i*vx_i)/sum(m_i)`，单位m/s。
- 同时保存质量加权速度模长 `sum(m_i*|v_i|)/sum(m_i)`。

没有颗粒时，通量和质量为0，颗粒速度未定义，CSV中留空，图上断开，不补零。

```bash
# 改画通量密度和速度模长
python3 plots/analyze_mono_transport.py runs/mono200_sine \
  --layer-flux density --particle-velocity speed

# 速度曲线仅显示层内至少有3个颗粒的采样点（导出的原始统计不丢弃）
python3 plots/analyze_mono_transport.py runs/mono200_sine --min-particles 3
```

高度分层输出为瞬时轨迹采样，不是 `transport.csv` 的0.0005 s窗口平均值。默认 `grains.dump` 每0.05 s一帧，每个1 s周期约20个采样点。风速剖面通常也每0.05 s保存。细小时间尺度上的高度响应不能从此数据中得到。图保留原始采样，连线仅连接采样点，不代表中间已被解析。

`--dump motion.dump --rebuild-layers` 可使用0.005 s的细轨迹，但本例约40 GB，读取量明显更大。默认使用约1 GB的 `grains.dump`，流式逐帧读取，不把整个轨迹文件装入内存。

输出：

- `height_resolved.pdf/svg/png`：默认分面布局，每列一个高度，每行一种物理量：实际风速、层通量、质量加权颗粒速度。同一行共用纵轴尺度，便于公平比较；速度用原始采样散点，不连接稀疏的速度样本。
- `layers.csv`：时间、高度、层上下界、颗粒数、质量、层通量、通量密度、顺风速度与速度模长。
- `layers_metadata.json`：分层设置、参考高度、帧数、采样间隔和来源文件。
- `wind_at_heights.csv`：各固定高度的实际风速时间序列。

### 清晰查看周期响应

高度任务另外生成 `height_phase_average.pdf/svg/png`，现在采用统一蓝色层次的2×2比较版式：实际风速、层通量、质量加权颗粒速度，以及颗粒出现比例各占一个面板。同一面板使用相同坐标尺度比较所有高度，并通过颜色深浅及标记形状区分高度。它对分析窗口内的完整周期进行相位平均；图上的点来自原始相位采样，没有额外平滑或时间插值。

第四个面板的颗粒出现比例为每个相位中层内至少有1个可动颗粒的采样帧比例。它用于判断高层速度数据的稀疏程度，不等同于浓度或起沙概率；即使速度通过 `--min-particles` 设置了更高门槛，此面板仍按至少1个颗粒统计。

默认相位分箱最多20个，且不超过颗粒轨迹和风速剖面在一个周期内的原始采样数。本例0.05 s采样、1 s周期，使用20个箱，实际相位分辨率约18°。相位坐标采用箱内实际采样相位的均值，避免粗采样时人为产生半箱偏移；闭合曲线只在显示时周期重复第一个相位点。

- 风速和通量先在各周期内分箱，再对周期等权平均。
- 通量平均保留空层的零通量，不只统计有颗粒的时刻。
- 速度为符合 `--min-particles` 条件的颗粒动量与质量跨周期汇总后的比值，**不是瞬时速度的简单平均**。
- 汇总后仍无颗粒的相位，速度继续留空，不插值。
- `height_phase_average.csv` 记录相位平均、周期间标准差、颗粒出现比例、样本数及参与统计的周期数。
- `height_phase_metadata.json` 记录实际分析窗口、相位箱数和原始采样分辨率。标准差仅表示周期波动，不是置信区间；为减少拥挤，标准差只导出到表格，不默认画阴影。
- 至少需要3个完整周期和每周期4个原始采样，否则跳过高度相位平均并写明原因。

重复出图可直接使用已有分层表，无需重新读取大文件：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights \
  --layers-csv runs/mono200_sine/mono_analysis/layers.csv
```

只想放大最后5 s的原始时间图：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights \
  --layers-csv runs/mono200_sine/mono_analysis/layers.csv --time-range 15 20
```

`--height-phase-bins 10` 可使用更宽相位箱，降低相位分辨率并增加每箱采样。不能超过原始采样允许的上限。旧的四条曲线重叠布局可用 `--height-layout overlay` 恢复；默认 `facets`。

## 缓存与重复出图

现在默认自动管理缓存。首次运行以及缺少CSV或配套元数据时，从原始轨迹提取；后续只调整画图范围或样式时，自动校验并复用已有缓存。首次和后续都可以使用：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights
```

不需要提前创建 `layers.csv` 或 `layers_metadata.json`，也无需手动创建输出目录。显式指定某份缓存仍然支持：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine \
  --layers-csv runs/mono200_sine/mono_analysis/layers.csv
```

若显式指定的CSV或配套元数据缺失，脚本会显示缺失路径，并从 `--dump` 指定的原始轨迹重新提取，将新缓存写到当前输出目录。

完整缓存会检查配置、选择高度、层厚、参考平面与CSV校验和；如果原始轨迹还在，还会检查其大小和修改时间。参数不一致、CSV损坏或轨迹变化时，不会静默使用旧数据，而是明确提示重新提取：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights --rebuild-layers
```

更换高度、层厚、参考平面或轨迹文件时，请添加 `--rebuild-layers`。新缓存先写临时文件，完成后再发布CSV和元数据，元数据中保存CSV校验和，防止中断后错配。如果缓存不完整且原始轨迹也不存在，脚本会说明需要补回哪个文件。

服务器尚无Matplotlib时，可先仅提取数据（此任务只需NumPy）：

```bash
python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks extract
```

## 图像与其他参数

- 默认180 mm图宽，PDF/SVG矢量图与600 dpi PNG。全套采用统一的蓝色/灰色体系、轻边框、少量主刻度、留白和分层英文标题；原始时间图保留完整采样，周期响应图用于主要比较。
- `--formats pdf svg png tiff` 增加LZW压缩TIFF。
- `--time-range 15 20` 只控制时间图的显示范围；**不会改变** `--analysis-window`。
- `--outdir 路径` 改输出目录，默认在算例内。
- `--phase-bins 100` 控制整体通量相位平均的分箱数量，不改变FFT分辨率。
- `--tasks global phase heights` 是默认的完整任务；可只选其中一项。
- 同名分析文件会更新，原始输入数据不变。

每幅图配有英文 `*_caption.txt`。`analysis_manifest.json` 记录参数、输入哈希、分析脚本哈希、NumPy版本和采样口径。不要把这些基础数据检查等同于物理模型验证或周期统计已收敛。
