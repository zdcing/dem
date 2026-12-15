> 本文记录 V6.4。V6.5.1 的正式颗粒域和空气域统一使用 0.30 m 顶面，下面的旧高度命令只适用于历史版本。见[当前设置](V651_BED_CN.md)。

# V6.4 周期压力梯度与空气动量守恒

## 先选要比较的量

正式入口为 [periodic_unsteady.slurm](../run_cases/periodic_unsteady.slurm)。主组 pressure 在整个空气域施加相同的顺风向加速度，顶部保持恒定剪切应力。对照组 stress 沿用 V6.3，从空气顶传入周期剪切应力。二者都使用一维非定常空气动量方程和 DEM 双向耦合。原始全颗粒 motion.dump 仍每 5 ms 一帧。旧版命令行直接调用 prepare.py 或 run.sh 时，省略 --wind-driver 仍按 stress 解释。

从全新目录解压、编译及自检的方法见 [部署说明](../README.md)。进入 run_cases 后，以下命令每行提交一个独立作业。选一套实验即可。

**比较相同周期平均顶部剪切应力下的两种输入。** 第一个数字是周期，第二个数字是空气求解残差容差。

~~~bash
sbatch periodic_unsteady.slurm 1 1e-6 pressure
sbatch periodic_unsteady.slurm 1 1e-6 stress
~~~

**比较相同无沙参考风速基频振幅下的两种输入。** 建议用于区分激励强弱和驱动方式的影响。第四个数字 0.01 表示无沙参考点速度的一次谐波振幅为 0.01 m/s。标定发生在输运前，输运中不使用含沙反馈去追踪目标值。

~~~bash
sbatch periodic_unsteady.slurm 1 1e-6 pressure 0.01
sbatch periodic_unsteady.slurm 1 1e-6 stress 0.01
~~~

无沙预扫描默认最大步长为 0.0005 s，指定目标时缩小到 0.000125 s。正式模拟仍使用 0.000010 s 的空气更新间隔，需复核实际运行中无沙参考振幅。标定只在输入振幅上限内搜索。pressure 调整 B，stress 调整 A 并重算背景摩阻风速，以保持周期平均顶部剪切应力。两组参考点的相位、壁面剪切、含沙风速和实际 Q 仍可能不同。上述 0.01 m/s 是 1 s 工况下的示例。0.5 s、空气顶 0.30 m 的无沙剪切组试算只有约 0.00457 m/s，要求 0.01 会停止。可在 run_cases 中先检查同一张床的可达范围。示例床高必须换作自己沉降床的初始空气下边界，或用 --case 指向同模式已准备好的目录。

~~~bash
python3 calibrate_upper.py --floor-m 0.00351906 --air-top-m 0.30 --wind-driver pressure --periods 0.5 1
python3 calibrate_upper.py --floor-m 0.00351906 --air-top-m 0.30 --wind-driver stress --periods 0.5 1
~~~

**原高度对照和高度检查** 可在提交时单独改空气顶。默认颗粒反射面位于全局 z = 0.20 m，空气顶位于 z = 0.30 m。固定参考点在初始空气下边界上方 0.010 m。实际空气厚度随床面改变。高出颗粒域的部分只求空气。选择 0.30 m 的无沙试验数据见 [本地验收](../validation_records/v64/README.md)。

~~~bash
AIR_TOP_M=0.20 sbatch periodic_unsteady.slurm 1 1e-6 stress
AIR_TOP_M=0.40 sbatch periodic_unsteady.slurm 1 1e-6 pressure
~~~

更换模式、高度或驱动参数请从相同沉降床重新开始。可在提交前设置 SETTLED_FROM 指向兼容的沉降结果目录。不得以 V6.3 输运检查点冒充 V6.4，V6.4 也会拒绝续算时切换驱动、改变振幅、周期、开始时间或参考高度。V6.3 原输入仍可使用原 upper63 语法复算。旧式第三个数字参数会选 stress，只有两个参数则按新的主组 pressure 运行。

## 这股风怎样施加

沉降 0.5 s 与输运计时分开。正式脚本纯流体启动，输运总时间 20 s，前 5 s 外力恒定，床面和颗粒仍可改变局部风速。改 --gust-start 0 可从输运开始就驱动。默认周期 T = 0.5 s。前 5 s 为预运行设置，是否已有稳定输沙仍需看结果。

令 $\theta=2\pi(t-t_0)/T$，正 x 为顺风方向，空气密度 $\rho=1.225$ kg/m³。

* **pressure** 的顶部应力为 $\tau_H=\rho u_b^2$，$u_b=\sqrt{0.412^2+0.103^2/2}=0.41838798$ m/s。$t<t_0$ 时压力梯度为零。之后给定
  $$U_p=B\sin\theta,\quad a_p=\frac{2\pi B}{T}\cos\theta,\quad \partial_xp=-\rho a_p.$$
  --pressure-amplitude 0.10 给出 B，单位为 m/s。$U_p$ 是加速度积分得到的外部速度扰动，近床风速由求解器计算。在开始瞬间 $U_p=0$，加速度跳至正峰值，速度连续。T = 1 s 时加速度峰值约 0.6283 m/s²，压力梯度绝对峰值约 0.7697 Pa/m。T 减半且 B 不变，两峰值均翻倍。若要固定压力梯度峰值 G，令 $B=GT/(2\pi\rho)$。
* **stress** 的压力梯度为零。开始前 $u_*=u_0$，之后 $\tau_H=\rho(u_0+A\sin\theta)^2$。--gust-amplitude 0.103 给出摩阻风速振幅 A，默认 $u_0=0.412$ m/s。保留平方带来的倍频分量。
* 未标定的默认参数只对齐了完整周期内的平均顶部应力 0.2144344125 Pa。开始前 pressure 和 stress 的顶部摩阻风速分别为 0.418388 和 0.412 m/s。压力体力引起的瞬时动量输入另算。若初始状态影响明显，应延长预运行或舍弃更多过渡周期。

这里指定均匀水平压力梯度，没有求解三维压力场。压力只作用于空气。颗粒通过局地相对风速受到拖曳，现有模型没有额外加入颗粒直接压力梯度力或附加质量。空气质量沿用原一维表观空气柱定义，不另乘局部空隙率。无沙平行柱使用相同外力和固定初始下边界，其与含沙柱之差包含床面运动和颗粒反馈。

## 怎么复核动量

求解 $\rho\partial_t U=\partial_z\tau+\rho a_p-f_{a\rightarrow g}$，其中 $f_{a\rightarrow g}$ 是空气给颗粒的单位体积顺风向力。风场每 20 个 DEM 步更新一次，默认间隔 10 μs。每次按正弦函数的端点差精确积分压力加速度，跨启动时刻只算开启后的时段。先移动下边界和重映射，再按每个网格的实际空气厚度施加冲量，包括最下方被床面切开的网格。时间变化的空气质量采用更新后厚度作离散近似。

按单位水平面积计算，各项冲量均为 Pa·s。设 $H$ 为空气顶，$h_i$ 为更新后的空气下边界，$U_i=U_p(t_i)$。

$$J_p=\rho\sum_i(H-h_i)(U_i-U_{i-1})
=\rho[(H-h)U_p]_{开始}^{结束}+\rho\sum_i U_{i-1}(h_i-h_{i-1}).$$

最后一项是 air_J_pressure_geometry，已包含在 air_J_pressure 内。它用于复核，不能再次相加。固定空气厚度下完整周期内的压力净冲量应接近零。动态下边界下，从启动相位开始的整周期压力净冲量等于几何项。air_abs_J_pressure 是各空气更新净冲量绝对值之和，用来识别正负抵消。

| 收支 | 应满足的关系 |
|---|---|
| 含沙空气 | $\Delta P_a=J_{top}+J_p-J_{wall}-J_{grains}+J_{remap}$ |
| 活动颗粒 | $\Delta P_g=J_{grains}-J_{bed}$ |
| 两者合计 | $\Delta P_a+\Delta P_g=J_{top}+J_p-J_{wall}-J_{bed}+J_{remap}$ |
| 固定床面的无沙平行柱 | $\Delta P_c=J_{top}+J_{p,c}-J_{wall,c}$ |

$J_{wall}$ 是空气壁面剪切损失，$J_{bed}$ 是颗粒向固定床传递的有符号冲量，$J_{remap}$ 是床面改变空气域带来的动量变化。合计式中的颗粒拖曳属于内部交换，抵消后不重复计算。守恒检查覆盖模型中的显式项，无法检验遗漏的物理机制。

## 结果先看哪里

1. 在 run_cases 下执行 **python3 check_periodic.py runs/算例目录名**。检查 cumulative_air_Pa_s 下的 residual、clean_residual、joint_residual 和 exchange_error。脚本独立核验时间、驱动、冲量、窗口连续性和累计闭合。还要看 upper 中的碰顶计数。
2. 在 transport.csv 中，air_pressure_U 是外部正弦参考，air_pressure_a 和 air_dpdx 是窗口末瞬时值。air_dU_pressure、air_J_pressure 是窗口内积分量。air_U_ref 是含沙参考风速，clean_U_ref 是无沙参考风速。压力组 ustar_applied 恒定属正常现象。
3. 在 branch_analysis/wind_cycles.csv 看每个完整驱动周期的基频振幅、相位和冲量。momentum_cycle 为 aligned 时才合计收支。若周期边界落在 0.5 ms 统计窗口内部，会标记 unaligned，仅保留风速谐波诊断。要逐周期查账，令开始时间与周期均为统计窗口的整数倍。
4. 研究等 Q 不对称时，先看 branch_pairs.csv 的 kind=level、status=paired，核对实际 Q 差，再看 branch_overview.csv 和 branch_profiles.csv。默认用 Q_all 配对。branch_wind_pairs.csv 是另一种比较，其 target_pressure_U 表示相同的外部速度扰动。压力组 Q 相对于正弦 $U_p$ 的滞后和相对于余弦加速度的滞后相差四分之一周期。建议同时报告 Q 相对于实际 air_U_ref 的滞后，注意相位环绕和弱信号。
5. 先验证各组是否持续起沙、周期是否重复，再检查含沙高度敏感性。相同 Q 两支上的瞬时压力梯度、局部风速和拖曳可能不同，不宜仅凭差异归因到颗粒记忆。建议保留两种驱动、多个随机种子，分别报告压力输入、颗粒拖曳、动量蓄积和床面交换。
