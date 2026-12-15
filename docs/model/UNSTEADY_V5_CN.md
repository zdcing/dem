# 周期风的非定常空气动量求解器 V5

> 专题说明。当前 SCNet 提交命令和默认参数以 [V6.4 运行入口](../../README.md) 为准。

[V6.4 外部驱动与动量收支](../V64_PRESSURE_CN.md) · [空气下边界](V62_BOUNDARY_CN.md)

## 方程、离散和反馈

取顺风为正，$z$ 向上。$f_p$ 表示单位空气柱体积内空气施加给颗粒的顺风力。模型取常密度，指定水平压力梯度，忽略水平对流与气相体积分数修正。

$$
\rho_a \frac{\partial U}{\partial t}=-\frac{\partial p}{\partial x}+\frac{\partial \tau}{\partial z}-f_p,\qquad
\tau=\mu_a G+\rho_a\ell^2|G|G,\quad G=\frac{\partial U}{\partial z},\quad
\ell=0.4(z-h_0+z_0).
$$

- 底面在动态空气下边界 $h_0$，施加 $U(h_0)=0$。顶部在计算域上边界，施加本步的平均剪切应力。初始风场取相同边界下的无沙离散平衡解，含沙状态还需要调整。
- 竖向有限体积，空气速度在单元中心，应力在界面。混合长度使用相邻速度点间到粗糙参考面的距离的对数平均。时间用后向欧拉，非线性方程用三对角牛顿迭代与回溯求解。每层离散方程残差最大值和整列残差绝对值取较大者，除以当步顶部应力。超限停算，负剪切保留原符号。
- 在两次空气更新间，速度剖面保持不变，逐 DEM 步按颗粒速度、暴露面积与采样高度重算拖曳。按 Verlet 两次半步的权重累计顺风冲量，按采样高度分层，再以相反符号反馈给空气。空气内部扩散隐式，气固之间分步交换。检查 `--wind-every 20` 和 `10` 的区别，不能只靠减小牛顿容差检验时间精度。
- 动态床面沿用原有体积分数和低速判据。首个空气单元按实际高度截取。床面上移时扣除被掩埋空气的动量，下降时新露出的空气初始动量为零，单独记录 `air_J_remap`。落在新床面以下的历史反力归到首个有效单元。这个近床处理是假设，需要检查网格和床面敏感性。
- V5 同时改变了瞬态项、分子黏性、近床边界与反馈时间离散。V5 与 `coupled` 的差值不能全部归因于空气惯性。做机制分解时可先在 V5 内比较空床、含沙、不同周期和充分缓慢的驱动。

## 结果怎么看

在 `run_cases` 下运行 `python3 check_periodic.py runs/实际算例名`，检查时间、驱动、每窗更新次数、收敛、空气动量和气固冲量交换。正式脚本结束时也会运行此检查。

| 文件和列 | 含义 |
|---|---|
| `transport.csv` 的 `ustar_applied`、`air_tau_top` | 窗末外部摩阻速度 m/s 和顶部剪切 Pa |
| `air_U_1d`、`air_U_5d`、`air_U_10d` | 窗末相对瞬时床面 1、5、10 个平均粒径处的空气速度 m/s |
| `air_tau_wall`、`air_negative_updates` | 窗末床面空气剪切 Pa 和窗口中至少有一个负剪切界面的更新次数。`bed_stress_mean` 是颗粒接触项 |
| `air_max_residual`、`air_max_evals` | 窗内最大相对残差和单次更新最多求值次数 |
| `air_momentum_start/end` | 窗首、窗末单位面积空气动量，单位 Pa·s |
| `air_J_top`、`air_J_pressure`、`air_J_wall`、`air_J_grains`、`air_J_remap` | 顶部输入、压力驱动、床面剪切、全体活动颗粒拖曳和床面移动造成的冲量，单位 Pa·s |
| `air_budget_residual`、`air_exchange_residual` | 空气收支残差和气固冲量核对残差，单位 Pa·s |
| `transport_profiles.csv` | `z_lo/z_hi` 为单元界面，`tau_lower/upper` 为有符号剪切，`tau_air_model` 为两界面均值。`tau_p_interval` 为最近一次空气更新的上覆累计颗粒应力估计。床面以下为占位零值 |

对每个窗口，令 $P=\int_{h_0}^{H}\rho_a U\,dz$。应满足

$$
P_{end}-P_{start}=J_{top}-J_{wall}-J_{grains}+J_{remap}+R.
$$

另核对 `air_J_grains ≈ drag_mean × window_s`。这里是全体活动颗粒。`motion_layer.csv` 的 `J_drag` 只统计特定层内的颗粒，不能直接拿来闭合整列空气收支。空气有动量蓄积时，也不能再用顶部应力减去颗粒应力直接代替空气剪切。

## 对同一 Q 的增长段与衰减段

1. 先看 `branch_analysis/branch_cycles.csv`。`air_U_5d_amplitude` 和 `air_U_5d_lag_deg` 给出 1 mm 处风速的一次谐波振幅和相对外部正弦摩阻速度的相位滞后。角度按 ±180° 环绕，负角不能单独证明因果超前。振幅弱或波形没有重复性时不宜解读相位。
2. 在 `branch_pairs.csv` 选 `status=paired`、`kind=level`。默认按 `Q_all` 的增长、衰减分支配对。看 `relative_mismatch` 的实际值，默认上限为 2%。`diff_air_U_5d`、`diff_air_tau_wall` 都是增长段减衰减段。两段同 Q 并不保证局部风速相同。
3. `air_acceleration_stress` 为整列单位面积空气动量变化除以窗口时长，包含床面移动影响。与 `air_J_top_per_s`、`air_J_wall_per_s`、`air_J_grains_per_s`、`air_J_remap_per_s` 同为 Pa。再联合分析跃移层的质量、速度、入层和出层动量、碰撞与拖曳。这样可以区分局地驱动差异和颗粒历史效应。
4. 先检查多个完整周期内近床振幅、通量振幅和相位是否稳定，并跨种子检查。若通量消失或响应弱到无法区分升降段，保留这些结果并重新评估驱动条件。不能靠强制配对得到不对称性。

[V6.4 验收记录](../../validation_records/v64/README.md)
