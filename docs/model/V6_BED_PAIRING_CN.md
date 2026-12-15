# V6　床面识别与同通量配对

> 专题说明。当前 SCNet 提交命令和默认参数以 [V6.4 运行入口](../../README.md) 为准。

## 当前测床参数

见 [正式脚本](../../run_cases/periodic_unsteady.slurm) 和 [邻粒遮挡](V61_SHELTER_CN.md)。

```bash
--bed-drag sheltered \
--bed-surface sliced \
--bed-dz-dm 0.125 \
--bed-phi 0.10 \
--wind-solver unsteady \
--wind-every 20 \
--dt 0.0000005 \
--motion-dump-every 10000
```

`--bed-dz-dm` 只控制测量床面的网格。200 μm 的沙粒对应 25 μm 测床间距。空气网格 `--dz-dm` 默认 1，即约 200 μm。驱动方式见 [周期压力梯度与剪切对照](../V64_PRESSURE_CN.md)。每 10 μs 更新一次风，每 0.5 ms 一行输运统计，全体颗粒每 5 ms 一帧。接触、支承和来源仍按每个 DEM 步判断。

未显式指定床面方法的新动态床 coupled 和 unsteady 算例采用 sliced。`grid` 和 `interpolated` 仍按旧球心法计算，供复现。固定床和 legacy 默认沿用旧设置。已有 V5 输运检查点不能直接更换床面模型或测床参数。可用 `SETTLED_FROM` 复用通过检验的同一张沉降床。初始文件统一使用 LF 换行，旧床仅在原散列与文件相符、换行标准化后内容完全相同时允许兼容。

## 床面如何求得

1. 在每次风场更新时刻取颗粒位置快照。对各进程所属的固定和可动颗粒，将球体在每个测量层内的体积分摊到该层。若层界相对球心的截断坐标为 a、b，半径 R，则球段体积为 π(b−a)[R²−(a²+ab+b²)/3]。不统计穿出计算域底面的部分。进程间归并体积后除以层体积得到 φ。空气网格不参与这一步。
2. 从固定粗糙底附近向上寻找与底部连续的致密床体。φ 降到门槛以下并连续保持至少 0.5d 才视作离开床层，更短的低值空隙会被跨过。在这一段的首个交点两侧，用层中心的 φ 线性插值出 h₀。V6 不再用外部摩阻速度的 10% 决定这一层是否为床。V5 采用更新间隔内的平均量，V6 使用更新时刻的位置快照。
3. 程序检查底部是否存在支撑床体、交点是否存在以及上方是否重新出现厚度至少 1d、φ 不低于 max(0.3, 门槛) 的断开致密层。从第二次测量起，床面单次移动超过 1d 就报错。测量上界取整个计算高度与 max(基底高度+16d, 固定统计面+10d) 的较小值，向上取整到测量层边界。没有在范围内找到交点就停止，避免将床底当作表面。
4. `transport.csv` 的 `h0` 是当前床高，`bed_phi_lower`、`bed_phi_upper` 是夹住门槛的两层体积分数。`bed_phi_peak` 是测量范围内的最大值，`bed_bridged_gaps` 是跨过的短空隙数，以上均为最近一次更新的读数。`bed_max_jump_d` 是本统计窗口内最大的单次床高变化除以粒径。`check_periodic.py` 核对夹逼关系并汇报床高范围。`N_exposed` 是几何暴露数，`N_partial` 是部分暴露数，二者都不能直接当成已起跳数。

这些是几何测量假设。球段加和没有剔除颗粒重叠体积，固定粗糙底附近可能出现 φ 大于 1，程序保留原值。床面代表水平平均位置，未处理局部遮挡。薄层输运颗粒浓度足够高且与床连续时也可能影响床高。短期验收不能替代含沙长周期、不同种子和床面门槛检验。

## 两种时间划分

`branch_cycles.csv` 继续按外部风周期计算均值、振幅、相位和重复性。`--cycle-anchor trough` 只设定外部周期的起点与编号。`branch_events.csv` 记录从连续 Q 曲线找到的输沙峰和左右谷。相同输沙峰的两侧允许分属不同的风周期。关联各表时使用 `event_id`、`definition`、`kind`、`low` 和 `high`，再以 `branch` 区分增长和衰减。`cycle` 是峰所在的风周期编号，个别峰可能落在没有完整风周期记录的区间内。

在平滑后的连续曲线上寻找局部极大值，按峰值从大到小选峰，两个保留峰至少相隔半个外部周期。相邻峰之间取谷值。默认平滑时长参数为 min(50.5 ms, 0.05T)，实际取奇数个统计窗口。`--discard-cycles 1` 表示从周期驱动开始先跳过 1 个 T，左谷落在此前的事件不进入配对。记录两端缺少完整谷、端部平滑缺少上下文、总历时不在 0.5T–1.5T、峰谷过近或平坦的事件均标明排除原因。峰两侧若已有进入最高 5% 区域后又跌出最高 10% 区域的次峰，标为 `multiple_near_peaks`。这些条件适用于每周期约一个主峰的研究，间歇起沙、倍频和多峰情况要单独复核。脚本不会把每一段噪声都当作可信周期。

## “同通量”如何判定

- `--match-flux all` 用全部活动颗粒的 Q_all 寻找交点。`--match-flux fixed` 用固定统计面以上的 Q_salt_fixed。固定统计面仍为沉降后表面 P99 + 0.5d。两套匹配回答不同问题。固定层以上的飞行不一定都属于跃移。
- `range` 把左右两个谷值中较高的一个作为共同下限，再按共同下限到峰值的比例取点。`peak` 直接取峰值的比例。两套口径分别汇总，不能相加作为独立样本。默认 20% 到 90%，100% 只有一个峰，不配成两侧样本。
- 在平滑信号中分别寻找唯一的向上和向下交点。以交点为中心，半窗取 max(半个输出间隔, min(10 ms, 0.01T))，对齐到统计窗口边界。没有交点、多次同向穿越、窗口越过谷或峰、分辨率不足、局部斜率不符合方向的记录不纳入匹配。
- 分别用两个窗口内的**原始统计通量均值** G、D 验收。要求两者为正、窗口不重叠。第一项 2|G−D|/(|G|+|D|) 不超过 `--max-mismatch`，第二项 max(|G−Q目标|, |D−Q目标|)/Q目标 不超过 `--max-target-error`。两项默认均为 0.02。结果为近似等 Q，保留实际偏差。正式脚本的分析参数在 `run_cases/run.sh` 最后一行。
- `kind=level` 且 `status=paired` 才是通过的同通量点。`mismatch` 表示两侧不同，`off_target` 表示两侧接近但偏离目标，`unpaired` 的具体原因看 `rise_status` 和 `fall_status`。`kind=band` 的两侧可用时标记 `interval`，保留时长、通量和实际差异，用于区间研究，不进等 Q 点差值汇总。
- 共用时间口径为 (start_step, end_step]。起跳角、飞行时间、跳高按起跳时刻归属，入射速度按落地时刻归属。增长与衰减分别统计完整且未左删失的已分类床粒飞行。处在窗口开始时刻的起跳属于前一窗口。角度、入射速度和反弹速度各有单独的有效样本数。支持同一事件落入不同通量档的重叠窗口，统计推断时应按事件和种子分组。
- 窗口表中 `cross_phase` 为交点在外部风中的相位比例，`slope` 为交点窗口附近的平滑通量斜率，`target_rel_error` 是该侧均值对目标的偏差。`h0`、`N_exposed` 可用来判断同 Q 两侧的床面和暴露差异。`branch_summary.csv` 同时给出贡献事件数和风周期数。没有有效飞行样本时，均值留空。

## 如何复查

在 run_cases 目录执行下列命令。用自己的实际结果目录替换 CASE。重新分析旧结果时用独立的 --out，保留旧的统计表。

```bash
CASE=runs/实际目录名
python3 check_periodic.py "$CASE"
python3 analyze_branches.py "$CASE" --out "$CASE/paired_all_v6" \
  --match-flux all --definition range --cycle-anchor trough \
  --max-mismatch 0.02 --max-target-error 0.02
python3 analyze_branches.py "$CASE" --out "$CASE/paired_fixed_v6" \
  --match-flux fixed --definition range --cycle-anchor trough \
  --max-mismatch 0.02 --max-target-error 0.02
```

先看 `branch_events.csv` 中的峰谷与筛选原因，再看中文 `branch_overview.csv` 和 `branch_pairs.csv`。`branch_profiles.csv` 保留各层原始统计，按 `pair_status` 过滤。`branch_analysis.json` 的 `point_status_counts` 和 `point_window_status_counts` 分别统计配对和单侧筛选结果。若开启两套定义或调整平滑宽度，分别报告保留率。`check_periodic.py` 仍可检查正在运行的部分数据，不能据其退出状态认定 20 s 生产算例已结束。

[V6.4 验收记录](../../validation_records/v64/README.md) · [空气方程与边界](UNSTEADY_V5_CN.md)
