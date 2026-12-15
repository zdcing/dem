# 运行与结果索引

[首次部署与编译](../README.md) 完成后进入 AeoLmp/run_cases。下面的运行命令都从这个目录执行。

## 1　提交作业

[V6.5.2 碰顶与异常记录](../docs/V652_LID_CN.md)　有 INVALID_CASE.json 的目录整次失效，不能用于论文统计或续算。

[沉降说明](../docs/V651_BED_CN.md)　两域均高 0.30 m，首次运行请重新沉降。默认使用 518 层。加密验证可用以下命令。保持两组驱动、周期和初床一致，详见[两套网格与沉降床复用](../docs/V65_GRID_CN.md)。

~~~bash
AIR_CELLS=1036 sbatch periodic_unsteady.slurm 1 1e-6 pressure
~~~

只修改 [periodic_unsteady.slurm](periodic_unsteady.slurm) 即可设置正式工况。两种驱动共用这个入口。

~~~bash
sbatch periodic_unsteady.slurm 1 1e-6 pressure
sbatch periodic_unsteady.slurm 1 1e-6 stress
~~~

每行提交一个独立作业，周期均为 1 s。以上命令使用各自默认振幅。若希望在无沙参考点匹配振幅，见 [标定说明](../docs/V64_PRESSURE_CN.md)。改变参数前确认输出路径和种子。

## 2　查看进度

~~~bash
squeue -u "$USER"
~~~

作业开始后，到 unsteady_作业号.out 查找 Output directory。错误信息在同一目录下的 unsteady_作业号.err。结果目录 runs/ 由程序创建。每个作业单独建一个子目录。

## 3　查找结果

把下方变量中的目录名换成自己日志里的名称。

~~~bash
case_dir="runs/你的算例目录名"
python3 check_periodic.py "$case_dir"
python3 plots/plot_wind_flux.py "$case_dir" --flux Q_all
~~~

| 想了解什么 | 相对于算例目录的文件 |
|---|---|
| 本次实际运行参数和源文件版本 | config.json、SOURCE_HASHES.json |
| 输运时序、剪切应力与动量收支 | transport.csv、summary.json |
| 每个周期的无沙、含沙风速响应 | branch_analysis/wind_cycles.csv |
| 周期重复性与输沙事件质量 | branch_analysis/branch_cycles.csv、branch_analysis/branch_events.csv |
| 相同总通量处的两侧差别 | branch_analysis/branch_overview.csv、branch_analysis/branch_pairs.csv |
| 垂向通量、速度、浓度 | branch_analysis/branch_profiles.csv |
| 颗粒运动与起跳来源 | motion_flights.csv、branch_analysis/branch_origin_bounds.csv |
| 原始轨迹 | motion.dump，默认全体颗粒每 5 ms 一帧 |

先在 branch_pairs.csv 检查 kind=level 且 status=paired。增长和衰减按输沙率判定。各文件放在同一算例内，分析和续算都会按相对路径读取。

## 4　代码位置

- [run.sh](run.sh) 调用 [prepare.py](prepare.py) 生成输入，随后自动执行 [整体分析](analyze.py)、[运动分析](analyze_motion.py) 和 [分支配对](analyze_branches.py)。
- [calibrate_upper.py](calibrate_upper.py) 负责无沙标定。[check_periodic.py](check_periodic.py) 检查风场和动量收支。[check_shelter.py](check_shelter.py) 复核受风投影。
- [diagnostics/](diagnostics/) 为这些脚本共用的检查、事件和剖面模块，通常无需直接运行。
- [plots/](plots/) 放绘图及单粒径分析脚本。[offline/](offline/) 保留原始颗粒轨迹的离线抽帧工具。
- [tests/](tests/) 放自检和回归测试。
