# 本地运行与结果索引

回到 [AeoLmp 根目录](../README.md)，在 PowerShell 中从根目录运行命令。

## 1　启动

~~~powershell
python run_local.py steady --seconds 10
python run_local.py pressure --gust-period 1 --seconds 20
~~~

每行是一个独立算例。默认结果保存在根目录的 runs 下。参见[同床加密对照](../docs/V65_GRID_CN.md)。

## 2　查看进度

运行时屏幕打印实际结果目录和当前阶段。在另一个 PowerShell 窗口进入算例根目录，把下一行换成实际名称。沉降阶段看 settling_history.dat，输运阶段看 transport.csv 的 time 列。写盘缓冲可能使进度稍有延迟。

~~~powershell
$caseDir = "runs\实际算例目录名"
Get-Content "$caseDir\settling_history.dat" -Tail 3
Get-Content "$caseDir\transport.csv" -Tail 1
~~~

异常时先检查 INVALID_CASE.json，再看 screen.settle、prepare.log 或 screen.transport。计算完成后打开 validation_checks.json 和 summary.json。恒定风不生成周期配对文件。需要独立复查或画图时执行以下命令。

~~~powershell
python run_cases/check_periodic.py "$caseDir"
python run_cases/plots/plot_wind_flux.py "$caseDir" --flux Q_all
~~~

## 3　查找结果

| 想了解什么 | 相对于算例目录的文件 |
|---|---|
| 本次实际运行参数和源文件版本 | config.json、SOURCE_HASHES.json、local_run.json |
| 输运时序、剪切应力与动量收支 | transport.csv、summary.json |
| 每个周期的无沙、含沙风速响应 | branch_analysis/wind_cycles.csv |
| 周期重复性与输沙事件质量 | branch_analysis/branch_cycles.csv、branch_analysis/branch_events.csv |
| 相同总通量处的两侧差别 | branch_analysis/branch_overview.csv、branch_analysis/branch_pairs.csv |
| 垂向通量、速度、浓度 | branch_analysis/branch_profiles.csv |
| 颗粒运动与起跳来源 | motion_flights.csv、branch_analysis/branch_origin_bounds.csv |
| 原始轨迹 | motion.dump，默认全体颗粒每 5 ms 一帧 |

先在 branch_pairs.csv 检查 kind=level 且 status=paired。增长和衰减按输沙率判定。各文件放在同一算例内，分析和续算都会按相对路径读取。

## 4　代码位置

- [本地入口](../run_local.py) 调用 [prepare.py](prepare.py) 生成输入，随后自动执行 [整体分析](analyze.py)、[运动分析](analyze_motion.py) 和 [分支配对](analyze_branches.py)。
- [calibrate_upper.py](calibrate_upper.py) 负责无沙标定。[check_periodic.py](check_periodic.py) 检查风场和动量收支。[check_shelter.py](check_shelter.py) 复核受风投影。
- [diagnostics/](diagnostics/) 为这些脚本共用的检查、事件和剖面模块，通常无需直接运行。
- [plots/](plots/) 放绘图及单粒径分析脚本。[offline/](offline/) 保留原始颗粒轨迹的离线抽帧工具。
- [tests/](tests/) 放自检和回归测试。
