# AeoLmp V6.5.2 周期风输沙算例

用于比较周期风下相同输沙率处的增长段与衰减段。日常操作只需找两个脚本。默认用压力梯度驱动，顶部周期剪切应力对照也在同一份脚本里。

| 任务 | 进入哪个目录 | 用哪个文件 |
|---|---|---|
| 首次上传、重新编译与自检 | AeoLmp | [build_coupled.slurm](build_coupled.slurm) |
| 改周期、振幅、时长、启动方式，提交实验 | AeoLmp/run_cases | [periodic_unsteady.slurm](run_cases/periodic_unsteady.slurm) |
| 检查风场及动量守恒 | AeoLmp/run_cases | [check_periodic.py](run_cases/check_periodic.py) |
| 找结果、查看升降段、画图 | AeoLmp/run_cases/runs/算例名 | [运行与结果索引](run_cases/README.md) |

[V6.5.2 碰顶失效与异常记录](docs/V652_LID_CN.md) · [沉降检查](docs/V651_BED_CN.md) · [网格、跨层受力与续算说明](docs/V65_GRID_CN.md) · [当前风场和动量方程](docs/V64_PRESSURE_CN.md) · [V6.4 历史验收记录](validation_records/v64/README.md) · [论文分析与模型说明索引](docs/README.md)

## 在 SCNet 上运行

**首次部署**　把 `AeoLmp_v6.5.2.zip` 上传到新的空目录，在该目录运行以下命令。

```bash
unzip AeoLmp_v6.5.2.zip
cd AeoLmp
sbatch build_coupled.slurm
squeue -u "$USER"
```

编译作业会加载模块、检查源文件、编译 LAMMPS 并执行双进程小算例和续算检查。确认作业成功结束、日志没有错误、生成 `mpi_check_作业号.json` 和 `mpi_stress_作业号.json` 后，再提交正式算例。若直接修改了脚本，源码校验会报告变化，建议先用原包完成编译自检。

**正式实验**　在 `AeoLmp` 中进入 `run_cases`，确认脚本中启动方式、总时长、周期等参数，再提交作业。

```bash
cd run_cases
sbatch periodic_unsteady.slurm 0.5 1e-6 pressure
```

其中 `0.5` 是周期，单位为秒。改为 `1` 就是 1 秒周期。`1e-6` 是空气动量方程的相对残差容差。空气下边界固定采用动态偏移法。第三个参数 `pressure` 为周期压力梯度，`stress` 为顶部周期剪切。省略第三个参数时，本版默认 `pressure`。第四个参数可指定无沙参考点风速基频振幅，单位 m/s。例如比较 1 秒周期下相同无沙参考振幅的两种驱动，可分别提交以下作业。

```bash
sbatch periodic_unsteady.slurm 1 1e-6 pressure 0.01
sbatch periodic_unsteady.slurm 1 1e-6 stress 0.01
```

旧式第三个数字参数仍会触发剪切标定。本版两个驱动默认空气顶都是 0.30 m，默认使用 518 层平滑网格和跨层耦合。加密对照组用 `AIR_CELLS=1036 sbatch periodic_unsteady.slurm 1 1e-6 pressure`。两组使用相同周期和驱动进行网格检验。每次提交会创建独立结果目录。请用新版本重新沉降一次。只有需要复用已通过独立检查的沉降床时才设置 `SETTLED_FROM`。

| 正式脚本中的默认设置 | 数值 |
|---|---|
| 空气网格 | 518 层，近床 0.10 mm，顶部 2 mm。加密组逐层二等分为 1036 层 |
| 耦合 | 可见投影面积加权取风，水平反作用力按跨层面积分配 |
| 测床 | sliced，独立网格 0.125d，门槛 10% 仅用于测床和几何统计 |
| 受风 | sheltered，动态边界跟随半体积分数面位移，上游 1.5d，投影分 12 条带 |
| 颗粒与启动 | 200 μm 单粒径，`--startup fluid` 纯流体启动，冲击启动用 `--startup impact` |
| 时间 | 沉降 0.5 s，输运 20 s，输运前 5 s 施加恒定外力，随后打开周期驱动 |
| 主组 | 顶部摩阻风速恒为 0.418388 m/s，外部速度扰动振幅 B 默认 0.10 m/s |
| 剪切对照 | 顶部摩阻风速均值 0.412 m/s，未标定时振幅 0.103 m/s |
| 高度 | 颗粒与空气顶部均为 0.30 m，颗粒外表面首次触顶立即停算并标记整次输运失效，固定参考点在初始空气下边界上方 0.010 m |
| 采样 | 时间步 0.5 μs，逐步判断，0.5 ms 分层平均，全体颗粒轨迹每 5 ms 一帧 |

正式实验与顶部剪切应力对照都使用 periodic_unsteady.slurm。切换驱动时可复用兼容沉降床，需在独立目录重新开始输运。

## 目录分工

| 位置 | 用途 |
|---|---|
| [run_cases/](run_cases/README.md) | 正式提交、生成输入、自动分析和检查。结果运行后生成在 `runs/` |
| [build_package/src/](build_package/src/) | 风场、碰撞、颗粒运动和起跳来源源码 |
| [build_package/vendor/](build_package/vendor/) | 编译用的 LAMMPS 源码和依赖 |
| [docs/](docs/README.md) | 按物理模型、数据分析、历史方法查找说明 |
| [validation_records/v64/](validation_records/v64/README.md) | V6.4 的无沙扫描、计算检查与验证范围 |
| [build_package/tests/fixtures/](build_package/tests/fixtures/) | 编译自检使用的输入样本 |
| [verify_bundle.py](verify_bundle.py) 和 [BUNDLE_SHA256.json](BUNDLE_SHA256.json) | 从根目录执行 `python3 verify_bundle.py`，检查源码是否与发布包一致 |
| [package_source.py](package_source.py) | 打包源码，排除本地编译、结果、作业日志与 Python 缓存 |

每个运行目录中的轨迹、检查点、配置和诊断记录保持在一起。续算前保留整个目录。初次上传使用全新目录，防止旧脚本与新布局混在一起。
