# AeoLmp V6.5.2 · 本地运行

在资源管理器中打开这个文件夹，点地址栏，输入 powershell 后回车。所有命令从 AeoLmp 根目录执行，每次选一行即可。电脑上已有 Python 和 Windows 串行求解器，运行时请保持终端打开。

## 先检查，再运行

~~~powershell
python run_local.py steady --preview
~~~

预览会显示参数和可用空间，不创建结果。小算例会用 240 个活动床粒、冲击启动和 0.02 s 输运检查完整流程。

~~~powershell
python run_local.py smoke
~~~

**论文验证第一步**　恒定风 S0，沉降 0.5 s，输运 10 s，纯流体启动。

~~~powershell
python run_local.py steady --ustar 0.4183879778387519 --seconds 10 --startup fluid --seed 20261007
~~~

**周期风**　主组使用周期压力梯度，第二行是顶部剪切对照。振幅的物理含义不同，直接比较前见[风场标定](docs/V64_PRESSURE_CN.md)。

~~~powershell
python run_local.py pressure --gust-period 1 --gust-start 5 --seconds 20 --pressure-amplitude 0.10
python run_local.py stress --gust-period 1 --gust-start 5 --seconds 20 --ustar 0.412 --gust-amplitude 0.103
~~~

每行正式命令都会新建独立目录。正式计算有 30000 个活动床粒，单进程可能运行很久。先用 --preview 检查。要把大文件放到其他盘，在命令末尾加 --output-root "F:\AeoLmp_runs"。示例路径可自行替换。全部参数见 python run_local.py --help。

## 常用文件

| 目的 | 位置 |
|---|---|
| 运行恒定风、周期风与小算例 | [run_local.py](run_local.py) |
| 查看轨迹、日志和分析表 | runs/ 下按工况、网格、种子、时间戳命名的目录，见[结果索引](run_cases/README.md) |
| 论文验证计划、验收记录和无沙预计算 | [实验安排](docs/validation/README.md) |
| 查阅物理模型和统计口径 | [模型与分析说明](docs/README.md) |
| 准备输入、检查结果、绘图 | [run_cases](run_cases/) |
| 源码、求解器及编译依赖 | [build_package](build_package/) |
| 校验源码、制作源码压缩包 | [tools](tools/) |

## 固定设置与注意事项

- 正式组使用 200 μm 单粒径、动态床面、局部遮挡、跨层耦合和非定常空气动量方程。空气和颗粒顶部均为 0.30 m。默认 518 层，加密对照用 --air-cells 1036。
- DEM 步长 0.5 μs，空气每 10 μs 更新，统计窗口 0.5 ms，motion.dump 全程每 5 ms 一帧。10 s 正式输运约 2001 帧，每帧约 3.2 万颗粒，轨迹可能占数十 GB。
- 碰顶立即停算。出现 INVALID_CASE.json 时整次输运失效，见[判据与排查](docs/V652_LID_CN.md)。无标记也要检查计算是否正常结束。
- Windows 可执行文件保存在 build_package/build/。移动项目请复制整个目录。tools/package_source.py 只打包源码和说明，不含本地二进制程序和结果。Linux 通用编译和运行脚本保留在 build_package/build.sh、run_cases/run.sh。
- 源码校验可用 python tools/verify_bundle.py。每次本地运行独立保存源文件和实际求解器的 SHA-256。
