# 模型与分析说明

先看 [V6.5.2 首次碰顶停算](V652_LID_CN.md)、[V6.5.1 顶面和沉降](V651_BED_CN.md)、[V6.5 网格和受力](V65_GRID_CN.md) 与 [当前周期驱动和守恒检查](V64_PRESSURE_CN.md)，再按问题查阅下列专题。各专题保留了方法提出时的示例参数。实际计算参数请看每个算例的 config.json 和 [正式脚本](../run_local.py)。

[论文验证计划与本地验收](validation/README.md)

## 物理模型

- [非定常空气动量求解](model/UNSTEADY_V5_CN.md) · [顶部边界与无沙标定](model/V63_UPPER_CN.md)
- [几何床面与同通量配对](model/V6_BED_PAIRING_CN.md) · [动态空气下边界](model/V62_BOUNDARY_CN.md)
- [受风面积和邻粒遮挡](model/V61_SHELTER_CN.md) · [颗粒支承、运动与分层](model/MOTION_V3_CN.md) · [起跳来源及不确定性](model/ORIGIN_V4_CN.md)

## 处理结果

- [当前运行目录和常用输出](../run_cases/README.md) · [增长段、衰减段和同通量筛选](analysis/BRANCH_ANALYSIS_CN.md)
- [风速与通量绘图](analysis/plot_wind_flux_README.md) · [单粒径输沙分析](analysis/analyze_mono_transport_README.md)
- [轨迹抽帧脚本](../run_cases/offline/extract_branch_frames.py) · [V6.4 验收记录](validation/v64/README.md)

[返回算例首页](../README.md)
