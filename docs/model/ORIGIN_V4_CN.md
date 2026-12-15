# 颗粒起跳来源 V4

> 专题说明。当前 SCNet 提交命令和默认参数以 [V6.4 运行入口](../../README.md) 为准。

## 为什么保留 unknown

一颗沙粒跳多高，可以从轨迹中读出。要知道它为何起跳，还需要起跳前的接触、风力和运动历史。在记录开始之前已经发生的碰撞、经历多个中间粒的传递、同时出现的反弹和溅射线索，都可能使归因不唯一。强行分给某一类，会把资料缺失或模型能力的边界算进这种机制的贡献。

例如，增长段有 10 次完整起跳，其中 6 次判为反弹、2 次来源未知。衰减段同样 10 次，其中 2 次判为反弹、3 次未知。保持其余标签不动，将未知全部归入或全部排除出反弹，则增长侧占比为 60%～80%，衰减侧为 20%～50%。增长减衰减的差值至少为 10 个百分点，最多为 60 个百分点。这个范围只表示未知项的影响，不包含已分配标签的误判，也不是统计置信区间。

| 想看什么 | 文件及字段 |
|---|---|
| 整个算例有多少完整起跳无法解释 | `motion_summary.json` 下的 `launch_evidence`。看 n、origins、reasons、grades、unknown_fraction |
| 单次起跳为何这样判 | `motion_flights.csv` 用 id 和 takeoff_step 查 origin、origin_reason、evidence_grade、四项 evidence_* |
| 同通量两侧的未知比例 | `branch_analysis/branch_overview.csv` 有起跳次数占比、完整飞行净通量占比，二者分母不同 |
| 未知项能否让两侧差异翻转 | `branch_analysis/branch_origin_bounds.csv` 的 diff_min 和 diff_max，按起跳次数计算 |
| 哪一侧起跳前空气动力做功较大 | `branch_analysis/branch_windows.csv` 的 mean_pre_W_drag_J，同时看 mean_pre_duration_s、n_launch_budget 和 n_launch_resolved |
| 每个固定层时间窗的来源贡献 | `motion_layer.csv` 的 Q_origin_*，包含尚未完成的飞行 |

**读表先区分四件事。** 颗粒编号 id 表示身份。mode 是这次运动属于哪一种。origin 是起跳来源诊断。evidence_grade 是证据等级。每次起跳独立判定，同一粒沙可以先溅射后反弹。unknown 仍参加运动计算、总输沙率统计和适用的飞行分类。受支承颗粒的 dump 中 origin 也会归零，禁止直接统计整张 dump 的 origin=0 行数作为起跳未知率。

## 来源如何判定

V4 建立在 [V3 支承判据](MOTION_V3_CN.md) 上。每次从受支承变为无支承时，固定该次起跳的证据，之后空中的碰撞不会回写这次起跳。对普通失托，先要求起跳垂向速度 ≥0.01 m/s。整次飞行的时长和高度仍由 V3 独立判断。

| 编号及名称 | 默认条件和证据 |
|---|---|
| 0 unknown | 缺历史、速度不够、证据不足或反弹与其他撞击证据冲突，详见原因字段 |
| 1 splash_candidate | 在 2 ms 内有合格入射粒直接碰撞该床粒 |
| 2 rebound | 2 ms 内自身一次达到可分辨时长的飞行结束，并记录到着床前垂向速度 ≤−0.01 m/s |
| 3 aerodynamic_candidate | 有空气动力证据，无上述碰撞证据，保留的近床历史中实际受支承累计至少 2 ms，近期统计段除失托步外的支承占比至少 90% |
| 4 injected | 诊断开始时已在空中的 type 3 注入颗粒。其后再次起跳仍按具体证据判断 |
| 5 indirect_candidate | A 撞 B 后，B 在后续时间步中又与 C 发生合格的压缩接触。两次接触间隔 ≤0.2 ms，第一次接触到 C 起跳 ≤2 ms |
| 6 mixed_candidate | 空气动力与反弹、直接碰撞或间接碰撞线索同时达标，无法据此拆分因果贡献 |

**直接与间接碰撞。** 每次按实际 DEM 接触力检查法向压缩力为正。施力粒向受力粒的法向速度和两粒相对接近速度都要 ≥0.01 m/s。受力床粒累计有效支承至少 0.1 ms。第一跳施力粒在上方、上一时间步已失托至少 0.1 ms，且正向下运动达到速度门槛。第二跳只传播上一时间步已知的直接碰撞信息，中间粒尚未达到可分辨飞行时长。排除原粒回传、同一步传播、过期传递。接触力来自粒对求解器，跨 MPI 边界同步源粒 ID 和时间步。

每条路径保留最近一次合格记录，同一步有多次时优先法向力较大者，再按较小 ID 确定。direct 和 indirect 同时存在时保留两个标志，以直接路径作为主记录。与反弹证据冲突时保留 unknown。仅追踪 A→B→C 两次接触，无法覆盖更长路径、同一步先后关系及所有并发路径。确认了时序和接近运动，也不能单独证明能量由 A 传给 C。

**空气动力证据。** 有效统计段内受支承至少 0.1 ms，顺风拖曳冲量为正，且拖曳平动净功大于 `origin_work_factor × 0.5 × m × motion_speed²`。独立判为风力候选还有上表中的支承要求。混合候选意味着有两种证据，无法据此推导各占多少。床面遮挡、湍流和升力仍受当前风力模型限制。启动参数 `--startup impact` 或 `fluid` 只控制初始注入策略。

### 证据如何读取

- `root_id、root_step` 对应源粒 A 和第一次碰撞。`parent_id、transfer_step` 对应最后一次施力粒与接触步。`chain_depth` 可为 0、1、2。直接碰撞时源粒和最后施力粒相同。最后一段法向力和相对接近速率见 normal_N、approach_m_s。旧的 impact_step、partner_id 为兼容保留，判定 V4 应看新字段。
- `evidence_rebound、evidence_direct、evidence_indirect、evidence_wind` 可同时为 1。原始事件表以 origin_flags 保存 1、2、4、8 四个标志的和。单个证据达标不保证最终归因。
- `evidence_grade` 的 observed 仅用于已知初始注入，candidate 用于符合反弹、直接撞击或风力规则的候选，partial 用于间接与混合候选，unresolved 表示无法归因。这是操作性分级，不是准确率。
- 未知原因 `initial_history_missing` 表示启动时已在空中，`low_launch_speed` 表示失托速度不足，`short_history` 表示有效支承积累或比例不够，`insufficient_evidence` 表示支承条件足够但力学证据不足，`conflicting_impacts` 表示反弹和其他撞击线索同时存在。

### 起跳前收支

取近床支承片段，包含起跳判定步以及 V3 允许保留历史的短暂失托，确认失托或离开近床区后重置。按速度 Verlet 的两个半步分别累计拖曳力、接触合力、重力的冲量和质心平动功，使用每次速度变化前后的平均速度。接触合力从总力扣除本算例的拖曳力和重力，今后增加其他外力时需要单独扣除。

| 字段 | 解释 |
|---|---|
| pre_steps、pre_supported_steps、pre_duration_s | 实际累计步数、受支承步数、时长 |
| pre_J_drag_x/y/z、pre_J_contact_x/y/z | 三轴拖曳冲量和接触冲量，单位 N·s |
| pre_W_drag_J、pre_W_contact_J、pre_W_gravity_J | 各项对质心做的有符号平动功，单位 J |
| pre_R_px/py/pz、pre_R_energy_J | 动量变化减各力冲量之和、平动动能变化减各项功之和的数值残差 |

为限制内存，使用 8 个连续短块循环累计。默认步长 0.5 μs 和记忆 2 ms 下，每块 500 步。长期保持支承时，覆盖 3501～4000 步，约 1.75～2 ms。新开始的支承片段可能更短。碰撞和着床的记忆另按实际步差判断，最多 2 ms。pre_steps 为 0 表示无可用区间。分析时务必比较实际时长。旧字段 drag_work_J 累计规则不同。上述收支只涉及平动，未包含转动、接触弹性能和耗散的完整预算。

## 比较增长段和衰减段

1. 选 kind=level、status=paired 的相同周期和通量目标，核对相对偏差、峰形和周期重复性。默认按 Q_all 配对。
2. `launch_unknown_fraction` 的分母是窗口内起跳、有起止记录且被分类为短跳或跃移的 type 2 床粒飞行次数。计数按左闭右开区间，重叠目标分别统计。分母为零时留空。n_launch_budget 仅计算有有效收支区间的记录。全程统计采用 motion_summary.json 中的 launch_evidence。
3. `Q_final_origin_*` 是固定面以上已完成可分辨飞行的实际净输运贡献，含从之前时窗延续的飞行及符合条件的 type 3 后续飞行。七项相加应等于 Q_final_saltation + Q_final_short_hop。`resolved_unknown_fraction` 用其中来源未知的净通量除以该总和，逆风贡献可使结果超出 0～1，接近零时不宜解释。Q_final_unassigned 则是无法回填为完整跃移或短跳的输运贡献，含缺起点或未完成等情况。
4. `branch_origin_bounds.csv` 只输出两侧都有可用起跳的等通量点。rise_higher 或 fall_higher 表示即使把未知项按最不利情况分配，方向仍一致。undetermined 含零或跨零。对每种机制单独取界，不能把各类上限相加。还需用不同随机种子、周期和门槛检验稳定性。

## 使用与复现

新建周期算例默认启用 `--motion-criteria v3 --origin-model evidence`。`config.json` 中 motion.origin_schema 为 4。旧的 event_schema=3 保留原有事件合并机制。全体轨迹仍按 5 ms 保存，36 列不变。新证据写入事件和飞行表，事件及检查点会增大。compact 保留可分辨飞行和初始缺历史记录，普通极短失托仍只记总数。off 关闭逐次事件，不能回填来源。

[SCNet 算例脚本](../../run_cases/periodic_unsteady.slurm) 中可直接改下列参数。前四项影响判据，最后一项是轨迹保存间隔。

```bash
--motion-memory 0.002 \
--origin-chain-s 0.0002 \
--origin-approach 0.01 \
--origin-work-factor 1.0 \
--motion-dump-every 10000
```

将 origin-chain-s 改成 0 可关闭间接路径。将 origin-model 改成 legacy 可保留 V3 支承和分层、单独回到旧来源诊断。建议固定沉降床、种子和风场，每次只调整一个参数。对照 1、2、4 ms 记忆，0、0.1、0.2 ms 传递间隔，0.5、1、2 倍风功门槛。这里的参数均为待标定的研究定义。

在 SCNet 新目录解压上传包，进入 AeoLmp 运行 `sbatch build_coupled.slurm` 重新编译，检查两进程自检通过后再提交正式作业。示例脚本默认纯流体启动，冲击启动请设 `--startup impact`。旧的输运检查点无法补齐 V4 需要的历史，应从兼容的沉降床或新初态开始。旧 5 ms 轨迹无法准确恢复逐步碰撞力和做功。

[V6.4 验收记录](../../validation_records/v64/README.md)
