# JuBat 按需技术参考

这是项目入口的辅助导航，不是新的科学验收报告。规则以 [AGENTS.md](AGENTS.md) 为准；配置默认值、历史计数和实现状态以当前源码、对应任务证据核实。本次精简不修改模型或重跑实验。

## 源码与文档入口

`KB = D:/OneDrive/Desktop/lib知识库/lib-knowledge-base`；手册底稿在 `KB/raw/repos/jubat/md-raw/`，旧 docs 在 `KB/raw/repos/jubat/docs-archive/`。

| 主题 | 主要源码 | KB 底稿 |
|---|---|---|
| 参数与归一化 | src/Option.jl、src/parameters/Jellyroll.jl | 01_参数定义与归一化.md、15_颗粒与极片模量区分.md |
| 几何、边界 | src/Jellyrollmodel.jl（含 CZM 网格构造与静态边界节点属性）、src/CzmBC.jl | 02_几何与网格.md、03_边界条件.md |
| 电化学 | src/SPMe.jl、src/CallModel.jl | 04_电化学模型_SPMe.md |
| 热学 | src/ThermalDistributed.jl、src/ThermalPolar2D.jl | 05_热模型_二维分布式.md |
| 力学、CZM | src/Mechanical.jl、src/czm.jl、src/CzmSolve.jl | 06_内聚力模型_CZM.md |
| 热阻 | src/czm.jl 及热耦合调用路径 | 07_界面热阻模型.md |
| 多 SPMe、分流、循环 | src/Parallelsolution.jl、src/Solve.jl、src/CycleSolver.jl | 08_逐单元算法.md、09_分流求解器.md、10_参数传递与模块架构.md |
| 验证方案 | 相关测试、example 与任务记录 | 11_电化学验证方案.md、12_热模型验证方案.md、13_耦合验证方案.md |

手册和历史状态可能早于源码；先核对调用路径，不能以手册替代实现证据。理论推导从 [Theory/README.md](Theory/README.md) 按章读取。

## 模型数据流

每热单元一个 SPMe 时，状态按各单元化学向量加节点温度组合：
`yt_global=[yt_chem[1]; …; yt_chem[ne]; T_nodes]`，化学块包含负/正颗粒浓度及电解液浓度。

电化学产热传给热模型，单元温度反馈电化学；化学/热本征应变驱动力学与 CZM。损伤对热阻、有效面积等支路的实际作用须按当前开关和装配路径核实，不能从示意图推断所有支路已开启。

逐单元 SPMe 按本热单元的平均节点温度及两极各自的径向高斯点浓度装配颗粒刚度。`full` 另计颗粒应力。普通单 SPMe 的非 `full` 颗粒扩散保留参考温度近似。颗粒表面浓度、径向积分点浓度和颗粒体平均浓度各有自己的取值位置。

建例前在量纲参数上设置材料及冷却条件。`SetCase` 保留独立的量纲参数副本和归一化材料函数；电芯与极耳的 Bi 数按各自的换热系数和最终径向导热率计算。`Solve` 步内按当前状态装配。直接调用 `CallModel(...; jacobi="constant")` 时，单模型非 `full` 可复用已登记的两极颗粒扩散块，缓存保存在该 case 的 `mesh` 中。

CZM 接口：
`solve_czm_step(czm_mesh, case.mech, param, F_ext, opt.czm; dT_elem=…, Δsoc_n_elem=…, Δsoc_p_elem=…) -> CZMResult`。

宏观应力与颗粒应力分开；历史设计中 `export_macro_stress` 输出 xx/yy/xy/vonMises，czm-off 的 `thermal_diffusion_stress_2D` 使用 bonded 域。具体字段与有效性检查以当前实现为准。

## 热学归一化与模量

参考尺度与禁止混用的约束见 AGENTS。常用还原关系：

| 量 | 无量纲表达 |
|---|---|
| 密度 | ρ* = ρ/ρ_ref |
| 比热容 | c* = c·ρ_ref·L³·T_ref/(t₀·P_ref) |
| 体积热容 | (ρc)* = ρc·L³·T_ref/(t₀·P_ref) |
| 导热率 | k* = k·L·T_ref/P_ref |
| 热源 | q* = q·L³/P_ref = q/scale.q |
| 面积 | A_phys = A_mesh·scale.L² |

颗粒应力尺度为 `scale.E_p/E_n`，涂层宏观模量参考为 `scale.E_coat`。建参时由 PE–PCC 界面给出 CZM 参考应力 `σ_ref=PCC.σ_max` 和开度 `δ_ref=2*PCC.G_c/PCC.σ_max`。改材料后可沿用自洽参考，或像 Case 2 那样显式重算整组尺度。几何位移跳量以 `L` 为单位，进入本构时乘 `L/δ_ref`，输出牵引乘 `σ_ref`。刚度诊断分别比较每种界面自身的起损和失效开度。比较不同参考下的自由节点力残差时，按 `σ_ref L` 换算为 N/m。

## 配置检索提示

Jellyroll 耦合示例通常使用 `model="SPMe"`、`thermal_enabled=true`、`thermalmodel="distributed2D"`、`per_element_spme=true`、`mechanicalmodel="full"`、`czm.enabled=true`。电流、时间、步长与边界须显式匹配工况；这些不是全局默认值。

### 单次、半循环和完整循环

三种工况都调用一次 `Solve(case)`。设置相位时长和步长的单位均为秒。

| 工况 | 调用前的配置 | 返回结果 |
|---|---|---|
| 单次 | 默认 `case.opt.cycle = nothing`，按 `case.opt.time` 和 `case.opt.dt` 推进 | 单次结果字典。使用 `Solve(case; return_final_state=true)` 另取独立的 `result["final_state"]`。需要在失败后读取最后成功步的脚本可以传入 `variables`，读取 `variables["accepted"]`。 |
| 放电后静置 | `case.opt.cycle = CycleOption(n_cycles=1, half_cycle=true, t_discharge=1800.0, t_rest1=600.0)` | `CyclingResult.half_cycle.discharge` 和 `.rest1` 分别保留两段的详细结果与终态。已完成整圈数为 0。 |
| 完整循环 | `case.opt.cycle = CycleOption(n_cycles=1)`。通过 `t_discharge`、`t_charge`、`t_rest1`、`t_rest2`、`dt_cycle` 设定时长与步长，`charge_first=true` 可改为先充电。 | `CyclingResult` 保留逐圈容量、库伦效率、SOH 及停机结果。`save_detailed=true` 同时保留各相位的原始结果和终态。 |

每次切换相位都继承实际结束的时间、电热状态及力学历史。完整循环中，零时长的静置相位按原有约定跳过。半循环配置对应单次放电和一段正时长静置。

### 力学配置

`Option` 与 `CzmOptions` 的字段、默认值和校验均以 [src/Option.jl](src/Option.jl) 为入口。常查项：`model`、`iter_method`、`max_iter/tol`、`load_steps`、`arc_length_alpha`、`viscous_enabled`、`viscous_tau`、`geo_nonlinear`、`winding_prestress`、`j2_plasticity`、`area_loss_enabled`、`continuous_feedback`。

启用 CZM 后，每个正时长接受步都推进一次力学。求解使用当前试步的实际时长 `h_used * case.param.scale.t0`（秒），包括启动微步和截短的相位末步。算例在调用 `Solve(case)` 前显式设置 `case.opt.output_dir`。一次调用在该目录从 `step=0` 写一次全程初态，保留已有的界面损伤。此后每接受一步加一，跨相位和圈次连续编号。再次调用会覆盖该目录的六张力学表，需要保留两次结果时指定不同目录。

| 文件 | 每个完整步可读取的结果 |
|---|---|
| `mechanical_steps.csv` | 圈号、相位、步号、累计时间、相位时间和实际步长（秒），以及求解方法、收敛诊断和场量峰值 |
| `displacement.csv`、`bulk_stress.csv` | 按节点保存位移（m），按体单元保存应力分量与 von Mises 应力（Pa） |
| `cohesive_damage.csv`、`cohesive_gp_history.csv` | 按界面单元及积分点保存损伤、黏性损伤、断裂标志、开度（m）、牵引力（Pa）和本构历史 |
| `bulk_plastic_history.csv` | J2 模式下体单元各积分点的硬化变量 `kappa` |

读取时先从 `mechanical_steps.csv` 选取完整步，再用 `cycle,phase,step` 关联场表。初态中尚未求解的物理量按实际可用性留空或不写场行。电压截止细分丢弃的试步和未收敛步均不占步号。`variables["accepted"]` 提供最后接受态，单次求解通过 `return_final_state=true` 返回独立终态。失败试步的重放使用 `save_czm_step_snapshot` 保存的诊断文件。[逐步输出实现](src/MechanicalCSV.jl) · [失败步回放](src/CzmSolve.jl)

### 极耳累计角与锚点范围

用户约定（2026-11-04）：正极耳位于原始 inner 螺旋线，负极耳位于原始 outer 螺旋线，均使用各自累计卷绕角 θ，保留圈数和周向位置。令 `b=cell.layer/(2π)`，正极位置为 `r=Rin+bθ`，负极位置为 `r=Rin+cell.layer+bθ`；同一个 θ 对应不同物理位置，不能改成统一径向角或通过 `±2π` 折返改变圈号。

正极耳锚点范围为实际 inner 链的 `[θ_inner,first, θ_inner,last]`，负极耳锚点范围为实际 outer 链的 `[θ_outer,first, θ_outer,last]`，均含端点；取自真实 seed 构网角与链，不从扫描整个 mesh 的半径范围推断。本次 `czm_cycling_n20.jl` Case 2、nθ=20 案例两链均为 `[0,42π]`，不是所有几何/网格的固定范围。

窗口方向按各链首末角的中点确定。中点前的锚点沿角度增加方向铺满极耳宽度 `w`，中点后的锚点沿角度减小方向铺满 `w`。锚点与中点在 8eps 相对舍入范围内重合时，两侧各沿实际螺旋弧长铺 `w/2`。两条链半径不同，即使锚点与宽度相同，角区间也可以不同。每个窗口都须完整落在本链内，锚点或整段越界会在建网时显式报错。

热节点和集流箔共用上述物理端点。热路径把角端点换算为该极螺旋线上的半径，在闭区间内选取实际热节点。按半径量级处理舍入，可以保留合并或未合并网格上恰在边缘的节点。冷却与无箔极耳热沿用原有节点弧长权重。同极多个窗口覆盖同一个热节点时，该节点归最先覆盖它的极耳。箔焊区将窗口端点插入箔片网格，边段热载荷按各段与窗口重叠的弧长及边形函数分配。需要逐耳热载荷时，相接或重叠的同极焊窗会报错。

在上述 `nθ=20` 工况中，默认负耳 `42π` 位于外链末端，历史输入 `44π` 会越界。相同参数在 `nθ=12` 时，配置的 `42π` 比实际末角大一个浮点间距，按闭区间端点处理。正极耳位置扫描和只求参考网格的算例可以显式使用空角度数组。

### 力学边界检索

边界设计的易错语义（修改前核对 `resolve_mechanical_bc` 及测试）：

- `fix_inner=true` 的旧规则固定 O∪I∪S∪E；false 固定 O∪(E\{b})。bonded 路径须同步消费相应圈属性。
- `outer_bc=:fixed_xy|:radial_slide`；径向小位移滑移与 geo=true 的组合按入口契约拒绝。
- `fix_start/fix_end` 为显式布尔或 nothing；nothing 沿用旧规则。
- `endpoint_variant=:keep|:omit_a|:omit_b|:omit_ab`：omit 去除对应端点的人工圈属性补充与 S/E 固定贡献，保留真实几何支承；非法值入口报错。
- a 是卷绕起点的人工外圈端点；b 是末端的人工内圈端点，仅在 fix_inner=true 激活。历史 nθ80 计数或 omit_b 等价结果不是任意网格的常数。
- `area_loss_enabled` 的任务59契约是无阈值 factor=1−D；D=1 支路面积失活、I_e=0，全失活带载报错、静置 status=4 诊断。修改时连同分流/循环调用者与失败路径验证，不能把后续面积反馈方案直接当成已实现。
- `friction_mu` 是预留参数；字段存在不代表接触/摩擦已经装配。

## 输出与运行导航

常用结果有 `time [s]`、`cell voltage [V]`、`temperature`、`thermal2D temperature [K]`、`thermal2D element current/area`、`heat_source_fields`。分层热源包括 NE/PE 反应热和可逆热、SP 欧姆热、PCC/NCC 集流体热（单位 W/m³）。CZM 包括 `czm D_max/D_mean`、`czm n_fractured` 和法向分离统计。导出前检查实际键名、单位和有限性；不在此复制全部字段表。

- 快速行为对照：[example/testexample.jl](example/testexample.jl) 与 [Simplify/baseline.md](Simplify/baseline.md)。
- 独立绘图：[example/couple_example.jl](example/couple_example.jl)，按用户要求运行。
- 其他示例按任务检索 `example/`；热学验证在 `example/热模块验证/`，测试/工具归档及恢复流程见 AGENTS。
- 调试字段：`debug_coupling`、`debug_log_path`。调试日志/图像/CSV 遵循脚本输出目录约定。
- 历史提速配置 `-t8` 与 BLAS=8 来自特定 14700K/源码配置，不能直接认定当前最优；行为基线始终按规定的单线程配置。

原项目/全局/Theory 入口的完整原件、哈希与本次整理记录位于用户指定备份目录：
`D:/Graduate student/codex账户/记忆备份/20261021T150210+0800/`。
