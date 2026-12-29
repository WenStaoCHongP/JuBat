# JuBat 按需技术参考

项目规则见 [AGENTS.md](AGENTS.md)。函数、变量与物理参数命名见[命名规格](NAMING_SPEC.md)。切换工作树后按目标版本核对接口，数值结论另查[基线](Simplify/baseline.md)和对应运行记录。

## 源码与文档入口

`KB = D:/OneDrive/Desktop/lib知识库/lib-knowledge-base`；手册底稿在 `KB/raw/repos/jubat/md-raw/`，旧 docs 在 `KB/raw/repos/jubat/docs-archive/`。

| 主题 | 主要源码 | KB 底稿 |
|---|---|---|
| 配置与归一化 | [选项](src/Option.jl) · [选材与尺度](src/SetParams.jl) · [建例](src/SetCase.jl) · [参数集](src/parameters/) | 01_参数定义与归一化.md、15_颗粒与极片模量区分.md |
| 几何与边界 | [热网格、极耳、CZM 和边界节点集](src/Jellyrollmodel.jl) · [力学约束](src/CzmBC.jl) | 02_几何与网格.md、03_边界条件.md |
| 电化学与分流 | [SPMe](src/SPMe.jl) · [逐单元装配](src/CallModel.jl) · [支路求解](src/Parallelsolution.jl) | 04_电化学模型_SPMe.md、08_逐单元算法.md、09_分流求解器.md |
| 热学 | [纯热求解与集总热](src/Thermal.jl) · [二维热源与边界](src/ThermalDistributed.jl) · [极坐标](src/ThermalPolar2D.jl) | 05_热模型_二维分布式.md、07_界面热阻模型.md |
| 力学与 CZM | [状态与载荷](src/CouplingState.jl) · [应力](src/Mechanical.jl) · [本构装配](src/czm.jl) · [单步求解](src/CzmSolve.jl) | 06_内聚力模型_CZM.md、14_粘性正则化.md |
| 耦合求解与输出 | [推进与相位编排](src/Solve.jl) · [结果类型](src/CycleSolver.jl) · [循环汇总](src/CyclePostProcess.jl) · [字段与计时](src/PostProcessing.jl) · [CSV 结果](src/Results.jl) | 10_参数传递与模块架构.md |
| 验证方案 | [验证示例](example/verification/) · [本地任务索引](docs/planning-with-files/index.md) | 11_电化学验证方案.md、12_热模型验证方案.md、13_耦合验证方案.md |

手册和历史状态可能早于源码；先核对调用路径，不能以手册替代实现证据。理论推导从 [Theory/README.md](Theory/README.md) 按章读取。

## 模型数据流

每热单元一个 SPMe 时，状态按各单元化学向量加节点温度组合：
`yt_global=[yt_chem[1]; …; yt_chem[ne]; T_nodes]`，化学块包含负/正颗粒浓度及电解液浓度。

`CallModel_MultiSPMe` 用各单元的平均节点温度求支路电流，逐单元装配 SPMe 并把产热传给热模型。启用 CZM 时，`update_czm_damage!` 从候选电热状态提取节点温度和两极颗粒体平均浓度，构造本征应变载荷。

逐单元 SPMe 用该单元温度及两极各自的径向高斯点浓度装配颗粒刚度。`full` 另计颗粒应力。普通单 SPMe 的非 `full` 颗粒扩散保留参考温度近似。区分颗粒表面浓度、径向积分点浓度和颗粒体平均浓度。

建例前在量纲参数上设置材料及冷却条件。`SetCase` 保留独立的量纲参数副本和归一化材料函数；电芯与极耳的 Bi 数按各自的换热系数和最终径向导热率计算。`Solve` 步内按当前状态装配。直接调用 `CallModel(...; jacobi="constant")` 时，单模型非 `full` 可复用已登记的两极颗粒扩散块，缓存保存在该 case 的 `mesh` 中。

力学单步入口为 `solve_czm_step(czm_mesh, param, ms; czm)`。`ms` 是试步的 `MechState` 副本。`czm` 是含 `workspace, options, load, prestress, boundary, bc_dofs, bc_vals` 的命名元组。`MechanicalLoad` 携带温度与化学计量变化、外力、实际步长和全局采样时间。组装示例见 [update_czm_damage!](src/CouplingState.jl)。

宏观应力与颗粒应力分开。CZM 路径按模式调用 `compute_macro_stress` 和 `write_macro_stress!`。`thermal_diffusion_stress_2D` 使用 bonded 域。相位初态需已继承有效力学解才有初始宏观应力。

### 损伤与电热反馈

- **电子接触电阻**由 `opt.czm.contact_resistance_enabled` 控制。除 [CZM 网格要求](AGENTS.md#网格与力学边界) 外，还需逐单元 SPMe、`distributed2D` 和 PCC、NCC 两侧的 `rho_contact`。`map_czm_damage_to_thermal` 读取不可逆损伤 `D`，每个热单元按极性分别取对应界面单元的最大值。`solve_branch_currents` 据此计算接触电导，热模型用支路电流乘接触压降计算接触热。
- **断路判据**为任一极接触损伤达到 1，该支路电流为零。全部断路时带载报错，零总流时 `thermal2D Vsolve status` 为 4，`cell voltage valid` 为假，端压为 `NaN`。诊断电压仅供诊断。旧任务 59 的 `area_loss_enabled` 和注释中的 `continuous_feedback` 均不在当前 `CzmOptions` 字段中。
- **界面热阻**的损伤与开度修正代码在 [ThermalDistributed2D_BC](src/ThermalDistributed.jl) 中已注释。仅凭材料中的 `h_c0`、手册推导或接触热输出，无法认定装配已启用该反馈。
- **颗粒混合热**用 `opt.mix`，要求开启二维分布热和逐单元 SPMe，并提供两极的 `dUdx` 和 `d2UdxdT`。可查 [Jellyroll_pyecn](src/parameters/Jellyroll_pyecn.jl) 的定义。[Jellyroll](src/parameters/Jellyroll.jl) 未提供这组导数。`opt.czm.model="mix"` 单独选择混合模式内聚力本构。

## 热学归一化与模量

参考尺度见 [AGENTS.md](AGENTS.md#尺度与参数)。下表中的比热容与体积热容按分布式热模型列出。

| 量 | 换算关系 |
|---|---|
| 密度 | ρ* = ρ/ρ_ref |
| 比热容 | c* = c·ρ_ref·L³·T_ref/(t₀·P_ref) |
| 体积热容 | (ρc)* = ρc·L³·T_ref/(t₀·P_ref) |
| 导热率 | k* = k·L·T_ref/P_ref |
| 热源 | q* = q·L³/P_ref = q/scale.q |
| 面积 | A_phys = A_mesh·scale.L² |

正、负极颗粒应力尺度分别为 `scale.E_p`、`scale.E_n`，涂层宏观模量参考为 `scale.E_coat`。建参时由 PE–PCC 界面给出 CZM 参考应力 `σ_ref=PCC.σ_max` 和开度 `δ_ref=2*PCC.G_c/PCC.σ_max`。改材料后可沿用自洽参考，或像 Case 2 那样显式重算整组尺度。几何位移跳量以 `L` 为单位，进入本构时乘 `L/δ_ref`，输出牵引乘 `σ_ref`。刚度诊断分别比较每种界面自身的起损和失效开度。比较不同参考下的自由节点力残差时，按 `σ_ref L` 换算为 N/m。

## 配置检索提示

Jellyroll 耦合示例通常使用 `model="SPMe"`、`thermal_enabled=true`、`thermalmodel="distributed2D"`、`per_element_spme=true`、`mechanicalmodel="full"`、`czm.enabled=true`。电流、时间、步长与边界须显式匹配工况；这些不是全局默认值。

### 单次、半循环和完整循环

三种耦合工况都调用 `Solve(case)`，在 [Solve.jl](src/Solve.jl) 中按 `case.opt.cycle` 分派，共用 `solve_coupled_steps`。相位时长和步长均以秒设置。

| 工况 | 调用前的配置 | 返回结果 |
|---|---|---|
| 单次 | 默认 `case.opt.cycle = nothing`，按 `case.opt.time` 和 `case.opt.dt` 推进 | 单次结果字典。使用 `Solve(case; return_final_state=true)` 另取独立的 `result["final_state"]`。需要在失败后读取最后成功步的脚本可以传入 `variables`，读取 `variables["accepted"]`。 |
| 放电后静置 | `case.opt.cycle = CycleOption(n_cycles=1, half_cycle=true, t_discharge=1800.0, t_rest1=600.0)` | `CyclingResult.half_cycle.discharge` 和 `.rest1` 分别保留两段的详细结果与终态。已完成整圈数为 0。 |
| 完整循环 | `case.opt.cycle = CycleOption(n_cycles=1)`。通过 `t_discharge`、`t_charge`、`t_rest1`、`t_rest2`、`dt_cycle` 设定时长与步长，`charge_first=true` 可改为先充电。 | `CyclingResult` 保留逐圈容量、库伦效率、SOH 及停机结果。`save_detailed=true` 同时保留各相位的原始结果和终态。 |

相位之间继承实际结束时间、电热状态和力学历史。完整循环跳过零时长静置。半循环要求 `n_cycles=1`、`charge_first=false`，放电和第一次静置均为正时长。

逐单元二维 SPMe 的放电相位默认检查每个热单元两极颗粒表面化学计量比，要求严格处于 `(0, 1)`。候选越界时从上个接受态缩步重算。循环自动启用该检查，单次求解通过 `phase_type=PHASE_DISCHARGE` 启用。下截止取候选右端电热力状态的端电压，默认时间夹逼宽度不超过 1 ms。夹逼区间两端施加电流相同且电子连通性未改变时，电压超调还须不超过 10 µV。单次自适应放电可通过 `voltage_cutoff_tolerance_s` 指定仅按时间定位的容差。

放电相位的详细结果用 `accepted end voltage [V]` 保存与接受终态对应的端电压，循环相位汇总同样取此值。`voltage_cutoff_bracket` 记录跨越下截止时两侧的接受时间和同态端电压。默认详细历史和选字段 CSV 仍记录实际积分装配值。

单次逐单元二维 SPMe 可用 `accepted_step_callback` 只读观察初态和接受步。`retain_history=false` 只保留初态和最新结果列。回调或显式指定截止容差时，详细历史记录在候选右端重新计算的观测量。回调中带 `assembled ` 前缀的量来自实际装配，启动微步使用初始装配。计算转移电荷和耗散能时按接受步的装配值及时间权重累计。

**纯热模型**使用 [`solve_thermal(case; thermal_variables)`](src/Thermal.jl)。输入时间和步长为秒，末步按剩余时长截短。回调时间和返回的 `time` 已除以 `scale.t0`，`T_nodes` 和 `T_hist` 按 `T_ref` 归一化。要保留节点温度历史需指定 `thermal_record=true`。

### 恒流、恒压与 CC–CV 充电

`Solve(case)` 的独立恒流（CC）、独立恒压（CV）和 CC–CV 共用一套充电接口。

| 电化学入口 | 热力配置 |
|---|---|
| 单 SPM、单 SPMe、P2D | `thermalmodel="none"` 或 `"lumped"`，颗粒力学沿用各模型可用的组合。关闭热演化时使用算例初温。 |
| 逐单元 SPMe | `per_element_spme=true`、`thermalmodel="distributed2D"`。按 `SetCase` 的条件使用极耳冷却、箔汇流、共节点力学、CZM 与电子接触电阻。 |
| 纯热、独立力学、`sP2D` | 纯热和独立力学缺少电化学端压，现役代码缺少 `sP2D` 实现。 |

参数集另受模型约束。包含完整交换电流密度定律 `i0` 的电极参数须使用 SPMe。

逐单元 SPMe 在 CV 时按公共端压求各支路电流，尾流判据使用整芯电流之和。已有压降和产热路径继续消费实际装配电流。P2D 的接受态和记录端压使用同一浓度、温度和电流下收敛的电势。

载入 [example/spme_lumped_cccv.jl](example/spme_lumped_cccv.jl) 后，可以用以下任一方式配置独立 CC。

```julia
case = spme_lumped_cccv_case(protocol=JuBat.Experiment(["Charge at 5 A until 4.2 V"]))
result = JuBat.Solve(case)

case = spme_lumped_cccv_case(protocol=nothing)
case.opt.Current = t -> -5.0
case.opt.cutoff_voltage_V = 4.2
result = JuBat.Solve(case)
```

独立 CC 以已接受状态的端电压定位截止，保留截止区间并结束恒流阶段。`cutoff_voltage_V` 设定充电目标，须落在 `cell.v_l` 到 `cell.v_h` 的电压窗口内。单次求解的 `Current(t)` 用负号表示充电。循环仍给 `Current(t)` 正的放电电流，直接配置的 CC 充电相位取其相反数。字符串内的电流始终写正幅值，循环放电仍由 `Current(t)` 给定。只给 `Current(t)` 时，沿用其原有波形求解行为。

以下两种独立 CV 配置等价。

```julia
case = spme_lumped_cccv_case(protocol=JuBat.Experiment(["Hold at 4.2 V until 10 mA"]))
result = JuBat.Solve(case)

case = spme_lumped_cccv_case(protocol=nothing)
opt = case.opt
opt.Voltage = t -> 4.2
opt.cutoff_current_A = 0.01
result = JuBat.Solve(case)
```

独立 CV 的初始电流由端电压约束求得，没有 5 A 限流。`cutoff_current_A` 用正安培值，字符串中的 `C/50` 可对应 `case.param_dim.cell.I1C / 50`。独立 CC 的 `Current(t)` 和独立 CV 的 `Voltage(t)` 在充电装配时须给出恒定值。两者均接收秒，单次从 `opt.time[1]` 起算，循环充电从局部 0 s 起算。充电目标可等于电芯上限。两项直接入口相互独立，选择任一直接入口时须清除已有 `opt.charge_protocol`。

CC–CV 使用成对的 Charge 和 Hold 步。

```julia
combined = JuBat.Experiment([(
    "Charge at 5 A until 4.2 V",
    "Hold at 4.2 V until 10 mA",
)])
case = spme_lumped_cccv_case(protocol=combined)
result = JuBat.Solve(case)
```

同一个 `combined` 可赋给其它兼容算例。先按模型配置建算例，再选择充电协议，例如集总热 SPM。

```julia
param = JuBat.ChooseCell("Jellyroll")
param.NE.cs0, param.PE.cs0 = JuBat.compute_cs0_from_soc(param, 0.65)
opt = JuBat.Option(model="SPM", thermalmodel="lumped", time=[0.0 10800.0])
case = JuBat.SetCase(param, opt)
case.opt.charge_protocol = combined
result = JuBat.Solve(case)
```

字符串的电流支持 `A`、`mA`、`1C` 和 `C/50`，按 `cell.I1C` 换算 C 倍率。组合协议的两个电压必须一致，尾流低于恒流电流。

单次的 `opt.time` 或循环的 `t_charge` 限定整段充电。切换在同一时刻重建 CV 装配，切换前最后一个接受区间归 CC。分段 Ah 按实际推进的左右装配电流和时间权重累计，尾流按同一候选右端的整芯电流判断。稀疏历史或精简 CSV 不改变协议容量。采用显式协议的循环中，放电容量按每个接受步的绝对整芯电流作梯形积分，结果不依赖保存频率。

单次结果 `result["charge protocol"]`、循环相位 `cycle_result.charge.charge_protocol` 都保留 `cc_duration_s`、`cv_duration_s`、`cc_Ah`、`cv_Ah`、`total_Ah`、`switch_time_s` 和电压/尾流事件区间。时长为相位内分段秒数，切换和区间使用全局秒数。独立 CC 不填切换时刻，CV 直接起步的 CC 时长和 Ah 为零。接触通断造成阈值跳过时保存实际跨越两端和 `:electronic_connectivity_change`，持续违反控制约束的情况报错。

独立 CC 正常截止为 `"phase_target_high"`，循环相位记作 `:voltage`。CV 尾流截止为 `"current_cutoff"`，达到时间上限为 `"time_limit"`。显式充电的循环遇到时限、零充入量或放电量为零时返回 `incomplete_cycle`，并保留实际相位、终态与 `:charge_time_limit`、`:zero_charge_capacity` 或 `:zero_discharge_capacity`。该圈不生成库仑效率或 SOH。`save_detailed=false` 仍保留相位协议摘要，`save_detailed=true` 还保留完整相位结果和终态。selected CSV 中的 `assembled_voltage_V` 仍表示推进用装配电压。

运行示例用 `julia --project=. example/spme_lumped_cccv.jl`。

### 力学配置

字段与默认值查 [CzmOptions](src/Option.jl)。材料和模型组合查 [SetCase](src/SetCase.jl)，预应力、塑性和历史要求查 [CouplingState](src/CouplingState.jl)，迭代方法与黏性更新查 [CzmSolve](src/CzmSolve.jl)。

在算例开始前设置 `opt.czm.plane_assumption`，选择二维果冻卷截面的轴向条件。默认的 `:plane_stress` 假设电芯高度方向的应力 `σzz=0`。设为 `:plane_strain` 时，该方向的总应变 `εzz=0`。两种模式都将热膨胀和化学膨胀视为各向同性自由应变。该选项适用于粘结力学和 CZM，包括 CZM 的几何非线性与集流箔 J2 塑性。平面应变下，`σzz` 计入已有的 von Mises 输出。

对照时用相同初态分别求解，续算须沿用已接受力学状态的假设。`Solve(case)` 根据选项自动构造工作区。直接调用 `solve_czm_step` 时，用 `CZMWorkspace(mesh, param; plane_assumption=opt.czm.plane_assumption)` 构造匹配的工作区。

设置 `opt.czm.j2_plasticity=true` 启用 PCC、NCC 的逐积分点 J2 塑性。`geo_nonlinear=false` 时使用小应变与 Cauchy 应力，`geo_nonlinear=true` 时使用 Green–Lagrange 应变与参考应力返回，再推前得到输出应力。延续已接受的塑性状态时须保持同一运动学。独立粘结应力计算 `thermal_diffusion_stress_2D` 使用线弹性，卷绕预应力要求 `geo_nonlinear=true`。

小应变 J2 支持 `basic`、`gp_basic`、`load_substep` 和 `arc_length`。`load_substep` 保持目标本征应变，子步求解用于到达端点。`arc_length` 使用球面约束跟踪本征应变，从已平衡的参考态出发，保持外力固定。旧柱面弧长的快照与限时选项 `snapshot_path`、`wall_time_limit_seconds` 不适用于小应变 J2。正物理时间黏性仍用 `gp_basic`。

#### 柱面弧长的内力形式

在已启用 CZM 的线弹性算例中，于创建算例前选择求解方法和内力形式。

```julia
opt.czm.iter_method = "arc_length"
opt.czm.arc_force_form = :incremental # 改为 :total 使用原始总量形式
```

`arc_force_form` 为 `Symbol`，默认 `:total`，沿用原先用总载荷减总内力计算残差的顺序。`:incremental` 仅适用于小应变线弹性柱面弧长。几何非线性、J2 塑性、隔膜摩擦、卷绕预应力、其他迭代方法和关闭 CZM 的耦合算例均不支持该模式。非法取值和不兼容组合报错。两种形式均在开始求解前显式选定，失败时保持所选形式。

增量形式在每个物理步从上一个接受位移及其真实积分点历史建立固定参考，首次推进取算例初态。记参考位移和内聚力为 `u₀` 与 `f_coh₀`，`F_delta` 为包含热化载荷的目标外力与参考总内力之差。载荷因子为 `λ` 时，先计算 `(λ F_delta − K_bulk (u − u₀)) − (f_coh(u, history) − f_coh₀)`，再按原边界处理残差。参考在该物理步的子步、回溯和固定目标验收中保持不变。固定目标使用 `λ=1`，沿用真实内聚本构及原收敛门。被拒绝的候选步回滚至原接受态。重放旧 v3 快照须使用生成快照的源码和运行环境。

#### 在线力学网格与界面

`jellyroll_collector_seed_mesh(...; czm_enabled=true)` 生成分层力学子网格。用 `create_czm_mesh(seed.czm_submesh, case.mesh["thermal2D"], case.opt.czm)` 建网并挂载到 `case.mesh["czm"]`，即可在耦合算例中启用下列在线力学模式。选项须与实际网格匹配。颗粒应力由 `opt.mechanicalmodel` 独立控制。关闭 CZM 且没有挂载力学网格时，`Solve(case)` 沿用原纯电热流程。

| `opt.czm.enabled` | `opt.czm.separator_interface` | 力学网格与组装 |
|---|---|---|
| `false` | `:merged` | 共节点的逐层线弹性力学。直接使用 `submesh.mesh_bonded` 的节点和连通关系，边界取 `case.mesh["mechanical boundary nodes"].bonded` |
| `true` | `:merged` | 实体加箔–涂层内聚力，圈内隔膜–涂层共节点，跨匝 Φ 配对合并 |
| `true` | `:frictional` | 实体加箔–涂层内聚力与隔膜接触 |

在线共节点力学沿用多 SPMe 与二维分布式热配置（`thermal_enabled=true`、`per_element_spme=true`、`thermalmodel="distributed2D"`），使用小应变线弹性。几何非线性、卷绕预应力、J2 塑性和界面电阻反馈只适用于相应的 CZM 配置。原有 `thermal_diffusion_stress_2D` 可用于独立的粘结应力后处理。

仅启用摩擦接触会报错。选择 `:frictional` 时设置 `geo_nonlinear=false`，选用 `basic`、`gp_basic`、`gp_ptc` 或 `load_substep`，并显式给出有限非负的 `opt.czm.friction_mu`。两种平面假设和小应变箔 J2 均可组合使用。启用 CZM 的已有两参及关键字建网调用仍有效。三个模式的配置入口见[耦合示例](example/couple_example.jl)。

摩擦模式保留三条圈内隔膜界面及 Φ 重叠段的双侧自由度。接触按参考构形中的节点对计算，允许张开、闭合和小滑移。法向使用增广约束，切向使用 Coulomb 黏滑返回。`kn`、`kt` 按相邻层厚与弹性刚度自动设定，算法收敛容差按最薄参与层厚的 `1e-6` 计。接受态 `MechState.separator_contact` 按 `mesh.contact_pairs` 顺序保存 `gap`、`pressure`、`tangential_traction`、`tangential_displacement` 和 `status`（`:open`、`:stick` 或 `:slip`）。间隙与位移乘 `scale.L` 转为 m，压力与牵引乘 `scale.σ_czm` 转为 Pa。续算时须保留该历史。箔–涂层四个内聚面和热单元映射沿用原有定义，摩擦接触只进入力学残差。[接触本构与参数适用范围](Theory/04_CZM.md#30d-隔膜接触与摩擦)

摩擦接触线性校正默认做双边均衡。对施加边界后的矩阵取 `D[j,j] = 1 / sqrt(maximum(abs, K[:,j]))`，解 `(D K D) y = D R` 并还原 `Δu = D y`。`basic` 和 `gp_basic` 的常规支承路径在原矩阵内容相同且均衡模式相同时复用分解，平滑阶段的仿射校正共享这份分解。径向滑移的转动规范仍用带边方程。验收与回溯中的力残差在原坐标计算。

隔膜摩擦接触的单步试验可用 `JuBat.solve_czm_step(mesh, param, ms; czm, exact_separator_restart=true)`。仅支持 `basic` 和 `gp_basic`。首轮预测不变，更新法向乘子后沿用上一轮平衡位移，直接重组精确方程，跳过活动集预测。该选项在默认边界的 5 K 升温算例中出现过不收敛，故默认关闭。`Solve(case)` 保持原算法。

单步选项 `predict_separator_reclosure=true` 仅供摩擦接触 `basic`、`gp_basic` 的独立对照，默认关闭。精确 Newton 方向若使当前张开的接触对重新承压，按该方向进入受压区的行程比例乘以 `kn`，估计新增法向刚度。仅当预计新增法向力投影的范数超过当前力残差才额外求解一次。保持真实力和切向律不变，仍用精确残差回溯，T3 与局部限步开关独立。

在同一单步入口设置 `predict_separator_active_set=true` 可单独启用 T3，也可与 `exact_separator_restart=true` 组合。仅在隔膜摩擦接触的 `basic` 或 `gp_basic` 精确残差回溯中使用。前半段试探均被拒绝后，若局部接触力预估显示原方向在最小试探步仍不能下降，且预测出现开闭、黏滑、滑移反向或重闭分支切换，则在预测点线性化接触力，同时修正矩阵和右端。每次搜索最多追加一次线性求解，剩余试探仍按原精确方程验收。实验开关默认关闭，不改变时间步、摩擦律与增广验收条件。

单步入口的 `separator_constraint_search=true` 可独立启用，也可与 T2、T3 组合，沿用相同的摩擦界面与方法限制。默认关闭。参考 PorePy [接触指标](https://github.com/pmgbergen/porepy/blob/0ee933fcadcbd512364cd30a8cc26d7eb701422c/src/porepy/models/solution_strategy.py#L892-L1080) 和 [约束线搜索](https://github.com/pmgbergen/porepy/blob/0ee933fcadcbd512364cd30a8cc26d7eb701422c/src/porepy/numerics/solvers/line_search.py#L650-L842)。精确 Newton 回溯先找到降低力残差的候选位移，再依次检查法向 `λ − kₙg` 和闭合时的切向 `|τ_trial| − μp`。前者采用本轮固定乘子，后者沿用重闭后的有效滑移。以当前牵引估计的五次幂平均值开五次方归一化，变号且越界超过 0.3 时对所有接触对取最小步长比例。法向解析求交，切向局部二分。缩步后在原试探预算内重新装配，只有真实残差下降才可继续。该选项不改变物理时间步、内外层容差、摩擦律和状态提交条件。

两种模式的隔膜–电极物理界面计数相同。跨匝 SP–PE 界面记到外一匝的 PE，因此第一圈每角段有 3 个面段，第二圈起的 Φ 重叠部分每角段有 4 个。若总共有 `N` 个角段且第一整圈有 `nθ` 个角段，面段总数为 `3N + (N - nθ)`。摩擦模式下，每条圈内界面有 `N + 1` 对节点，跨匝重叠链有 `N - nθ + 1` 对节点。合并模式通过共享节点传力。

`setup_thermal2D_mesh` 默认合并热网格的跨匝 Φ 节点，两侧热单元共享边上的温度自由度。卷绕层的等效径向导热率由各材料层的厚度占比和串联热阻计算。摩擦开度、压力和滑移不会进入当前导热矩阵，热模型仍按原有连续传热计算。`use_merged=false` 是独立的热网格选项。[热网格](src/Jellyrollmodel.jl) · [材料导热率](src/Materialmatrix.jl) · [热学装配](src/ThermalDistributed.jl)

启用在线力学后，每个正时长接受步都推进一次力学。求解使用当前试步的实际时长 `dt_used * case.param.scale.t0`（秒），包括启动微步和截短的相位末步。算例在调用 `Solve(case)` 前显式设置 `case.opt.output_dir`。默认输出在该目录从 `step=0` 写一次全程初态，启用内聚力时保留已有的界面损伤。此后每接受一步加一，跨相位和圈次连续编号。再次调用会覆盖该模式使用的力学表，需要保留两次结果时指定不同目录。

| 文件 | 每个完整步可读取的结果 |
|---|---|
| `mechanical_steps.csv` | 圈号、相位、步号、累计时间、相位时间和实际步长（秒），以及求解方法、收敛诊断和场量峰值 |
| `displacement.csv`、`bulk_stress.csv` | 按节点保存位移（m），按体单元保存应力分量与 von Mises 应力（Pa） |
| `cohesive_damage.csv`、`cohesive_gp_history.csv` | 按界面单元及积分点保存损伤、黏性损伤、断裂标志、开度（m）、牵引力（Pa）和本构历史 |
| `bulk_plastic_history.csv` | J2 模式下体单元各积分点的硬化变量 `kappa` |
| `separator_contact.csv` | 摩擦模式下每个接触对的接受态。公共时间列后为 `pair_id,gap_m,pressure_Pa,tangential_traction_Pa,tangential_displacement_m,status` |

机械表的 `bulk_element_max_von_Mises_Pa` 对体单元报告的 von Mises 值取最大，与全体积分点的峰值分开。`D_max` 取界面单元损伤最大值，`D_max_GP` 和 `D_visc_GP_max` 分别取积分点不可逆损伤和黏性损伤最大值。隔膜接触的 `gap_m` 以张开为正，`pressure_Pa` 为非负压应力幅值。切向牵引和位移按接触对固定切向的投影保留符号。

共节点力学写 `mechanical_steps.csv`、`displacement.csv` 和 `bulk_stress.csv`。内聚力与共节点隔膜组合写原有六表，摩擦模式另外写 `separator_contact.csv`。

读取时先从 `mechanical_steps.csv` 选取完整步，再用 `cycle,phase,step` 关联场表。初态中尚未求解的物理量按实际可用性留空或不写场行。电压截止细分丢弃的试步和未收敛步均不占步号。`variables["accepted"]` 提供最后接受态，单次求解通过 `return_final_state=true` 返回独立终态。失败试步的重放使用 `save_czm_step_snapshot` 保存的诊断文件。[完整力学 CSV 实现](src/Results.jl) · [失败步回放](src/CzmSolve.jl)

#### 集流箔周向应力 CSV

[CSV 结果模块](src/Results.jl) 负责完整力学表与集流箔周向应力单表的写入。

运行 [中置极耳示例](example/collector_hoop.jl) 时指定力学模式、输出目录，可选指定终止时间（秒）。A 为共节点力学，B 启用内聚力，C 启用内聚力和隔膜摩擦（μ=0.1）。三组沿用 `Jellyroll_pyecn`、每匝 80 个角段、5 A 放电、平面应变和 8 s 常规步长，保留启动微步以及 2.50 V 截止定位。默认最多运行 3600 s。

```powershell
julia --project=. -t1 --startup-file=no example/collector_hoop.jl C path/to/output 24.000035999999998
```

`Solve(case; output=:collector_hoop, phase_type=JuBat.PHASE_DISCHARGE, voltage_cutoff_tolerance_s=0.1)` 将正时长接受步写入 `case.opt.output_dir` 下的 `collector_hoop.csv`。每步每个热角段一行，包含两侧集流箔的单元编号、箔长位置百分比和带符号的周向应力（MPa，拉正压负）。两侧位置分别按各自未变形中心线从内端到单元中点的累计长度计算。计算完成后发布 CSV，失败时保留该目录此前成功发布的文件。

### 按字段、整圈和时刻输出 CSV

在调用 `Solve(case)` 前设置 `case.opt.output_dir`。三个选择项默认均为 `nothing`，此时使用完整结果字典、默认循环汇总和在线力学 CSV。三项中任意一项设定后，CSV 按选项写出。

| 选项 | 设置方式 |
|---|---|
| `output_fields` | Symbol 元组，例如 `(:voltage, :temperature, :collector_hoop)`。仅指定字段时输出每个实际执行的整圈。省略字段时输出当前模型可提供的全部字段。 |
| `output_cycles` | 需要完整输出的圈号向量，例如 `[2, 4]`。从第 1 圈起编号。 |
| `output_snapshots` | 向量，每项给出 `cycle`、`phase`、`times`，例如 `(cycle=3, phase=:discharge, times=[9.0, 15.0])`。`times=:end` 选择终点。仅设时刻而省略圈号向量时只输出快照。 |

相位名为 `:charge`、`:discharge`、`:rest1` 和 `:rest2`。用 `:cycle` 从本圈实际开始时间计秒，或用 `:cycle` 搭配 `:end` 选择本圈最后执行相位的终点。相位时刻从该相位实际起点计秒，`times=[0.0]` 选择该相位的初态。同一全局时刻位于两个相位的交界时，按整圈时钟选取前一相位的末步，按新相位 0 秒选取新相位的初态。两侧的电热和力学状态相同，外加电流和相应装配量可随相位切换。未指定相位类型的单段求解用 `:single`、`cycle=1`。选择整圈和快照可以叠加，已在整圈写出的接受步只记录一次场表。

数值时刻在已接受的原始时间戳中取最近值，等距时取较早的步。求解的步长和场量保持原值。提前截止、跳过相位或提前停止循环造成无法到达的请求登记在 `snapshot_selection.csv`。该表还记录请求、实际时间和对应文件路径。整圈场表写在 `cycle_0002/` 等圈目录，独立快照写在该圈以实际相位和实际相位秒数命名的子目录。场表公共列包含圈号、相位、接受步号、全局秒、相位秒和本圈秒。循环算例在根目录写相位与整圈汇总，场表按需要提供网格编号映射。若重用输出目录，本次确实写出的表会被覆盖，路径不同的旧文件会保留。用新目录可保留两次运行各自的输出。

| 字段 | 量与单位 |
|---|---|
| `:voltage` | 装配端电压 `assembled_voltage_V`（V）、有效标记 `assembled_voltage_valid` 及电流（A） |
| `:temperature` | 二维热节点温度或集总温度（K） |
| `:current_density` | 两电极界面电流密度（A/m²） |
| `:heat_sources` | 二维热单元的装配热源分量（W/m³）。带符号电解液浓差热为 `q_conc_el_W_m3`，隔膜电解液欧姆热为 `q_ohm_e_sp_W_m3` |
| `:electrochemistry` | 支路电流（A）、表面与粒子体积平均化学计量比及 SOC |
| `:tab_heat_current` | 各极耳电流（A）、焦耳热和冷却功率（W），用于极耳冷却工况 |
| `:collector_hoop` | PCC 和 NCC 带拉压符号的周向应力（MPa）及未变形箔长位置 |
| `:mechanical_steps`、`:displacement`、`:bulk_stress` | 已接受力学步诊断、节点位移（m）、体单元应力（Pa） |
| `:cohesive_damage`、`:cohesive_gp_history`、`:bulk_plastic_history`、`:separator_contact` | 已接受的内聚力、塑性和隔膜接触状态，单位沿用上节力学表 |

端电压、分流、界面电流密度、热源以及极耳电流取该接受步实际使用的右装配量，启动 BE 微步取初始装配量。温度、位移、应力、损伤和接触记录取接受态。极耳冷却功率以该接受态的温度计算。截止细分丢弃的试步和失败步均不写表。对尚无力学解的初态，力学场按其可用性留空。

极耳充放电历史中的 `accepted_terminal_voltage_V` 是在接受态重新装配的端电压，`assembled_voltage_V` 是本步实际装配端压。极耳电化学表中的 `negative_equipotential_return_current_A` 是等势回流模式下符号相反的局部回流电流。循环汇总的 `coulombic_efficiency_pct` 以百分数表示，`soh_fraction` 为与首圈放电容量之比。分布式热的 `T_max_K` 取所记录时刻与热单元上的最大单元节点均温，`T_mean_end_K` 取相位末时节点算术平均。集总热直接取标量温度的峰值和末值。

逐单元 SPMe 的完整结果字典提供六个无量纲分数场，键均以 `thermal2D element ` 开头。`theta_n_vol`、`theta_p_vol` 是两极各自的颗粒球体积平均化学计量比，`theta_n_nodeavg`、`theta_p_nodeavg` 是诊断用径向节点算术均值。`soc_n`、`soc_p` 使用各极的 `(theta_vol - theta_0) / (theta_100 - theta_0)`，保留分母符号，正极标定通常为负斜率。旧 `soc_*_vol`、`soc_*_nodeavg` 键已由 `theta` 键取代。旧版本的 `soc_n`、`soc_p` 键曾保存体平均化学计量比，读取旧结果时按生成版本识别。力学膨胀仍消费体平均化学计量比与初值之差。显式传入 `initial_soc_distribution` 时，各单元初始化按各极的两个标定端点反算化学计量比，默认仍使用配置的 `cs0`。[命名规格与迁移](NAMING_SPEC.md#5-逐单元化学计量比和电极-soc)

选择 `:electrochemistry` 时，支路电流、表面化学计量比、体平均化学计量比和已标定 SOC 均取自该接受步的实际电化学装配。旧极耳回调的表面化学计量比仍取接受态。`theta_n_volume_mean`、`theta_p_volume_mean`、`SOC_n`、`SOC_p` 原有 CSV 列名和数值定义保持一致。

逐单元 SPMe 的 `thermal2D element normalized full-material current` 为无量纲求解量 `I_e`，等于实际支路电流除以该单元的完整材料面积分数及 `scale.I_typ`。实际支路电流见 `thermal2D element branch current [A]`。装配键 `thermal2D element zero-current voltage` 保存各单元支路电压律的零电流电化学项 `C1`，完整结果键带 `[V]` 后缀并乘 `scale.phi`。全局 `thermal2D diagnostic zero-current voltage [V]` 是各单元零流电压的算术平均诊断量。

启用 CSV 筛选的完整循环在 `save_detailed=false` 时在线累计容量梯形积分和热单元均温峰值，保留后续求解需要的接受态。`save_detailed=true` 保留各相位的原始结果和终态。`phase_completed` 回调仍可读取完整相位结果，半循环仍返回放电和静置两段详细结果。单段 `Solve(case; output=:collector_hoop)` 保留原来的原子发布接口。

[三圈导出示例](example/selected_cycle_csv.jl) 可直接设置这三个选择项。

```powershell
julia --project=. -t1 --startup-file=no example/selected_cycle_csv.jl path/to/output selected
```

### 极耳累计角与锚点范围

用户约定（2026-11-04）：正极耳位于原始 inner 螺旋线，负极耳位于原始 outer 螺旋线，均使用各自累计卷绕角 θ，保留圈数和周向位置。令 `b=cell.layer/(2π)`，正极位置为 `r=Rin+bθ`，负极位置为 `r=Rin+cell.layer+bθ`；同一个 θ 对应不同物理位置，不能改成统一径向角或通过 `±2π` 折返改变圈号。

正极耳锚点范围为实际 inner 链的 `[θ_inner,first, θ_inner,last]`，负极耳锚点范围为实际 outer 链的 `[θ_outer,first, θ_outer,last]`，均含端点；取自真实 seed 构网角与链，不从扫描整个 mesh 的半径范围推断。本次 `czm_cycling_n20.jl` Case 2、nθ=20 案例两链均为 `[0,42π]`，不是所有几何/网格的固定范围。

窗口方向按各链首末角的中点确定。中点前的锚点沿角度增加方向铺满极耳宽度 `w`，中点后的锚点沿角度减小方向铺满 `w`。锚点与中点在 8eps 相对舍入范围内重合时，两侧各沿实际螺旋弧长铺 `w/2`。两条链半径不同，即使锚点与宽度相同，角区间也可以不同。每个窗口都须完整落在本链内，锚点或整段越界会在建网时显式报错。

[jellyroll_tab_windows](src/Jellyrollmodel.jl) 为热节点和集流箔计算同一组物理端点。热路径按各极半径闭区间选取真实节点，并按半径量级处理端点舍入。同极窗口共享节点时，按输入顺序归入首个覆盖它的窗口。箔焊区把窗口端点插入箔片网格，按边段重叠弧长和形函数分配热载荷。需要逐耳热载荷时，相接或重叠的同极焊窗会报错。

`cool_method="tab"` 时，[tab_cooling_group_shares](src/ThermalDistributed.jl) 对每个有效极耳独立归一化焊区内的节点弧长权重。每耳换热导纳为 `tab.h * tab.area`，其中 `tab.area` 是单耳双面换热面积。极耳焦耳热另算。关闭箔汇流时，同极各耳均分该极总电流后分别计算 `I²R`。开启箔汇流时，按各焊区实际汇流电流计算。

在上述 `nθ=20` 工况中，默认负耳 `42π` 位于外链末端，历史输入 `44π` 会越界。相同参数在 `nθ=12` 时，配置的 `42π` 比实际末角大一个浮点间距，按闭区间端点处理。热节点分组允许某极角度数组为空。需要该极焊区的箔汇流路径要求至少一个锚点。

### 力学边界检索

[mechanical_boundary_nodes](src/Jellyrollmodel.jl) 分别读取 bonded 和 CZM 的实际连通关系，将起点 `a` 并入内圈节点集、终点 `b` 并入外圈节点集。[resolve_mechanical_bc](src/CzmBC.jl) 合并圈与端面各自贡献的约束。

| `opt.czm` 字段 | 默认值 | 作用 |
|---|---|---|
| `fix_inner` | `false` | 设为 `true` 时固定整个内圈节点集，含 `a` |
| `outer_bc` | `:fixed_xy` | 外圈含 `b`。`:radial_slide` 约束径向、放开切向，要求 `geo_nonlinear=false` |
| `start_bc` | `:none` | 起始端面可选 `:none`、`:fixed`、`:fixed_except_a` |
| `end_bc` | `:fixed` | 终止端面可选 `:none`、`:fixed`、`:fixed_except_b` |

端面排除只去掉该端面的贡献。例如 `end_bc=:fixed_except_b` 时，`b` 仍受外圈约束。多重约束以双向固定优先，可查 `MechanicalBoundary.provenance` 追踪来源。历史输入 `fix_start`、`fix_end` 和 `endpoint_variant` 已不适用。

## 输出与运行导航

耦合结果按启用的模型取数。字段与单位查 [PostProcessing.jl](src/PostProcessing.jl)，终态和终止原因查 [Solve.jl](src/Solve.jl)。

| 要查的量 | 读取位置与口径 |
|---|---|
| 时间与电量 | `time [s]`、`cell current [A]`、`cell voltage [V]` 和 `cell voltage valid`。逐单元转移电荷见 `thermal2D transferred charge [C]`，按相位累计 |
| 温度 | `temperature [K]` 为整芯温度，逐单元二维 SPMe 下取体积平均。`thermal2D temperature at nodes [K]` 为节点历史，`thermal2D temperature [K]` 为各单元的节点均值。`thermal2D final temperature at nodes [K]` 取节点历史末列 |
| 支路电流与面积 | 逐单元 SPMe 用 `thermal2D element branch current [A]`。物理截面积为 `case.mesh["thermal2D element area"] .* case.param.scale.L^2` |
| 二维热源 | `heat_source_fields` 乘 `case.param.scale.q` 得 W/m³，`thermal2D Q_contact [W/m3]` 等分项已还原。开启箔汇流时，`total heat source [W]` 包含箔内汇流焦耳热。极耳焦耳热单独施加到节点载荷 |
| CZM | `czm D_max`、`czm D_mean`、`czm n_fractured`、`czm δ_max_n [m]`。积分点历史按[力学 CSV](#力学配置)读取 |

计时输出中的四项 `avg [ms]` 均以 `timing CallModel calls` 为分母，`ratio [%]` 按四项累计耗时之和计算。初始装配、附加装配和被舍弃试步的调用也可能计入。不能据此推算每个接受步的平均耗时或全程墙钟时间。

- 快速行为对照：[example/testexample.jl](example/testexample.jl) 与 [Simplify/baseline.md](Simplify/baseline.md)。
- 独立绘图：[example/couple_example.jl](example/couple_example.jl)，按用户要求运行。
- 热学示例见 [example/verification/](example/verification/)，测试和工具的归档、恢复流程见 [AGENTS.md](AGENTS.md)。
- 调试字段：`debug_coupling`、`debug_log_path`。调试日志/图像/CSV 遵循脚本输出目录约定。
- 历史提速配置 `-t8` 与 BLAS=8 来自特定 14700K/源码配置，不能直接认定当前最优；行为基线始终按规定的单线程配置。

2026-10-21 整理前的项目、全局及 Theory 入口原件、哈希和当次记录保存在
`D:/Graduate student/codex账户/记忆备份/20261021T150210+0800/`。
