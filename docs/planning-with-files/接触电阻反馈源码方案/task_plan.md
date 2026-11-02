# 损伤依赖电子接触模型：源码修改方案

日期：2026-11-02。状态：方案已形成，生产代码未实施，参数未标定。

> 执行者：后续获准实施时由 GPT-6.1sol 或 zcode 执行，按项目 AGENTS.md 评审及验收；本文件不构成源码实施授权。规划技能的通用逐步测试/自动提交要求服从项目延期验证与明确提交范围规则。

**目标**：在固定完整材料与锂库存下，以四界面最大损伤控制电子接触电阻，统一分流、SPMe、热源、时间积分及结果输出。

**架构**：一热单元一 SPMe；复用现有 CZM 损伤聚合、分流 Newton、SPMe 矩阵与二维热装配。新增粗化接触参数与明确的断路状态，不建立四电阻真实网络。

**技术栈**：Julia 1.11.2、现有稀疏有限元/分流求解与 Test；不增依赖或求解框架。

**规范**：[Theory05](../../../Theory/05_电化学源.md) §4.5.3、[Theory06](../../../Theory/06_热源.md) §5.2.2/5.4、[旧变量核对](../../旧变量x_e电流与热源口径核对_20261102.md)。现行源码证据见 [findings](findings.md)，执行边界见 [progress](progress.md)。

## 1. 固定决定与边界

- 当前工作区：D:/OneDrive/Desktop/Jubat For Cursor/JuBat；分支 codex/src-physics-modularization；HEAD 64e882bc4097cfdb7910eef3c91b589baa936c7c，加既存 dirty。HEAD 不代表全部被核读源码。
- 旧 A 源码候选已经撤回，不能直接恢复旧补丁冒充本方案；`docs/planning-with-files/A方案电流库存统一/task_plan.md`仅为本地历史，未纳入本方案提交范围。
- 不修改 cell.area、完整活性材料体积、颗粒 a_s、j0 或浓度/锂库存来表示电子损伤；不加失活区锂账本，不恢复压闭导电。
- 四个面各用已有 GP 权重平均的不可逆 D，再取最大 Dstar；不用 D_visc，不取所有 GP 的最大值。非控制面增长不一定改变 Dstar，这是已选粗化模型的限制。
- 不把相同平均温度当作两条真实电路必然同电流的证明；共享 SPMe 状态仍是均化假设。
- 本期生产入口限定 SPMe + per_element_spme + distributed2D；接触损伤路线需要真实 CZM 映射及接受态。SPM/P2D/单状态接触扩展不在本期。
- R_ref 是均匀完好电芯中本地电子接触贡献的粗化参考，单位 Ω，尚无可直接采用的 LG M50 独立标定值。涂层 σ、整芯 DCIR/ACIR/Rct、极耳电阻、热接触 h_c0、PyBaMM 参数零值均不能替代。
- 不借本期修复微颗粒 full 模式能量分解、所有非线性时间离散误差、旧弧长候选或材料参数；相应边界单列，不冒称完整能量闭合。

## 2. 唯一电流、接触与库存合同

固定材料份额 β_e=areas[e]/sum(areas)，A0_e=β_e A_cell。所有量先明确单位：

    q_e = I_b,e / (I_typ β_e)                       # 无量纲完整材料电流
    sum(β .* q) = I_app / I_typ                     # I_app、I_typ 单位 A
    R_contact,e = R_ref / (β_e (1-Dstar_e))          # Ω，仅 Dstar<1
    r_ref = R_ref / scale.R_cell                    # scale.R_cell=phi/I_typ
    r_e = r_ref / (1-Dstar_e)                       # 无量纲接触压降系数
    V_terminal,e* = V0_e*(q_e,z_e,T_e) - r_e q_e = Vc*
    dV_terminal*/dq = dV0*/dq - r_e
    ΔV_contact,e = phi r_e q_e                     # V，可正可负
    P_contact,e = I_b,e ΔV_contact,e                # W，非负

这里 r_e 并非 Ω 电阻 R_contact,e 的同名数值，β 在两者转换时抵消；不能再对 q、j、热源或总流约束乘 1-D。C5 继续只表示原体内欧姆项。V0 含基础 SPMe 极化及既有应力电压修正，不是 OCV，也不含新增接触项。

完好均匀同态检验：I_b,e=β_e I_app，ΔV_contact=I_app R_ref，sum(P_contact)=I_app² R_ref；均匀损伤 d 时后二者除以 1-d。不能再自动乘二、除二或将四个面电阻另行相加。

逐支路逐极库存使用物理量：

    N_k,e = β_e A_cell L_k ε_s,k c_s,max,k cbar_k,e   # mol，cbar为FE球体积平均
    ΔQ_e = h_used t0 [(1-θ_used) I_b,e,left + θ_used I_b,e,new]
    F (N_n,e,new - N_n,e,old) = -ΔQ_e
    F (N_p,e,new - N_p,e,old) = +ΔQ_e

ΔQ 必须来自实际用于本步装配的两个源电流；首步按真实 BE/初始化路径取 θ_used=1。不得用稀疏历史梯形积分、绝对值 Ah 或两极之和替代此判据。电解液源仍与同一 j(q) 对应，边界零盐通量不变。

## 3. 参数与开关（第一批）

涉及：src/SetParams.jl 的 Cell、NormaliseParam；src/Option.jl 的 CzmOptions；src/SetCase.jl 入口；相关示例配置。

推荐接口：

    # Cell：param_dim中为Ω；param中按现有R_cell归一化
    R_contact_ref::Union{Nothing,Float64} = nothing
    # CzmOptions：明确关闭新增电子接触模型，不表示实测零电阻
    contact_resistance_enabled::Bool = false

未配置值保持未配置，不转换为零；开启时 SetCase 在归一化之前要求显式有限正值。提供的非法数值即使尚未启用也不作为有效参数保留。NormaliseParam 对已提供值除以 scale.R_cell，不新增尺度、不改变 ChooseCell 面积。

进入分流后的取值固定为 `r_ref = case.param.cell.R_contact_ref`（已无量纲，不再除 scale.R_cell）；物理电导与 Ω 输出使用 `R_ref_ohm = case.param_dim.cell.R_contact_ref`。两者不能混用或重复归一化。

删除旧 area_loss_enabled 字段及生产 A_eff/gamma 路线，迁移仓内调用。旧外部配置将明确报字段/参数错误，迁移说明指向 contact_resistance_enabled 和必须设置的 R_contact_ref；不得把旧 true 静默翻译成接触启用。

不向 parameters/Jellyroll.jl 或 LGM50.jl 写入猜测的电阻值。模型关闭时其他型号无需填写 R_ref。接触开启而 R_ref 未显式提供或非法时，运行在入口显式失败；程序不从一个合法数值推断它已获实验标定。标定值、敏感性研究输入或合成测试值的身份与来源由对应配置/运行记录声明，不新增标定认证机制；合成测试显式设置自己的测试值并标注非 M50 标定。

SetCase 尚无完整热/CZM 网格，不能在此要求这些网格已挂载。完整映射在实际 Solve 初始化、第一次装配前集中核对：每个接触模型热单元有四面，材料配对为两面 PE_PCC、两面 NE_NCC；复用真实映射与 GP 均值，不在每个内部函数重复检查拓扑。

## 4. 分流与 SPMe 同批切换（第二批）

涉及：src/Parallelsolution.jl、CallModel.jl、SPMe.jl。

1. solve_branch_currents 直接构造 β，未知数/初值/总流残差统一为 q。initialize_currents 的线性约束修正保留，但输入为 β 与 I_total；取消 I_total/gamma。当前生产每次传初值 nothing，不新建无需求的电流 warm-start 状态。
2. 保留 compute_element_coefficients 的 C5 为基础体电阻。推荐 branch_voltage(coeff,q,r) 与 branch_dVdI(coeff,q,r) 显式接收接触系数；调用者必须给 r，关闭模型时显式给零接触系数，不用缺参回退。
3. 电子连接集 Dstar<1 与原电压允许集分别形成，Newton 只在交集 active_idx 计算电压/导数。保留原电压截止政策，不把接触压降加到零流 OCV 判据；实际端电压截止必须使用 Vterminal。
4. 删除导数被替换为 1e-12 或 -C5 的路径，改为在结果边界要求 dV/dq 有限且严格负。Schur 分母 sum(β/dVdq) 各项同号，要求有限且负；删除固定 abs(denom)<1e-12 的奇异判定。真实不可表示增量/不收敛仍失败，不限幅 R 或增加漏电。
5. CallModel 将 q 传入每个 SPMe；推荐注入关键字 I_e 改名 q_e，内部 I_app 若保留名称须注明是无量纲材料电流。颗粒、液相、BV、固液欧姆都消费此输入，不分别乘 f。所有热单元仍推进化学状态，不能用 active_elements 跳过断路单元。
6. CallModel 当前局部电压一致性门必须改为：导通且电压允许支路的 SPMe V0 减 r*q，与同一时间层 Vc 比较。不能仍拿裸 SPMe 电压比较，也不能把接触过电势加入 η_BV。

核心代码关系：

    beta = areas / sum(areas)
    q = initialize_currents(ne, beta, I_total, q_prev; active_mask=active)
    # 对导通支路，r来自显式Rref；开路支路不评价r*q
    V_e = branch_voltage(coeff_e, q_e, r_e)
    d_e = branch_dVdI(coeff_e, q_e, r_e)
    I_branch_A = I_typ .* beta .* q

此批与热源、输出修改组成同一科学候选；中间状态不得作为可运行的完整修复发布。

## 5. 热源、三种电压与输出（第三批）

涉及：src/ThermalDistributed.jl、Variables.jl、PostProcessing.jl、CallModel.jl、CycleSolver.jl、CyclePostProcess.jl；相关 CSV/云图消费者。

原反应/可逆热随 j(q)、η(q) 更新；原固液、隔膜、箔欧姆热显式改用 q²，完整层体积分数不变。浓差项必须同步：

    Q_EL = -q_e * Δphi_c_star
    P_EL = P_ref * beta_e * Q_EL

新增接触热均匀分配到对应母热单元完整体积。H 为 param_dim.cell.width（m）；areas 为无量纲热截面面积：

    V_th = areas[e] * scale.L^2 * H
    q_contact_star = P_contact / (V_th * scale.q)
    heat_source_fields[e] += q_contact_star

把它加在原热项已转换到 FEM 尺度之后；不再乘 fks、β、1-D 或 L²/A_cell。复用原 Q4 热装配，并验证 (P_ref H/L) sum(areas .* q_contact_star)=sum(P_contact)。现有 total heat source 只统计体热：接触体热纳入其中；直接边界载荷的极耳热仍单列，不混作接触电阻。

统一输出命名，旧歧义键删除/迁移，不静默换含义：

| 新/保留键 | 单位与责任 |
|---|---|
| thermal2D branch material fraction | β，无量纲、固定 |
| thermal2D branch current ratio | q，无量纲，替代旧 element current |
| thermal2D element branch current [A] | 保留真实 I_b 键，公式改为 I_typ β q |
| thermal2D contact damage used | 本次装配消费的 Dstar，不覆盖成随后机械新D |
| thermal2D contact conductance [S] | β(1-Dstar)/R_ref，开路为0；关闭模型不伪造物理无穷导纳 |
| thermal2D electrochemical voltage [V] | V0，全部支路可定义 |
| thermal2D contact voltage drop [V] | 导通接触的有符号 I_b R；开路不填0冒充有效压降 |
| thermal2D contact voltage drop valid | 接触开启时为电子连接集掩码；关闭新增模型时零附加压降有定义 |
| thermal2D branch terminal voltage [V] | 有效等压支路的 V0−ΔV；与有效性掩码配套 |
| thermal2D branch terminal voltage valid | 实际电压活动集掩码；真实断路和电压截止原因另存 |
| thermal2D terminal voltage valid | 母线端电压是否被方程确定，0/1 |
| thermal2D diagnostic OCV [V] | 全断路时可保存的诊断均值，明确非端电压 |
| thermal2D contact power [W] | 每支路接触耗散，断路为0 |
| thermal2D q_contact / Q_contact [W/m3] | 内部 FEM 无量纲热源 / 后处理物理体热源 |

统一结果保存 electrical contact enabled 模式标志。电导和 contact damage used 只在接触模式注册、填写和导出；关闭模式不生成虚假的电导/损伤值。两种模式都提供 q、β、I_b、基础/端电压及有效性；关闭附加模型时接触压降与功率明确为0，不是把缺失R_ref补成0。StandardVariables、CallModel、Variable_update!、PostProcessing须按同一模式注册合同工作，不用缺键回退。

公开 result 中已有 cell voltage [V] 改为真实母线端电压，不能保留平均 OCV 冒名。已有旧 element current A=I_typ*x 别名退役。对有量纲新键不再乘 phi/I_typ/P_ref；V0、压降、功率各有明确单位。

## 6. 断路、零总流及未定义观测（同批必改）

- 局部 Dstar=1：q=I_b=P_contact=0；从等压方程排除，材料/锂/热容量保留，颗粒及液相继续零反应通量扩散。不能计算 0*Inf，也不用小电导或电阻上限。
- 全断路且总流非零：装配前显式失败，保持最后接受态。
- 全断路且总流零：沿用 status=4 的扩散/导热模式，但母线端电压未定义。terminal_voltage_valid=0，诊断 OCV 另存；此模式的母线端电压观察值可用 NaN 标记。局部接触压降和支路端电压分别服从各自有效性掩码，部分断路而母线仍有效时也可能有局部未定义观测。只允许明确未定义的这些观测字段使用 NaN；不放宽 y、浓度、温度、损伤、已求解电压及其他物理字段的有限性要求。
- Solve 中初始化/循环的有限端电压门、日志、截止判断，以及 PostProcessing、CyclePostProcess 的 V_start/V_end、CSV/图像必须同批理解有效性；禁止把 NaN 传播进动态方程、热源或全局功率计算。
- CycleSolver 的 PhaseResult 增加 V_start_valid/V_end_valid 两个显式布尔字段，并在默认构造与 run_phase 的结果赋值处接线；CyclePostProcess 从真实有效性历史提取两个标志。即使save_detailed=false剥离solve_result，阶段摘要仍保留端电压定义状态；CSV阶段表同步导出，不由NaN或旧值猜测。
- 部分电压截止与真实电子断路分别记录原因，不把所有非 active 支路都叫断路。仍连接但电压截止并令 q=0 的支路不强施加公共等压约束；端口输出按其有效性说明，不伪造一致。
- 静置仅意味着总流为0，异质支路可存在均衡电流及正接触热；不统一清零 q。

## 7. 接受态与 θ 缓存修正（第四批，必要科学改变）

当前 Solve 使用 (1-θ)K_old/F_old + θK_new/F_new，随后才更新机械 D。缓存仍对应更新前 D；Dstar 已达1时，下一区间可能通过旧 F 继续发生反应。

推荐本期最小修正：缓存伴随保存其实际消费的 Dstar，以及源电流/接触功率；这些是派生装配缓存，不是新的机械历史或 checkpoint 状态。

    # 在下一attempt右端装配之前；t_start为相位局部无量纲时间
    if contact_enabled && theta_used != 1 && Dstar_accepted != Dstar_left_cache
        M_left, K_left, F_left, vars_left, phi_left =
            CallModel(case, accepted.y, t_start;
                      jacobi="update", mech=accepted.mech)
        # 成功后原子替换局部左缓存及其D/q/P来源；不覆盖上一接受记录
    end
    # 随后按原接口在t_candidate装配右端；两端消费同一accepted.mech

比较的是实际 Dstar 向量，不是 D_visc，也不只看全局 Dmax。成功左缓存可供同一接受态的 dt 重试复用；失败不发布 accepted/history。BE 的左源权重为0，无需额外刷新；首次与相位入口使用现有真实初始化。不可传 accepted.t_global 替代 t_start，从而改变原 Current 函数时间语义。

右端候选 y_new 驱动的机械新D，仍只作用于后续区间。若这次损伤产生全断路，当前已完成区间可按原事务接受；下一带载区间在入口明确无解，不能回写刚完成区间的 q/P。

刷新是真正的离散事件重启：它同时重评 accepted.y 的温度/化学系数，受损 CN 轨迹不保证与旧算法逐值相同，也不能声称差异全由接触物理造成。成本为每个实际电损伤变化且使用旧端权重的接受边界最多一次额外完整 CallModel；不编造耗时比例。全区间统一刷新属于更广的时间离散重构，本期不默默加入。

验收需比较相同左端刷新安排的真实装配小算例，并做断路事件附近的步长收敛；不能把不同数值时序的 ON/OFF 全差异直接归因于 R。理想关闭模式不根据 D 人为刷新，因此仍满足既定损伤消去前提。

## 8. 按依赖实施与验证

本次仅方案；后续源码候选可按项目约定先形成待评审差异，再对最终候选统一验证。各批在文书/审阅上可拆，电流—电压—热—断路—时序未齐前不作物理验收或生产提交。

- [x] 当前源码、既有未提交差异及已选理论核对。
- [x] 独立核查分流/SPMe、热/状态及数值/验收缺口。
- [ ] B1：参数与开关迁移，保留 R_ref 未配置状态；冻结当前候选前源码/配置身份。
- [ ] B2：q/β 分流、接触电压/导数与 SPMe 同步；完成活动集及求解器真实失败路径。
- [ ] B3：Q_EL 权重、接触热、三电压与输出消费者同步；完成全开未定义电压合同。
- [ ] B4：Dstar 对应的左端缓存失效刷新与真实装配电量/功率审计。
- [ ] B5：迁移相关真实测试和审计脚本；用户评审后运行最终候选适用验收。
- [ ] B6：依据实际证据更新理论“已实现/未验证”状态；只有另获提交指令才暂存/提交，审查全部当前 dirty src 的缺参回退路径。

### 必须通过的具体验收

| 门 | 输入/调用与独立预期 |
|---|---|
| G1 完好/均匀损伤 | 非均匀 β、同 z/T、d=0与0.4、正负外流；真实分流解 I_b=βI，压降 IR_ref/(1-d)，总热 I²R_ref/(1-d) |
| G2 非均匀/静置 | 不同 Dstar/T/c、零总流；sum(I_b)=0、允许局部反向、P>=0，导通 V0−ΔV=Vc；不要求每支路零流或损伤热单调 |
| G3 精确/近断路 | 混合D=1、全部D=1零/非零总流；近1不加阈值；检查活动集/无定义电压/零源扩散、参数缺失失败 |
| G4 Newton小分母 | 调用真实Newton、β=(1/2,1/2)、线性电压夹具r=2^48、q初值(0,2)、I_total=1；确解q=(1,1)，合法Schur分母虽小于1e-12仍求解；夹具不作M50参数 |
| G5 逐极库存与热积分 | 真实SPMe质量/源矩阵与FE球体积平均，逐支路FΔN=∓ΔQ；Q4热积分严格还原sum(Pcontact)，浓差项还原−I_bΔphi_c |
| G6 损伤事件与回滚 | 接受Dstar从<1到1后的CN区间，该断路支路左/右颗粒和液相反应源及接触热均零，其他热源/导热不被清零；拒步/机械失败不污染accepted/history；跨阶段/循环D不回退；电量用真实装配电流 |
| G7 生产回归与边界 | 关闭新增模型的适用60s基线；启用模型单独按上述物理不变量/事件收敛判定，不要求受损输出复制旧面积模型；PyBaMM只作同口径有限对照 |

G4 的候选接口测试示例，使用生产 Newton，不复制求解算法：

    using Test
    coeff = (C1=4.0, C2=0.0, alpha_p=-1.0, alpha_n=1.0, C5=1.0)
    r = fill(2.0^48, 2)  # 算法线性夹具，非电芯温度或电阻标定
    q = [0.0, 2.0]
    V, ok, _ = JuBat.newton_iteration(q, 0.0, 2, [0.5, 0.5], 1.0,
                                     [coeff, coeff]; r_contact=r,
                                     active_mask=trues(2))
    @test ok
    @test q == [1.0, 1.0]
    @test V == 4.0 - (1.0 + 2.0^48)

补充/迁移已有 test_review_p1_activity.jl、test_review_p1_voltage_consistency.jl、test_multispme_output.jl、test_temperature_current.jl；新增专用 test_contact_current_inventory.jl 只承载未被覆盖的真实装配库存/热/事件预算。旧序列化 fixture 的结构若因 Cell 字段变化不兼容，不补缺参继续跑；保留其历史身份，用其明示参数重建当前真实夹具。

先读取 Simplify/baseline.md。固定 Julia1.11.2、-t1 --startup-file=no --project=.、OPENBLAS_NUM_THREADS=1、GKSwstype=100、nθ20/60s，纯文字、不生图。当前 mixed tree 不自动等同历史源码；实施前确认关闭接触的参考适用性，若不适用先建立明确对照方案，不重冻结旧基线。测试/工具按项目既有 KB 恢复和同步规则；计划阶段不执行这些命令。

    julia -t1 --startup-file=no --project=. test/test_review_p1_activity.jl
    julia -t1 --startup-file=no --project=. test/test_review_p1_voltage_consistency.jl
    julia -t1 --startup-file=no --project=. test/test_contact_current_inventory.jl
    julia -t1 --startup-file=no --project=. example/testexample.jl

test_multispme_output.jl 需要 reference/candidate/source_root 参数，按现有入口调用，不能把它当无参脚本。其他回归只在受影响或新疑点时追加。

### PyBaMM 对照条件与防重复计入

沿用 [Theory05 §4.5.3](../../../Theory/05_电化学源.md) 和 [Theory08 §7.3.2.1](../../../Theory/08_极限检验.md) 已记录的固定版本边界；实施对照时记录实际 PyBaMM 版本、参数集和选项，不混用不同版本变量名。第一层只核对接触端口代数：相同有符号电流、温度、化学状态及基础电化学电压下，扣除同一个 I*R，耗散为 I²R。D=0 是有限完好接触，不是关闭模型。

只有全部支路同温同化学状态、同损伤d且满足均匀集流体假设时，本模型接触网络才可与单个 PyBaMM 集总电阻 R_ref/(1-d) 作上述等效对照；d=0时为R_ref。非均匀损伤/温度/浓度导致局部状态和均衡电流时，单个固定集总R不代表该网络完整动态过程。完整轨迹对照还需匹配材料参数、初态、电流波形、热边界、状态/电流离散和应力开关；当前none模式的既有颗粒温度处理差异必须先隔离，不能由端口代数通过推定轨迹一致。

当前C5只有原体内项，本期加完整接触压降及完整接触热，不擅自减去R_ref。若未来基础参考已明确包含同一完好接触，须改用Theory05的参考电压/增量电阻分解并同步热账本；不能既在C5中吸收完好接触，又另加完整R_contact。PyBaMM整芯额外串联电阻可能包含极耳/焊点/引线，不能未经物理分解便直接当作本地箔—涂层R_ref，尤其不能与既有极耳热重复计算。

## 9. 仍需满足的实施/科学条件

- 软件候选可用明确标为合成的正 R_ref 验证；LG M50 生产参数仍需独立标定或明确标注的敏感性研究输入。不得让实现完成变成参数已测得的声明。
- 旧面积开关和歧义输出字段的迁移是可见 API 改变，仓内消费者一并处理，外部旧配置显式失败。
- 本期提供逐极电量及新增接触功率闭合，不宣称修复 full 模式全部机械/化学自由能项；非均温 PyBaMM 动态对照受既有 none 模式颗粒扩散矩阵温度处理限制。
- 先前 LG M50 文献入库仍待完成，不能把尚未发布的 KB 来源链接或预备文件作为“已入库”证据；不以此阻塞已核源码的方案讨论。

## 疑义记录

当前没有需要重新选择物理路线的问题。后续若发现四面覆盖不成立、基线身份不适用或现有接口无法表达明确开路观测，执行者须记录实际证据并交评审，不通过补零、旧值、漏电、放宽容差或删有效测试继续。
