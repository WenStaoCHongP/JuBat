# 当前源码证据与修改落点

## 2026-11-04 合成损伤直接证据

原n20基准PCC起裂驱动达到阈值96.75%，首试在独立验证profile只降低PCC法/切强度5%，自然损伤于机械接受2111.000036 s起始；同一后续区间左源在2111刷新，含新D的右源/接受记录为2121，不能称反馈延后整步。两组4800 s完成，C1最终面Dmax0.341904，实际关键GP峰D0.476013；冻结旧位移的GP峰预测0.018仅是参数选择依据，实际开度反馈及统计口径不同。

独立同态S1在充电末固定y/T/Rcc/总流/几何，仅D真实→0：144损伤热单元沿载荷方向少10.567999 mA，276未损伤单元多同量，总流差约4.36e−16 A。53次真实损伤左源刷新及电导/端压/实际F通量/独立库存门通过；没有完全断裂。本轮图与参数证据详见 [损伤验证记录](damage_validation.md)，不将ON/OFF异轨差或单纯随时间变化当独立损伤因果证据。

## 2026-11-04 n20 实际执行结论

本轮在src提交edfe77f5上新增默认OFF的接受库存/实际F观测，C0/C1均真实完成4800 s、四相位、420热单元、602条记录，混合热OFF。独立CSV验收及最终60 s文字增量21/21通过，结果/源码身份见 [execution.md](execution.md)；下节“未运行”仅描述此前计划阶段。

同态S2保持真实状态和金属电阻，只把接触电阻加倍，在四个相位末样本中最大支路变化为3.2332316470132585e−6 A（4200 s充电末）。两组真实损伤均0，S1差为0，故未获得损伤驱动重分布或断路/G6事件证据。ON/OFF差仍不能全部归因接触，因为开关同时改变金属端口压降。

全程最大总流残差8.8818e−15 A、实际边界通量折算电流残差1.0408e−17 A、逐步库存电量残差6.0670e−14 C。末端全局库存误差约2.48e−10 C，不是严格零；原库存界未改。首轮CSV校验遗漏累计量差分的实际浮点运算链，已按前向误差界修正该观测比较，失败和修正依据保留，未改物理模型或重跑仿真。

## 2026-11-04 n20 验证计划核查

本次为只读源码/脚本核查，未运行 Julia。身份：`codex/src-physics-modularization`，HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199` + 当前 dirty；详细方案见 [validation_plan.md](validation_plan.md)。行号用于本轮定位，不替代后续源码身份核对。

| 位置 | 已核实证据与计划影响 |
|---|---|
| example/czm_cycling_n20.jl:215–304、run_tab_case | Case 2、SOC 0.65、5 A、nθ20、1循环1800/600/1800/600 s；相位 dt_cycle=[1,10]。默认是七极耳工况，须只选 Case 2 |
| src/Option.jl:26、78；n20:282–294 | 接触默认 OFF、混合热 opt.mix 默认 false；czm.model="mix" 是 CZM 本构，不是混合热 |
| src/Parallelsolution.jl:269–300、372–407 | I_branch=I_typ βq；ON同时扣金属/接触端口压降，OFF两项不扣。纯接触归因必须固定真实 Rcc，不能仅解释 ON−OFF |
| src/CallModel.jl:8–56 | 两极各自两面电阻平均、不可逆面损伤取同极最大；可独立构造 electrical 副本做固定状态诊断，不改 param/mech |
| src/SPMe.jl:86–107、130–143；src/SetParams.jl:263–264、285–290、355、377 | 颗粒反应 j 和边界通量的真实来源；名义反应面积 β A_cell L a_s，正负极符号相反，不能另乘 1−D |
| src/Solve.jl:259–295、371、402–437 | 右源来自 y_old 装配，接受后历史时间标签为 t_candidate；普通粒子浓度没有被更新为 candidate.y。新增曲线需直接记录接受端点库存 |
| src/Solve.jl:263–279、402–416 | 损伤变化会刷新左源但不增历史列；已累计电量来自实际左右源与 θ，不能以可见相邻电流的普通梯形积分代替 |
| src/PostProcessing.jl:26–46、132–160 | 已有反应 j、支路 A、电导、压降、damage used、电量的物理单位输出；不重复量纲还原 |
| test/test_contact_current_inventory.jl:105–113、249–294、309–310 | 已有独立 r² FE 库存积分及短程真实初末库存门；不覆盖整条接受态库存曲线或真实动态事件 G6 |
| example/run_czm_current_audit.jl:9–28 | 已有 branch_current_audit.csv 长表及 q_e/beta/I_branch_A 列，扩展此合同，不另建重复电流表；当前入口引用另一 cycling，不能直接当 n20 |
| example/czm_cycling_n20.jl:407–475；example/cycling_csv_time.jl:42–49 | n20自身 mesh_nodes 乘 scale.L，可正确导出物理坐标；现有 cloud_current 只含一个选点 q_e。element_map 是 cohesive 位置表，不是热单元位置表 |
| src/Solve.jl:495 | 名为 thermal2D nodes xy [m] 的赋值直接用 mesh.node；本计划明确使用 n20 脚本的物理坐标转换，不据字段名假定单位已还原 |
| D:/OneDrive/Desktop/output/postprocess/plot/plot_tab_study_clouds.py:41、60、123–155 | 可复用 Q4/网格/极耳绘制；旧脚本 q_e×I_typ 标为单元安培，须修正 β 因子或明确画宏观密度 |
| 同目录 plot_czm_current_onset.py:65–78、124–134；analyze_czm_current_audit.py:50–62 | 旧 a_effective/gamma 合同不适用，不能伪造旧字段兼容 |
| D:/OneDrive/Desktop/output/postprocess/plot_paths.py:4–11、16–25 | 已有 data、postprocess/figures、data/plot_tables 布局；共享网格 theta80 不可替代 n20 自身网格 |

本次推断/计划选择：两次 fresh 完整循环展示耦合响应，少量同态 S1/S2 隔离接触因素；逐步真实端点库存和左右源用于新增曲线。尚未证明该工况会发生足够非均匀损伤或完成4800 s，不把历史短程通过外推为本计划结果。

---

以下为2026-11-02原方案阶段的只读核查；身份为 codex/src-physics-modularization、64e882bc4097cfdb7910eef3c91b589baa936c7c + 当时 dirty。未运行 Julia，行号是当时定位线索。F1记录修改前的源码/参考核对，F2记录映射候选，F3记录参数及实验借用；金属箔增补仍仅为后续修正范围。最新“两极基准平均、各极最大损伤、不压闭复接”裁决及旧面积路线退役见文末，替代历史四面Dstar/R_ref选择；历史记录不回写为当前实现。各阶段证据不互相替代；F1/G7原OFF精确基线的适用性仍按金属增补收紧。

| 文件/函数位置 | 已核现状 | 对应方案任务 |
|---|---|---|
| src/SetParams.jl:129–157、314、454–471 | Cell无电子接触R；已有scale.R_cell=phi/I_typ；cell.area归一后为1 | R_ref放Cell并按既有尺度归一，不改面积 |
| src/Option.jl:42；SetCase.jl:1–8 | 旧area_loss_enabled；SetCase先归一后建电化学网格 | 新开关/缺参合同与旧配置迁移；原拟有限正值检查已按F3用户指示取消 |
| src/CallModel.jl:11–27、83–99 | 面D映射max，缺反馈源/状态已有显式失败；每次分流初值nothing | 改接触消费，不扩建电流warm-start |
| src/CzmSolveCommon.jl:190–206 | D与D_visc各自按固定GP权重平均 | 复用不可逆D，保留本构 |
| src/Jellyrollmodel.jl:create_czm_mesh（约638–755） | 四面邻接与thermal_elem_map构造；未见逐热单元四面覆盖门 | 原拟入口检查已在F2评审中撤回：关系由构网建立，见文末证据 |
| src/Parallelsolution.jl:65–106 | C5=R_EL+c_sigma，无新增接触；裸V/导数 | 独立r_e输入，不把R混进C5 |
| 同文件:379–396、487–526 | A_eff=areas(1-D)，a=βf，w=a/gamma，目标I_total/gamma；真实I_b=I_typ*a*x | 全部改固定β/q，旧面积分流退役 |
| 同文件:227–239、259–270 | 先评全部支路、导数1e-12替代、Schur固定阈值 | 开路先排除、真实导数与同号分母有效性检查 |
| 同文件:435–484 | 全断路带载报错，零流status4返回平均OCV诊断 | 保留物理边界，诊断与端电压分开 |
| src/SPMe.jl:86–107、125–188 | 通量、液相、BV及体欧姆均消费注入I_e | 改注入q，方程内不再乘β/f |
| src/CallModel.jl:127–135、225–229 | 所有单元化学都推进；现比较裸SPMe V与Vc | 保留全单元扩散，比较V0−ΔVcontact |
| src/ThermalDistributed.jl:303–428 | 热继承旧x；Q_EL外乘βf；已有FEM尺度转换 | 热全用q，Q_EL外权重β，接触热在转换后加入 |
| 同文件:180–194；PostProcessing.jl:110 | 极耳I_app²Rtab直接加边界载荷；总体热结果只含体热 | 接触体热入总热，极耳另账不重复 |
| src/Solve.jl:239–258、323、374–393 | 电热消费accepted；机械用右端候选；缓存保留旧消费D | 按Dstar变化刷新下一含左权重区间的左缓存 |
| src/Variables.jl:148–190、321–352 | 固定历史键，由variables[k]直接写入 | 新键每条路径真实供值，不靠预分配零值 |
| src/PostProcessing.jl:78–140 | 当前旧电流/面积/电压键及单位还原 | 新字段及单位、有效性统一迁移 |
| src/CyclePostProcess.jl:43–48、71–73 | 阶段直接取端电压；容量为外流绝对值梯形积分 | 端电压有效性；容量不能代替逐极预算 |
| src/CycleSolver.jl:6–43、173–174；CyclePostProcess.jl:append_cycle_result! | PhaseResult仅保存两个Float64端电压，非detailed会剥离solve_result | 显式保存V_start_valid/V_end_valid并同步摘要/CSV |

## 已确定的科学风险

1. 只改SPMe输入，Q_EL继续βf，会形成二次损伤折减。
2. 只给分流电压加IR，CallModel裸V一致性门会拒绝合法解。
3. 只给新源置零，CN旧F缓存仍可在断路后注入锂反应。
4. 近开路时小Schur分母不等于奇异；禁止用R封顶/G下限修补。
5. 全开零外流端电压未定；有限平均OCV不能称为母线端电压。
6. R_ref与四面真实比电阻不同；没有参数证据就不能填值，也不能用接触热位置推断四面分流。

## 已发现的相关消费者（必须按语义迁移，非全文件重写）

示例：example/czm_cycling.jl、czm_cycling_n20.jl、run_boundary_current_clouds.jl、check_selected_boundary_multicycle.jl、run_czm_current_audit.jl、verification/coupled_spme_thermal.jl、pyecn_comparison.jl。

选项/字段出现的其他现行检查入口：example/check_mechanical_boundary_branches.jl、check_czm_n20_arc_cycle.jl、check_czm_mesh_refinement_off.jl、check_czm_n20_gp_off_fixed5_cycle.jl、check_czm_n20_gp_off_cycle.jl；test/test_case_batch_a.jl、test_case_batch_c.jl、test_cycling_csv_timeline.jl、test_czm_arc_failure_20261025.jl、test_czm_options78.jl、test_dirty_fallbacks.jl，以及主方案列出的活动集/电压/输出测试。

其中历史算例的数值结论不重写：只在其仍作为当前可执行入口时迁移选项/字段，旧结果保持来源身份。example/run_czm_current_audit.jl 不再用1-a/a0反推损伤，应读D_used；接触OFF与同R_ref、D=0是不同对照。

example/verification/coupled_spme_thermal.jl:80–96 的旧检查漏I_typ，并将无量纲soc_n+soc_p冒作锂库存；需改成真实安培总流和逐极物理mol预算，不能沿用旧PASS作本期证据。

## 对照边界

- example/testexample.jl采用Crank–Nicolson，但未启用旧area_loss；接触关闭时按现有基线适用性核对。当前dirty意味着不能仅用HEAD认定旧基线适用。
- SPMe.jl:19–24的mechanicalmodel=none复用矩阵；初始化约81–82行固定Arrhenius温度1.0。此既有差异不能被接触实现自动修复；非均温对照不冒称与PyBaMM全面等价。
- full模式既有过电势与机械能分解另有边界。本方案只对新增接触电功率/热和有符号电量库存负责。
- 全量左端刷新会同时重评化学/温度系数；本期采用明确的损伤事件刷新，须记录离散轨迹影响，使用同刷新安排的局部对照与步长收敛。

## 理论与外部来源

物理选择来自本会话已确认的Theory05/06及旧变量核对。PyBaMM固定版本参数/接触项核查复用已核官方证据：v25.10.1 Chen2020是LG M50参数集，其接触零值只是配置；v26.7.1.0 electrical_parameters说明额外串联电阻可含层间/极耳/焊接/引线。二者不提供本方案粗化R_ref实测值，不把不同版本拼成同版运行验收。

- https://docs.pybamm.org/en/v25.10.1/source/api/parameters/parameter_sets.html#chen2020
- https://docs.pybamm.org/en/pybamm-v26.7.1.0/_modules/pybamm/parameters/electrical_parameters.html

## 有限元流程拆分依据（2026-11-02）

本次整理复用上述源码核读与原计划 §1–7，未把历史行号当作当前源码复审结果。模型是既有 SPMe/热有限元与代数支路网络耦合；因此新清单区分了网格映射、局部离散响应、全局分流和时间事件，不把粗化接触本构扩展为新的电势有限元问题。

- F2/F3 分别处理空间代表关系与参数本构，可在 F1 后独立准备；F4 收口单位、源项、残量及离散算子合同，F5 明确工况和有效性。
- F6/F7 共同实现局部响应与全局约束；电化学、电压与热不能按文件各自验收。F8 单列损伤消费时间层、左缓存来源及接受/拒绝事务，静态 Newton 通过不能代替事件验收。
- F9 输出必须保留装配时间层与有效性；F10 统一承接既有 G1–G7，不因任务分段新增重复基线或扩大为全网格/长循环验收。

F4 的算子对应表、F5 的初边值工况表和 F8 的时间层表是后续子任务交付物，本次尚未实施或宣称完成。R_ref 标定与模型适用性限制继续见 task_plan §9。

## F1 当前源码、模型合同与基线适用性

日期：2026-11-02。F1结束时结论：**F1 完成，模型路线保持；接触电阻源码未实施，F2–F10 当时未执行。** 本节是F2修改前相关源码的静态核对与既有证据适用性判断，不是新的数值试验、参数标定或物理验收；F2候选见后节。

### 1. 源码身份与核对范围

- 工作区：D:/OneDrive/Desktop/Jubat For Cursor/JuBat；分支 `codex/src-physics-modularization`；HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`。F1开始时仅本目录三份跟踪文书已有未提交修改，父索引受忽略规则管理；src、依赖声明、材料入口和 testexample 无未提交差异。
- 当前接触路线相关源码与 `3006e0821e74b1d1340388ff0e980fa10bf3218e` 一致。原 `64e882b + dirty` 是历史审计身份，不能仅凭提交差异断言当时 dirty 与当前逐文件相同。
- 对原提交至当前的相关差异核对：SPMe full 已改用真实当前温度并重装扩散；SetParams 仅改极耳注释；ThermalDistributed 删除了旧极耳参数分支；Variables 简化了内部形状/类型检查。分流、CallModel、CZM面损伤聚合/拓扑、Solve及循环电压结构未改变。上述变更均属 `3006e08`；其验证边界见[提交前验证记录](../../validation/workspace_20261102.md)。
- 材料实际入口为 [src/parameters/Jellyroll.jl](../../../src/parameters/Jellyroll.jl)：`testexample:64 → ChooseCell("Jellyroll") → SetParams:240,247–248`。仓库根目录无 parameters；原计划中的简写已改正。该材料文件没有额外外部数据读取。
- 读取范围限于本任务的参数、网格映射、分流/SPMe、热、Solve、输出/循环及参考记录；未作无关全库审计、未恢复历史源码副本、未改生产文件或测试。

### 2. 模型范围、输入输出与单位合同

以 [Theory05 §4.5.3](../../../Theory/05_电化学源.md) L252–294、[Theory06 §5.2.2/§5.4](../../../Theory/06_热源.md) L69–94、192–233 与 task_plan §1–7 互核。下表是已选候选的合同，不能当作当前源码字段已经存在。

| 对象 | 来源、单位与责任 |
|---|---|
| 模型域与状态 | SPMe + per_element_spme + distributed2D；每热单元一套完整材料化学状态 z_e，温度来自对应真实热场，力学/损伤来自 accepted.mech。完整材料、孔隙/层体积、a_s、j0 和锂库存不因电子连接损伤缩减。 |
| β_e、A0_e、V_th,e | β=areas/sum(areas)，无量纲固定材料份额；A0=β A_cell，m²；V_th=areas*L²*H，m³。β不是四面真实接触面积。 |
| D_i,e、Dstar_e | 已接受不可逆 GP D 经现有固定权重逐面平均，再对四面取最大；均无量纲。不是 D_visc、所有GP最大值、独立重建的损伤或实验标定面积率。 |
| I_app、I_b,e | 实际电流，A；Current 接收相位局部秒时间，I_app 正值放电；I_b 可以因均衡而反向。sum(I_b)=I_app。 |
| q_e、Vc* | 分流未知量：q=I_b/(I_typ β)，无量纲完整材料电流；Vc*为归一化公共端电压。全部断路且外流零时Vc不由方程确定。 |
| R_ref、R_contact,e | Ω；前者为显式提供的本地接触粗化参考，后者为 R_ref/[β(1−Dstar)]，仅在Dstar<1计算。不是整芯总阻抗、极耳阻抗或Ω·m²比电阻。 |
| r_ref、r_e | 无量纲；r_ref=R_ref/(phi/I_typ)，r_e=r_ref/(1−Dstar)。case.param已归一；Ω输出用case.param_dim，不能重复归一。 |
| V0、ΔV_contact、Vterminal | V；基础SPMe电压、带符号接触压降、有效支路端电压。Vterminal=V0−phi*r_e*q，C5仍为原体内项，接触压降不进入η_BV。 |
| 零电流诊断电压 | phi*C1，V；C1含当前液相浓差项，full时另含应力项。全断路可另存phi*mean(C1)，既非已求解端电压，也非严格平衡态OCV。 |
| N_k,e、ΔQ_e | mol与C；N使用固定β、真实材料参数和FE球体积平均。ΔQ来自实际装配左右源电流及h_used/theta_used，逐极FΔN=∓ΔQ；首步使用真实BE口径。 |
| P_contact、q_contact_star | W与FEM无量纲体热源；导通P=I_b*ΔV≥0，断路直接定义P=0；q_contact_star=P/(V_th*scale.q)，加入原转换后的热源，积分还原同一P。 |
| 输出有效性 | 模式标志及电压有效性显式记录；未定义电压观测可以NaN，不能进入动态状态/热源。接触关闭与接触启用且D=0不同；OFF不伪造接触电导或损伤。 |

**输入边界**：材料/几何与真实初态、Current波形、热/力边界、模式、真实四面映射/接受损伤及接触参数。正电阻仍是模型输入条件；后续F3用户明确由操作人员保证已提供参数的有限性与正值，不新增程序校验，详见文末。缺失状态与动态数值合同继续保留；当前数据形状的合法入口合同沿用 `3006e08` 裁决，不恢复已获准删除的内部检查，也不承诺任意畸形输入下历史原子性。

**输出责任**：真实q/β/I_b、基础/接触/端口电压及有效性、接触耗散/体热源、当次装配消费的Dstar、接受物理状态与逐极预算证据；F9迁移既有消费者，历史容量Ah不能代替有符号逐极预算。

**保留/排除**：复用真实热/CZM网格、SPMe与Q4离散、现有截止政策和热/力边界；保持完整材料及跨相位温度/损伤历史。本期不加电势FE、四电阻真实网络、逐GP电导积分、接触摩擦、压闭复接、活动/隔离锂账本，也不修复none模式温度处理或full模式全部自由能分解。四面max与1/β是已选现象学粗化，不能称为真实网络精确等效或已标定损伤规律。

### 3. 当前实现与候选合同的差距

以下行号对应本节HEAD。各项是当前源码核实；库存比例差异是据实际公式的静态推断，没有新增数值测量。

| 位置 | 已核现状与判断 | 后续归属 |
|---|---|---|
| [SetParams](../../../src/SetParams.jl) L129–157、314、454–471；[Option](../../../src/Option.jl) L24–42；[SetCase](../../../src/SetCase.jl) L8 | 无R_contact_ref/contact_resistance_enabled；有R_cell=phi/I_typ，area归一为1，仍有area_loss_enabled。新参数/模式尚未实现。 | F3 |
| [CallModel](../../../src/CallModel.jl) L11–27、83–99；[CzmSolveCommon](../../../src/CzmSolveCommon.jl) L190–205 | 面D与D_visc各自按NCweight平均，映射后取面D最大符合选定来源；无覆盖时仍是0，旧面积开关在无CZM且CZM关闭时可走几何权重。这两条不能作为新接触入口的缺状态回退。 | F2/F3 |
| [Jellyrollmodel](../../../src/Jellyrollmodel.jl) L654–679、736–755、817–835、868–883 | 真实共边/层序与host_outer_elem映射可表达每角段2PE_PCC+2NE_NCC。未发现静态拓扑矛盾；逐热单元四面覆盖实际计数尚未运行确认。 | F2/F10 |
| [Parallelsolution](../../../src/Parallelsolution.jl) L382–396、487–526；[SPMe](../../../src/SPMe.jl) L86–107、126–131、163–185 | 当前A_eff=areas*f，a=βf，gamma=sum(a)，w=a/gamma，分流目标I_total/gamma；SPMe源消费旧x，真实I_b=I_typ*βf*x。固定β库存按x推进，因而与按βf*x定义的支路电量不同；这正是既定q迁移理由。 | F4/F6/F7 |
| Parallelsolution L73–106、227–239、258–267；CallModel L225–229 | C5只有体内项，电压/导数无接触；Newton仍评价全部支路、有导数替代及固定小分母阈值；CallModel比较裸V与Vc。需统一残量/导数/活动集/一致性，不能只加热或只加IR。 | F6/F7 |
| Parallelsolution L83、162–173、420–448、494–517 | 零总流允许导通均衡；全部面积失活带载失败，零流返回mean(C1)。C1含浓差和适用应力项，旧OCV命名不准确。连接状态、实际电压允许集和母线有效性需显式迁移。 | F5/F7/F9 |
| SPMe L19–46、74–82、145–151、186–187；CallModel L127–135、195–198 | full已用当前温度重装，none仍用T*=1初始化的颗粒K；两极表面浓度写回、全单元化学推进及FE球平均存在。应保留这些真实路径；none对照限制仍成立。 | F6/F10 |
| [ThermalDistributed](../../../src/ThermalDistributed.jl) L303–311、353–428 | 体热仍消费旧x；Q_EL功率为P_ref*a*Q_EL，a=βf，未有接触热。当前OFF时a=β；“迁移Q_EL”不等于关闭模式必然改变。需要与q同步迁移并在FEM尺度加入新增热。 | F4/F6 |
| ThermalDistributed L44–58、176–194；[PostProcessing](../../../src/PostProcessing.jl) L109–110 | 原Q4体热装配及(P_ref*H/L)还原已存在；极耳I²R直接进入边界载荷，total heat source仅为体热。可复用但不能重复计接触/极耳功率。 | F6/F9 |
| [Solve](../../../src/Solve.jl) L173、202–219、239–258、323–330、374–393 | 首步BE、旧/新θ缓存、候选机械更新与接受发布存在；K_old/F_old来自机械更新前装配，尚无消费Dstar/q/P来源及损伤事件左刷新。初始和步内端电压仍无条件要求有限。 | F8/F9 |
| [Variables](../../../src/Variables.jl) L145–187、321–353；PostProcessing L113–140 | 保留旧面积/电流/电压键，history直接消费variables[k]；尚无接触模式/电压有效性注册。需从真实生产值接线，不能以预分配零充当结果。 | F9 |
| [CycleSolver](../../../src/CycleSolver.jl) L6–43、118–154、173–184；[CyclePostProcess](../../../src/CyclePostProcess.jl) L41–48、71–73 | Current相位语义和final_state继承存在；阶段电压仅Float64无有效性；容量按输出历史绝对电流积分。不能把容量当作本期逐极库存验收。 | F5/F8/F9 |

**F1裁决**：上述差距属于已计划的F2–F9迁移，没有要求改选物理路线的新矛盾。新增命名疑义已在task_plan记录并闭环：拟新增诊断键改称 `thermal2D diagnostic zero-current voltage [V]`，原C1截止公式不变。尚待F2实际覆盖检查和F10运行验证，不能把F1静态判断写成二者完成。

### 4. 现行参考身份与配置适用性

以 [Simplify/baseline.md](../../../Simplify/baseline.md) 当前指向的 [20261102_3006e08基线](../../../Simplify/baseline/testexample_20261102_3006e08/README.md) 为准，实际源码参考提交为 `3006e0821e74b1d1340388ff0e980fa10bf3218e`。本次只读检查结果：

| 身份检查 | 结果与限度 |
|---|---|
| [source_manifest.tsv](../../../Simplify/baseline/testexample_20261102_3006e08/source_manifest.tsv) 与Git | 49项记录的blob ID/SHA均有效，当前HEAD的49项blob均与参考相同。包含46份src Julia（含src/parameters/Jellyroll.jl）、Project/Manifest及testexample；src集合无缺项/多项。 |
| 当前磁盘与原运行SHA | 49/49匹配run_sha；35项与规范Git blob原字节一致、14项仅EOL不同，规范化后49/49一致。未创建/恢复任何源码副本。 |
| 原日志/冻结日志 | 原baseline60s.log与冻结run.log原字节一致，SHA256=`9979761993336b31086e63dc80035081ec239fa5fba1dfa9e0bc0f0514107418`，两份退出码均0；artifact_manifest的9项SHA/长度吻合。 |
| 原运行前后与冻结 | source_before_after.json各49项身份记录完整；原成功运行发生在64e882b+候选，之后提交3006e08。freeze_receipt记physical_reruns=0、independent_rerun=false；已有21/21是同源转录，未当作新运行。 |
| 依赖与环境 | Project/Manifest相同仅证明依赖声明相同，没有核验所有安装包内容。原run_environment和run_validation.py记录Julia1.11.2、-t1、startup关闭、BLAS1、GKS100。当前PATH指向Julia-1.11.2目录，但未执行Julia；当前OPENBLAS_NUM_THREADS/GKSwstype/JULIA_PROJECT/JULIA_NUM_THREADS未设置，不能声明本次运行环境已复现。 |

只读命令包括 `git status --short`、`git branch --show-current`、`git rev-parse HEAD`、`git diff --name-only 3006e08 HEAD -- src Project.toml Manifest.toml example/testexample.jl` 和同范围工作区diff（后两项无输出）。身份检查按清单逐项计算当前文件SHA256，读取 `git show 3006e08:<path>`、`git rev-parse HEAD:<path>` 对照清单ID/SHA，并检查仅EOL区别；结果49项通过、problems为空、退出0。日志/产物按既有清单校验，未再次运行同源21字段比较或Julia。

**固定参考工况**：`example/testexample.jl` L64–100、118–120；Jellyroll恒正5A、60s、SPMe/per_element_spme=true/distributed2D、surface cooling、颗粒mechanicalmodel="none"；CZM mix/basic、geo/J2 ON，黏性/area_loss/winding_prestress按Option默认OFF；nθ20、420热单元、441节点、20记录时刻，dt=[0.5,10]、CN/auto、Jacobi update、load_steps10、tol1e-3。材料初态沿src/parameters/Jellyroll.jl，PE.cs0=17038、NE.cs0=29866 mol/m³，T0=T_amb=298.15K；不擅自换成其他SOC。

21个精确打印指标以 [metrics.toml](../../../Simplify/baseline/testexample_20261102_3006e08/metrics.toml) L7–27 为唯一数值表，不复制/修改阈值。已有结果为退出0、V起止4.0333/3.9387V、温度298.15–299.13K；记录Dmax/Dmean为0.0000%，日志commit Dmax=0.0。因此该门确实覆盖多SPMe与二维热正常短程，但不提供损伤事件证据。原命令/环境与退出码见基线run_environment.json及output/validate_workspace_20261102/runs.json的baseline60s项。

**适用裁决**：该基线可作为未来接触关闭、原配置保持的60s回归参考；已有历史成功结果仍可用于说明参考行为，F1不需要重跑。未来候选源码变化后不能继承“已通过”，应按F10对最终候选执行一次适用文字比较，并显式设置原固定环境。接触ON且D=0仍有有限接触损失，不应要求复制OFF结果；若后续确有基础物理或时间离散改变，应先说明差异来源与同条件/单因素对照，不能用重冻结掩盖失败。

**本轮metal增补后的适用说明**：上段是F1核对当时的裁决。新增金属穿厚基础物理修正后，即使contact OFF也可能改变输出，不能再自动要求复制3006e08的旧金属热；原精确参考保留为修正前来源与差异定位。实施前确定单因素reference/candidate及解析验收，ON/OFF固定同一metal实现；具体见文末增补和task_plan G7，不重跑或撤销原F1历史证据。

### 5. G1–G7 的证据边界与对照安排

| 验收门 | 当前60s参考能否替代 | 后续既定安排 |
|---|---|---|
| G1 完好/均匀损伤接触 | 不能：没有接触R_ref项，D=0也不是接触ON | 合成正R_ref、同z/T、非均匀β与正负总流的真实分流解析极限。 |
| G2 异质静置均衡 | 不能：恒正5A非零总流工况 | 同真实状态来源构造异质D/T/c与零总流，核对守恒、反向支路和耗散。 |
| G3 精确/近断路与无定义电压 | 不能：原门无该事件 | 实际活动集、全断路零/非零总流、参数入口及输出有效性。 |
| G4 Newton小分母 | 不能：原门不覆盖指定极限 | 真实Newton的原计划线性夹具，不增加漏电或放宽阈值。 |
| G5 逐极库存与接触热积分 | 不能：21字段不含实际两端电流预算或新增接触功率 | 真实SPMe矩阵/FE球平均与Q4热装配，逐支路逐极有符号预算。 |
| G6 损伤事件、拒绝回滚与续算 | 不能：原门零损伤、无相位/周期切换 | 相同初态与左端刷新安排的事件对照及事件附近步长收敛，保留接受态事务。 |
| G7 生产回归 | 可作为OFF参考，未来候选尚未验收 | 原60s纯文字21字段精确比较；full模式、其他网格/载荷、完整循环与绘图不由此门覆盖。 |

旧20261025基线不同于当前边界/载荷采样时层：候选及精确父版对其均15/21，同六项分离/应力差异，父/候选21/21；不能替代现行同条件参考，详见[原差异报告](../../validation/workspace_20261102.md)。halfcycle75源为ce6ae09+历史候选，SOC0.65、1800s放电+600s静置、gp_basic/mix及不同黏性/材料缩放，与本期不同；其损伤/历史继承证据不等于新接触或当前完整循环验收，参见[历史半循环说明](../../../Simplify/baseline/czm_cycling_n20_halfcycle75/README.md)。本轮不重冻、不扩展重跑旧门。

R_ref仍无本任务可直接采用的独立标定值；软件可使用明确标为合成的正值，生产须有标定或清楚标注的敏感性研究输入。没有在F1重做外部文献搜索或宣称新标定。PyBaMM仍只保留原计划的同口径有限对照条件，不能由本次源身份一致推出动态等价。

## F2 几何映射与损伤输入候选

日期：2026-11-02。**已修改，待用户评审/统一验证。** 用户授权复用现有映射、只作必要最小改动并更新记录，测试和基线延期。源码执行者GPT-6.1sol；主代理评审方案与实际差异。起点为F1的HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`，分支不变，保留已有三份文书修改；未暂存/提交。

### 1. 复用的真实映射与本轮改动

实际数据链为 `cohesive_elements[i].host_outer_elem → czm_submesh.thermal_elem_map[host_outer_elem] → 热单元e → 第e个SPMe化学块`。`cohesive_to_thermal`只是旧文档中的派生关系名称，不是当前CohesiveMesh字段；本轮没有恢复这个旧字段，也没有另存同义数组。

Jellyrollmodel的共享角节点和逐层/逐段构造保持原样；cohesive来自真实共边及PE/PCC、NE/NCC材料配对，Φ配对不计入四面。CzmSolveCommon L190–205的 `aggregate_gp_damage_states` 保持原样，面D仍由GP不可逆D按既有权重平均；热单元聚合取这些面D的最大值，不使用D_visc或所有GP最大值。

| 文件与当前位置 | 最小改动与作用 |
|---|---|
| [CallModel.jl](../../../src/CallModel.jl) L11–30 | 保留原submesh存在、损伤长度和D有限/[0,1]检查；max累积改以−Inf为临时哨兵，返回前拒绝未覆盖项。已覆盖热单元的结果来自真实D；−Inf不作为物理状态返回。索引错误仍按原生BoundsError失败。 |
| [Solve.jl](../../../src/Solve.jl) | 初版新增的 `validate_czm_thermal_mapping` 及调用已按评审删除；Solve与HEAD一致。原CZM启用缺网格检查保留，不再重复扫描构网已保证的拓扑。 |
| [Jellyrollmodel.jl](../../../src/Jellyrollmodel.jl) L629 | 仅纠正一行文档：热映射由host_outer_elem和thermal_elem_map直接派生；不改几何、节点连接或构网算法。 |

固定拓扑直接复用构网保证，不新增或搬移同义检查。导出的 `map_czm_damage_to_thermal` 仍可被现有例子/局部调用直接使用，`ne_thermal`由调用者独立传入；保留的缺覆盖判据检查本次归约结果是否全部赋值，避免未覆盖项被初始化零值掩盖。它不扫描四面数量、材料标签或host唯一性，原动态D检查也保持不变。

### 2. 固定几何量、状态来源与生命周期

| 数据 | 真实来源与单位 | 生命周期/本轮责任 |
|---|---|---|
| areas[e] | setup_thermal2D_mesh调用jellyroll_element_properties，由Q4 GP积分得到；保存于case.mesh["thermal2D element area"]，无量纲截面面积 | Jellyrollmodel L539–545已有缓存；随最终热网格固定，不由D缩减。本轮不另建副本。 |
| β_e | areas[e]/sum(areas)，无量纲固定完整材料份额 | 后续F4/F7共用同一真实areas来源。本轮只明确合同，不新增未消费缓存，不改当前A_eff/gamma分流。 |
| A0_e | β_e*case.param_dim.cell.area，m² | 使用有量纲完整电芯面积；归一param.cell.area=1不能当物理面积。参数SetCase后按既有合同冻结，不随损伤改写。 |
| V_th,e | areas[e]*case.param_dim.scale.L²*case.param_dim.cell.width，m³ | H对应已有width字段，ThermalDistributed L401已使用该表达式；完整热体积保持，不加损伤权重或新H字段。 |
| 四面→热父 | 两侧host和现有thermal_elem_map，整数索引 | 固定网格关系由构网建立，Solve与归约直接索引消费，不重复拓扑检查。未缓存D或重建角度。 |
| Dstar_e | map_czm_damage_to_thermal消费传入mech.damage_states[i].D并取映射面最大，实际D来自既有GP聚合或真实首次初始化 | 随接受态推进重新计算；不持久保存为机械历史。本轮未新增Dstar结果键或消费时间层缓存，F8/F9负责后续时序/输出。 |
| SPMe块e | setup_thermal2D_mesh确定n_chem和热自由度位置；CallModel按(e−1)*n_chem切分真实化学状态 | 热单元e与SPMe块e关系保持；不因电连接损伤删状态或跳过推进。 |

### 3. 构网保证与静态差异审查

用户指出构网已保证这些关系后，沿正常耦合调用链重新核对，确认初版把未变化的内部构造结果当成了新的校验边界。以下四项在当前支持的构网流程中均有直接来源，因此删除新增helper和Solve调用，不迁移检查或新增状态。

| 原校验项 | 现有构造保证（Jellyrollmodel.jl） |
|---|---|
| 两host同热父 | L81–88热单元按seg编号，L196–198传入同一theta；L868–884各层逐seg建Q4并赋thermal_elem_map=seg。径向材料界面两侧属于同一seg，Φ节点合并不改变元素行号。 |
| 每个真实面唯一 | L645–651以无向节点边为Dict键收集相邻单元；L656起每个唯一共边只处理一次，L699–746每个界面对只生成一个cohesive。当前逐层/逐段Q4相邻宿主只共享一个面。 |
| 界面标签与材料一致 | L659–665从两host的真实material_type直接生成PE_PCC或NE_NCC标签，L736–746沿用该标签及host生成CohesiveElement。 |
| 每热单元2PE_PCC+2NE_NCC | L817–835固定层序PE/PCC/PE/SP/NE/NCC/NE/SP；PE/NE细分仅增加同材边，不增加cohesive。Φ外SP到内PE配对也不属于这两类界面。 |

- 正常入口如example/testexample.jl L118–125，以及cycling/couple例子均沿上述构网链；定向核对src/example未见构网后改写host、标签、thermal_elem_map或cohesive列表的耦合路径。CzmUnitMesh采用同样八层序列；手造单界面的czm_single_element_cycle只走纯力学步进，不进入多SPMe Solve。此结论限于已核构网合同，不把任意损坏手造网格假设扩展成新机制。
- F3接触开关尚未实现，F2不借旧area_loss_enabled表示新接触模式。原CZM启用缺网格失败保持；F3仍须在新接触启用入口要求真实CZM/接受态，不能缺失后回退。
- 新增haskey、计数数组及host_pairs Set已随重复检查删除。保留的submesh nothing分支只报错；−Inf是本次归约哨兵且返回前失败，不是缺失D替代。没有get/default、旧值替代、漏电、限幅或吞异常成功路径。
- 调用者已核对：生产CallModel及Solve、导出入口，test_case_batch_b/c、test_czm_options78与使用映射的现有诊断例。原D长度/NaN/submesh失败和越界BoundsError合同保留；完整覆盖情况下仍取原最大D。未修改这些测试或宣称它们已通过。
- 未改SetParams/Option、分流残量、SPMe方程、热公式、CZM本构/GP聚合、材料参数、网格构造行为和公开结果键；未新增类型、依赖、缓存或工具。最终源码差异为两文件9增6删，其中Jellyrollmodel仅注释。
- 执行者与主代理均已审查返工后的源码差异；源码`git diff --check`退出0，仅有LF→CRLF提示；`git diff --exit-code HEAD -- src/Solve.jl`退出0，src内不再有该validator。没有运行Julia、加载模块、生成网格或执行测试；本记录不是语法加载/数值验收结果。

### 4. 延期统一验证清单

F2验收保持待办，后续在用户评审后的最终一致候选上覆盖：

1. 真实构网后逐热单元四面计数及2PE_PCC/2NE_NCC材料配对、host到同热父关系；不把静态构造阅读当实际计数通过。
2. 公开归约的结果缺覆盖不能输出无损0，保留原缺submesh、损伤长度、有限性/范围与越界合同；复用现有相关测试，仅补新增缺覆盖行为。撤回为已删除validator拟加的重复host、错标签、跨热父等手造损坏拓扑测试要求。
3. 完好全零D和异质面D的正确max，以及非均匀GP先平均后取面最大；保留原损伤长度/有限性与越界行为。
4. 固定β/A0/V_th与逐极库存、Q4热积分的G5验收，待F4–F9整合后进行，不为本轮重写镜像物理测试。
5. 最终候选的适用3006e08接触OFF 60s文字基线及受影响回归。F1确认的49项一致性只属于修改前起点，当前候选未运行；不重冻结、不增加网格扫描/长循环或生图门。

## F3 参数小批次：PCC/NCC 实验借用值（2026-11-02）

**已修改，待统一验证；F3整体未完成。** 用户明确要求界面接触参数归PCC/NCC，NormaliseParam不检查已提供值有限且为正，由操作人员保证；随后授权查实验文献决定参数含义与数值，可先借用此前NMC532实验值。上述要求取代原拟Cell.R_contact_ref与有限正值入口校验；不把同一检查搬到SetCase。只授权本轮参数小批次，未接通开关、粗化本构或电热消费。

### 1. 实验原值与选择

来源：Vogel et al., **Li-Ion Battery Electrode Contact Resistance Estimation by Mechanical Peel Test**, JES **169**, 080508 (2022)，[DOI](https://doi.org/10.1149/1945-7111/ac8504)、[OSTI原文](https://www.osti.gov/pages/servlets/purl/1988769)、[本地18页作者稿](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/papers/Vogel_2022_contact_resistance_peel_JES.pdf>)。本轮在线检索取得原文Table 2索引文本；直接PDF请求失败后，执行者读取既有本地原PDF，并对第6页Table 1、第10页Table 2作文字与视觉核对，第7页核对干态方法。不是新全文精读或实验复现。

| 参数归属 | Table 2 原样品 | 原比接触电阻（Ω·cm²） | Jellyroll填入（Ω·m²） |
|---|---|---:|---:|
| PCC.rho_contact | C 90% NMC532 | 0.48 ± 0.03 | 4.8e-5 |
| NCC.rho_contact | C Graphite | 0.31 ± 0.01 | 3.1e-5 |

C表示压延，原±为95%置信区间；代码只取均值。换算使用1 Ω·cm²=1e-4 Ω·m²。两侧取同一研究的压延组，避免把正极数值复制给负极；现有Lanterman 2015石墨0.776 Ω·cm²仍是另一材料/试验来源，不与本次0.31混为同一数据。

Table 1中压延NMC532/石墨孔隙率分别30.2%/34.9%，粘结剂分别Solvay5130/Kureha9300 PVDF。方法为无电解液干态，电子测量压力在本次核读中未明确；22 kPa对应剥离胶带预处理，不能写为电学测量压力。Fig.1确认NMC532/Al，未找到本次石墨样品箔材的直接说明，因此只称“压延石墨借用值”，不冒称已核Cu配对。上述均不等于Jellyroll所代表电芯的湿态实测/标定；用户授权的是借用输入，不验证损伤律，也不据转引加湿态倍率。

### 2. 代码和单位边界

- [SetParams.jl](../../../src/SetParams.jl) L110：在已有CurrentCollector增加 `rho_contact::Union{Nothing,Float64}=nothing`，由PCC/NCC各自持有，不在Cell加字段。按用户后续命名要求已去掉_ref后缀；物理量仍为完好箔—涂层面积比接触电阻。
- 同文件L499–503、520–522：沿既有PCC/NCC归一化块，对已配置值除以 `param_dim.scale.R_cell * param_dim.cell.area`。未配置沿函数已有deepcopy保留nothing；这是未配置状态，不补零或另一侧值。没有新增有限性/正值检查、helper、Scale字段或缓存。
- [Jellyroll.jl](../../../src/parameters/Jellyroll.jl) L173–176、197：写入两侧原文均值的SI值，注释保留DOI、Table 2、干态压延借用及非本型号标定。其他材料文件不变。
- 独立量纲核对：取参考面电流密度j_ref=I_typ/A_cell，局部欧姆式的无量纲系数为rho*=rho*j_ref/phi=rho/(R_cell*A_cell)。这里A_cell是参考尺度，不证明真实界面面积A_Gamma=A_cell；从rho得到真实端口R=rho/A_Gamma或原粗化R_ref仍需面积/端口约定。**本批没有合成R_ref，也没有改变四面max损伤模型。**
- Option、SetCase、Solve、分流、SPMe、热及结果输出均未因本批改动；没有暴露一个会被旧求解器忽略的新开关。旧area_loss字段/路线迁移留待F6/F7真实消费同批收口；原先讨论的临时启用错误不属于本批实现。

### 3. 差异审查与后续

源码执行者GPT-6.1sol、主代理评审；HEAD仍为 `2d469b3957e8ce3c41dd99ed2059d5cff2040199`。本批两文件13增1删，保留F2后共四份源码22增7删；未暂存或提交。执行者源码diff检查退出0，主代理已核实际差异和单位；没有Julia加载、构网、单元测试、仿真、基线或重冻结。

下一步先明确两侧比电阻到原粗化R_ref的规则，再实施模式/本构接线。F3验收保持未勾选；数值与适用OFF基线仍在最终候选统一验证，不新增被用户取消的有限正值检查测试。原49项基线身份核对属于F2/F3修改之前，不能称本候选通过。

## 金属箔穿厚欧姆压降与热源一致性增补（2026-11-02）

**状态：仅纳入文书，未实现。** 用户要求将本轮集流体欧姆热发现合入现有接触电阻反馈修改方案，留后续批次实现；本轮不改src，不运行Julia/测试/仿真，不暂存或提交。保留F1历史核对及既有F2/F3 dirty候选；不建立沿箔电阻网络、不改变一热单元一SPMe、不把接触损伤等同金属bulk电导率变化、不改Dstar/R_ref既定选择。

### 1. 已核源码、Git历史及手册错误

- 本轮只读核对身份：工作区与分支沿用本任务，HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`。当前[热源](../../../src/ThermalDistributed.jl) L353、381–382直接使用本热单元I_local，令Q_PCC=I_local²/(3sigma_pcc)、Q_NCC同；后续乘对应fks并转换到FEM热源尺度。代码没有求解金属电势/电流场，也未指定产生1/3的金属电流剖面或边界。
- `git blame`将当前381–382行定位到 `6e2c0b7d0cf0ccb835c582ab1c5925d0299de03b`（2026-03-24，热源分量重构）。实际只是保留原公式；当前HEAD可达历史首次引入为 `907ae6f43a0e46424a7c6f595f412d36bd5963e8`（2026-03-10，新建ThermalDistributed.jl），快照367–368行已有同式，相邻只有“各层热源”“加权求和”，无专用推导。
- 所有本地引用中另有更早 `4a8d62def5c7d4007f9770c71900dba96c722470`（2025-11-17），但不是当前HEAD祖先。其ThermalDistributed.jl快照406–407行为电极I²t/(3sigma_eff)，415–416行为金属I²/(3sigma_cc)；并列存在不能证明作者复制动机，也不能补足金属物理依据。
- 本地upstream/main=`352c48e9c91c3c7f0c8ebdf06d8068aa0aa066ac`的Thermal.jl无PCC/NCC热项；SPM/SPMe分支L12令Q_ohm=0，P2D分支L35–46积分电极/电解液场。因此不能将集流体1/3归因于该upstream实现。证据来自本地Git，不冒称重新联网取得最新上游。
- 主代理本会话已核旧[热模型手册](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/md-raw/05_热模型_二维分布式.md>)：L78称1/3源于线性电势下有限元积分；L104–128先自行推出I²L/(σA)后直接加1/3；L150–151列出金属公式。该解释错误：线性φ在常σ下给出恒定j及j²/σ，FEM本身不产生材料热源的1/3。旧[热模型对照](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/md-raw/对照/05_热模型对照.md>) L54–55只核对源码一致，不能替代物理推导。此处复用主代理已核精确行号，不重新读取手册；只读原件保留，不在本轮改写生成/归档底稿。

以上Git命令与源码核对已在本会话完成，本轮文书保存复用其证据，不重新审计源码或重跑已有仿真。

### 2. 可采用的解析闭合与单位

局部平板恒截面、准稳态、金属无体反应且忽略面内散度时，电荷守恒为∂n j_n=0。再取常σ，有：

    j_n = I_b / A_perp                             # A/m²，真实支路电流/法向有效面积
    phi(n) = phi(0) - j_n*n/sigma                   # V，n沿规定电流方向
    R_cc = ell_cc / (sigma*A_perp)                 # Ω，sigma单位S/m
    ΔV_cc = I_b*R_cc                               # V，有符号耗散压降
    P_cc = I_b*ΔV_cc = I_b²*R_cc >= 0               # W
    Q_cc,path = j_n²/sigma                         # W/m³，有效路径内均匀体热
    r_cc,e = I_typ*beta_e*R_cc,e/scale.phi          # 无量纲，R_cc,e按已定两极路径合计

如果σ随n变，R_cc=∫dn/(sigma(n)*A_perp)，φ一般不线性。均匀φ是零法向电流或理想高电导/可忽略压降近似，不能由“薄箔”严格推出。当前并联端口等压与总流守恒不指定ell_cc/A_perp，更不决定全厚或半厚。

电极I²/(3sigma_eff)与金属项分开：在均匀体反应、固相电流沿电极厚度线性变化的条件下，层平均平方积分给出1/3。该依据不适用于无反应且恒穿厚电流的金属；本批保留电极已有1/3，不能全局搜索替换。

双面涂层向同一箔向内集流并转向极耳时，完整无内部汇金属不满足上述“忽略面内散度且恒j_n”的全厚解。可以作局部等效路径/理想汇流面选择，但必须显式注明边界和代表面积，不能直接各面串全厚或默认半厚；这并不要求本期新增沿箔网络。

### 3. 后续合同与未闭环几何

- F3/F4明确ell_cc、A_perp、双面到理想母线的端口等效，以及有效路径体积A_perp*ell_cc和真实金属热层体积的关系。A_perp不是热截面面积A_th，也不是沿箔截面积tH；A0=beta*A_cell也不能未经映射就宣布等于真实单面导流面积。当前记录不能唯一选择，已登记CC-01疑义，闭环前不实施相关金属源码批次。
- 电流继续唯一使用I_b=I_typ*beta*q。接触rho_contact/A与金属ell/(sigma*A_perp)分开，接触D不改变金属bulk sigma；contact OFF仅消去contact，metal修正仍属于基础物理。
- V0保持原基础SPMe含适用应力修正的定义，不含新metal/contact；C5保持原基础体内项。分流、导数及CallModel一致性共同消费V0−ΔV_cc−ΔV_contact=Vc，不把金属项隐藏进contact或BV过电势。局部Dstar=1时q=0，两类局部耗散均0，保持原零源扩散及断路/有效性合同。
- 原计划§5“箔热只改q²”已撤换：按闭环后的几何替换/一致映射原Q_cc。若选将功率均匀分配到指定体积，须说明为何该热体积适用并核对Q4积分；不能仅删1/3继续沿原fks而未经功率核对就称修复。旧Q_cc与新P_cc不能重复相加，金属热、接触体热与极耳边界热各记一次。
- F9分列V0、ΔV_cc、ΔV_contact、端电压、P_cc/P_contact及体热和单位，明确原分侧q_pcc/q_ncc与新增合计字段关系。F5–F8仍共用真实状态/时间层，不添加独立历史或电势求解器。

### 4. 验收与基线适用性增补

G5扩充独立恒j/常σ解析φ、j²/σ、充放电符号及P_cc=I_bΔV_cc；真实Q4积分分别还原两类新增耗散，检查两极路径组合、ell/A_perp及有效路径/热层体积因子；R_cc→0回原基础电压，保留电极1/3回归。与既有逐极库存、接触热和G1–G7协调，只为这些具体未覆盖行为补检查，不新建测试框架。

F1的49项一致性和3006e08原OFF精确参考均是修正前证据，历史结论保留。金属基础物理改变即使contact OFF也可改变温度及电压等输出，因此原OFF不再自动成为修正后逐指标应相同的物理目标；不能强迫复制旧错误热，也不能自动重冻或放宽指标。CC-02要求实施前明确同初态的metal单因素reference/candidate、受控差异及解析不变量验收。接触ON/OFF须固定同一metal实现；最终一致候选按固定环境运行一次适用nθ20/60s文字门，原基线保留为定位差异的来源，不重复冻结或在本轮运行。

### 5. 知识库归档指向

本轮[集流体欧姆热纠错笔记](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/notes/2026-11-02-jubat-current-collector-ohmic-heat-correction.md>)及canonical[JuBat二维分布式热模型](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/wiki/concepts/jubat-distributed-thermal-2d.md>)已入库。执行者published只读检查确认：7个目标文件SHA与已评审候选一致，21个新增Markdown链接目标及1个来源路径可达；两篇wiki的verified保留旧值，旧raw原件未改。此处复用主任务交付的局部发布检查结果，不重新核验KB，也不把整篇文档或科学模型标为已验证。后续实施仍以F4闭环合同及真实源码/验收为准，入库不代表科学修正已实现。

## F3代表界面本构裁决与旧面积路线退役（2026-11-02，历史阶段）

### 1. 最新模型选择

用户先确定“无损基准取PCC/NCC各自两侧界面电阻平均、损伤取各极两侧最大值”，随后明确本期不考虑压闭恢复电导，再允许将旧损伤面积折减路线在知识库开发记录标为被接触电阻取代，并清理过时源码依赖。以下是当前合同，优先于上文历史的四面单max、独立R_ref及待定组合表达。

对每热单元e、每极k=p,n及其两面i=1,2：

    A_ki,0 = cohesive_ki.length * param_dim.scale.L * param_dim.cell.width
    R_k0,e = (param_dim.CC_k.rho_contact/A_k1,0 + param_dim.CC_k.rho_contact/A_k2,0)/2
    D_p,e = max(D_P1,e, D_P2,e)
    D_n,e = max(D_N1,e, D_N2,e)
    R_contact,e = R_p0,e/(1-D_p,e) + R_n0,e/(1-D_n,e)  # 两极D均<1
    r_contact,e = beta_e * R_contact,e / param_dim.scale.R_cell

其中CC_p=PCC、CC_n=NCC；length为初始无量纲界面长度，乘L、H得到m²；rho为Ω·m²，R为Ω，r无量纲。R_k0取的是两面电阻算术平均，不是面积平均或真实并联；最后只相加正、负极两个代表界面，不把四面串联。每面D沿用现有固定GP权重平均的不可逆损伤，再分别取同极max，不用D_visc或所有GP最大值。

线性折减的是有效面积A_eff=(1-D_k)A_0，电阻因此按1/(1-D_k)增长。这一代表界面及最大损伤规则是用户选择的均化假设，实验rho值本身不能证明该损伤律或真实网络连通性。任一面完全损伤会令该极max=1，进而将整个代表支路判为开路；先分支处理q=I_b=P_contact=0，不计算0×Inf，不设漏电或上限。完整材料/锂库存、扩散与热容量保留。损伤后压闭不恢复基准电阻或重新导通，本期不添加间隙、压力、开闭状态或复接参数。

### 2. 已核映射、几何与实际消费边界

- [Jellyrollmodel.jl](../../../src/Jellyrollmodel.jl)的固定八层PE/PCC/PE/SP/NE/NCC/NE/SP给出P1=1|2、P2=2|3、N1=5|6、N2=6|7；既有材料标签及host→thermal映射足够分组，不重造配对或网格。初始cohesive.length由节点坐标差计算；参数height沿现有cell.width解释。
- [CzmSolveCommon.jl](../../../src/CzmSolveCommon.jl)已有面GP加权不可逆D，复用其状态含义。构网保证四面数量、唯一性、材料标签及同热父，不在Solve复查。
- 本轮清理前，[SetParams.jl](../../../src/SetParams.jl)只有rho_contact字段/归一化与[Jellyroll.jl](../../../src/parameters/Jellyroll.jl)借用赋值，没有接触求解消费者。[CallModel.jl](../../../src/CallModel.jl)仍将四面max的D_elem交给[Parallelsolution.jl](../../../src/Parallelsolution.jl)的旧A_eff/gamma路径；不能直接把旧map返回值改成(D_p,D_n)交给旧消费者。
- 最新授权允许独立退役旧面积路径。固定beta后现有I_e在数值上即完整材料电流q=I_b/(I_typ beta)，无需为本次清理同时做全链改名。保留有实际诊断/局部用途的公开损伤map及真实CZM数据；新两极R/D计算仍随F6/F7的残量、导数、热和开路消费接入，不提前新增孤立helper或缓存。
- 参数数值继续由操作人员保证，不恢复NormaliseParam/SetCase有限正值检查。原rho单位转换保持，不增加Cell字段或独立R_ref。金属穿厚路径CC-01及其验收CC-02仍独立待闭环，本轮不实施金属修改。

### 3. 必须随合同更新的下游事项

- 新几何不保证R_contact,0,e∝1/beta_e，故r=beta R/R_cell中的beta不能按旧R_ref式抵消。同态同损伤也不一般推出I_b=beta I_app；G1仅对满足beta_e R0_e=C的明确解析夹具保留该解，一般几何按真实分流检验总流、等压及sum(I_b²R)。D_p=D_n=d仅保证逐支路R(d)=R(0)/(1-d)，不一般保证重新分流后总热同比例增长。
- F8必须保存/比较实际消费的(D_p,D_n)。例如(0.8,0.2)→(0.8,0.5)使R改变而四面总max不变；同极非控制面增长且两个极max都不变则不触发接触变化刷新。无需压闭状态缓存。
- F9分别输出positive/negative contact damage used，电导为1/R_contact、开路为0；保留实际装配时间层，不用随后机械更新覆盖。热仍按总P_contact=I_b²R_contact只装配一次；不增加两面/两极重复因子。
- task_plan已据此同步§1–7、F2–F10和G1/G2/G3/G6及PyBaMM有限对照条件。Theory05/06/08的旧表达待后续交付同步，当前文书定稿不代表源码模型已接通或经过实验验证。

源码退役、知识库发布及静态差异核对的实际结果另见progress最新记录。测试/基线仍延期，不将旧F1身份核对扩大为本候选验收。

## 接触、整厚金属及近断路集成候选（2026-11-03，C1筛选修订前批次）

用户同意后已形成F2–F9一致源码候选；本节更新上文历史“未接通/几何待定”状态。工作区仍为本任务D盘OneDrive克隆，分支codex/src-physics-modularization、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加未提交差异。以下为源码与静态审阅事实，不是运行、收敛或科学验收结果。

### 方程、数据来源与生产算子

| 物理量/合同 | 表达及单位 | 生产位置与独立验收判据 |
|---|---|---|
| 固定完整材料电流 | β=areas/sum(areas)，I_b=I_typ β q [A]；内部I_e保留原名、语义为q | Parallelsolution总流；CallModel传每个SPMe；颗粒/液相源及BV使用同q；G5按两极各自材料体积/浓度积分验库存，不用soc_n+soc_p代替 |
| 两极接触基准及损伤 | A_ki=初始length×L×H [m²]，R_k0=mean_i(ρ_k/A_ki) [Ω]；D_k=max_i(既有GP加权不可逆D_i) | CallModel.map_czm_damage_to_thermal返回(;Rp0,Rn0,Dp,Dn)，沿真实host→thermal映射；构网合同不在Solve重复检查 |
| 独立金属路径 | R_cc,k=mean_i(t_k/(σ_k A_ki)) [Ω]，t为整层厚度、A不随D变 | Jellyrollmodel.setup_thermal2D_mesh从实际Q4径向边和既有层偏移产生平均倒面积缓存；CallModel.electrical_resistance_data供ON/OFF真实消费者；G5独立整厚解析R及P=IΔV |
| 接触端口 | f_k=1−D_k；g=f_p f_n/(Rp0 f_n+Rn0 f_p) [S]；gtilde=R_cell g/β | Parallelsolution在精确开路分支之后评价q−gtilde(V0*−r_cc q−V*)；同号尺度Schur及下降线搜索；最终仍核真实电压/总流残差，G1–G4检验 |
| 电压响应 | V_terminal=V0−I_b R_cc−ΔV_contact；r_cc=βR_cc/R_cell | SPMe/branch_voltage保持基础V0；CallModel同一时间层减两类压降后与母线比较；不改C5、BV或原C1电压允许集政策 |
| 金属体热 | P_cc,k=I_b²R_cc,k [W]，在完整对应金属层体积均布 | ThermalDistributed替换旧金属1/3项，保留电极固/液相1/3；经既有层权重和FEM尺度后，Q4积分分别恢复两极P_cc |
| 接触体热 | P_contact=I_b ΔV_contact [W]；q_contact*=P_contact/(areas L²H scale.q) | ThermalDistributed在既有FEM尺度转换后加一次；(P_ref H/L)Σareas q_contact*=ΣP_contact，不另乘损伤/β/层权重 |

### 初边值、时间层与事务

既有浓度、温度、机械接受态和跨周期继承不重建；电流仍沿既有相位局部Current及充/放/静置符号，热/力边界不在本批改变。contact_resistance_enabled控制接触消费，czm.enabled控制机械推进；可消费明确提供的真实冻结损伤，缺网格/状态必须失败，不要求为接触额外开启机械推进。

| 工况/时间层 | 候选行为与来源 | 验证边界 |
|---|---|---|
| 任一极D=1 | 对应整支路q/I_b/P_cc/P_contact=0；全部材料与零外通量扩散保留 | G3检查部分/全部断路；非物理的0×Inf不进入方程 |
| 全断路非零总流 | 显式无解失败，不推进候选化学/热 | 生产失败事务待运行验证 |
| 全断路零总流 | 零外流扩散；母线电压NaN且valid=false，C1平均只为诊断 | 无定义电压只作观测，不参与物理功率；部分连接及异质静置沿真实分流 |
| 左端装配缓存 | 与K/F同次产生的Dp/Dn及I_b/Pcc/Pcontact；非BE且接受损伤pair变化时用accepted.y/mech、局部t_start刷新 | 不用旧history反推刷新后的源；成功派生刷新可供拒步重试复用 |
| 右端实际消费源 | 使用本次电热装配消费的状态；随后机械新D仅作用下一有效区间 | 输出不被机械右端新D回写，不回改已接受区间 |
| 接受预算 | ΔQ/ΔE=h_used*t0×[(1−θ_used)左源+θ_used右源]，单位C/J；相位初值为0 | 仅成功接受后累计；BE取θ=1，manual稀疏输出仍覆盖全部接受步；拒步/机械失败不累计 |

累计三项为 `thermal2D transferred charge [C]`、`thermal2D collector dissipated energy [J]`、`thermal2D contact dissipated energy [J]`。它们是相位内验收诊断，不进入物理checkpoint，不替代锂库存、隔离锂状态或总能量闭合。现有CycleSolver只积分abs(I)时间求容量，没有I×V能量消费；本批无需另设零流×NaN积分机制。PhaseResult从真实结果历史取得V_start_valid/V_end_valid，非详细摘要仍保留定义状态。

### 实际范围及证据边界

本批新增接线实际修改12份src（包括独立solver执行者的Parallelsolution）、12份必要example消费者和7份既有test调用；tools相对上批退役无新增量。测试文件只作现有接口/字段静态迁移，不新增测试框架或测试结果。Theory04/05/06/07/08与README同步，原Theory11无关修改保留；完整理论单文件窄检索未定位，未伪造同步完成。

执行者完成实际差异审查，`git diff --check -- src example test tools`退出0；独立静态审阅覆盖solver代数/尺度/活动集、几何及热积分表达、输出有效性和时间层。唯一后续必修为F8刷新后左源来源缺口，已补真实源及相位预算并完成定向复审；未再发现必须修改的问题。静态结论不保证任何近断路恒流工况可解，也不证明运行收敛。

未运行Julia、模块加载、构网、测试、仿真或基线；不提交/推送。F10保留G1–G7与相关回归，旧parent逐值物理相等门及旧序列化夹具的源码/模型适用性须先判定。旧3006e08仅定位metal受控变化；新接触ON/OFF固定同一metal，不能删断言、放宽容差或重冻旧参考来宣布通过。当前rho借用值和代表双面均化/最大损伤律仍未完成实验标定。

## C1支路筛选移除裁决（2026-11-03，后续增量）

### 物理依据及授权

当前模型没有各子SPMe独立开关；电子连接支路必须满足同一母线端口方程。令E_e=phi*C1,e，支路端压函数在有效正阻抗/动力学系数下随放电电流严格递减，零流端压为E_e，因此sign(I_b,e)=sign(E_e−V_bus)。当母线在窗口内，总放电下E_e≤v_l的支路应为零流或反向充电；总充电下E_e≥v_h的支路应为零流或反向放电。旧筛选会移除这类均衡电流，强制q=0而不满足端口等压，等价于未建模开关。C1含当前液相浓差及适用应力项，不是局部已满/已空的判定量。

用户已明确授权移除该筛选及相关截止状态/输出，保留真实断路、公共端压截止和局部状态有效性检查；覆盖前批为限定范围而沿用旧C1政策的决定。前批静态审阅结论仅覆盖当时合同，不能据此证明被沿用的旧筛选物理成立。

### 必要清理边界

- Parallelsolution全部电子连接支路进入真实等压/总流方程，active_mask/n_active_elements只表示电子连接；移除CutoffInfo、detect_cutoff_elements及status5电压集合耗尽分支。C1系数及有真实消费者的element OCV零流诊断保留，不新增兼容别名。
- 删除C1专属n_cutoff、cutoff_elements/ocv/type、nearest/margin、inactive_reason、Solve首次/累计截止统计与all_elements_cutoff原因；对应CallModel、Variables、PostProcessing和CyclePostProcess消费者共同清理。
- D_p或D_n精确1的开路、全断路非零流显式失败、全断路零流status4/未定义电压、真实Newton残差及局部电化学合法性门保持；公共端压check_voltage_bounds与Solve窗口/相位终止规则保持。不改变金属/接触本构、热、缓存或接受事务。
- 既有Solve入口仅核端压定义/有限性，没有“有限初始端压越界即失败”门；旧初始化status5失败来自C1筛选。移除后应允许真实CallModel装配，并沿原候选端压规则正常接受终止。测试按该实际合同迁移，不能为保留旧测试结果新增入口政策。

现有test_review_p1_activity中筛空/status5断言已改为连接集、总流/等压、正负反向均衡及公共端压终止/真实发布行为。反向均衡fixture的电压窗口在SetCase前配置，诊断选窗后重新构造case/y，不写冻结运行param。其他失败路径不因本批放宽，旧测试迁移不等于已运行通过；测试和基线仍统一延期。Theory05/07仅同步上述必要表述；其余理论、历史raw及无关差异保持。

本批实际6src+1test，生产改动为Parallelsolution、CallModel、Solve、Variables、PostProcessing、CyclePostProcess；example/tools无新增量。执行者以本批before逐段核对，compute_prefactors/coefficients、branch V/dV、initialize_currents、check_voltage_bounds、Newton/line_search、require_terminal_voltage及CallModel局部有限/电压一致性检查原段保持；实际src/example/test/tools无旧C1截止消费者。被忽略的历史example/output源码快照不作活动调用者改写。独立增量静态审阅无待处理问题；主审发现并修正测试运行期写param，定向复审完成。差异/保留检查证据见[static-review.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/c1_filter_removal/static-review.json>)；静态检查不证明新的夹具、快照或运行截止结果通过。

## PhaseResult端压有效性存储简化（2026-11-03，后续裁决）

用户明确不处理随后F2–F9只读核对提出的旧浓度域/abs问题；本轮仅移除PhaseResult.V_start_valid/V_end_valid。原F9采用两Bool的记录保留历史身份，当前合同改为从已有相位端电压推导。

真实来源链为Solve.require_terminal_voltage→PostProcessing的cell voltage [V]→postprocess_phase_result→PhaseResult.V_start/V_end。出口检查要求：valid为真时电压有限；valid为假时必须同时满足status4、零电流、NaN，其他情况显式失败。因此在相位结果层，isfinite(V)可准确表示定义状态，无需重复保存Bool；这不意味着任意NaN都能被当作合法结果。求解出口、公开cell voltage valid历史和真实断路合同保持。

最小清理包括PhaseResult两字段、默认构造参数、solve_phase赋值及无消费者phase_data键；相位日志和既有CSV有效性列即时推导，列名保持。非detailed剥离solve_result后V_start/V_end仍在，推导不依赖已剥离数据。不增加兼容属性、默认有效性或新的包装函数。此简化不改电流/电压方程、热源、状态接受或局部浓度实现。

实际已修改2份src（CycleSolver/CyclePostProcess）及9份必要example调用者，无test/tools改动。默认PhaseResult的15个字段与15个构造参数匹配；占位对象的电压在成功solve_phase返回前被真实值覆盖，循环日志/CSV不消费未完成占位。执行者窄差异检查及主代理审阅未发现本批遗漏，src/example/test无两个字段的遗留访问，CSV表头中的原列名有意保留。git diff --check通过；未运行Julia、模块加载、测试或基线。本批[增量差异](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/phase_voltage_simplification/incremental.diff>)及before原件保留，状态为已修改、待统一验证。

## 热功率归属ThermalDistributed（2026-11-03，后续局部迁移）

按用户要求，Parallelsolution只负责分流、电压与压降，金属及接触热功率计算移至compute_heat_sources。CallModel既有electrical通过必需关键字传给两处热源调用；热模块复用实际I_branch向量及同次Rcc_p/Rcc_n，以I.*(I.*Rcc)保留原运算顺序，接触ON仅对真实连接支路计算I*已有压降，OFF/断路功率仍为物理零，避免0*NaN。功率有限非负结果门随计算迁移，分流/端压/有效性门不变。

Q_pcc/Q_ncc仍先按完整箔层体积计算W/m³，再按fks分配并除scale.q；接触功率仍按完整母热体积映射，未增加尺度或层权重。热模块写回原两侧金属、合计金属和接触四个功率键；完整CallModel出口之后的Solve初始源、事件刷新及接受预算读取点保持。直接调用solve_branch_currents只承担电流/电压，现有直接调用者不读取热功率；不以预分配零值充当完整装配结果。

本批仅3src（Parallelsolution、CallModel、ThermalDistributed），未新增字段/缓存/helper或改测试/示例。静态差异及生产/消费者核对完成，git diff --check通过；无Julia、模块加载、测试或基线。证据为[本批差异](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/resistive_power_relocation/incremental.diff>)及同目录before，旧批次所记功率计算位置保留历史身份。

## 电阻—压降—热源计算链无量纲化（2026-11-03，后续裁决）

用户明确参与计算的量应无量纲，量纲还原仅在PostProcessing处理。前一批内部Ω/A/V/W及接受步C/J只属于迁移前状态；本批修订不改变界面均化、整厚金属路径、损伤面积律或非线性算法。

已核对SetParams实际合同：rho*=rho/(R_cell*A_cell)，sigma*=sigma/scale.sig，scale.sig=L/(R_cell*A_cell)，厚度及高度除以L。因此复用area_ratio=L*scale.sig*R_cell=L²/A_cell；真实无量纲界面长度乘H/L再乘该比值，得到A/A_cell。rho*/(A/A_cell)及t*/[sigma*(A/A_cell)]分别直接给出接触与金属R/R_cell。cell.area仍为已有归一化参考1，不把它改成空间几何或损伤控制量，也不新增Scale字段。

分流使用I_branch*=beta*q，r_cc=beta*(Rcc_p*+Rcc_n*)；接触g*=R_cell/R_contact、gtilde=g*/beta。电压与压降均除以phi，热模块得到P*=I_branch*ΔV*。热体积V*=areas*(H/L)采用L³尺度；Q_pcc/Q_ncc=P_k*/(V* fks_k)，再按fks分配，q_contact=P_contact*/V*，这些项已在FEM尺度，不能再次除scale.q。原电化学热项按area_ratio转FEM，Q_EL同样在无量纲功率与体积之间换算，不绕行W。

Solve实际左右源和相位累计均用无量纲电流、功率、时间，保留接受/拒步及事件刷新来源。PostProcessing以I_typ、phi、P_ref、1/R_cell、I_typ*t0、P_ref*t0还原对应公共结果，键名与物理单位保持。element OCV原raw实际为V却位于“无量纲直传”列表；本批改为内部无量纲、后处理乘phi，公开值保持。无消费者的common voltage V物理影子删除。外部电压窗口仍为物理输入，在Solve入口归一化；未定义端压与数值失败的出口区分保持。

以上为尺度推导与调用合同，数值等价性、收敛及物理验收仍待F10统一验证。实际改动和静态审阅结果在progress记录。

## 首次执行验证与库存失败（2026-11-03）

用户后续授权运行验证。实际环境Julia1.11.2、单Julia线程/BLAS1、GKSwstype100；源码为HEAD 2d469b3加本批既存dirty。activity 75/75、case_c 92/92、options78 12/12均退出0。新增contact_current_inventory调用真实几何、GP聚合、CallModel/Newton、Q4热装配和短Solve；482通过、336失败，退出1。细分统计及日志见progress文末；不能将部分通过记为F10完成。

库存失败不是后处理A/C/J漏乘尺度：电流/电压/功率关系、实际接受步物理秒积分及C/J输出对应门通过。库存独立预期从初始y和真实final_state.y取浓度，以分段线性FE的解析r²积分求N；避免把装配左化学/接受右温度混合的history列冒充完整接受态。诊断直接积分Δc仍有约5.85e-7的偏差，故不能简单归因N1-N0相减消差。

发现既有四点高斯规则常数错误：SetMesh.jl:488–489外节点为±0.861134311594053，Legendre多项式P4=(35x⁴−30x²+3)/8的解析外根为±sqrt((15+2sqrt(30))/35)=±0.86113631159405257。当前节点/权重对x²给出0.66666427026594344，而精确积分为2/3；4点规则本应对该多项式精确。当前质量矩阵所用r²积分与解析体积在同一归一化质量尺度下存在系统差：NE为211.41476057713118对211.41477245137756，PE为284.60996050101949对284.60997648632156。由此破坏离散质量测度与物理库存的对应，不能通过放宽新库存判据消除问题。

两极均有此测度误差；336个失败恰为两个载荷方向的168个正极支路，负极较大初始库存对应的绝对浮点门未触发。Git blame定位常数自08fe276导入已有，本轮未改SetMesh。生产F常数、ts_n/p、t0、首步BE与θ的来源核对未发现相互不一致；当前没有用改积分阶次/物理开关来隐藏失败。原节点未修改，最终60s未启动；通用GSweight修正须明确影响范围后另作小批次验证，不改写此前基线。

G6真实损伤事件仍缺稳定入口：现有options78非零损伤由外力维持开口，生产力学路径F_ext=0，搬入初态只能验证继承，不能保证新的增长或断路。快照有真实GP史，但没有已证实的事件就不能声称验证了左缓存刷新、全局max不变事件或断路后预算。未新增observer、注入钩子或求解器替换；F10继续未验收。

## 用户授权修复四点规则（2026-11-03，库存失败已消除）

仅将SetMesh的两个外节点改为±0.861136311594053。新增独立多项式矩门直接调用真实GSweight，修前54/72通过、18失败；修后同一专项890/890通过（原818项加72矩检验），原336个正极库存断言恢复。原库存解析积分、4096eps容差、rtol=0、短程参数及物理开关均未修改，因此不是通过放宽门槛或更换积分阶次隐藏问题。修前失败文件、日志和独立诊断均保留，具体命令/源码身份/退出码见progress最新节。

此修复影响GSweight四点规则的实际消费者，包括默认gsorder4的颗粒/电解液装配和Q4四点积分；COH2D4的NCweight是独立规则，没有被修改。此前179项回归因化学网格用默认4点而需重跑；60s入口显式2点，此两常数对该入口无直接积分变化，但它仍需作为整批接触/金属候选的最终文字运行。独立评审确认仅两数字及必要测试增量，未改模型参数或其他生产逻辑。

修复后activity75/75、case_c92/92、options78 12/12已重跑通过，连同接触专项890项，本轮1069个断言均通过。最终唯一一次nθ20/60s实际运行退出0并通过终点/time_limit断言，49份源码/依赖/入口运行前后身份一致；原3006e08文字参考21/21按保存精度一致，未改字段、打印精度、阈值或冻结来源。记录见progress最新节。该结果补齐本次缺陷修复和适用回归证据，不能外推为未跑的接触动态损伤事件G6或全轨迹/所有物理工况验收。

## 端口压降开关修订（2026-11-03，覆盖此前OFF保留金属压降约定）

用户明确要求多SPMe仅在contact_resistance_enabled开启时扣除接触及集流体压降，关闭时恢复原SPMe端电压公式；随后明确选择“保留当前I²R集流体热，仅切换电压公式”。故ON满足Vc=V0−ΔV_cc−ΔV_contact，OFF满足Vc=V0；两种模式仍由真实支路电流及真实Rcc计算P_cc=I_b²Rcc。OFF的collector voltage drop输出表示端口实际采用量0，不能再据该输出要求P_cc=I_bΔV_cc，也不能把ON/OFF电压差全部归为接触贡献。这是明确的模型开关约定，不是全端口电热闭合模型。

最小源码改动位于Parallelsolution：保留已有真实Rcc及结果校验，OFF将独立派生的r_collector置零；最终collector_drop复用r_collector*q。Newton残量、导数、初值、末次端压检查及CallModel实际SPMe核对因此共用同一模式；CallModel/电阻几何/ThermalDistributed无需增加分支或更改热功率。必需状态和未收敛错误、无量纲链、C1政策、Gauss修复、预算与容差不变。

原专项中OFF的高电导率极限夹具替换为普通有限电导率的正负流工况，检查逐支路端压精确等于V0、collector采用量为零、公共等压成立及真实非零I²R热的Q4积分。完整专项903/903通过（原890项净增13项）；开启模式已有两压降、功率、库存及接受步预算检查仍通过。当前源码身份及后续回归/60s范围见progress本轮记录；G6等原未覆盖子项不因此完成。

本轮最终activity75/75、case_c92/92通过；本次候选唯一60s运行/身份/比较均退出0，3006e08原文字指标21/21一致且未重冻，49个运行输入文件身份稳定。该证据覆盖本次OFF电压公式切换及适用回归，不把打印精度下相同扩大为逐值轨迹相同或完整接触事件验收。
