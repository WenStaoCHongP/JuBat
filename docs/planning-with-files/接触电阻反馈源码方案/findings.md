# 当前源码证据与修改落点

2026-11-02，只读核查；身份为 codex/src-physics-modularization、64e882bc4097cfdb7910eef3c91b589baa936c7c + 当时 dirty。未运行 Julia，行号是本轮定位线索。

| 文件/函数位置 | 已核现状 | 对应方案任务 |
|---|---|---|
| src/SetParams.jl:129–157、314、454–471 | Cell无电子接触R；已有scale.R_cell=phi/I_typ；cell.area归一后为1 | R_ref放Cell并按既有尺度归一，不改面积 |
| src/Option.jl:42；SetCase.jl:1–8 | 旧area_loss_enabled；SetCase先归一后建电化学网格 | 新接触开关、必填正参数校验、旧配置明确迁移 |
| src/CallModel.jl:11–27、83–99 | 面D映射max，缺反馈源/状态已有显式失败；每次分流初值nothing | 改接触消费，不扩建电流warm-start |
| src/CzmSolveCommon.jl:190–206 | D与D_visc各自按固定GP权重平均 | 复用不可逆D，保留本构 |
| src/Jellyrollmodel.jl:create_czm_mesh（约638–755） | 四面邻接与thermal_elem_map构造；未见逐热单元四面覆盖门 | 接触入口集中核对2PE_PCC+2NE_NCC |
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
