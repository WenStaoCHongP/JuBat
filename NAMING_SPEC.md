# JuBat 函数、变量与物理参数命名规格

## 1. 适用范围与依据

以本地 `main` 的 `352c48e9c91c3c7f0c8ebdf06d8068aa0aa066ac` 为参照。核对时 `origin/main` 位于 `ab8530b`，两者的 `src` 和 `example` 目录树分别相同。下表中的源码位置均指该版 `main`，可用 `git show 352c48e:src/Mechanical.jl` 等命令复核。按行首长式声明统计，主分支 `src/**/*.jl` 有 48 处函数和 13 处类型定义。短式函数、闭包和变量不计入这两个数。

| 对象 | 主分支中的实际写法 | 来源 |
|---|---|---|
| 模型、流程入口 | `SPMe`、`sP2D`、`Solve`、`CallModel`、`SetCase`、`NormaliseParam` | `SPMe.jl:1`、`sP2D.jl:1`、`Solve.jl:1,103`、`SetCase.jl:1`、`SetParams.jl:233` |
| 同族子过程 | `SPMe_BC`、`SPMe_variables`、`P2D_mass_BC`、`P2D_charge_BC` | `SPMe.jl:38,63`、`P2D.jl:49,76` |
| 原位写入 | `RecordMatrix!`、`Variable_update!` | `Solve.jl:126`、`Variables.jl:97` |
| 类型、材料与区域 | `Case`、`CurrentCollector`、`Params`，字段为 `NE`、`PE`、`SP`、`EL`、`NCC`、`PCC`、`cell`、`tab`、`binder`、`scale` | `SetCase.jl:101`、`SetParams.jl:37–172` |
| 物理参数与选项 | `cs_max`、`theta_0`、`Ds`、`E`、`sig`、`dUdT`，配置有 `Current`、`dtType`、`outputType` | `SetParams.jl:37–68`、`Option.jl:3–28` |
| 状态和装配量 | `y_old`、`y_new`、`M_old`、`K_new`、`F_new`、`dt_min`、`t_end` | `Solve.jl:1–60` |
| 颗粒与电热量 | `stress_theta_n_surf`、`hydrostatic_stress_p`、`I_app`、`V_cell`、`j_n`、`j0_n_gs`、`eta_p`、`T`、`Q_rxn` | `Mechanical.jl:1–65`、`SPMe.jl:63–107`、`Thermal.jl:1–30` |
| 物理场和输出 | `variables["cell voltage"]` 在输出边界换算为 `result["cell voltage [V]"]` | `Variables.jl:1–96`、`PostProcessing.jl:1–17` |

## 2. 函数、参数与数据处理

1. 模型和公共入口沿用既有拼写、词序、大小写和缩写。同一模型新增的变量提取或边界过程参照同族的 `_variables`、`_BC`。已有的 `phie_fit`、`Variable_update!` 等有独立拼写，不能从主分支推断出全库唯一的大小写规则。
2. 内部过程用明确的动作和物理对象命名，同一组过程沿用同一词干。以修改传入对象为目的的新过程使用 `!`。原有公开函数、关键字、结构体字段和配置选项保持其调用约定。对同名的多个分派按签名核实。
3. 沿用 `case`、`opt`、`mesh`、`param_dim`、`param`、`scale` 的职责。`case.param_dim` 保存量纲参数，`case.param` 提供归一化计算所用参数。由实际参数源取值，按既有尺度在边界换算。名称整理不能移动换算、替换公式或改变数组顺序、物理开关及接受态。
4. 同一物理量直接使用统一词干。优先沿用 `main` 中同一作用域的明确名称。主分支也有 `c_n` 和 `cs_n` 两种写法，先看它们指向的字典键和采样位置。短符号如 `T`、`E`、`t` 在含义明确的公式中可以保留。避免将一个物理量转交给只剩方向、序号或泛称的局部变量。
5. 对量名的限制词保持一致。负、正极用 `_n`、`_p`，材料域用 `NE`、`PE` 等，表面、中心、高斯点、平均值用 `_surf`、`_center`、`_gs`、`_av` 或同一模型已定义的专用限定词。已有 `csn_gs`、`csp_gs` 等成对缩写须成对核对。相邻过程应能看出同一量从哪里来、何时更新、在哪一层有量纲。
6. 结果字典键、CSV 表头、单位、顺序、既有快照和绘图读取接口分别按公开契约核对。内部改名须覆盖定义、调用、解构、命名元组、字段读取、测试和示例。公开表示与内部名称的映射只在相应边界表达，不增加双写、同义键或缺值兜底。

## 3. 物理变量的判定与二维应力补充

认定同一量之前，核对其来源、对象和极性、坐标系及分量、空间位置和离散方式、时间层、单位与归一化尺度、标量或数组含义。直接传递、取索引、换单位时保持同一物理词干，用限定词表明变化。两个量若仅数值巧合或符号相似，应分别保留。

| 场景 | 处理规则 |
|---|---|
| 二维实体应力 | 按本分支的明确要求，用 `sigma_xx`、`sigma_yy`、`sigma_xy`，有面外正应力时用 `sigma_zz`。局部量、参数和内部返回字段均保留 `sigma_`。禁止以裸 `xx`、`yy`、`xy`、`zz` 指代应力。主分支只有颗粒应力，二维命名是本规格的补充。 |
| 投影与等效量 | 径向、周向、剪切和 von Mises 应力保留各自的物理标识。集流箔周向应力保留拉压符号。颗粒表面切向应力、实体周向应力、界面牵引和接触压力不能互换。坐标、应变和几何积中相同的方向字母须按各自含义判断。 |
| 电化学和热学 | 外加电流、支路电流、界面电流密度、交换电流密度分别命名。固相与液相浓度、表面与体平均浓度、化学计量比与 SOC 分开。总热功率、体积热源和热通量保留各自尺度。 |
| 计算状态和时间 | 旧步、试步、当前装配和已接受状态保留时间层。全局时间、圈内时间、相位时间、请求时间和实际步长各有独立含义。配置中的秒与求解器归一化时间按原边界换算。 |

## 4. 分支用名与接口对照

下表按计算对象选择名称。沿用字段的理由写在对应位置。只读一行赋值可能看不出物理差别，核对时应沿右列追到原始量。

| 对象 | 分支计算中的统一写法 | 边界与核对位置 |
|---|---|---|
| 颗粒力学入口 | `Mechanical(case, variables)`，内部调用 `Calstressdisp` | `main:src/Mechanical.jl` 定义为 `Mechanical`，但主分支的 `SPM`、`SPMe`、`P2D` 等调用写作 `Mechanicaloutput`。本分支以定义为准，所有调用取同一拼写。 |
| 实体面内应力 | `sigma_xx`、`sigma_yy`、`sigma_xy`，按此顺序恢复、解构和输出。试应力用 `sigma_trial`，屈服强度用 `sigma_y` | [塑性更新](src/CzmPlasticity.jl) 与[应力恢复](src/Mechanical.jl)。平面应力迭代中前三个未知量是面内直角坐标分量。有限变形中的第二类 Piola–Kirchhoff 应力 `S` 与 Cauchy 应力 `sigma` 需保留变换关系。 |
| 等效应力与塑性 | `sigma_vm` 为单元量，`sigma_vm_gp` 为高斯点值，`sigma_vm_max_gp`、`kappa_max_gp` 为高斯点最大值 | [结果输出](src/Results.jl) 中 `sigma_vm_max_Pa` 对单元恢复值取最大并换算到 Pa。它与高斯点最大值的统计对象不同。集流体周向应力按单元中心的极坐标周向单位向量 `e_theta = (-y, x) / hypot(x, y)` 作有符号投影。沿螺旋箔长的切向应力还需要螺旋倾角，两者见[几何与运动学 §1.1](Theory/02_几何与运动学.md)。 |
| 界面 | 内聚开度 `δ_n`、`δ_t`，接触间隙 `gap`、切向相对位移 `tangential_displacement` | [内聚装配](src/CohesiveAssembly.jl) 和[隔膜接触](src/SeparatorContact.jl) 分开。`:slip` 表示接触状态，切向相对位移也可在黏着阶段变化。 |
| 固相与液相 | `cs_n`、`cs_p` 为颗粒场，`csn_surf`、`csp_surf` 为表面值。`ce_n_av`、`ce_p_av` 为负、正极内液相浓度的层平均值 | [SPMe](src/SPMe.jl) 与[分流模型](src/Parallelsolution.jl) 均对 `ce_n_gs`、`ce_p_gs` 积分并除以极片厚度。交换电流密度的层平均量用 `j0_n_av`、`j0_p_av`。 |
| 化学计量比与 SOC | `theta_n_vol`、`theta_p_vol` 为颗粒体平均化学计量比，`Δtheta_n`、`Δtheta_p` 为相对初值的增量。`soc_n`、`soc_p` 只表示按端点换算后的电极 SOC | [逐单元装配](src/CallModel.jl)、[结果字典](src/PostProcessing.jl)、[力学输入](src/CouplingState.jl) 以及 [CSV](src/Results.jl) 按第 5 节共享定义。 |
| 外加与支路电流 | 有量纲外加电流 `I_app_A`。以 `I1C` 归一时用 `I_app_1C`，分流方程的总电流 `I_total` 用 `I_typ` 归一。单颗粒模型沿用 `I_app` | [电流入口](src/CallModel.jl) 与[分流方程](src/Parallelsolution.jl)。即使当前 [参数初始化](src/SetParams.jl) 令两种尺度相等，仍保留各自来源。`I_e` 是按完整材料折算的局部电流，实际支路电流为 `I_branch = area_fraction .* I_e`。 |
| 电压 | `V_electrochemical` 表示扣除集流体与接触压降前的局部电压，`V_branch_terminal` 为扣除后的支路端压，`V_cell` 为公共端压 | [求解器](src/Solve.jl) 的 `V_cell_init`、`V_cell_assembled`、`V_cell_right`、`V_cell_accepted` 表示初态、装配态、右端与已接受态。等压残差保留不同电压的独立来源。 |
| 发热与累积量 | `q_electrochemical`、`q_collector`、`q_contact` 分项保留。功率用 `P_collector`、`P_contact`，积分耗散能用 `E_collector`、`E_contact`，支路转移电荷用 `Q_branch` | [分布式热模型](src/ThermalDistributed.jl) 按原体积和面积比例装配，箔面集流热 `q_foil` 单独计算。输出边界用 `_W_m3`、`_J`、`_C` 标明量纲。 |
| 时间与温度 | 求解器归一化步长用 `dt_used`，力学步长用 `mechanical_dt_s`。圈、相位时间原点用 `cycle_origin_s`、`phase_origin_s`。环境温度区分 `T_amb_nd` 与 `T_amb_K` | [求解器](src/Solve.jl)、[循环统计](src/CyclePostProcess.jl) 和[结果输出](src/Results.jl) 以实际接受时间为准，快照保留请求时刻和入选时刻。 |

直接使用内部接口的脚本需同步迁移。原 `JuBat.Mechanicaloutput` 改用 `JuBat.Mechanical`。应力命名元组的 `.xx`、`.yy`、`.xy`、`.vonMises` 分别改用 `.sigma_xx`、`.sigma_yy`、`.sigma_xy`、`.sigma_vm`，原 `.maxVonMises`、`.maxKappa` 分别改用 `.sigma_vm_max_gp`、`.kappa_max_gp`。表头和结果键的变更见第 5、6 节。

## 5. 逐单元化学计量比和电极 SOC

内部字典和结果字典都用完整键。在计算中取出对应量后，直接用末尾的物理名称。下表中 `n` 是负极，`p` 是正极。两极独立使用本极参数，所有值均为无量纲分数。

| 字典键 | 计算变量 | 定义与用途 |
|---|---|---|
| `thermal2D element theta_n_vol`、`thermal2D element theta_p_vol` | `theta_n_vol`、`theta_p_vol` | 颗粒内 `c_s / c_s,max` 的球体积平均，沿用 `particle_volume_average`。作为化学膨胀输入，也用于换算电极 SOC。 |
| `thermal2D element soc_n`、`thermal2D element soc_p` | `soc_n`、`soc_p` | 对各自电极取 `(theta_vol - theta_0) / (theta_100 - theta_0)`。采用有符号分母，正极通常为负。不得取绝对值或裁剪到 [0, 1]。 |
| `thermal2D element theta_n_nodeavg`、`thermal2D element theta_p_nodeavg` | `theta_n_nodeavg`、`theta_p_nodeavg` | 颗粒径向离散节点的算术平均值，仅在完整输出中保留作诊断。 |

完整装配与按需选取 `:electrochemistry` 时，两条路径由同一换算定义产生体平均量和 SOC。完整输出继续保存六个独立场。按需输出未选择电化学场时，不为它们分配额外的历史矩阵。CSV 保留 `theta_n_volume_mean`、`theta_p_volume_mean`、`SOC_n`、`SOC_p` 等原列，以对应字典值直接输出，避免二次换算。

力学过程只从 `theta_n_vol`、`theta_p_vol` 减去各极归一化初始浓度 `cs0`。内部按材料映射的增量使用 `Δtheta_n_czm`、`Δtheta_p_czm`。导出的 `MechanicalLoad` 构造参数及字段 `Δsoc_n`、`Δsoc_p` 和既有快照 `Δsn`、`Δsp` 仍按原契约传递化学计量比增量，不接收端点归一后的 SOC 增量。

[显式逐单元 SOC 初始化](src/Initialisation.jl) 使用每个电极自己的 `theta_0 + soc_e * (theta_100 - theta_0)` 写入归一化浓度。按 [SetParams.jl](src/SetParams.jl) 的同一关系，用有量纲初值时再乘本极 `cs_max`。未指定分布时沿用原来的均匀初态或显式状态。各电极的局部换算值不等同于整电芯可用容量或剩余电量。定义和适用范围见[电化学源 §4.4](Theory/05_电化学源.md)和[本征应变 §2.2](Theory/03_本构理论.md)。

**旧结果迁移**　旧版 `thermal2D element soc_n` 和 `thermal2D element soc_n_vol` 曾保存同一负极体平均化学计量比，正极同理。读取旧文件时须按生成版本识别。新版删除带 `soc_…_vol` 与 `soc_…_nodeavg` 的旧键，使用上表的 `theta` 键。相同拼写的 `thermal2D element soc_n`、`thermal2D element soc_p` 现已改变语义，不提供旧值回退或同义别名。向 `thermal_diffusion_stress_2D` 手工组装输入时，两极都要提供体平均化学计量比键。

## 6. 电热与力学结果键、CSV 表头迁移

名称以生产者实际计算的量为准。分支实现、示例和验证器都使用新名。已经落盘的历史数据保持原文件，读取不同版本时，只有物理定义、单位和统计对象相同的列才能在文件入口处按表头对应。

### 6.1 结果字典

| 原内部键 | 新内部键 | 新结果键与定义 |
|---|---|---|
| `thermal2D branch current ratio` | `thermal2D element normalized full-material current` | 结果键同内部。对应 `I_e`，满足 `I_branch_A[e] = I_typ * area_fraction[e] * I_e[e]`，静置时仍允许非零局部电流。不能把它当作支路电流占电芯总电流的比例。 |
| `thermal2D element OCV` | `thermal2D element zero-current voltage` | `thermal2D element zero-current voltage [V]`。保持当前浓度场、温度及已启用的颗粒应力项，将该局部支路的电流设为零得到 `C1`，输出乘 `scale.phi`。它与平衡开路电压、外电流为零时的公共端压、各支路的全局算术平均诊断值分别定义。 |
| `thermal2D q_sp` | `thermal2D q_ohm_e_sp` | `thermal2D Q_ohm_e_SP [W/m3]`，隔膜中电解液欧姆发热对热单元的贡献。 |
| `thermal2D q_el` | `thermal2D q_conc_el` | `thermal2D Q_conc_EL [W/m3]`，由电解液浓差电压产生的带符号功率折算为体积热源。它既不包含电解液全部热源，也不代表固相颗粒混合热。 |

### 6.2 CSV 表头

| 文件或输出 | 原列名 | 新列名与物理含义 |
|---|---|---|
| `element_currents.csv`、`cloud_current.csv` | `q_e` | `normalized_full_material_current`，见第 6.1 节，量纲为一 |
| `cycle_summary.csv` | `coulombic_efficiency`、`soh` | `coulombic_efficiency_pct` 表示百分数，`soh_fraction` 表示相对于首圈放电容量的比值 |
| `voltage.csv` | `voltage_V`、`voltage_valid` | `assembled_voltage_V`、`assembled_voltage_valid`，实际步内装配的电压及有效标志 |
| 极耳充放电历史 | `voltage_V` | `accepted_terminal_voltage_V`，采用接受态重新计算的端压。保留的 `assembled_voltage_V` 记录推进该步使用的装配端压 |
| 极耳 `electrochemistry.csv` | `negative_reference_current_A` | `negative_equipotential_return_current_A`，等势回流假设下等于支路电流的相反数，其他情况留空 |
| `heat_sources.csv` | `q_sp_W_m3`、`q_el_W_m3` | `q_ohm_e_sp_W_m3`、`q_conc_el_W_m3`，对应第 6.1 节两种不同机制 |
| `mechanical_steps.csv`、极耳充放电历史 | `bulk_max_von_Mises_Pa` | `bulk_element_max_von_Mises_Pa`，取报告的单元等效应力最大值，不能据此推算高斯点最大值 |
| `tab_case_matrix.csv` | `pcc_D_gt0`、`ncc_D_gt0` | `pcc_count_D_gt_1e_minus_8`、`ncc_count_D_gt_1e_minus_8`，按各界面损伤严格大于 `1e-8` 计数。极耳历史中的受损单元计数另按 `D > 0` 统计 |

时间戳是所选接受步的实际时刻。按需输出的电化学量来自推进该步的装配，温度和力学量来自已接受状态。极耳回调则在接受态取得颗粒浓度及其 SOC，并单独标记用于该步装配的电流、电压和热源。在比较变化迅速的物理场时须同时检查时间戳和取值状态。

## 7. 分支核查与验收

先清点当前工作树的生产代码、示例、工具和测试，包括新增未跟踪的 Julia 文件，排除输出、备份、历史探针和外部依赖。按函数、形参、局部绑定、类型字段、命名元组和输出键查找异名。对命中项追踪定义与消费者，区分可统一的同量、需保留的不同量和公开接口。

本次变更须记录改名前后对照、保留理由与扫描范围。验收时复扫原异名，核对调用链和实际结果，包括力学分量、周向投影、求解与 CSV 输出。第 5 节的显式逐单元 SOC 初始化和结果语义用独立的物理关系核查。第 6 节的列名迁移逐列核对，保持列序与数据内容。其余计算量与接受条件用同工况数值和已有基线核对。
