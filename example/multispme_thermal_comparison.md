# 多SPMe电化学–热耦合曲线与CSV

## 2026-11-16 与 PyECN 正极耳位置对齐的 JuBat 1C 热源导出

重用此入口时，先按[知识库恢复说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/oregan-heat-export.md>)将脚本放回 `example`，再为新运行指定新的输出目录。

JuBat 使用当前工作区的 `Jellyroll_pyecn`，含 O’Regan2022 本构与粒子混合热，采用默认初始浓度，初温和环境均为 298.15 K。1C 为 5 A，计算时间上限 3600 s，电压窗口 2.5–4.2 V。采用 nθ=20、420 个 Q4 单元、441 个节点、1680 个求积点，首步 BE、随后自适应 CN，力学、CZM 和接触反馈关闭。外圈对流 h=30 W/(m²·K)，单正极耳 h=10 W/(m²·K)，等效两端面冷却关闭，求解器注入正极耳原生 I²R。

右侧 PyECN 保存的正极电学连接器索引 600 对应热节点索引 240（均从 0 起算），绘图横截面坐标约为 (0, 4.958418) mm。JuBat 在原正极内侧螺旋链上取横截面最近的真实网格节点 166，对应累计角 16.5π rad，坐标约为 (0, 5.002200) mm，偏差 43.782 μm。以该点为增角方向 4 mm 极耳窗口的起点，实际装配热节点 166–168。保留既有极耳面积 59.4 mm²、热导 hA=0.000594 W/K，5 A 时热源为 0.007922535 W。右侧保存的 PyECN 工况采用全壳对流，正极连接器提供位置参照。 [坐标和输入身份](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/tab_position_match.json>)

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. example/export_jubat_oregan_heat.jl 'D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116' 3600 '51.8362787842316'
```

Julia 1.11.2，分支 `codex/src-physics-modularization`，HEAD `edfe77f55e730a3355b1dfe6c36a7807b43aa631` 加本批保存的工作区差异。材料预检与导出通过，退出码 0，Solve 用时 37.15 s。电压从 3469.000036 s 的 2.566929361 V 降至 3479.000036 s 的 2.481976610 V，触发低压截止并保留该接受步。共 360 个接受时刻，600、1800、2400、3300 s 各 ±10 s 窗口完整。末态最低、FE 体积平均、最高温度为 312.254844、312.921660、313.455298 K。 [运行元数据](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/jubat_1C/run_metadata.toml>) · [日志](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/run.log>) · [源码差异](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/source_worktree.patch>)

| 实际累计热量 | J |
|---|---:|
| Q4 体产热 | 3668.625103732 |
| 正极耳边界产热 | 27.562500285 |
| 总产热 | 3696.187604017 |
| 外圈散热 | 3003.910755819 |
| 正极耳散热 | 15.715079019 |
| 端面散热 | 0 |
| 热储能增加 | 676.561769188 |

离散热方程累计余额为 1.4791×10⁻⁹ J，最大单步余额绝对值为 1.7293×10⁻¹¹ J。空间表保留体源 Q4 单元的原生和 BE/CN 施加源，分列记录源状态时间与装配求值时间。极耳边界 CSV 单独记录实际节点位置、接受态温度、节点对流热导、原生及区间施加 I²R 和对流散热、累计能量，逐接受点加和与热平衡一致。分流总和与 5 A 最大差 1.78×10⁻¹⁵ A，原生和施加体源的单元 qV 积分与全局功率最大差 1.11×10⁻¹⁵ 和 1.33×10⁻¹⁵ W。与 11-09 左列结果的差异同时包含运行时源码差异和冷却边界变化，本批作为当前候选与保存的 PyECN 右列对照。 [横截面热源对照](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_positive_tab_heat/cross_section_sources_vs_pyecn.png>) · [空间导出摘要](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/jubat_1C/spatial_summary.toml>) · [离散热收支](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/jubat_1C/thermal_balance.csv>) · [正极耳节点热账](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_positive_tab_heat_20261116/jubat_1C/tab_boundary_heat.csv>)

四窗对照图沿用原公共色标，右侧 PyECN 四个面板的图像逐像素一致。左侧青点标记同一正极耳的三个装配节点，底图显示区间平均 Q4 体源。 [PNG](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_positive_tab_heat/cross_section_sources_vs_pyecn.png>) · [SVG](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_positive_tab_heat/cross_section_sources_vs_pyecn.svg>) · [PDF](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_positive_tab_heat/cross_section_sources_vs_pyecn.pdf>) · [绘图数据与来源清单](<D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_oregan2022_positive_tab_heat/cross_section_sources_vs_pyecn_manifest.json>)

## 2026-11-09 完整 O’Regan 本构候选的 1C 热源导出

下方是当时的运行命令。精确重放需使用本次工况元数据记录的旧版入口，两个版本的哈希见[归档说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/oregan-heat-export.md>)。

使用当前独立 `Jellyroll_pyecn.jl`，在 Chen 库存和当前 Jellyroll 热物性上使用 O’Regan2022 两极扩散/动力学、正极电导、熵和 Landesfeind 电解液函数。模型为逐热单元 SPMe–二维热，含粒子混合热，5 A 放电，`surface`、h=30 W/(m²·K)，初温和环境均为 298.15 K。nθ=20，420 个热单元、441 个节点、1680 个积分点；自适应 0.5–10 s、Crank–Nicolson 及原生启动 BE。力学、CZM、接触反馈关闭。体热保留原局部集流体耗散，surface 工况不注入极耳边界 I²R，沿箔汇流热源仍为理论候选。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. example/export_jubat_oregan_heat.jl 'D:/OneDrive/Desktop/output/data/jubat_oregan2022_spatial_heat_20261109'
```

使用 Julia 1.11.2，分支 `codex/src-physics-modularization`，HEAD `edfe77f55e730a3355b1dfe6c36a7807b43aa631` 加实际工作区差异。材料预检通过，正式命令退出 0。数据根目录保存材料采样、源码差异和运行身份，目录同级保存日志与退出码。算例子目录包含全局电压/电流/温度/热功率、分项原生与区间施加功率、累计热量、Q4 节点/单元/积分点、热收支 CSV 及 `spatial_history.jls` 分析状态。[本批数据](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_spatial_heat_20261109/jubat_1C>) · [日志](<D:/OneDrive/Desktop/output/data/jubat_oregan2022_spatial_heat_20261109.log>)

保留 360 个实际接受时刻。2.5 V 低压截止由上一接受点的 3469.000036 s、2.538219146 V 到终点 3479.000036 s、2.447862436 V 触发，按原求解器规则保存截止步，无回插或外推。末态节点最低、FE 体积平均、节点最高温度依次为 311.117952、311.729681、312.218284 K。600、1800、2400、3300 s 各 ±10 s 的源窗口均完整覆盖。

| 实际累计热量 | J |
|---|---:|
| 体产热 | 3738.693759212 |
| 外圈散热 | 2708.228675879 |
| 等效两端面散热 | 408.497474901 |
| 热储能增加 | 621.967608435 |

原生 `I_branch_A` 来自热源装配所在列，分流总和与 5 A 最大差 1.78×10⁻¹⁵ A。`T_element_source_K` 取实际左接受态的单元节点均温，初始行和首个 BE 间隔复用初态装配。`source_state_time_s` 与 `source_eval_time_s` 分列记录；CN 区间源是相邻装配源按求解器权重平均。单元 `qV` 和施加源恢复全局功率的最大差分别为 8.88×10⁻¹⁶、1.33×10⁻¹⁵ W。热方程累计余额 −4.29×10⁻⁹ J，单步余额最大绝对值 3.63×10⁻¹¹ J。这些量核对装配和离散热方程收支；SPMe 端口电功、自由能与熵/焓的完整闭合和实验一致性仍属独立验证。

与历史 `jubat_pyecn_spatial_heat/jubat_1C` 对照，节点和求积表字节一致，单元共同字段数值一致，包含连接、体积及五层体积分数，卷芯高度 0.065 m。历史热覆盖文件和基础参数前像与原运行 SHA256 对应。厚度加权体积热容旧/当前为 2.851344/2.419426 MJ/(m³·K)，径向热导率 1.153377/1.318438 W/(m·K)，周向热导率 24.139829/25.263328 W/(m·K)。对照差异同时包含热物性、成套电化学本构和电解液电压闭合的变化。

600、1800、2400、3300 s 各±10 s窗口按真实求解区间重叠长度平均的施加热源，体积加权 CV 依次为 0.372%、0.262%、0.0649%、0.665%。对应平均热源密度为 52.149、48.560、52.317、103.835 kW/m³。空间图使用真实 Q4 单元，上排绝对热源、下排相对体积均值偏差，各排四窗共用色标；原生时刻源与区间施加源分开记录。 [空间云图](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/native_q4_heat_maps.png>) · [空间指标与电流密度](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/spatial_heat_and_current_trends.png>) · [热功率和温度时序](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/heat_power_and_temperature.png>) · [绘图来源与统计表](<D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_oregan2022_spatial_heat/>)

**双列横截面对照图。** 沿用原 4 行×2 列布局、四个 20 s 窗口、物理坐标、径向边界 `[0,4,6,8,12] mm`×20 周向箱及 `magma` 公共色标 `0–115.233521736 kW/m³`。左列替换为本批 O’Regan2022 的施加热源，按原 Q4 积分体积分箱，并在真实 Q4 单元上显示分箱再平均。四窗分箱积分恢复保存总功率的最大差为 6.66×10⁻¹⁶ W。右列保留原 PyECN nx20 分箱和几何，四个面板与原图逐像素一致。两侧材料本构与热物性有差异，本图用于比较各自模型配置的输出。 [新版 PNG](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/cross_section_sources_vs_pyecn.png>) · [SVG](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/cross_section_sources_vs_pyecn.svg>) · [PDF](<D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_oregan2022_spatial_heat/cross_section_sources_vs_pyecn.pdf>) · [绘图入口](<D:/OneDrive/Desktop/output/postprocess/plot/plot_oregan2022_pyecn_cross_section.py>) · [分箱和来源清单](<D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_oregan2022_spatial_heat/cross_section_sources_vs_pyecn_manifest.json>)

## 历史配置与结果

**2026-11-04 时的参数与运行状态：** `Jellyroll`借用ORegan2022两极熵系数及对应解析导数，当时`Jellyroll_pyecn`自动继承。该批完成mix ON、surface h=30的1C/2C耦合CSV及Shen Li文献温度对照，具体配置与结果见文末“ORegan熵系数候选的1C/2C运行与文献重绘”。以下各批次沿用其各自的参数与配置记录。

本例按用户2026-11-03确定的范围运行：沿用`testexample.jl`的Jellyroll参数、默认初始浓度/SOC、nθ=20和surface冷却，仅保留多SPMe–二维热耦合。关闭力学、CZM、接触电阻反馈、J2与几何非线性，不增加极耳模型。首批h=10结果保留；最新温度对照按用户要求仅将h改为30，其他配置不变。

| 配置 | 取值 |
|---|---|
| 电流与请求时间 | 1C：5 A、3600 s；2C：10 A、1800 s |
| 初温与环境温度 | 298.15 K（25 °C） |
| 冷却 | surface，最新温度对照h=30 W/(m²·K)；首批h=10结果保留，均使用既有外圈及等效端面散热 |
| 电压窗口 | 2.5–4.2 V，沿用testexample；允许真实电压截止 |
| 化学网格 | Nn/Ns/Np=10/5/10，Nrn/Nrp=10/10，gsorder=2 |
| 时间推进 | Crank–Nicolson，原生首步BE，auto dt=[0.5,10] s，保留全部接受步 |
| 执行环境 | Julia1.11.2，单线程、OPENBLAS_NUM_THREADS=1、GKSwstype=100 |

本节记录历史运行命令。入口已归档，运行前请按[恢复说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_comparison.md>)选用匹配版本。[原 h=10 工况](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/)和 [h=30 工况](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/h30/)可直接用于后处理。

在项目根目录运行：

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. example/multispme_thermal_comparison.jl
python "D:/OneDrive/Desktop/output/postprocess/plot/plot_multispme_thermal_comparison.py" --data-dir "D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/h30" --temperature-only
```

绘图只读取两工况已完成并通过导出检查的CSV，不会重新启动仿真。

## 数据定义

每个倍率目录提供：

- `raw_temperature_power.csv`：真实接受时刻、电流、电压、节点最低/最高温度、FE体积平均温度、总发热功率和累计热量。
- `heat_components.csv`：正负极反应热、可逆热、固/液相欧姆热、隔膜、铝箔、铜箔、液相浓差项及接触项的功率W与累计热量J，同时单列Joule、reaction、reversible、concentration_EL和total分组。
- `final_heat_J.csv`：实际终止时的分项与分组累计热量。分项与汇总不能再次相加。

温度极值和均值均取求解后的接受态节点温度；它们不是文献的core、surface、top传感器读数。原生热源记录对应生产CallModel的实际求值时层，区间施加功率按真实首步BE/后续CN权重计算。累计热量从全部真实接受区间积分，之后才进行绘图抽样，不从稀疏点重建。初始累计热量为0，首行区间长度/区间平均功率无定义而留空；初始原生功率保留真实求值。

本例关闭接触反馈和力学，没有损伤事件重装配左端热源，因而可用相邻原生热源记录还原区间积分。该规则不能直接推广到动态接触损伤事件。两极现有dUdT=0，可逆热为模型结果，不补造非零值；EL浓差项保留符号。Joule只汇总固/液相欧姆项、隔膜及金属/接触耗散，不把反应热、可逆热或浓差项统称焦耳热。surface模式的体热不额外加入极耳边界发热。

遇电压截止只输出实际计算区间，不补齐请求时长。缺失、非有限值、分项积分不一致或求解失败仍显式报错，不调整电压窗口、容差或预算掩盖失败。

## 文献参考与可比范围

用户的热柱图来自Li等2021年《Optimal cell tab design and cooling strategy for cylindrical lithium-ion batteries》Fig.6(e)：21700电池、1C、绝热整次放电的累计热量，比较五种极耳结构。[作者后印本](https://pure.coventry.ac.uk/ws/portalfiles/portal/42940846/Binder2.pdf)

用户的温度图来自Li等2024年《Internal temperature estimation for lithium-ion batteries through distributed equivalent circuit network model》Fig.4(c,d)：1C/2C、环境25°C、侧壳h=30，端部采用实测焊接极耳温度作Dirichlet边界；图中的Top不是独立预测验收点。[正式版全文](https://pure.coventry.ac.uk/ws/portalfiles/portal/94810489/Amietszajew2024VoR.pdf)

首批采用h=10的surface工况；最新温度图按用户要求改为h=30，但既有等效端面散热仍不同于文献的实测端温边界，不称同条件论文复现，不计算不适用的拟合误差。二维卷芯没有独立轴向top温度；现有金属箔穿厚电阻也不是沿箔到极耳的汇流网络，不能把一套模型冒充五种极耳设计。原h=10热量柱图保留，本次只重绘h=30温度曲线。

参考CSV复用已有图像数字化结果，非作者原始数据：

- 温度：`D:/OneDrive/Desktop/output/data/literature_temperature/li2024_comparison/li2024_reference_points.csv`及其数字化元数据。
- 热柱：`D:/OneDrive/Desktop/output/data/literature_temperature/reference_digitized/reference_heat.csv`；约67.23 J的像素读数容差，不能分辨的小箔热保留为空，不能当作严格零。

绘图必须保留模型/文献及边界条件标签、实际终止时间和缺失值；不对累计热柱虚构时间曲线，不将总热与其组成重复堆叠。具体运行身份、终止情况、检查结果与绘图输入来源保存在本次输出元数据中。

## 首批h=10运行结果（2026-11-03，保留）

源码身份为`codex/src-physics-modularization`分支、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加现有未提交源码。此次仅新增独立运行/绘图脚本及本说明，未修改生产源码、旧例子、物理参数定义或求解容差，未暂存/提交。每案49份实际源码/依赖/入口运行前后身份相同，精确SHA保存在各案`run_metadata.toml`。

| 工况 | 实际终止s | 原始CSV行数 | 末态Tmin/Tmax °C | 末态FE均温 °C | 累计总热J | 累计Joule热J |
|---|---:|---:|---:|---:|---:|---:|
| 1C / 5 A | 3579.500036 | 371 | 40.645894 / 41.075139 | 40.884474 | 2514.572584 | 595.347208 |
| 2C / 10 A | 1745.000036 | 236 | 69.513542 / 70.724405 | 70.188495 | 4298.531779 | 1454.583620 |

两案均在原生求解步触发`voltage_cutoff_low`；不额外定位阈值穿越时刻，也未补齐3600/1800s。初温均为25°C。最终进程退出0，温度/功率有限性、真实时间单调、均温范围、13分项W/J总和、Q4热源积分、求解器金属/接触接受步累计能量及源码身份检查均通过。各案metadata为`complete`。

首次启动在Solve之前遇到导出脚本顶层变量与Base.identity命名冲突，已仅改局部命名。首轮1C随后正常截止，但新增的严格均温边界检查把均匀初态约5.1×10⁻¹³ K的加权求和舍入误报为越界。该次CSV、failed元数据、脚本与日志均保留于[首轮证据](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/electrothermal_comparison_20261103/first_export_failure_1C/>)。修订只按实际FE正权求和项数的γ_n误差界允许机器舍入，未裁剪温度或修改物理求解；为补齐首轮尚未执行的Q4及公开累计能量交叉检查，随后按相同配置完整运行1C/2C，得到上表最终结果。最大允许舍入量约1.88/2.05×10⁻⁹ K，仅用于导出数值检查。

输出中`figures/temperature_1C_2C`、`heat_power_W`、`cumulative_heat_J`、`endpoint_components_1C`各含PNG/SVG；`plot_manifest.json`记录图文件、实际输入CSV、参考数字化文件及软件版本。参考只显示已有core/surface实验数字化点，现有参考CSV未包含Top，因此不补造该曲线。热柱中不可分辨的箔热继续标记缺失。`references/`保留原参考CSV及数字化元数据副本。

历史数据已迁入外部工况目录。数据链接：[1C温度与总热CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/1C/raw_temperature_power.csv)、[1C热分项CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/1C/heat_components.csv)、[2C温度与总热CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/2C/raw_temperature_power.csv)、[2C热分项CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/2C/heat_components.csv)。

## h=30温度对照与原图样式（2026-11-03）

用户随后要求温度工况改为h=30，并让1C/2C两张图沿用参考图(c)/(d)的尺度和配色。新数据放在`h30/`子目录，旧h=10结果不覆盖；本次只重绘温度，不改原发热量对照图。

构造入口有一个必须同步的派生量：`ChooseCell`已按默认h=10计算`scale.h=h*L/lambda_r`，`SetCase`的归一化并不刷新它，而外圈对流和surface端面项实际读取该缓存。因此本轮首次只覆盖`pd.cell.h=30`的输出与h=10逐数字相同，属于“声明h30、有效h10”，不是有效h=30试验。该轮CSV、元数据、脚本及日志独立保存在[无效配置证据](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/electrothermal_h30_20261103/stale_biot_run/>)，不用于新图。

最小修订仅在本例`SetCase`前同步`pd.scale.h=pd.cell.h*pd.scale.L/pd.cell.lambda_r`；记录真实边界来源`boundary_Biot_hL_over_lambda_r`和反算`effective_boundary_h_W_m2K`，用机器舍入界核对实际值等于设定值。没有修改生产源码或旧`pyecn_comparison.jl`，也没有改物理求解容差。

温度图按原图使用独立纵域：1C显示时间−500至4000s（主刻度0/1000/2000/3000/4000）、22.5–47.5°C；2C显示时间−250至2000s（主刻度0/500/1000/1500/2000）、20–90°C。负时间仅是原图左侧留白，没有负时间数据。模型Tmax红色虚线、Tmin绿色虚线，文献core/surface分别浅红/浅绿实线；图例保留全域极值与测点的区别。只连接已有数字化点，缺口断线，不平滑、不延长；不把均温当Top。单图及并排图均导出PNG/SVG，来源记录为`h30/figures/temperature_plot_manifest.json`。

有效h=30两案最终运行退出0，实际Bi均为0.0039319255993549235，边界反算h均为30.0 W/(m²·K)；全部原定导出检查和49份运行输入的前后身份核对通过。两案均按原生步触发低压截止，没有延长到请求上限：

| 工况 | 实际终止s | CSV行数 | 末态Tmin/Tmax °C | 末态FE均温 °C | 累计总热J |
|---|---:|---:|---:|---:|---:|
| 1C / 5 A | 3569.500036 | 370 | 31.379837 / 31.903218 | 31.670794 | 2710.539751 |
| 2C / 10 A | 1735.000036 | 235 | 45.877007 / 47.570390 | 46.821754 | 4665.826668 |

最终[运行结果](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/electrothermal_h30_20261103/result.json>)与日志/前后源码身份位于同一证据目录。新数据：[1C CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/h30/1C/raw_temperature_power.csv)、[2C CSV](D:/OneDrive/Desktop/output/data/jubat/output/multispme_thermal_comparison/h30/2C/raw_temperature_power.csv)。本轮仅为h=30指定工况及绘图，不扩展为论文同条件验收；未暂存/提交。

## 非熵热差异根因诊断（2026-11-03）

本轮只增加诊断入口、同配置回放及保存态后处理，未修改生产源码、物理参数或求解容差。JuBat身份仍为上述HEAD加现有工作区差异；PyECN为`D:/Graduate student/pyecn`、HEAD `32540fe0819bfc4d099bcd601d1ab0625cb524a3`加其现有差异，不能把两者视为干净提交或同条件论文复现。统一记账到JuBat的实际截止3569.500036 s，PyECN最后一个不足整秒区间按持续时间计入：

| 非熵热记账项 | JuBat / J | PyECN / J | PyECN−JuBat / J |
|---|---:|---:|---:|
| 电极/电解液等非金属部分 | 2710.539750 | 3747.718067 | 1037.178317 |
| 金属集流体 | 0.000001139 | 798.427108 | 798.427107 |
| 合计 | 2710.539751 | 4546.145175 | 1835.605424 |

这是热量账目的分解，不是可相加的因果反事实分解。JuBat的浓差EL项仍按原模型口径列入非熵热；把浓差电压功进一步分成耗散与化学储能，需要单独的电解液能量推导。

**已确认的主要模型差别：**

1. **集流体电流路径不同。** JuBat目前仅有穿厚路径`R=t/(σA)`；PyECN显式计算沿箔螺旋/轴向网络的`R=ℓ/(σtw)`与逐边`(ΔV)^2/R`。本次Al为471.745985 J、Cu为326.681124 J，解释了金属部分约798 J的量级差。没有发现逐边重复计热或W与W/m³导出混用。增加沿箔汇流需要几何/极耳连接及电势网络，不能放大穿厚厚度来代替。

2. **JuBat未显式计入颗粒内部扩散耗散。** 在当前保存的真实径向浓度场上，按[Richardson与Korotkin的能量守恒推导，式19–20](https://arxiv.org/pdf/2104.01590)计算：

   \[
   Q_{\mathrm{diff},k,e}=-\frac{3F\epsilon_{s,k}V^{\mathrm{chem}}_{k,e}D_kc_{\max,k}}{R_k^2}
   \int_0^1 U'_k(x)(\partial_\xi x)^2\xi^2\,d\xi,
   \qquad V^{\mathrm{chem}}_{k,e}=A_{\mathrm{cell}}\beta_eL_k.
   \]

   这里`x=c/cmax`，`ξ=r/Rk`，`U`以V计；实现使用实际FE形函数/梯度、OCP复步导数和原生时间积分。按电化学代表体积累计为NE **214.992312 J**、PE **1297.556455 J**，合计 **1512.548766 J**；换成实际热层体积为 **1479.263718 J**。这确认了kJ级遗漏，但不是网格收敛后的精确值，也不是新热耦合仿真结果。按热体积机械相加后将比PyECN非金属热高约442.09 J，故不能把该项直接认作1037.18 J差额的唯一来源。`I(U_bulk−U_surface)`积分1553.051634 J仅为极化功指标，包含浓度非均匀储能影响，不能代替扩散耗散积分。

3. **热体积与电化学代表体积略有不一致，但影响很小。** 定义`γ=Vthermal*f_k/(Acell*β*L_k)`；当前已包含的反应/固液相欧姆/隔膜/EL项，其实际热量与相应`IΔV`之差合计 **−9.527374 J**。逐项γ映射可复原原热源。双涂层计数、固相电阻的1/3及EL面积因子均一致，不存在可解释kJ差的×2、×3或重复面积权重。

4. **固相电导参数解释的差异方向相反。** 当前使用`σeff=σ*εs`，而[官方PyBaMM v25.8.0 Chen2020参数](https://github.com/pybamm-team/PyBaMM/blob/v25.8.0/src/pybamm/input/parameters/lithium_ion/Chen2020.py)的固相Bruggeman为0。冻结本轨迹，仅按后者计算固相欧姆热会减少59.703958 J；因此当前口径使JuBat增热，不能解释其偏低。未据此改参或重跑。

**尚不能唯一归因的部分：** PyECN的R0热为1764.351218 J，三个RC电阻热合计1983.366849 J。它们来自端电压响应辨识，与JuBat的反应、欧姆和扩散损失没有逐项对应关系；RC占比52.92%本身不能说明差额由RC或R0主导。当前仍没有足够证据证明R0已包含或已剔除集流体电阻。冻结轨迹按源码局部缩放扣除13.27 mΩ所对应的量为942.129694 J，而非直接`Iapp²Rcc*t`的1184.181637 J；这只是缩放项诊断，不能作为重复计热结论或修正量。

PyECN对照尾段还有适用域问题：3395 s首次低于配置的2.7 V，但该配置值未进入当前运行终止判据；3433 s首支路低于LUT最小SOC=0.04，3472 s全部低于该下界，3568 s首支路SOC负值。3394 s至共同截止的非金属热为315.277912 J。这是区间能量，不能全归为外推误差或直接扣除。JuBat的2.5 V截止、PyECN固定运行时长、不同热边界/测温位置仍限制温度曲线的直接比较。

**证据及运行状态：**

- [JuBat诊断能量CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/diagnose_multispme_heat/1C/diagnostic_energy_J.csv)、[逐时电压/热源诊断](D:/OneDrive/Desktop/output/data/jubat/example/output/diagnose_multispme_heat/1C/voltage_heat_diagnostics.csv)。诊断输出已迁至上述数据目录。原三份CSV逐字节复现，50项源码/输入身份未变。
- [PyECN分项与回放记录](D:/OneDrive/Desktop/output/data/jubat/output/diagnose_pyecn_heat_gap/summary.json)、[逐时R0/RC数据](D:/OneDrive/Desktop/output/data/jubat/output/diagnose_pyecn_heat_gap/r0_rc_diagnostics.csv)。3600步回放退出0，逐步原温度、分区热量和电压在既定1e-11容差内复现，86项身份不变。OCV源功−端口功=4546.145175 J非熵热+54.187137 J RC非电阻端口交换，累计代数残差约5.83e−7 J。因C随状态变化及离散时层，不能用`Δ(ΣCV²/2)`直接替代RC交换。
- JuBat首轮Solve成功后，新增诊断遇Julia动态参数函数的world-age错误；按原配置补跑一次，先保存真实profile和initial/final accepted state。补跑Solve完成，但新增1e-10 W级表面OCV余额门过严，原进程退出1，`run_metadata.toml`保留`failed`。随后仅从保存态后处理，未再Solve；实际最大残差3.470315e−10 W，低于生产Newton既定无量纲电压/电流容差换算的功率上界（最大比值0.110739）。这不是生产求解失败，亦不把原失败记录改成通过。
- 保存态[分析脚本](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/heat_gap_diagnostic_20261103/postprocess_saved.jl>)及[退出/身份记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/heat_gap_diagnostic_20261103/postprocess-result.json>)保留。运行命令为Julia 1.11.2 `-t1 --startup-file=no --project=.`接该脚本绝对路径，BLAS=1；离线分析退出0。独立只读复核确认公式、时层和残差换算。新增主诊断门随后按生产合同修订，历史日志/脚本身份保留；使用370行保存态核验新功率界通过，计入求和舍入界后的最大残差/上界为0.110629，见[核验记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/heat_gap_diagnostic_20261103/newton-power-gate-check.toml>)。未因此重跑仿真，不扩展为科学验收。

## JuBat–PyECN热柱补入颗粒扩散耗散（2026-11-03）

用户指定仅更新JuBat与PyECN对比图，JuBat采用最新1C、h=30数据。入口为[plot_heat_with_particle_diffusion.py](D:/OneDrive/Desktop/output/postprocess/plot/plot_heat_with_particle_diffusion.py)，运行`python "D:/OneDrive/Desktop/output/postprocess/plot/plot_heat_with_particle_diffusion.py"`。共同终点取原始metadata中的3569.5000359999894 s；PyECN按原生逐区间功率积分，最后不足整秒的区间仅计覆盖时长。

JuBat深蓝原热柱上方新增浅蓝斜线段，使用实际热层体积对应的颗粒扩散耗散1479.263718 J；合计由2710.539751 J变为4189.803469 J。PyECN沿用原图全部热项，保留627.389866 J熵热，合计5173.535041 J。此图不采用上节“排除熵热”的诊断口径；扩散耗散单列，未改原`E_Joule`定义。纵轴0–8000 J、主刻度2000 J，保留深蓝电极、橙色铜箔和灰色铝箔。新增段为保存轨迹后处理，尚未反馈至温度和电化学状态。

输出：[PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_heat_with_particle_diffusion/cumulative_heat_with_diffusion.png)、[SVG](D:/OneDrive/Desktop/output/postprocess/figures/plot_heat_with_particle_diffusion/cumulative_heat_with_diffusion.svg)、[绘图数据CSV](D:/OneDrive/Desktop/output/data/plot_tables/plot_heat_with_particle_diffusion/cumulative_heat_with_diffusion_J.csv)、[来源与汇总记录](D:/OneDrive/Desktop/output/data/plot_tables/plot_heat_with_particle_diffusion/plot_manifest.json)。绘图核对输入身份、共同终点、PyECN区间积分和各段总和，并检查成图标注及裁切；未重跑仿真，未改生产源码或旧图。

## Jellyroll_pyecn热物性与温度对照（2026-11-03）

按用户指定的[参数对照说明](D:/OneDrive/Desktop/output/data/plot_tables/compare_pyecn_jellyroll/comparison_notes.md)，新增[src/parameters/Jellyroll_pyecn.jl](../src/parameters/Jellyroll_pyecn.jl)，通过`ChooseCell("Jellyroll_pyecn")`加载。文件先复用原Jellyroll参数，再统一五层的热导率、密度和比热；对应数值已与当前PyECN普通圆柱配置核对：

| 层 | λ / W/(m K) | ρ / kg/m³ | cp / J/(kg K) |
|---|---:|---:|---:|
| PE | 1.04 | 2895 | 1270 |
| NE | 1.58 | 1555 | 1437 |
| SP | 0.34 | 1017 | 1978 |
| PCC | 238 | 2702 | 903 |
| NCC | 398 | 8933 | 385 |

层厚、几何、电化学、初态和机械参数沿用原Jellyroll，EL物性未改。按原`2PE+2NE+2SP+PCC+NCC`层序重算cell密度、比热、质量及径向/面内热导率，随后再执行原ChooseCell尺度计算；没有把全芯等效参数直接填给各热单元。完整新旧数值见[参数表](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/parameter_comparison.csv)。新等效体积热容为2.851344 MJ/(m³ K)，增加17.8521%；λr=1.153377、λt=24.139829 W/(m K)。这些数值使用JuBat层厚，不能与说明中采用PyECN层厚的整层平均值混用。

新入口[example/multispme_thermal_pyecn.jl](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_pyecn.md>)复用本说明原运行函数，仅运行1C、5 A、h=30、surface、默认SOC的纯多SPMe–二维热工况；机械、CZM、接触电阻反馈关闭。热源公式不变，颗粒扩散耗散仍未接入热方程。调用命令为`julia -t1 --startup-file=no --project=. example/multispme_thermal_pyecn.jl`，Julia1.11.2、BLAS=1、GKSwstype=100。

实际运行退出0，51项源码/输入前后身份一致；nθ20、420热单元/441节点，370条记录，在3569.500036 s触发原生低压截止。参数预检确认新旧对象独立、非热标量字段相等、函数采样一致、派生值与独立预期一致；五层归一化ρcp及外圈/等效端面换热系数检查通过，实际h仍为30。原运行的有限性、时间、FE均温、W/J分项、Q4热源、金属/接触累计能量检查全部通过。

| JuBat参数 | 截止时刻 / s | Tmin / °C | Tmax / °C | FE均温 / °C | 累计原生热 / J |
|---|---:|---:|---:|---:|---:|
| 原Jellyroll（复用既有h30） | 3569.500036 | 31.379837 | 31.903218 | 31.670794 | 2710.539751 |
| Jellyroll_pyecn（本轮运行） | 3569.500036 | 31.295504 | 31.878937 | 31.619460 | 2713.541383 |

两案原始时间序列相同，末态均温差为−0.051334°C，全程最大绝对均温差为0.357198°C（339.500036 s）。这表明本工况下统一热物性的温度影响较小，不能据此认为已消除两库的热源与边界差异。PyECN既有输出只有真实卷芯体积均温，独立终点3600 s、末温38.795276°C；不把该均温冒充Tmax/Tmin，也不将不同终点直接相减。

绘图入口为[plot_pyecn_thermal_properties.py](D:/OneDrive/Desktop/output/postprocess/plot/plot_pyecn_thermal_properties.py)，使用`--new-run D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/1C`。图(a)显示新旧JuBat全域极值，图(b)显示新旧JuBat与PyECN体积均温；保留原采样和各自实际终点，无平滑、重采样或延长，坐标0–4000 s、22.5–47.5°C。图已实际打开核对。

- [新工况原始CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/1C/raw_temperature_power.csv)、[热量CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/1C/heat_components.csv)、[运行metadata](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/1C/run_metadata.toml)、[参数预检](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn/parameter_preflight.toml)。
- [温度对照PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_pyecn_thermal_properties/temperature_comparison.png)、[SVG](D:/OneDrive/Desktop/output/postprocess/figures/plot_pyecn_thermal_properties/temperature_comparison.svg)、[5821行绘图数据CSV](D:/OneDrive/Desktop/output/data/plot_tables/plot_pyecn_thermal_properties/temperature_comparison.csv)、[绘图来源记录](D:/OneDrive/Desktop/output/data/plot_tables/plot_pyecn_thermal_properties/plot_manifest.json)。
- [执行证据目录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/thermal_parameters_pyecn_20261103/>)保存preflight/run日志、result.json、identity-check.json及本轮增量diff。最初新增入口的文件头文档字符串导致启动错误，已改普通注释，失败发生于Solve前；实际新参数仅完成一次1C Solve。

源码身份为原HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加原有工作区差异及本批增量。原Jellyroll参数文件字节未改；生产入口只新增ChooseCell分支及支持名称，原exporter增加可复用参数和直接执行guard，原默认工况及求解路径保持。旧h30作为原参数对照复用，不能称为本批相同源码身份重新复现；新增参数的适用验证是本次实际1C路径及上述检查，未重跑无关CZM文字基线，不扩展为完整物理验收。未暂存/提交。

## 温差来源：保存态热收支及热源时间形态（2026-11-03）

用户指定的`D:/OneDrive/Desktop/output/postprocess/figures/plot_multispme_thermal_comparison/h30/temperature_1C.png`比较的是原Jellyroll的全域极值与Li2024 Fig.4(c)实验测点数字化曲线，并非本地PyECN输出。参考仅支持8.602–3435.699 s；3000 s时实验core/surface约38.795/35.143°C，JuBat的Tmax/Tmin为31.103/30.639°C，而本地PyECN体积均温为34.251°C。上述量具有不同空间定义，不能据此计算同测点RMSE，也不能将实验最后点与JuBat的3569.5 s末态直接相减。

只读取已有保存态和CSV，本轮不修改生产源码、不调用Solve。新[analyze_temperature_gap.py](D:/OneDrive/Desktop/output/postprocess/analyze_temperature_gap.py)按原生接受区间积分热源；温度表格仅在各自支持域内线性插值到明示时点，曲线数据不重采样。新[diagnose_thermal_balance.jl](../../../output/postprocess/diagnose_thermal_balance.jl)使用保存的441节点×370时刻真实温度，重建原工况的生产热容量及边界矩阵，计算真实FE储能与外圈/端面散热。

| 时间段 / s | JuBat原生平均热功率 / W | 本地PyECN原生平均热功率 / W | JuBat颗粒扩散后处理 / W |
|---|---:|---:|---:|
| 0–1000 | 0.764249 | 1.157476 | 0.310876 |
| 1000–2000 | 0.714165 | 1.313239 | 0.483929 |
| 2000–3000 | 0.743734 | 1.519051 | 0.352377 |
| 3000–3569.500036 | 0.857579 | 2.078611 | 0.583111 |

第三列包含PyECN原生熵热，第四列完全未进入JuBat热方程。后处理颗粒扩散总量1479.263718 J仍不能当作温度仿真已使用的热量。JuBat中段总热源较平，PyECN热源更强且随SOC变化；RC及熵热的时间形态共同作用，但RC分支不能逐项等同某个SPMe物理机制。所有时间段截断均按实际覆盖时长计入，不用插值端点功率重建原生积分。

实际热矩阵给出容量45.802829 J/K、外圈G=0.115476 W/K、双端面G=0.017542 W/K，总G=0.133018 W/K；均温量级时间尺度C/G=344.334 s。真实FE收支为：

\[
2710.539751\ \mathrm J
=305.531627\ \mathrm J\ (\text{储能})
+2076.071153\ \mathrm J\ (\text{外圈散热})
+328.936971\ \mathrm J\ (\text{双端面散热}).
\]

全程残差−4.96e−9 J，相对输入−1.83e−12；内部导热净贡献为舍入量。储能使用`1ᵀMΔT`，未用体积均温乘统一热容量代替。功率/能量恢复尺度分别为`P_ref*H/L`及其乘`t0`，首BE、后CN与原离散一致。末记录原生源0.979329 W、边界损失0.855640 W，仍有净加热，不能称严格恒温平台；末源使用保存的旧接受态装配时层，不称重新评价末态的精确瞬时导数。该结果排除了本轨迹中足以造成数摄氏度差异的离散能量丢失，不证明物理热源已完整。

物性单因素结果（上一节最大均温变化0.3572°C、末态−0.0513°C）说明五层λ/ρ/cp数值不是本工况数摄氏度差距的主要解释。优先级更高的是当前未入方程的颗粒扩散耗散、零熵热、穿厚集流体热与沿箔汇流热的不同，以及SPMe/ECN极化热的辨识口径。不能将跨模型热量差分解直接当作各项独立温度修正量。

热边界与测点仍需区分：[Li2024原文](https://pure.coventry.ac.uk/ws/portalfiles/portal/94810489/Amietszajew2024VoR.pdf)§3.1和§4.1描述轴心中高处core、外表面测点、侧面h=30及焊接极耳实测温度Dirichlet输入；JuBat没有轴向与显式壳体，内半径1.92 mm排除了轴心，`surface`模式将`2h/H`端面换热分布到整个截面。本轨迹双端面约占总散热13.68%，但它与实测极耳边界的差异不能直接分摊为确定温差。论文Table 1给的是铝壳物性，而当前本地PyECN配置为钢壳物性；五层材料一致不等于完整论文配置一致。相同h也不代表相同热问题。

证据：[温差分析报告](D:/OneDrive/Desktop/output/data/plot_tables/analyze_temperature_gap/findings.md)、[各阶段热量CSV](D:/OneDrive/Desktop/output/data/plot_tables/analyze_temperature_gap/stage_heat.csv)、[逐时点对照](D:/OneDrive/Desktop/output/data/plot_tables/analyze_temperature_gap/point_comparison.csv)、[分析manifest](D:/OneDrive/Desktop/output/data/plot_tables/analyze_temperature_gap/analysis_manifest.json)；[热收支汇总](output/diagnose_thermal_balance/balance_summary.toml)、[逐接受步热收支](output/diagnose_thermal_balance/thermal_balance.csv)。两份离线脚本均退出0，原生历史与后处理增量分列，未改变任何原结果。

## 颗粒混合热闭合复核与暂停接入（2026-11-03）

用户随后要求先核对颗粒混合热、现有极化热和熵热的闭合关系，再决定是否接入；不能根据1C热量差额增加正热源。本轮停止接入及重跑，已将尚未运行的3份生产源码和2份运行脚本恢复至本轮开始前的逐字节状态，保留此前dirty修改；绘图脚本也恢复至上次执行manifest所记SHA。HEAD仍为`2d469b3957e8ce3c41dd99ed2059d5cff2040199`，index未变，无新Solve、温度CSV或温度图。未确认的候选仅存于scratch供审阅，不属于当前实现。恢复证据：[5文件恢复记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/diffusion_heat_20261103/restoration-manifest.json>)。

**源码事实与理论边界：** 当前`SPMe.jl`使用颗粒表面浓度计算OCV；无应力时`ThermalDistributed.jl`中的`a_s*abs(j)*abs(eta)`等于BV表面反应耗散，并非以体积平均浓度OCV定义的全部极化功。颗粒内部扩散耗散不因此自动包含在现有BV项内。当前`Jellyroll_pyecn`继承两极`dUdT=0`，这是所用参数假设，不是实验上熵热为零的证明。

每个颗粒内部温度均匀、无应力，令物理浓度为`c`，`alpha(c)=∂U/∂T`。由`∂g/∂c=-F U`和`∂s/∂c=F alpha`可推导：

\[
Q_G=-F\int D\,U_c|\nabla c|^2\,dV,\qquad
Q_{\mathrm{rev,exact}}=\oint jT\alpha_s\,dA
+FT\int D\,\alpha_c|\nabla c|^2\,dV.
\]

这里对真实颗粒体积求和；`j`以向颗粒外为正，化学变化在固定温度下求导，显热另计。第一项是Gibbs自由能耗散，第二式首项是当前表面熵热。因而保留现有表面熵热时，与之配套的颗粒焓混合项应为：

\[
Q_{H,\mathrm{mix}}=-F\int D\,\partial_c(U-T\alpha)|\nabla c|^2\,dV,
\quad Q_G+Q_{\mathrm{rev,exact}}=Q_{H,\mathrm{mix}}+Q_{\mathrm{rev,surface}}.
\]

当前源码`U=Uref+(T-T0)*alpha(c)`下，焓混合项的导数是`Uref'−T0*alpha'`。仅添加`U_c`形式的Gibbs耗散而继续使用旧表面熵热，一般遗漏熵梯度项；`alpha=0`或`alpha_c=0`时该修正消失。焓混合项不应强制取正，也不能用`abs`或截断修补符号。这是从[Richardson–Korotkin Eq.19–20、26–27](https://arxiv.org/pdf/2104.01590)及当前本构推导的分解；文献Eq.27的表面熵热明确采用颗粒径向浓度均匀近似。full力学模式另涉及应力功及弹性储能，不能由本次无应力推导认定已闭合。

**避免把储能当热：** 固定温度，定义`Psi=G[真实浓度场]−G[同锂库存的均匀浓度场]`，并以`U_bulk/U_surface`表示两极相应OCV之差，则有

\[
I(U_{\mathrm{bulk}}-U_{\mathrm{surface}})=Q_G+\dot\Psi.
\]

因此以bulk OCV计算的总极化功已经混有扩散耗散和非均匀储能变化，不能在其上再直接叠加`Q_G`。现有保存轨迹按同一电化学代表体积计算：bulk−surface指标1553.051634 J，颗粒Gibbs耗散1512.548766 J，两者差40.502868 J；在独立计算`Delta Psi`以前，这40.502868 J只是待解释残量。热体积映射后的1479.263718 J属于另一测度，不可直接代入上述关系。

已有surface OCV功减端口输出功为2720.067124 J，与直接损失项之和的累计差约3.61e−8 J；热体积映射修正为−9.527374 J。但电压代数闭合不等于全电芯热力学闭合：若纳入电解液自由能，固定温度、同一测度下还需`Qirr=Qexisting+QG−dG_el/dt`。当前`Q_EL`是浓差电压功，尚未独立分解为电解液储能和耗散。因此不将“原生热量+颗粒后处理热更接近PyECN”作为接入依据。

**本轮独立保存态核对：** 仅读取原Jellyroll、1C、h=30的370条保存态（终点3569.500036 s），不是新Jellyroll_pyecn运行。采用真实`initial_accepted_y`及`final_accepted_y`，中间接受态对应下一列保存的source profile；逐项核对时间映射，未插值或重建缺失状态。Chen OCP解析原函数的导数与当前实际U核对，NE/PE最大误差分别2.22e−16/8.44e−15 V；在原线性FE浓度场上进行16/32点球体积积分，使用`F*cmax*eps_s*Acell*beta*Lk`化学代表体积，不混入gamma。

实际`Delta Psi`为NE **13.068621 J**、PE **28.659328 J**，合计 **41.727949 J**；16/32点之差约1.56e−11 J，原GS2积分则为41.725654 J。因此1553.051634−1512.548766−41.727949=**−1.225082 J**。储能变化解释了40.502868 J差异的主体，但−1.225082 J仍未归因；求积收敛不证明原扩散PDE或热源时层闭合。

进一步按保存的真实支路电流、表面OCV和原生首BE/后CN区间积分，直接核对固相总自由能收支：

| 量 | J |
|---|---:|
| 真实浓度场固相自由能释放 `G(0)−G(tf)` | 66790.794909 |
| 表面OCV电功 `W_surface` | 65340.199435 |
| 颗粒Gibbs耗散积分 `E_G` | 1512.548766 |
| 直接余额 `G(0)−G(tf)−W_surface−E_G` | **−61.953292** |
| 均匀参考自由能释放 `Ghom(0)−Ghom(tf)` | 66832.522859 |
| 体相OCV电功 `W_bulk` | 66893.251069 |
| 均匀参考余额 `Ghom(0)−Ghom(tf)−W_bulk` | **−60.728211** |

`W_bulk`由真实`W_surface`加既有bulk−surface功获得，并非又一次独立OCV求积。两个直接余额相减才得到−1.225082 J；小差值不能掩盖约−62 J的绝对余额。真实源时层、时间离散及线性FE不自动满足非线性自由能链式法则，均是需要定位的因素，当前未分离其贡献、不放宽容差判通过，也不把残差补成热源。

核对脚本仅离线读取保存态，两次执行均退出0、未调用Solve，独立只读审阅未见公式、测度或端点映射错误。原始产物保留，旧字段名`remaining_time_space_discrete_residual_J`不代表已确定原因。证据：[自由能脚本](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/diffusion_heat_20261103/check_free_energy_closure.jl>)、[直接电功脚本](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/diffusion_heat_20261103/surface_work_balance.jl>)、[逐时自由能CSV](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/diffusion_heat_20261103/free_energy_history.csv>)、[汇总与输入身份](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/diffusion_heat_20261103/final_closure_receipt.json>)。

**本阶段结论：** 已确认本工况下颗粒耗散与表面BV反应热的定义不重复，并确认bulk−surface功包含储能变化；尚未通过离散固相及全电芯焓收支验收。保持生产源码未接入、未重跑、未更新温度图。下一步范围应先定位上述直接余额并明确与现有熵热配套的焓分解，再裁决是否接入，不能以与PyECN热量差额接近作为判据。

## −61.95 J固相能量余额来源定位（2026-11-03）

按用户要求仅定位来源。新增只读离线脚本[diagnose_particle_energy_balance.jl](../../../output/postprocess/diagnose_particle_energy_balance.jl)，沿用上节原Jellyroll、1C、h=30、370记录时刻/369接受区间的真实保存轨迹；未调用Solve，未修改任何生产源码或物理参数，未接入颗粒耗散热，也未更新温度曲线。分支仍为`codex/src-physics-modularization`、HEAD为`2d469b3957e8ce3c41dd99ed2059d5cff2040199`。该余额属于固相化学能、表面OCV功及后处理耗散的记账，不替代此前热方程自身的储能/散热检查。

**时层与积分合同已核实。** `Solve.jl`初步采用BE，后续采用CN；颗粒实际推进为

\[
M(c_k-c_{k-1})/h_k^*=(1-\theta_k)[Kc_{k-1}+F_{k-1}]
+\theta_k[Kc_k+F_k],\quad h_k^*=\Delta t_k/t_0.
\]

首步`theta=1`，其余`theta=1/2`。但`CallModel(case,y_old,t_candidate)`中的化学变量及源评价仍消费`c_{k-1}`；之后只将热节点替换为新接受温度，再以`t_candidate`标记历史列。因此历史源profile落后于该列接受态一个区间。原热量诊断的BE/CN权重与实际求解一致，未发现把首步误用为梯形积分的问题。

本轮逐步保留原位`F_k`及其真实分流电流，使用原矩阵与实际步长核对推进残差，并以真实接受端点重新评价能量；没有将电流序列前移，也没有重新求分流。颗粒质量/刚度及边界载荷来自生产装配函数。两极矩阵方程最大绝对残差约3.07e−14，对应累计能量项−1.005e−9 J；现有保存态满足其颗粒推进方程至数值舍入量级。

**完整分解如下，所有量均按同一化学代表体积计量：**

| 来源 | 对原余额的贡献 / J |
|---|---:|
| 表面OCV功的源时层滞后 | −74.170809452 |
| 颗粒耗散的源时层滞后 | +12.959375778 |
| 非线性自由能的时间链式项 | +0.082770763 |
| CN端点乘积与均值乘积的交叉项 | −0.037356645 |
| 颗粒质量矩阵欠积分 | −0.001860443 |
| 非线性化学势的FE投影相容性（含边界项） | −0.778092236 |
| 颗粒耗散GS2与收敛高阶求积之差 | −0.007320005 |
| 真实接受态PDE残差对应能量 | −0.000000001 |
| **总余额** | **−61.953292241** |

源时层两项净贡献为 **−61.211433674 J**，是本余额的主要来源。仅在离线记账中对齐状态评价后，余额为 **−0.741858568 J**；该数值不是修改源码后得到的新模型结果。NE/PE原余额分别为−29.059085134/−32.894207107 J。首BE区间的三项时间贡献仅1.38e−11 J，交叉项严格为零；后368个CN区间合计+0.045414117 J，故启动步不是约61 J余额的原因。

分解以半离散自由能释放功率`A=−gᵀ M⁻¹(Kc+F)/t0`为中间量，`g=∂G/∂c`。从原source记账依次连接：同电流的接受端点连续体功率、耗散高阶积分、精确质量矩阵下的半离散功率、原GS2质量矩阵下的半离散功率，最后接真实端点自由能释放。各项不重叠并可相加；逐区间加和误差最大5.96e−14 J，累计最大4.05e−13 J。该加和只验证分解一致性，原因解释另有以下独立依据。

**颗粒有限元证据。** 线性径向单元的质量被积式`r² Ni Nj`为四次多项式，而GS2只能精确积分至三次。单元长度`h_e`下，直接解析可得

\[
M_{\mathrm{exact}}-M_{\mathrm{GS2}}
=\frac{h_e^3}{180}\begin{bmatrix}1&-1\\-1&1\end{bmatrix},
\]

生产归一化矩阵再乘原`ts/t0`。实算矩阵差与该式的相对偏差约7.8e−13；其行和为零，所以库存守恒不受此欠积分影响。刚度被积式仅二次，GS2与GS3差约3.36e−16相对量。质量欠积分确实存在，但在这条保存轨迹上的能量贡献只有−0.00186 J，不是本余额主因；这里没有运行更换质量矩阵后的新PDE轨迹。

非线性`U(c_h)`一般不属于原线性FE试验空间，投影化学势的体内梯度和边界值与连续表达存在差异；这解释了约−0.77809 J的相容性项。高阶16/32/64点核对中，耗散最大差不超过6.67e−16 W，自由能梯度最大差不超过2.28e−13 J/sto，故该项并非尚未收敛的高阶求积主导。旧source耗散与接受态滞后GS2重算的差不超过1.67e−15 W；旧source表面功与同profile、同位电流重算的差不超过7.11e−15 W，排除了把旧公式差异混入“时层贡献”的可能。

**执行与证据边界。** 命令为`julia -t1 --startup-file=no --project=. example/diagnose_particle_energy_balance.jl`，Julia1.11.2、BLAS=1、GKSwstype=100；成功执行退出0，46.09 s。首轮诊断脚本在初末态索引表达式处失败、未进入数值分解循环；修正脚本语法后完成，失败记录保留。没有重跑仿真或调整容差。成功运行记录的12份输入/相关源码SHA与当前文件一致；Solve/CallModel另与此前有效生产记录核对未变，保存态/初态/源功率与原后处理记录一致。本次未额外获取独立开跑前SHA快照，不将上述证据描述成新的完整前后快照验证。

产物：[总分解CSV](output/diagnose_particle_energy_balance/energy_decomposition_J.csv)、[逐区间分解CSV](output/diagnose_particle_energy_balance/interval_decomposition.csv)、[两极汇总JSON](output/diagnose_particle_energy_balance/energy_decomposition_totals.json)、[尺度/恒等式及输入身份](output/diagnose_particle_energy_balance/decomposition_summary.toml)；[退出记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/particle_energy_balance_20261103/result.json>)、[身份核对](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/particle_energy_balance_20261103/identity-check.json>)、[BE/CN分别汇总](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/particle_energy_balance_20261103/startup-time-terms.json>)。独立只读审阅确认源码时层、尺度、矩阵解析差及实际数值分解，无新增执行。

**定位结论：** 原−61.95 J不再整体列为“原因未知”；主要来源是隐式颗粒推进与滞后源评价之间的时层不一致，剩余项已按上述定义分离。后续若修改，应先统一化学能、电功与热源评价的时层合同；仅提高Gauss阶数或移动CSV列不能解决主要问题。本轮保持生产源码、物理参数及温度结果不变；此诊断不构成新增耗散热或完整电芯焓平衡的验收。

## 混合热根本理论与首批焓候选（历史，2026-11-03）

**状态更新：本节保留首批焓候选的实现及静态证据；用户随后要求按PyBaMM实际实现修改，当前公式已由文末“按PyBaMM实现调整mix”取代。** 既有before副本与receipt不覆盖为新候选。

**本批裁决：** 用户要求先修订根本理论、再修源码；随后明确选择“先完成mix，求解器另批处理”。因此本批只接通颗粒焓混合热开关，保留既有Solve/CallModel及源评价时层。此前源滞后诊断仍成立，不能把新增热分项当作时层已修复，也不能用PyECN或PyBaMM温升差额校准新增热源。分支与HEAD沿用上节，已有未提交工作保留。

**理论先行已完成：** [热源§5.3.3](../Theory/06_热源.md)从化学势、完整颗粒熵变化推导

\[
P_{H,\rm mix}=-F\int D\,\partial_c(U-TU_T)|\nabla c|^2dV,\qquad
P_G-T\dot S|_T=P_{H,\rm mix}+P_{\rm rev,surf}.
\]

已有表面BV热不含该颗粒内部梯度项；bulk−surface OCV功另含非均匀储能变化，不可整体当成热再重复相加。现有线性温度OCV使焓势导数为 `Uref'(x)-cell.T0*alpha'(x)`，其中真实锚点298.15 K不等于归一化温标298 K。热源内部保持无量纲，复用颗粒FE梯度及球积分、现有扩散算子和层权重，`area_ratio`仅计一次；几何比gamma及未闭合的电解液/机械能量限制仍保留。相关电化学链接、时间方案、极限检验、文献和导航已同步；独立静态审阅纠正了过强的“必须”表述及E3来源归属。完整单文件未定位，**单文件同步未完成**。

PyBaMM本机24.9.0与官方固定v26.8.0.0的实际混合项仍使用 `U_c`，并配表面熵热、直接进入总热；没有焓势导数修正。上述焓形式是本文按所列假设重排推导，不冒称PyBaMM实现或E3原式。当前Jellyroll/Jellyroll_pyecn两极熵系数为零时，两种混合项相同；非零且随浓度变化时不能混称。来源及阅读范围见[附录C.2f](../Theory/11_附录C_文献引用.md)；在线核实的是固定v26.8.0.0，不声称已核实latest。

**实现范围：** 默认 `opt.mix=false`，独立于 `opt.czm.model="mix"`；ON增加NE/PE有符号焓混合项及总热，OFF不影响扩散。首批支持多SPMe、distributed2D、无力学；支持域外开启应显式拒绝。两极显式解析导数输入 `dUdx`、`d2UdxdT` 对计量比求导，开启时必需，不从缺失函数补零；Jellyroll给出既有OCV的解析导数及明确的零熵导数，Jellyroll_pyecn继承。不开启新AD依赖，不改参数数值、原热边界、电压公式或颗粒推进。新增结构字段会改变序列化布局，本批不添加旧Case/Params快照迁移。

**实现与验证状态：** 9文件候选已形成并完成独立静态审阅：7份src为Option、SetParams、SetCase、ThermalDistributed、Variables、PostProcessing及parameters/Jellyroll；2份example为multispme_thermal_comparison及multispme_thermal_pyecn。新增 `thermal2D Q_mix_NE [W/m3]` / `thermal2D Q_mix_PE [W/m3]` 出口、CSV两分项及独立mix机制，区域NE/PE统计包含本极mix，总热计入一次，strict Joule分组不变。开启示例为建模前 `opt.mix=true`；已有PyECN热物性入口可调用 `run_pyecn_thermal(;mix=true)`，输出至 `example/output/multispme_thermal_pyecn/mix/1C/`，默认OFF仍保留原路径。

静态审阅核对了两极解析导数、真实浓度剖面及FE积分、无量纲系数、入口支持域、分项到总热及CSV消费者。可选导数的 `nothing` 仅表示OFF时不需要的输入，ON缺失显式失败；OFF的零热贡献是开关定义，不是缺失状态兜底。Solve、CallModel、Parallelsolution及用户另一批PyBaMM导出/绘图脚本与本批前SHA相同，HEAD/index未变。增量与身份记录：[incremental.diff](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_enthalpy_source_20261103/incremental.diff>)、[static_manifest.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_enthalpy_source_20261103/static_manifest.json>)，同目录保留本批前9文件副本。

按已有延期约定，本批**未运行Julia、模块加载、测试、仿真或文字基线**，未生成新的JuBat温度曲线；当前状态为“静态审阅完成，待用户评审后统一验证”。本批mix的待验收限值见[§7.2.7](../Theory/08_极限检验.md)；端点Picard、收敛阈值、通量/源同端点及新求解器验收另批处理。已读取 `Simplify/baseline.md`：旧文字门不能证明mix ON通过；OFF兼容性也须结合最终候选及既有dirty差异判断适用性，不重冻结基线。

### 已有PyBaMM mixing ON/OFF导出

用户提供[目录](<D:/OneDrive/Desktop/output/data/jubat/output/export_pybamm_mixing_1c/20261103T114655475453Z>)中的已有结果，本批只读核对，未重跑或修改。其工况为PyBaMM24.9.0、Chen2020、SPMe、5 A（1C）、lumped、h=10 W/(m²·K)，两案独立同初态并由最低电压事件截止。依据[manifest](<D:/OneDrive/Desktop/output/data/jubat/output/export_pybamm_mixing_1c/20261103T114655475453Z/manifest.json>)、[summary.csv](<D:/OneDrive/Desktop/output/data/jubat/output/export_pybamm_mixing_1c/20261103T114655475453Z/summary.csv>)及保存的 `generator_used.py`。

| 工况 | 实际截止 / s | 末温 / °C | mixing / J | 总热 / J |
|---|---:|---:|---:|---:|
| OFF | 3562.325982 | 38.384430 | 0 | 2446.079887 |
| ON | 3565.885858 | 46.906855 | 1519.896686 | 3809.838883 |

共同时间3562.325982 s处，ON温度46.824157 °C，比OFF高8.439727 °C，ON混合项积分1515.060755 J；总热差约1356.097 J包含温度反馈，不等于独立追加混合积分。能量采用1 s输出点及事件终点的梯形积分，并非内部求解步预算；共同截止温度采用线性插值，功率补共同终点后积分。这批h10集总结果不是JuBat h30二维温度的同条件基线，也不能验证非零熵导数下的焓修正。

## 按PyBaMM实现调整mix（2026-11-03，当前候选）

用户明确要求按PyBaMM实际实现修改源码。本次重新核对本机24.9.0的 `base_thermal.py:315–381` 及JuBat实际SPMe温度修正：混合热改用 $U_c(c,T)$，继续保留表面熵热。对现有线性温度OCV，全部归一化后采用

\[
\partial_xU^*(x,T_e^*)=
\mathtt{dUdx}(x)+(T_e^*-T_0^*)\,\mathtt{d2UdxdT}(x).
\]

这是从首批 `dUdx-T0*d2UdxdT` 焓势导数改为对真实 $U(x,T)$ 求导，不新增另一份热源。当前Jellyroll/Jellyroll_pyecn两极熵系数及其导数均为零，所以本工况两种公式相同；这不是新仿真或温度一致性验证。非零熵导数时不能继续使用旧焓候选的限值预期，Theory/06式(5.M9)、相关导航与Theory/08待验收表已同步；完整焓分解保留为理论比较，不称当前近似已完成焓—熵闭合。

**仅3份源码／脚本增量：** `ThermalDistributed.jl` 的两个调用将既有源温度 `T` 与 `param.cell.T0` 显式传入helper；helper使用上式。`Option.jl` 注释及 `multispme_thermal_comparison.jl` 导出说明改为Gibbs型mix。导数参数接口、归一化、默认关闭、独立NE/PE出口、总热单次计入及支持域保持。扩散系数仍复用none颗粒方程的 `Ds*Arrhenius(Eac_D,1)`，不顺带移植PyBaMM的FV、OCV边界正则或扩散温度本构。Solve/CallModel时层修复继续另批处理。

**静态证据与验证边界：** 两调用和一helper签名已核对，相关src的 `git diff --check` 退出0；本次改动未触及表面熵热、SPMe、求解器、导数输入/归一化及已有PyBaMM输出。保护文件SHA、HEAD/index未变；旧焓候选记录保留。本次增量及身份为[新incremental.diff](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_pybamm_source_20261103/incremental.diff>)、[新static_manifest.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_pybamm_source_20261103/static_manifest.json>)。未运行Julia、模块加载、测试、仿真或基线，未更新温度曲线；保持“已修改、静态审阅完成，待用户评审后统一验证”。

**用户审核确认（2026-11-03）：** 用户明确“审核通过按理论修改源码”。本轮核对当前实现与Theory式(5.M9)一致，9份相关文件SHA匹配首批静态记录及后续PyBaMM修订记录（后者3文件覆盖对应项），两极调用均传入真实源温度 `T` 和 `param.cell.T0`；未发现需补改的源码，故保留上一轮已落实的实现，不制造重复增量。已有静态审阅证据继续适用。本轮只更新审核状态，未重跑Julia、测试或基线；当前状态更新为**“用户审核通过，源码已按所选理论落实，待统一数值验证”**。本次审核不改变此前求解器源时层修复另批处理的范围。

## Jellyroll mix ON、1C、h=10运行与PyBaMM温度对照（2026-11-03）

**最终工况以用户纠正为准：** 使用原 `Jellyroll` 参数，1C=5 A、默认初始浓度、`mix=true`、surface冷却、h=10 W/(m²·K)，初温及环境温度298.15 K；多SPMe–distributed2D、无力学/CZM/接触反馈。对照用户提供的PyBaMM24.9.0、Chen2020、mixing ON、lumped已有导出，本次未重跑或覆盖PyBaMM。双方h已一致，热物性、几何、热模型和其他参数仍不同，不能称为全部参数一致的模型验证。

新增入口 [multispme_thermal_mix.jl](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_mix.md>) 复用现有 `run_case`，仅给后者增加 `h_W_m2K` 关键字（默认仍30，本入口显式10），同步更新无量纲对流尺度；未修改生产源码、Jellyroll参数文件或求解器。新增 [plot_jubat_pybamm_mix.py](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_pybamm_mix.py) 从双方已有CSV绘图。图写到 `D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pybamm_mix`，表写到 `D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pybamm_mix`。仓库根 `output` 为外部目录联接，本次参考数据只读。

**本次生产路径运行成功，未达到3600 s即正常触发低压截止。** 请求时长3600 s，实际接受末态3579.5000359999894 s、371行，终止原因为 `voltage_cutoff_low`。末态电压2.481487461960217 V，是现有时间步截止结果，不冒称精确定位2.5 V事件。没有放宽截止、增加预算或补造3600 s数据。配置为nθ20、热网格420单元/441节点、颗粒10/10单元、电化学10/5/10单元、GS2、自动步长0.5–10 s、首步BE及后续CN，热源继续使用既有评价时层。

| 指标 | JuBat本次结果 |
|---|---:|
| 末态全域最低温度 / °C | 49.996363348 |
| 末态全域最高温度 / °C | 50.680867161 |
| 末态FE体积平均温度 / °C | 50.376758811 |
| NE混合热累计 / J | 226.665985028 |
| PE混合热累计 / J | 1266.183691176 |
| 两极混合热累计 / J | 1492.849676204 |
| 全部热源累计 / J | 3844.158831136 |

**温度对比：** PyBaMM在3565.8858582121165 s按自身最低电压事件终止，集总末温46.906855345 °C。这个共同时间处，JuBat均温线性插值为50.073446250 °C，高3.166590905 °C；插值只用于 [共同时间统计](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pybamm_mix/common_time.csv)，绘图及长格式CSV均保留原采样点和各自实际终点。PyBaMM只有一个集总温度，不解释为空间最高/最低或实验测点。红实线/绿点线/蓝点划线分别为JuBat最高/最低/体积均温，黑虚线为PyBaMM集总温度；横轴0–4000 s，纵轴从22.5–47.5 °C扩至22.5–55 °C，避免裁去本次峰值。已实际查看PNG，图例、单位、曲线及差异说明可读。

产物：[原始温度/功率CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_mix/1C/raw_temperature_power.csv)、[热分项CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_mix/1C/heat_components.csv)、[累计热量CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_mix/1C/final_heat_J.csv)、[运行metadata](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_mix/1C/run_metadata.toml)；[对比PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pybamm_mix/temperature_comparison.png)、[PDF](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pybamm_mix/temperature_comparison.pdf)、[SVG](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pybamm_mix/temperature_comparison.svg)、[对比曲线CSV](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pybamm_mix/temperature_comparison.csv)、[实际终点表](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pybamm_mix/endpoints.csv)、[绘图输入及输出身份](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pybamm_mix/plot_manifest.json)。JuBat累计热量沿真实接受区间的BE/CN源积分；PyBaMM参考沿1 s输出和事件端点梯形积分，二者不可直接解释成同一内部能量预算。

**执行与证据边界：** 分支 `codex/src-physics-modularization`、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199` 加现有未提交候选。执行 `julia -t1 --startup-file=no --project=. example/multispme_thermal_mix.jl`，Julia1.11.2、BLAS=1、GKSwstype=100；仿真与身份核对均退出0，求解27.528 s、整进程46.837 s。原导出器的有限值、接受步长、FE均温边界、W/J分项加和、Q4功率、集流体/接触接受热量和源码身份检查全部通过，51项源码/输入在运行期间未变。绘图退出0，14项输入/输出哈希核对一致。证据见 [result.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_jellyroll_h10_20261103/result.json>) 及 [identity-check.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/mix_jellyroll_h10_20261103/identity-check.json>)；后者原始输出含Git换行警告，已完整保留为同目录 `identity-check.log` 并仅提取原JSON对象，未重跑或改变检查结果。

当前状态为**“Jellyroll零熵系数、mix ON、1C、h10生产路径及导出检查通过，温度对比已生成”**；不扩大为全部mix极限、非零熵系数、OFF回归、网格/时间收敛或完整电芯能量闭合已验收。本次未重跑历史文字基线或无关测试。源时层滞后仍按用户约定留待后批处理，新增混合热不代表该问题已修复。

## h10温差来源核对（2026-11-03）

**范围与结论：** 用户要求查差异来源。本次只读已有两条mix ON轨迹、核对实际源码/参数、装配热矩阵及进行固定热源的离线标量响应；未修改生产源码或参数，未调用Solve重跑电化学–热仿真。共同时间3565.8858582121165 s，JuBat均温50.073446250 °C、PyBaMM集总温度46.906855345 °C，差3.166590905 K。证据支持**实际散热面积及总散热系数不同是本次温差的主要解释**；同为h10不能认为热边界已一致，也不能据此称JuBat的mix重复加热。

### 实际热容量和散热边界

| 量 | JuBat真实FE装配 | PyBaMM本次集总模型 |
|---|---:|---:|
| 热体积 / m³ | 1.90037969275e−5 | 2.42e−5 |
| 有效体积热容量 / J/(m³·K) | 2410193.582 | 1767574.303 |
| 总热容量C / J/K | 45.802829381 | 42.775298127 |
| 实际冷却面积A / m² | 0.004433947547 | 0.00531 |
| 总散热系数G=hA / W/K | 0.044339475475 | 0.05310 |
| 均温近似时间常数C/G / s | 1033.0034 | 805.5612 |

JuBat总热容量高7.0778%，总散热系数低16.4982%。外缘缓存19条边（均为真实单元素外露边，没有内部Φ边）贡献A=0.003849215334 m²；surface的双端面域内项贡献A=0.000584732213 m²。内孔与螺旋切口没有另加边对流。依据[外缘装配](../src/ThermalDistributed.jl)、同文件 `apply_cool_method` 的 `2h/H` 项、[层加权热容量](../src/Materialmatrix.jl)及真实网格边缓存。PyBaMM用 `lumped.py:54` 的 `−h_total*A_cooling*(T−Tsurf)`；`thermal_parameters.py:71` 为五层厚度加权ρcp，arbitrary几何直接读取Chen2020的A和V。

不能用JuBat名义完整圆柱的 `cell.cooling_surface=0.004769478630 m²`、`cell.volume=2.02847815298e−5 m³` 或 `cell.mass*cp=49.077528532 J/K` 代替本次FE实际值。实际值由螺旋nθ20、角端点裁剪、外边选择及Q4积分得到；本轮未调查网格收敛或裁决这些几何选择的物理准确性。

JuBat容量均温与输出体积均温的差可由协方差界约束：`|T_C−T_V|≤0.00214792994*(Tmax−Tmin)`，原末态上界仅0.0014703 K。因此3.17 K不能归结为这两种均温定义。分布式温度仍会影响边界散热，这与均温定义差是两件事。

### 同一时间的热量及固定源响应

| 热量 / J | JuBat | PyBaMM | Ju−Py |
|---|---:|---:|---:|
| 电输运电功（不含集流体/接触） | 1244.671995 | 1122.201507 | +122.470488 |
| 界面反应 | 1095.873924 | 1167.740689 | −71.866765 |
| 颗粒mix | 1474.692176 | 1519.896686 | −45.204510 |
| 全部热源 | 3815.238096 | 3809.838883 | +5.399213 |

总热差仅0.1417%；两边可逆熵热均0，集流体累计均约1e−6 J，接触热均0。电输运组的配对为JuBat严格Joule加有符号EL浓差电功（扣除独立集流体/接触）对PyBaMM原生Ohmic（扣除集流体）；后者含 `−i_e·∇φ_e`，不能只与JuBat严格Joule相比。这里是已耦合求解轨迹的记账差，不把各行热量差直接作为温差的因果份额。

固定保存的Q(t)，用 `C*d(T−Tamb)/dt=Q(t)−G*(T−Tamb)` 逐区间解析积分，不重算电化学或温度反馈、不拟合参数。在共同截止时：

| 固定源诊断 | 温度 / °C |
|---|---:|
| JuBat Q、JuBat C/G | 49.823539 |
| 同一JuBat Q、同一C，仅换PyBaMM G | 46.378755 |
| 同一JuBat Q，再换PyBaMM C | 46.605694 |
| PyBaMM Q、PyBaMM C/G | 46.883168 |

仅换G使该低阶估计降低3.444784 K，再换C增加0.226940 K，支持较小散热系数足以解释当前温差量级；在同一PyBaMM C/G下，JuBat热源时序反而给出低0.277473 K的结果。标量模型相对原轨迹全时最大误差为JuBat0.249785 K、PyBaMM0.023711 K，不能用它声称精确重现二维场，或把上述交换顺序的温差当作完整耦合的独立因果贡献。

### 剩余电化学与离散差异

已核实以下差异，但本轮未逐项做相同状态或单因素耦合对照，不分配其全程因果份额：

- **固相有效电导：** JuBat在 `SPMe.jl:171` 和 `ThermalDistributed.jl` 使用 `σeff=σ*eps_s`，NE/PE为161.25/0.1197 S/m；PyBaMM Chen2020固相Bruggeman指数0，对应215/0.18 S/m。相同局部电流下JuBat固相欧姆热会更大。
- **电解液近似：** JuBat按NE/SP/PE分别平均κ，并使用 `(〈ce〉p−〈ce〉n)/ce0` 浓差线性式；PyBaMM默认Composite conductivity按全域平均浓度评价κ，保留局部 `log(ce/ce_av)` 电势项。依据 `SPMe.jl:172–181`、`ThermalDistributed.jl:377–407` 与PyBaMM `electrolyte_conductivity/composite_conductivity.py:27–31,67–83,116–147`。
- **BV平均顺序：** JuBat先平均j0，再求 `asinh(j/(2〈j0〉))`；PyBaMM先求局部η，再积分a*j*η。依据 `SPMe.jl:163–168`、PyBaMM `inverse_butler_volmer.py:36–68,95–97` 和 `base_thermal.py:133–138,159–167`。反应热差不能全部归给温度反馈。
- **mix离散：** 当前连续公式及Ds本构相同，两极熵系数与导数均0；JuBat用10单元FE内部梯度，PyBaMM用20点FV且梯度含表面Neumann通量、映射至节点再平方。初始均匀浓度的已存Qmix分别为0与0.0646986653 W，证明初期离散差异，尚不能将全程−45.2045 J都归给该项。
- **时层：** JuBat接受左端化学/温度组装源、首BE后CN；PyBaMM自适应耦合求解。JuBat本次累计按保存BE/CN区间源计算，PyBaMM按1 s输出及事件终点梯形积分。不能套用另一条Jellyroll_pyecn/h30/no-mix轨迹的−61.95 J余额；时层修复继续按约定另批处理。

已经相同的主要电化学输入包括电极/隔膜厚度、粒径、Ds、De和κ函数、孔隙率/活性分数、液相Bruggeman、迁移数、热力学因子、k及活化能、初始/最大浓度；不是整套电化学参数完全不同。小差别包括JuBat动力学Arrhenius参考298 K、PyBaMM298.15 K，以及石墨OCV首项1.97938对1.9793，不拔高为温差主因。

> 2026-11-18 归档说明：本节及后文的 `codexscratch` 命令保留原运行路径。复现时先按[探针归档清单](../../../lib知识库/lib-knowledge-base/raw/repos/jubat/diagnostics/2026-11-18-jubat-one-off-probes/README.md)把相应脚本恢复至匹配版本的 JuBat 工作区；不要直接在知识库运行。

**证据和复现：** [诊断脚本](D:/OneDrive/Desktop/output/postprocess/diagnose_jubat_pybamm_mix.py)、[热参数与边界](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_jubat_pybamm_mix/thermal_properties.json)、[真实装配参数](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_jubat_pybamm_mix/thermal_properties_jubat.toml)、[记账与响应总表](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_jubat_pybamm_mix/accounting_summary.json)、[热分项CSV](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_jubat_pybamm_mix/accounting_components.csv)、[固定源响应CSV](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_jubat_pybamm_mix/accounting_fixed_source_replay.csv)。执行 `julia -t1 --startup-file=no --project=. codexscratch/diagnose_thermal_properties.jl`（BLAS=1、GKSwstype=100，只装配）、`python codexscratch/complete_thermal_properties.py`、`python "D:/OneDrive/Desktop/output/postprocess/diagnose_jubat_pybamm_mix.py"`，最终均退出0。相关JuBat及PyBaMM源码身份与原运行记录匹配，CSV身份、有限值、原积分增量和分项加和检查通过；HEAD沿用上节。后续若进行参数匹配对照，应先明确实际总热容量及散热面积，保持h=10，再核对电化学近似；本次不擅自实施这些模型变更。

## 图4(c)(d)仿真曲线与Jellyroll_pyecn、mix ON、h30双倍率数据（2026-11-03）

**本次范围：** 按用户提供的高分辨率图4，重新提取(c)1C和(d)2C的红色核心、绿色表面仿真虚线；两种倍率均运行Jellyroll_pyecn、mix ON、surface冷却、h=30 W/(m²·K)，请求最长3600 s。用户随后明确四条文献曲线起点为 **(0 s, 25 °C)**；该起点作为用户确认锚点加入，不冒充可见像素。JuBat本次初温、环境温度均为298.15 K，已满足此初始条件，无需因文献锚点补充而重跑。

### 文献数据与可追溯性

图源为用户的 `C:/Users/user/Downloads/1-s2.0-S0378775324006530-gr4_lrg.jpg`，2370×2798像素，与文献目录的 `publisher_fig4_highres.jpg` 字节相同，SHA256为 `bb8ae821d4acf09b731cc2a423ff9b47e1619b3f070cd3652330f62a2de09d73`。沿用原目录元数据的DOI `10.1016/j.jpowsour.2024.234701` 和图号4；本次未重新检索论文工况。

[数字化脚本](D:/OneDrive/Desktop/output/postprocess/digitize_literature_temperature.py) 用实际刻度标定坐标，以深红/深绿颜色及曲线区域筛选仿真虚线，逐像素列取中位数，不平滑、不外推末端。实验浅色实线、Top曲线和图例排除。三个像素对应的温度尺度约为1C的0.1072 °C、2C的0.3004 °C，仅是像素敏感度，不代表统计置信区间。原始像素观测保留在 [observed_dark_pixel_columns.csv](D:/OneDrive/Desktop/output/data/plot_tables/digitize_literature_temperature/observed_dark_pixel_columns.csv)；虚线间隙及起点到首个观测的插值另存 [绘图插值表](D:/OneDrive/Desktop/output/data/plot_tables/digitize_literature_temperature/li2024_plot_interpolated_points.csv)，不并入原始观测。

替换目标为 [li2024_reference_points.csv](<D:/OneDrive/Desktop/output/data/literature_temperature/li2024_comparison/li2024_reference_points.csv>) 中四组 `kind=simulation`、`variable=core_C/surface_C`、`rate=1C/2C`。最终点数依次为1C核心469、1C表面497、2C核心477、2C表面465，每组包含一个 `evidence=user_confirmed_anchor` 的(0,25)点。其像素坐标是标定投影，不是实测位置。原1C表面首个像素观测(0.517732 s,24.978556 °C)仍保留，未人为截到25 °C。

其他8条实验/电压曲线及其元数据保持不变。两次安装分别保存原版和锚点修订前版本，回执记录备份路径、输入/输出SHA及保留性检查：[首次替换回执](../docs/_work/codexscratch/li2024_sim_cd_replacement_20261103/install_receipt.json)、[锚点修订回执](../docs/_work/codexscratch/li2024_sim_cd_anchor_20261103/install_receipt.json)。[最终叠图QA](D:/OneDrive/Desktop/output/postprocess/figures/digitize_literature_temperature/li2024_sim_cd_QA_anchor_20261103.png)已实际查看：四条提取曲线沿仿真虚线，蓝星标示用户初值；[数字化manifest](D:/OneDrive/Desktop/output/data/plot_tables/digitize_literature_temperature/digitization_manifest.json)分列原始观测、虚线插值及锚点插值来源。

### 1C、2C运行和绘图输入

新增 [运行入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_pyecn_mix.md>) 复用既有 `run_case` 及Jellyroll/Jellyroll_pyecn参数预检，仅切换参数文件、mix及输出路径；未修改生产源码、参数文件或求解算法。1C=5 A、2C=10 A，默认初始浓度，关闭力学/CZM/接触反馈，保留既有集流体I²R热。网格为nθ20、热420单元/441节点、电化学10/5/10、颗粒10/10、GS2；自动步长0.5–10 s、首步BE后续CN、截止窗口2.5–4.2 V。输出元数据确认两种倍率的实际边界h均为30。

| 指标 | 1C | 2C |
|---|---:|---:|
| 请求最长时间 / s | 3600 | 3600 |
| 实际接受末时刻 / s | 3579.500036 | 1735.000036 |
| CSV行数 | 371 | 235 |
| 末态最低温度 / °C | 35.524400 | 56.879098 |
| 末态FE体积均温 / °C | 36.062050 | 58.502233 |
| 末态最高温度 / °C | 36.490647 | 59.789770 |
| 全部热源累计 / J | 4127.788650 | 6936.658030 |
| 两极mix累计 / J | 1492.848467 | 2495.396538 |

两种倍率均正常触发 `voltage_cutoff_low`，没有延长截止或补造3600 s数据。主要绘图输入：[1C温度/功率CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn_mix/1C/raw_temperature_power.csv)、[2C温度/功率CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn_mix/2C/raw_temperature_power.csv)，横轴 `time_s`，温度列 `T_min_C`、`T_max_C`、`T_volume_avg_C`。各目录另含 `heat_components.csv`、`final_heat_J.csv` 和 `run_metadata.toml`。JuBat最低/最高温度是全域热节点极值，不能直接宣称为文献表面/核心传感器测点。现有 `plot_multispme_thermal_comparison.py` 仍筛选实验数据，本次未改绘图消费者；使用新文献仿真数据时须显式选择 `kind=simulation`。本次交付绘图数据与数字化QA，未生成新的JuBat—文献对照曲线图。

**执行与验证边界：** 分支 `codex/src-physics-modularization`、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199` 加运行时未提交候选。命令 `julia -t1 --startup-file=no --project=. example/multispme_thermal_pyecn_mix.jl`，Julia1.11.2、BLAS=1、GKSwstype=100，进程退出0。原导出器的有限温度/功率、正接受步长、FE均温边界、W/J分项加和、Q4功率、公开集流体/接触接受热量及源码前后身份检查通过；额外记录所包含参数预检入口的SHA。见 [运行回执](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_pyecn_mix/run_receipt.json>)、[参数预检](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn_mix/parameter_preflight.toml)、[入口依赖身份](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_pyecn_mix/entry_dependency.toml)、[运行时源码差异](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_pyecn_mix/source_worktree.patch>)。本次不扩大为网格/时间收敛、完整物理验收或新文字基线通过；热源时层继续沿用当前实现，求解器修复仍另批处理。

### 最新CSV的JuBat—文献仿真温度对比图（2026-11-03）

按用户后续要求，新增 [plot_jubat_literature_mix.py](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_literature_mix.py)，只读上节两组JuBat CSV及更新后的文献CSV，显式选择 `kind=simulation`。文献核心/表面用深红 `#FF0000` / 深绿 `#008000` 虚线，JuBat全域最高/最低温度用浅红 `#FF9999` / 浅绿 `#99CC99` 实线；图例明确区分两类空间量，不绘制均温或Top。保留四条文献用户确认的(0 s,25 °C)锚点及所有后续原始点，以折线连接，不平滑、不外推、不重采样JuBat，也不统一终点。1C中段温度回落为保存的模型结果，绘图未修改。

坐标参照高分辨率原图：1C为x=[−500,4000] s、y=[22.5,47.5] °C，主刻度1000 s/5 °C；2C为x=[−100,2000] s、y=[20,90] °C，主刻度500 s/10 °C；次刻度为主间隔的一半，白底四边框、无网格。两种倍率的八条曲线均无数据点超出坐标范围。此前通用绘图脚本的2C左界−250 s不适用于本次高分辨率原图，因此本次使用−100 s。

产物：[1C PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_mix/temperature_1C.png)、[2C PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_mix/temperature_2C.png)、[双面板PNG](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_mix/temperature_1C_2C.png)，各自另有同名PDF和可编辑SVG；[绘图长表CSV](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_literature_mix/temperature_comparison.csv)保存模型/文献、变量、实际时间、温度和证据类型，[plot_manifest.json](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_literature_mix/plot_manifest.json)记录输入/输出SHA、软件版本、筛选条件、颜色、坐标及各条曲线点数/初值/终点。输入身份与上节运行metadata和文献安装回执一致。

本次仅执行 `python "D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_literature_mix.py"` 绘图，未运行Julia、未修改生产源码/参数、未改写外部文献数据或旧绘图脚本的实验数据筛选语义；运行数据检查与图示审阅仅适用于本次图件，不代表新增模型验收。

### 1C中段温度回落的热收支核对（2026-11-03）

用户询问正内热源为何出现降温。本次只读最新Jellyroll_pyecn、mix ON、h30的1C轨迹，另用同一生产装配计算热容量及对流权重，未调用Solve、未修改参数或生产源码。结论：中段源功率仍为正，但低于边界散热，电池释放已储存热量；正热源本身并不要求温度单调上升。

保存的全域最低/最高/FE体积均温在1789.500036–2949.500036 s共同连续下降116步，分别回落0.583178/0.637209/0.613319 K，均温由34.031800降至33.418482 °C。不是仅最高温位置变化或绘图插值造成的现象。真实FE热容为54.0000941811 J/K，外壁/双端面散热系数为0.115476460029/0.017541966395 W/K，合计G=0.133018426424 W/K，C/G≈405.96 s。

对流装配的节点权重均为正，故真实节点场的瞬时散热满足 `G*(Tmin−Tamb) ≤ P_loss ≤ G*(Tmax−Tamb)`。把左右端的这两个界按求解器实际BE/CN权重积分，可独立比较实际区间入热，不必用 `Q−C*dT/dt` 反推散热。

| 实际步末时间 / s | FE体积均温 / °C | 区间入热 / W | 区间散热下界 / W | 区间散热上界 / W |
|---|---:|---:|---:|---:|
| 1999.500036 | 33.943238 | 1.100876 | 1.131650 | 1.237013 |
| 2399.500036 | 33.573547 | 1.056794 | 1.084881 | 1.185837 |
| 2799.500036 | 33.444534 | 1.065051 | 1.068274 | 1.167682 |
| 3199.500036 | 33.755309 | 1.297194 | 1.105578 | 1.207773 |

下降段106/116个区间的散热下界已超过正入热（右端1839.5–2889.5 s），独立证明其中确实散热占优；转折附近上下界较宽，不能仅凭它确定净功率符号。容量均温和体积均温的偏差全程上界0.000541 K，远小于0.613 K回落；以C乘均温变化估计的储能变化−33.119257 J，因均温定义引入的误差界±0.046660 J。

源功率中段主峰1259.500036 s至谷2329.500036 s，由1.194835降至1.054719 W（−11.73%）；区间实际入热对应下降0.140093 W。native分项变化为PE mix −0.134118 W、NE mix −0.020062 W、反应热+0.013963 W、EL +0.000102 W、Joule约不变、熵热0。正极mix减小是这段总功率下降的主要记账来源；两极mix仍非负，所有时刻总热源为正，熵热全程零，EL仅初始两行有约−6.34e−17 W舍入量。末段NE mix及反应热上升，入热重新超过散热，温度回升。

恒流不保证恒定发热：[ThermalDistributed.jl](../src/ThermalDistributed.jl)的反应热依赖过电势，mix依赖OCV浓度导数和颗粒浓度梯度平方。两者均随状态演化。这里只确认分项功率趋势；最新CSV没有颗粒化学态，不能把PE mix下降唯一归因于OCV斜率而排除梯度演化。均匀温度近似 `T_eq=Tamb+Q/G` 下，以上源峰/谷对应平衡温度约33.98/32.93 °C，说明为何正源下降可驱动已升温的电池冷却；它不替代二维FE温度场。

证据：[只装配脚本](../../../lib知识库/lib-knowledge-base/raw/repos/jubat/diagnostics/2026-11-18-jubat-one-off-probes/codexscratch/diagnose_1c_thermal_properties.jl)、[实际热参数与权重](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_1c_temperature_decline/thermal_properties.toml)、[离线诊断脚本](D:/OneDrive/Desktop/output/postprocess/diagnose_1c_temperature_decline.py)、[总表](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_1c_temperature_decline/summary.json)、[实际时刻表](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_1c_temperature_decline/key_times.csv)、[热源分项变化](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_1c_temperature_decline/source_attribution.csv)、[区间热收支界](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_1c_temperature_decline/interval_balance_bounds.csv)、[温度与功率诊断图](D:/OneDrive/Desktop/output/postprocess/figures/diagnose_1c_temperature_decline/temperature_source_cooling_bounds.png)。执行Julia1.11.2 `-t1 --startup-file=no --project=. codexscratch/diagnose_1c_thermal_properties.jl`（只装配，BLAS=1、GKSwstype=100）及 `python "D:/OneDrive/Desktop/output/postprocess/diagnose_1c_temperature_decline.py"` 均退出0；3个CSV身份、51项运行时源码身份、BE/CN区间积分与分项加和核对通过。PNG已实际查看。

本次没有完整节点温度历史，不能恢复精确FE储能并验收离散能量残差。源仍由accepted-left状态计算，既有时层滞后未修复；本次使用保存的实际区间源及同区间对流界解释当前轨迹，不据此宣称时层误差已排除或与文献温度已经吻合。

### 与Shen Li 2024图4温差的分层分析（2026-11-03）

本次核对最新1C/2C的Jellyroll_pyecn、mix ON、h30保存轨迹和图4仿真数字化值，读取[论文正式出版版](https://pure.coventry.ac.uk/ws/portalfiles/portal/94810489/Amietszajew2024VoR.pdf)（DOI 10.1016/j.jpowsour.2024.234701），不把另一篇2021五种极耳热量柱图或公开PyECN默认运行当成本图的原始热源。没有修改生产源码、参数或原始CSV，没有重跑电化学–热仿真。

**首先存在显著空间温度跨度不足，而不只是整体温度偏移。** 下表都在双方支持域内，按保存点线性插值到同一时间；文献为核心/侧表面测点，JuBat为全域极值，后者不冒充同位置观测。

| 工况/时刻 | 文献核心 / °C | 文献表面 / °C | JuBat最高 / °C | JuBat最低 / °C | JuBat跨度 / 文献跨度 |
|---|---:|---:|---:|---:|---:|
| 1C，1000 s | 33.112 | 31.172 | 33.189 | 32.494 | 35.8% |
| 1C，3400 s | 41.555 | 37.606 | 34.897 | 34.059 | 21.2% |
| 2C，1000 s | 54.975 | 46.765 | 54.228 | 51.745 | 30.2% |
| 2C，1650 s | 66.047 | 53.523 | 57.656 | 54.905 | 22.0% |

2C在1000/1500/1650 s同时出现全域最高温低于文献核心、全域最低温高于文献表面，故在现有JuBat温度场中换选节点也不能同时覆盖文献两个点。1650 s的跨度差为12.524−2.751≈9.773 K，远大于图像3像素约0.300 K的温度尺度。这个事实要求独立核对空间传热和源分布；不宜用统一增热或仅调h来拟合。固定源条件下单一h主要影响整体温升，完整耦合温度反馈的影响尚未做单因素检验。

**已核实的模型差异：** 论文§2.1/§3.2/§4.1及图4包含三维轴向、壳体、核心填充和极耳热路径，侧表面h30，正负极耳采用实测温度Dirichlet边界；核心/表面位于中高度。图4是模型验证，使用表面反馈的Kalman估计在§4.2，不能用“图4被KF强制贴合”解释差距。电学为按多温度及1C/2C试验辨识的串联R与三RC网络，热源包含电阻损耗及可逆熵热。JuBat此批仅匹配层材料lambda/rho/cp，保留原几何/层厚、电化学和穿箔电流路径；二维截面没有轴向/壳体温度场，端面散热以全截面 `2h/H*(T−Tamb)` 项表达。因此h同为30和材料物性相近，并不构成同一边界/结构/发热模型。

**发热时序：** 当前两倍率mix已开启并贡献约三分之一累计热量（如1C3400 s为1337.92/3813.20 J；2C1650 s为2277.85/6474.12 J），熵热仍严格为零。上节已定位1C正极mix下降导致源功率中段减小、热收支转为散热占优。这说明JuBat曲线形状的直接机制；论文没有提供本图对应的原始分项热源CSV，本次不能把两图温差定量分配给熵热、RC、mix、集流体或任一单项，也不能靠再加正热源来宣称对齐。

**生产传热源码与只装配诊断：** [Materialmatrix.jl](../src/Materialmatrix.jl)采用各层串联径向、并联周向导热率并在高斯点旋转，实际径向约1.15341–1.15353、周向约24.1434–24.1566 W/(m K)，没有简单的径向/周向交换。论文给出的径向1.17相近；论文37.91为轴向量，不能直接拿来与本模型周向量比较。Φ配对最大坐标差2.06e−16 m，未发现跨不同半径合并节点的拓扑短路；两模型都采用电极—集流体完美热连接，不能把该假设单独列为新增错误。

对真实20/40/80角段网格，施加节点规定场u=r、r²（仅用于矩阵诊断，不是物理温度推进），用生产梯度和张量分解径向/周向能量，并以同一高斯点的解析径向梯度积分为参照：

| 每圈角段 | u=r的周向/径向能量 | u=r总能量/解析参照 | u=r²总能量/解析参照 |
|---|---:|---:|---:|
| 20 | 17.50% | 1.19453 | 1.21355 |
| 40 | 4.32% | 1.04752 | 1.05113 |
| 80 | 1.08% | 1.01181 | 1.01217 |

结果确认粗Q4直边网格的径向插值梯度带有周向分量，被较大周向导热率放大；20段规定场的导热二次型高约19–21%。生产矩阵能量与分解能量相对差最大7.54e−14。该离散偏硬方向与温差偏小一致，量级值得处理，但规定场能量误差不是瞬态温差误差，不能推断它解释全部或固定比例的曲线差距。

**边界与后续优先级：** 当前已证实温度跨度不足、源时序/校准不一致，以及粗角网格规定场偏硬；未得到各因素的耦合因果份额。若后续继续，应先用相同给定热源核对径向热响应和角向收敛，再选择与文献相容的轴向/壳体/极耳边界及测点映射，最后对齐电学和热源时序。此前源时层问题仍保留；不因本次分析自动实施源码修改或调整h、mix、熵系数。

证据：[同刻分析脚本](D:/OneDrive/Desktop/output/postprocess/diagnose_shenli_temperature_gap.py)、[同刻温度CSV](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/same_time_temperature_comparison.csv)、[同刻热量CSV](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/same_time_heat_accounting.csv)、[支持域与图像尺度](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/support_ranges.csv)、[同刻分析metadata](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/summary.json)、[径向patch脚本](../../../lib知识库/lib-knowledge-base/raw/repos/jubat/diagnostics/2026-11-18-jubat-one-off-probes/codexscratch/diagnose_radial_patch.jl)、[patch CSV](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/radial_patch.csv)、[patch metadata](D:/OneDrive/Desktop/output/data/plot_tables/diagnose_shenli_temperature_gap/radial_patch.json)。Python离线分析、Julia1.11.2单线程只装配诊断均退出0，六个运行CSV与各自metadata哈希一致，径向诊断所用源码与完成运行身份一致；HEAD仍为2d469b3957e8ce3c41dd99ed2059d5cff2040199加当前未提交候选。本次证据不等于完整时间/网格收敛或模型物理验收。

### 同一给定热源的径向响应与每匝分段收敛（2026-11-03）

按用户要求，仅推进热传导，冻结发热输入，比较每匝nθ=20/40/80/160。使用Jellyroll_pyecn、h=30 W/(m² K)、surface冷却、初温/环境25 °C，生产热容量、各向异性导热、热源载荷及边界装配；力学/CZM/接触反馈关闭，不推进电化学。新增[诊断脚本](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/fixed-source-thermal-convergence.md>)，所有输出在[固定源诊断目录](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/)。未修改生产源码或参数文件。

**固定输入与时间定义：** 第一组每个网格均施加总计1 W、体积均匀的稳态热源。另两组使用最新mix ON的1C/2C `Q_total_applied_interval_avg_W`，保留原始接受时间和步长，末时刻分别3579.500036/1735.000036 s。mix已包含在输入总功率，不再次计算或叠加。各网格以实际FE体积归一，使同一时间区间的总W完全相同；这是统一空间源的传热诊断，不是原来非均匀电化学热源场的重放。使用生产M/K/F，在诊断入口做首步BE、后续CN的线性求解；固定区间平均源同时施加于该区间两端，不再对相邻区间的平均值二次平均。内部仍用归一化量，导出恢复SI。未调用Solve，没有修改既有热源时层算法。

**新发现及其单因素核对：** 拓扑检查发现，生产选择的内/外弧各仅nθ−1条边；全部外露边还包含一条漏选内弧、一条漏选外弧及两条真实径向切边。20段漏选外弧长3.058331 mm，160段为0.383889 mm，确实减少侧面对流，而非仅改变均温观测。生产网格以floor截取末角，边界识别却使用理论末角窗口，因此不能把该生产网格序列的全部变化归为导热插值误差。保留原生产边界结果后，增加诊断专用完整外弧模式：由Q4单元局部(2,3)的count-one外露边施加侧面对流，局部(4,1)取完整内弧；两条径向切边不加对流，端面项不变。只替换诊断case的边缓存，未修复生产边界。两种模式的径向观测统一为完整内弧与完整外弧的弧长加权均温差，不用全域极差冒充径向差。

| 每匝nθ | 1 W原生产边界径向差 / K | 1 W完整外弧对流径向差 / K | 完整外弧固定1C源末态径向差 / K | 完整外弧固定2C源末态径向差 / K |
|---:|---:|---:|---:|---:|
|20|0.665305|0.668158|0.937854|2.849372|
|40|0.749152|0.750730|1.049549|3.191503|
|80|0.773502|0.774306|1.081394|3.289074|
|160|0.780009|0.780412|1.089634|3.314328|

完整外弧模式下，20段的1 W径向差比160段低14.38%；80→160增加0.006106 K（相对160为0.782%）。1C/2C末态80→160分别增加0.008241/0.025253 K，约0.756%/0.762%。1 W全域极差为0.696782/0.782671/0.807169/0.813509 K，80→160相差0.006340 K。160仅为本组数值参照，不是解析真值；本次报告相邻细化变化，不自定验收阈值。

补全外弧不能消除粗网格径向温差偏小，但对整体温升有可分辨影响：1 W、20段FE体积均温由32.833831降至32.509327 °C；160段由32.552024降至32.513703 °C。完整外弧下20→160均温只变化0.004377 K，而径向差仍变化0.112254 K。因此“整体均温较稳定”和“径向温差已稳定”是不同判断。此结果支持前述粗Q4径向插值偏硬确有温差影响；不能把全部温差变化归为单一矩阵误差，因为实际多边形体积仍从1.900380e−5变到1.935304e−5 m³，热容从54.000094到54.992632 J/K。完整外弧总散热系数由0.138982到0.139912 W/K，原生产边界则为0.133018到0.139163 W/K。

**验证与适用范围：** 两模式单位源积分为1 W（舍入精度），稳态散热为1 W，最大逐区间能量残差低于3e−10 J。独立后处理使用保存节点温度、热容及边界权重重算储能、散热和完整弧均温；相同倍率在全部网格使用相同源与时间数组。实际运行Julia1.11.2、单线程、BLAS=1、GKSwstype=100，两次进程退出0；命令为 `julia -t1 --startup-file=no --project=. example/fixed_source_thermal_convergence.jl` 及添加 `--full-outer-arc` 的第二次运行，后者没有重跑原模式。[执行记录](<D:/Graduate student/实验数据/JuBat_20261118_workspace/fixed_source_thermal_convergence/>)是工具输出的转录，明确不冒充重定向原始日志。源码前后哈希与原1C/2C运行身份相同，分支/HEAD仍为codex/src-physics-modularization / 2d469b3957e8ce3c41dd99ed2059d5cff2040199加原未提交候选。

本次核对的是现有螺旋热网格的每匝分段收敛，未独立细分层厚、改变时间步长或重跑完整电化学–热耦合，不能称完整空间/时间收敛或文献物理验收。当前已确认生产外弧漏选；后续若修复，应在生产构网/边界入口处理，而非通过调整h或热源补偿。本次不自动实施该源码修复。

产物：[统一观测汇总CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/convergence_common_observation_summary.csv)、[边界模式影响CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/boundary_mode_effects.csv)、[边拓扑覆盖CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/boundary_topology_coverage.csv)、[完整外弧逐网格数据](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/full_outer_arc/)、[绘图与独立核对脚本](../../../output/postprocess/plot/plot_fixed_source_thermal_convergence.py)、[收敛总图](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_thermal_convergence/figures/fixed_source_common_arc_convergence.png)。原模式与完整外弧模式各自保存节点场、网格、温度/热收支CSV、run_manifest，执行记录已移至实验数据目录；求解时脚本身份与后来仅文案修订的身份分列，未把不同版本混写。

### 生产边界改用实际构网索引（2026-11-03）

用户批准“修复：复用构网索引”。**状态：已修改，待用户评审/统一数值验证。** 本轮未运行Julia、测试、基线或重绘温度曲线；上节诊断数值仍属于修复前生产候选及其诊断专用完整外弧对照，不能当作本批源码已经验证的结果。

[Jellyrollmodel.jl](../src/Jellyrollmodel.jl)复用seed已有`inner_nodes`、`outer_nodes`、`interface_pairs`和`merge_map`，没有新增结构字段。整条内螺旋节点数减去Φ配对数即每圈分段数；首、末各截取`nθ+1`个节点，merged路径用既有映射，unmerged路径用原节点号。相邻节点直接生成`nθ`条弧边，保留跨匝连接端点；不会把径向切边或未合并Φ界面计入外侧对流。按当前均匀构网合同，这些弧边覆盖实际起/末端的一整圈`2π`，不依赖理论Rout反推末角，也不把螺旋首尾绑定成闭合圆。

机械边界同步复用`CzmSubmesh.phi_pairs`及`thermal_elem_map`确定每圈分段数，直接从传入的bonded/CZM实际单元连接提取第一层首圈、末层末圈节点，避免原始号与Φ合并/CZM复制后的编号混用。逐层`start_nodes/end_nodes`、a/b定位及`inner∪a`、`outer∪b`规则保持。没有改变网格坐标、Φ连接、CZM本构或力学边界选项。

旧`edge_boundary`几何反算实现及导出移除；`identify_boundary_nodes(mesh,param[,opt])`改为`identify_boundary_nodes(mesh,seed;use_merged=true)`，仍返回内外节点布尔标记。未合并网格须显式传`use_merged=false`。仓库非归档直接消费者已同步；没有保留自动猜测参数或几何兜底。`apply_convection_bc`未收到显式边缓存/节点标记时直接读取case的生产边缓存；缺失即KeyError。ring的显式节点标记路径保持。

本批源码仅涉及Jellyrollmodel、ThermalDistributed的边缓存选择和JuBat导出；既有collector/mix等未提交改动保留。另适配现存固定源脚本、`verification/thermal_2d_vs_lumped_vs_pybamm.jl`及两个`codexscratch/diagnose_*thermal_properties.jl`调用，未改历史输出、输入哈希门、snapshot或归档源码。限定文件`git diff --check`通过；调用搜索和静态审查核对了合并/未合并、完整弧节点链、切边排除及机械特殊端点合同。范围差异见[本批差异](../../../lib知识库/lib-knowledge-base/raw/repos/jubat/diagnostics/2026-11-03-jubat-seed-boundary-index-fix/codexscratch/seed_boundary_indices.diff)：该文件按读取过的改前片段重建，仅作改动定位，不冒充运行前完整源码备份或数值证据。

分支/HEAD仍为`codex/src-physics-modularization` / `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加未提交候选，未提交或暂存。后续统一验证应核对各网格完整`nθ`条弧边、merged/unmerged对应、实际h乘弧长面积的散热量，以及bonded/CZM特殊端点和适用生产路径。已有固定源脚本的旧输入源码身份门及snapshot身份门保留，不能绕过它们将历史证据报为新候选通过；既有文字基线也不自动重冻。

### 继续核对冷却路径与电学产热（2026-11-03）

**范围：** 读取当前源码、原运行配置、论文正文与用户已有补充材料，并对保存CSV重新核算共同时间区间；未修改生产源码/参数，未运行Julia或PyECN。当前JuBat源码仍含上节尚未数值验证的边界修复；以下保存轨迹早于该修复。此前mix OFF的热量缺项判断不能直接套用到当前mix ON轨迹。

#### 三个对象的冷却条件不能混用

| 路径 | JuBat：Jellyroll_pyecn、surface、h30 | 本地PyECN普通圆柱/导出preset | Shen Li 2024图4 |
|---|---|---|---|
| 侧面 | 裸卷芯外弧对流 | 壳体侧面对流 | 侧壁h30 |
| 端部 | 整个截面分摊双端面对流`2h/H` | 壳体顶、底也施h30 | B/G镍焊片实测温度Dirichlet |
| 空间结构 | 二维横截面，无轴向/壳体/核心填充温度场 | 三维、有壳、SepAir核心 | 三维、壳体、隔膜填充核心 |
| 壳体材料参数 | 未建模 | ρ8050、cp420、λ45 | 表1为ρ2702、cp903、λ238 |
| 比较观测 | 全域节点极值/FE均温 | 三维节点 | 中高度轴心和侧面测点 |

论文依据：[正式发表版](https://pure.coventry.ac.uk/ws/portalfiles/portal/94810489/Amietszajew2024VoR.pdf)，正文§2.1、表1、§3.1、§4.1。图4为模型验证，不能与后面的KF表面反馈混为一谈。PyECN依据本地`D:/Graduate student/pyecn`的`pyecn/cylindrical.toml`及实际`output/export_cylindrical_csv/steps_3600/cylindrical_csv.toml`，`cylindrical.py:903–931`装配AllConv；该仓库HEAD为32540fe且有本地修改，不称为论文原始运行配置。

当前[端面项](../src/ThermalDistributed.jl:125)来自轴向降维闭合。若上下端面向外热流为`q_top/q_bottom`，截面方程的端部项是`−(q_top+q_bottom)/H`；取完整端面相同对流系数并近似端面温度等于截面温度，才得到`−2h(T−Tamb)/H`。局部焊片Dirichlet的热流还取决于轴向传热和施加区域，不能直接由相同h换算。h30、H=0.065 m时该系数为923.0769 W/(m³ K)。旧完整外弧nθ20诊断的端面G=0.01754197 W/K，占总G=0.13898217 W/K的12.62%；这是散热导纳份额，不是温差的因果份额。

[Jellyroll_pyecn](../src/parameters/Jellyroll_pyecn.jl)只对齐五材料λ/ρ/cp，仍保留PE/NE/SP/Al/Cu厚度75.6/85.2/12/16/12 μm，不能称为整体热模型已匹配。其厚度加权径向/面内导热率约1.153377/24.139829 W/(m K)；论文Cu厚27 μm等几何不同。论文轴向量不能直接当成JuBat已建模的轴向自由度。

#### 最新mix ON轨迹的产热账目

新[只读分析脚本](../../../output/postprocess/plot/audit_electrical_heat_alignment.py)对JuBat直接读取原接受区间累计能量；PyECN按原生区间恒功率积分，仅截取共同终点所在区间的持续时间，不补NaN、不外推。共同区间为0–3579.500036 s：

| 热量/J | JuBat 1C、mix ON | 本地PyECN 1C |
|---|---:|---:|
| 非金属、非熵热 | 4127.788649 | 3765.854893 |
| 集流体热 | 0.000001142 | 800.640824 |
| 熵热 | 0 | 635.418545 |
| 总热 | 4127.788650 | 5201.914263 |

JuBat非金属热含Joule595.348028、反应1405.039207、有符号EL浓差电功634.552947、mix1492.848467 J。它已经比本地PyECN的R0+RC电阻热高361.933756 J；总热差1074.125613 J不能继续解释成“缺少颗粒mix”，也不能据此另加一个正热源。这些是不同电学/冷却配置下的账目差，不是同状态或单因素温度因果分解。2C JuBat至1735.000036 s为6936.658030 J，本次没有可用的2C PyECN保存轨迹，未伪造对应比较。

本地PyECN源码`core.py:1493–1511`采用集流体边`ΔV²/R`、电极`i²R0+Σi_RC²Ri`；`Iη_RC`还含非电阻端口交换，不能全部当热。`LUT.py:131–132`的`R0_minus_Rcc`只扣固定Rcc再作局部面积缩放，并不识别拟合R0中的物理成分；现为No，尚不能判定集流体重复计热。JuBat当前集流体为[穿厚电阻](../src/CallModel.jl:47)和[实际支路I²R](../src/ThermalDistributed.jl:316)，未建沿箔汇流网络。R0不能逐项对应SPMe欧姆热，RC也不能逐项对应mix。

#### 论文电学输入仍有实质缺口

用户补充材料[原DOCX](C:/Users/user/Downloads/1-s2.0-S0378775324006530-mmc1.docx)的SHA256为`961428c5f38ca2bbcb39a973084786d94ed2be3b68008fd21cdf3192dce85c54`。[渲染第2页式(5)–(6)](output/li2024_paper_inputs/supplement_render/page-2.png)明确使用`R_j(SOC,T,i)`三维查表，`j=0,…,nRC`，包括R0；T节点15/25/35/45/55 °C，I节点5/10 A。公开PyECN当前`core.py:798`等接口只接收SOC、T，RC参数的另一索引是支路编号，并非电流轴。此结构差异已核实；没有拟合值不能断言R0实际倍率效应的大小。

附件未给拟合后的R0/R1–R3/C1–C3或固定时间常数数字表，未给实际SOC节点数组、熵系数表和B/G温度完整时序；其测试图不能当成数字LUT。论文正文Data availability为按请求提供数据。先前公开仓库核查见[原记录](D:/OneDrive/Desktop/output/data/literature_temperature/pyecn_source_audit/report.md)，其中旧JuBat参数状态按当时版本阅读。不能把普通Cylindrical_Cell1默认参数作为图4的已确认输入。

#### 下一批最小范围（方案，尚未执行）

1. 延续此前不增加极耳模型的范围，先量化现有完整端面对流的影响。固定同一已保存Q(t)/dt，在[固定源诊断入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/fixed-source-thermal-convergence.md>)复用已分离的`Kouter/Kends`；保留`Fends`，端面关闭组取`K−Kends`、`Famb−Fends`及仅外弧散热权重。h30、源输入与时间方法保持。预计约20–35行诊断脚本变更，独立输出，不改生产surface语义；只回答端面对流影响，不宣称复现论文局部焊片边界。
2. 源CSV冻结在旧轨迹，热求解使用修复后候选时，必须分别记录两种源码身份并保留运行前后稳定性检查。不能删除当前诊断的旧身份门后把新候选称为旧轨迹重播；此前延期的适用验证不自动视为通过。
3. 电学先按同温度、同电流、明确初始SOC/OCV及截止条件建立电压/热账对照，再决定沿箔汇流和熵热的具体处理。复现图4需要对应三维辨识LUT与B/G数据；不得用任意Rcc扣减、重复mix或补RC正热拟合温度。沿箔网络和新的轴向/壳体状态另属模型扩展，本次未实施。

**本轮执行证据：** `python example/audit_electrical_heat_alignment.py`退出0，输出[能量CSV](output/audit_electrical_heat_alignment/energy_accounting.csv)及[输入SHA/范围/电压摘要](output/audit_electrical_heat_alignment/manifest.json)。补充材料只读提取及必要页渲染已核对。未修改历史结果、基线、生产源码或参数，未外写知识库；本节为调查与下一步范围，不代表已完成冷却/电学对齐。

### cool_method=none的同源冷却对照（2026-11-04）

用户要求将`cool_method`设为`none`判断散热条件能否对齐。本批在同一当前源码下真实调用`surface/none`两种生产边界入口，未手动减去矩阵冒充模式。`ThermalDistributed2D_BC`先装配外弧对流，再调用`apply_cool_method`；`none`仅跳过附加端面/极耳项，外弧h30仍生效，不是全绝热。本次只在诊断case中切换，不改生产默认值、参数文件或src。

新增[薄运行入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/fixed-source-cooling.md>)，复用原固定源脚本的装配、BE/CN推进和导出，仅参数化其输出目录、网格数、cool_method和显式源码身份模式。旧默认`:same_run`仍严格要求与原运行源码相同；新入口使用`:frozen_total_power`，保持原CSV/metadata校验，分别记录旧Q生成源码身份和当前热求解候选前后身份。边界修复后的候选不冒充旧耦合轨迹重播。

**条件：** 每匝nθ80、1682单元/1763节点、Jellyroll_pyecn、GS2、初温/环境25°C、h30；机械/CZM/接触关闭。1W均匀体源稳态及保存的1C/2C区间总功率，mix已包含；沿用原接受time/dt、首步BE后续CN，每网格按实际FE体积归一总W。原1C/2C末时刻3579.500036/1735.000036 s保持。本批不推进电化学、不重算温度反馈、不复放原非均匀空间源。

| 散热导纳 / W K⁻¹ | surface | none |
|---|---:|---:|
| 外弧 | 0.122024148 | 0.122024148 |
| 完整双端面 | 0.017850572 | 0 |
| 合计 | 0.139874720 | 0.122024148 |

两组node/element、M、Kcond、单位源F、完整弧观测权重及外弧cache完全一致；内/外各80条边。总热容量54.950234274 J/K、实际体积1.933812008e−5 m³。模式切换只取消端面散热与其环境载荷，矩阵差扣除端面项的无量纲∞范数为1.302e−14。

| 固定源工况 | surface FE均温 / °C | none FE均温 / °C | surface完整内外弧差 / K | none完整内外弧差 / K |
|---|---:|---:|---:|---:|
| 1W稳态 | 32.512767 | 33.677621 | 0.774306 | 0.897618 |
| 原1C源末态 | 35.651854 | 37.018965 | 1.081394 | 1.226069 |
| 原2C源末态 | 57.246197 | 61.419660 | 3.289074 | 3.730797 |

同刻与文献图4仿真点作定性对照，时间仅在各自支持域内线性插值，不外推。模型全域极值与文献传感器不是同一观测量，因此下表用于判断温度范围能否覆盖，不报告跨模型验证误差：

| 同刻 | surface Tmax / Tmin（°C） | none Tmax / Tmin（°C） | 文献core / surface（°C） |
|---|---:|---:|---:|
| 1C，3400s | 34.589555 / 33.610416 | 35.954519 / 34.831970 | 41.554861 / 37.605611 |
| 2C，1650s | 56.674976 / 53.445353 | 60.922137 / 57.246291 | 66.047151 / 53.523242 |

**结论：** `none`消除了原来额外施于完整双端面的对流，使固定源温度和径向温差上升，但不能实现图4冷却/温度的完整对齐。2C的最高温仍低于文献核心5.125015 K，最低温却高于文献表面3.723049 K；当前温度场不能同时覆盖两者。1C均温中段最大回落仍有0.561362 K（surface为0.606695 K），因此仅取消端面对流不能消除回落。该结论限于固定Q的热传导A/B；新的完整电化学–热耦合结果和截止时间尚未计算。论文轴向/壳体/核心填充及局部焊片边界仍未对齐。

**执行与检查：** Julia1.11.2、`-t1 --startup-file=no --project=.`、BLAS1、GKSwstype100，执行`example/fixed_source_cooling_comparison.jl`，进程退出0；[原日志](<D:/Graduate student/实验数据/JuBat_20261118_workspace/fixed_source_cooling_comparison/run.log>)、[命令/退出记录](<D:/Graduate student/实验数据/JuBat_20261118_workspace/fixed_source_cooling_comparison/execution_record.json>)、[同源与身份合同](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_cooling_comparison/comparison_manifest.toml)。源码与两个driver运行前后SHA一致，原始time/Q逐值相同；1W稳态损失等于1W至约1e−11 W。随后一次[后处理](../../../output/postprocess/plot/plot_fixed_source_cooling_comparison.py)退出0，从保存节点场独立重算逐区间能量残差，最大1.5943e−10 J，源功率差为0。仅此次n80 A/B，不是新四级收敛或完整生产/文字基线验收；子manifest继承的160参考网格说明不适用于本次，主manifest及后处理已明确限定。

产物：[对照PNG](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/cooling_comparison.png)、[SVG](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/cooling_comparison.svg)、[同刻及末态CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/snapshots.csv)、[回落幅度CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/mean_temperature_decline.csv)、[独立能量检查](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/independent_energy_balance.csv)、[绘图输入身份与范围](D:/OneDrive/Desktop/output/data/jubat/example/output/plot_fixed_source_cooling_comparison/plot_manifest.json)。1C/2C逐时数据分别位于[工况目录](D:/OneDrive/Desktop/output/data/jubat/example/output/fixed_source_cooling_comparison/)下的 `{surface,none}/n80/temperature_{1C,2C}.csv`。未改历史输出/参考、未重冻或运行文字基线。

### 热源总量、时序与空间归属核对（2026-11-04）

**范围与身份：** 继续调查温度差异，只读当前生产公式、既有1C/2C混合热轨迹及本地PyECN 1C回放CSV。JuBat工作目录/分支/HEAD仍为本仓库、`codex/src-physics-modularization`、`2d469b3957e8ce3c41dd99ed2059d5cff2040199`加原未提交候选；原耦合轨迹早于边界索引修复，不冒充当前源码重跑结果。新增[audit_heat_source_timing.py](../../../output/postprocess/plot/audit_heat_source_timing.py)，输出在[同名目录](output/audit_heat_source_timing/)。不修改生产源码、参数或原CSV，不运行新模型/基线。

**总量不是缺少mix：** 沿用并核实上次共同区间0–3579.500036 s的输入身份，JuBat总热4127.788650 J、本地PyECN 5201.914263 J。PyECN减JuBat的1074.125613 J可记账分解为金属+800.640823 J、熵热+635.418545 J、非金属非熵热−361.933756 J；不是温度差的因果份额。JuBat mix已含1492.848467 J，不得再次叠加。R0/RC与SPMe热项没有逐项物理对应，PyECN无独立mix输出不等于其拟合损耗漏掉了相应电化学效应。

**新增时序证据：** 下表为各窗口平均实际入热功率，单位W。JuBat从相邻接受态累计E差还原整步平均功率，保留原BE/CN能量；600 s分界落在步内时，按该步平均功率和覆盖时间分摊，是窗口统计约定，不是重新求解的子步功率。PyECN使用原生区间恒功率。初始缺失值不补零、无外推。

| 时间窗/s | JuBat总功率 | 本地PyECN总功率 | PyECN熵热 |
|---|---:|---:|---:|
| 0–600 | 1.013833 | 1.090619 | 0.083029 |
| 600–1200 | 1.150505 | 1.216012 | −0.120753 |
| 1200–1800 | 1.184806 | 1.248941 | 0.066391 |
| 1800–2400 | 1.086768 | 1.805998 | 0.533020 |
| 2400–3000 | 1.068194 | 1.288039 | 0.073911 |
| 3000–3579.500036 | 1.424201 | 2.091714 | 0.438411 |

1800–2400 s差额0.719230 W中，熵热+0.533020 W、金属+0.223053 W、非金属非熵热−0.036844 W。末窗口差额0.667513 W中，熵热+0.438411 W、金属+0.227053 W，非金属非熵热约+0.002048 W。早段熵吸热可抵消部分不可逆热，后段转为放热，因此不能用一个恒定增热量代表全程差异。JuBat当前熵热始终为零。

**JuBat中段形状的具体来源：** 总源在1259.500036–2329.500036 s由1.194835降至1.054719 W，原native记账中PE mix下降0.134118 W，NE mix下降0.020062 W，反应热增加0.013963 W。1259.5 s是该段总源峰，不能称为PE mix峰；PE mix自身峰在1539.5 s约0.508128 W。当前参数的`dUdx`为OCP解析导数，`d2UdxdT=0`、颗粒Ds恒定，mix按实际径向浓度场计算`−Ds*U'(c)*|grad(c)|²`积分；随时间变化来自浓度剖面和所处OCP斜率。CSV未保存完整颗粒径向历史，故不能把峰谷严格归结为单独的OCP斜率，排除梯度演化。

**空间与尺度边界：** `Jellyroll_pyecn`仅改五层热物性，电化学仍为原Jellyroll/Chen2020参数，未换成论文辨识电学。JuBat为每个横截面热单元一个SPMe，热源沿高度均匀；集流体热仅按穿厚电阻计算，未包含沿箔汇流网络。PyECN电流/RC状态及电阻热在三维网络中分布，所保存的全芯总量CSV不能还原两者同位置热源场。当前源码中fks及FEM尺度转换各应用一次，金属功率也独立加一次；既有n20真实层体积与电化学代表体积比NE/SP约1.00432、PE约0.97363，未见支持倍数级稀释的面积/双面计数证据。这是公式及现有尺度核对，不是完整热力学闭合验收。

PyECN逐边计热的补充核对：`cylindrical.py:497–525`按i<j建立每条Al/Cu电阻一次，`core.py:1490–1499`将每条电阻热计入一个集流体热节点，没有支持额外乘/除2的证据。R0/RC/熵热归入电极热节点，随后统一除热体积，不能与JuBat整Q4层平均源场混同。原`q_4T_record`在熵热加入前记录，而当前导出observer捕获的是加入熵热后的总功率；以后若分析空间记录必须先核对该时点，不能把前者当完整总热场。当前所用CSV分项加和已核实。

**论文适用性限制：** 本地PyECN `Cylindrical_Cell1` 1C不是已确认的Shen Li 2024图4配置；论文使用多温度、1C/2C实验辨识的R0/三RC及熵热，具体拟合表和图4原生分项热源仍缺失。现有2C JuBat累计6936.658030 J，没有对应PyECN2C保存轨迹；不能把1C差额乘倍率或I²后当成2C参考。以上找到的是现有两模型热源差异及时间位置，不能据此断言它们单独解释论文约12.5 K径向温差，也不能追加一个补偿热源来拟合。

**执行与产物：** 只读Python后处理退出0；8项原始输入SHA仍与既有manifest一致，累计E差还原的整步功率与原导出区间功率最大差约1.15e−13 W，各分项和及整段累计热量通过核对。成图已查看，无平滑、无人工终点降零；本批不新增耦合或物理验收。[分窗CSV](output/audit_heat_source_timing/window_heat.csv)、[区间样本](output/audit_heat_source_timing/interval_power_samples_1C.csv)、[1C热源图](output/audit_heat_source_timing/heat_source_timing_1C.png)、[SVG](output/audit_heat_source_timing/heat_source_timing_1C.svg)、[身份与统计口径](output/audit_heat_source_timing/manifest.json)。

### Jellyroll接入ORegan2022熵系数（2026-11-04）

**授权与状态：** 用户同意按已核对方案，仅在[Jellyroll.jl](../src/parameters/Jellyroll.jl)加入两极熵系数及对应导数，复用现有计算通道，并明确测试、基线延期统一验证。状态为“已修改，待用户评审/验证”。工作目录为本仓库，分支`codex/src-physics-modularization`、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加原未提交差异及本批参数增量；未暂存、提交或覆盖既有无关修改。

**来源与本批修改：** 采用本机PyBaMM 24.9.0 `ORegan2022.py`的`graphite_LGM50_entropic_change_ORegan2022`和`nmc_LGM50_entropic_change_ORegan2022`，来源为O'Regan等，Electrochimica Acta 425 (2022) 140700，[DOI](https://doi.org/10.1016/j.electacta.2022.140700)、[开放参数数据](https://zenodo.org/records/5171874)。仅替换`PE/NE.dUdT`与`PE/NE.d2UdxdT`四个函数并添加来源注释；`dUdx`仍为原Chen2020参考OCP的导数。负极保留PyBaMM修订后的a1=0，未恢复其已关闭的双曲正切拟合项。

令输入`x=c_s/c_s,max`为各电极真实化学计量比，两极熵系数为：

$$
\alpha_n(x)=10^{-3}\left[-0.1112x+0.02914+0.3561\exp\left(-\frac{(x-0.08309)^2}{0.004616}\right)\right],
$$

$$
\alpha_p(x)=10^{-3}\left[0.04006\exp\left(-\frac{(x-0.2828)^2}{0.0009855}\right)-0.06656\exp\left(-\frac{(x-0.8032)^2}{0.02179}\right)\right].
$$

`dUdT=alpha`、`d2UdxdT=dalpha/dx`，归一化前均为V/K（x无量纲）；代码使用广播，兼容现有标量及数组调用。10⁻³仅将拟合mV/K转为V/K，不在参数文件再次归一化。对应导数对指数项使用`d exp(−(x−b)²/c)/dx=−2(x−b)/c * exp(−(x−b)²/c)`，与同一熵系数保持一致。

**复用现有通道与影响：** `NormaliseParam`已将两函数乘以`scale.T_ref/scale.phi`；SPMe及并联分流已有`U_ref+(T−cell.T0)*alpha`，热源已有带符号`a_s*j*T*alpha`。mix ON时已有`dUdx+(T−cell.T0)*d2UdxdT`，因此同时替换解析导数，不只增加表面熵热。非零熵系数会影响熵热、OCP、分流及mix；不保证温度处处升高。`Jellyroll_pyecn.jl`通过include继承，不重复定义。未修改求解器、归一化、热源装配、开关、初态、其他电化学或热物性。

**适用边界：** 当前`cell.T0=298.15 K`同时充当初温与OCP展开参考温度，与本次拟合锚点一致；`scale.T_ref=298 K`只是归一化尺度。以后若独立改变初温，需另行分离初温和OCP参考温度。此候选属于Chen2020基础参数加ORegan2022熵系数，不是完整ORegan2022参数集或M50T标定。沿用Theory/06已有PyBaMM式Gibbs mix＋表面熵热组合；非零alpha'下不能把它宣称为完整焓—熵闭合。此前Theory/06及本记录描述的alpha=0、alpha'=0等性质只适用于原零熵参数阶段。

**本轮核对与延期项：** 仅进行调用/单位核对和参数增量静态审查，未执行Julia、数值导数对照、测试、仿真或文字基线。原CSV/图未改，旧的零熵热数值不能作为新候选验收。函数数值、解析导数、无量纲调用及最终耦合结果随最终候选统一验证；此前热源时层问题仍未修复。

### ORegan熵系数候选的1C/2C运行与文献重绘（2026-11-04）

**授权、配置与身份：** 用户要求运行脚本导出CSV、重绘Shen Li文献温度对照，随后要求绘图脚本移至`D:/OneDrive/Desktop/output/postprocess`。本批复用现有参数预检与`run_case`，仅新增[薄求解入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_oregan_mix.md>)，未修改生产源码或原求解入口。使用`Jellyroll_pyecn`继承ORegan2022熵系数，mix ON、h=30 W/(m²·K)、`cool_method=surface`、nθ=20、420热单元/441热节点、初温与环境25°C、默认初始浓度，1C=5 A、2C=10 A，两者请求最长3600 s并保留2.5 V截止。力学/CZM/接触反馈关闭；原CN/首步BE和自动步长保留。此前`none`仅为冻结热源诊断，本批沿用完整耦合对照的surface设置。

源码为本仓库`codex/src-physics-modularization`、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加原未提交候选；本次同时包含已修复的外弧索引与新的熵系数，不是单因素熵热试验。`Jellyroll.jl` SHA256为`449c230f533fa67be2a6aaee11fd9b19b993573290a1072ed4c8ca4191148471`；每工况51项源码/输入身份及预检入口依赖运行前后一致，完整列表见[工况目录](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_oregan_mix/)，工作树差异与执行记录见[实验数据](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_oregan_mix/>)。

**实际执行：** Julia1.11.2，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`，以下两条命令均真实执行并退出0；见[求解执行记录](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_oregan_mix/execution_record.json>)、[求解日志](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_oregan_mix/run.log>)和[绘图执行记录](<D:/Graduate student/实验数据/JuBat_20261118_workspace/multispme_thermal_oregan_mix/plot_execution_record.json>)。

```powershell
& 'D:/Julia-1.11.2/bin/julia.exe' -t1 --startup-file=no --project=. example/multispme_thermal_oregan_mix.jl
python 'D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_literature_oregan_mix.py'
```

| 工况 | 实际末时/s | 接受态行数 | 末态Tmin/°C | 末态Tmax/°C | 末态FE均温/°C | 总热/J | 熵热/J | mix/J |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1C | 3579.500036 | 371 | 38.095459 | 39.361386 | 38.797919 | 4382.430999 | 250.135700 | 1494.964347 |
| 2C | 1735.000036 | 235 | 59.859637 | 63.199091 | 61.718377 | 7233.969452 | 269.683537 | 2509.139089 |

两组均为`voltage_cutoff_low`，未补齐或外推至3600 s。全历史最低温均25°C，最高温分别等于表中末态Tmax。热量保留有符号分项，按原接受步首步BE、后续CN积分；mix与熵热已包含在总热内，不再次叠加。参数预检、温度/源功率有限性、时间递增、FE均温界限、分项功率与累计热量和、Q4实际总源、集流体/接触接受能量、源码身份检查均通过。这里是指定两工况的运行与导出证据，未另跑数值导数专项或文字基线，未修复延期的热源时层问题，也不代表完整物理闭合验收。

**数据与绘图：** [1C原始温度/功率CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_oregan_mix/1C/raw_temperature_power.csv)、[2C原始温度/功率CSV](D:/OneDrive/Desktop/output/data/jubat/example/output/multispme_thermal_oregan_mix/2C/raw_temperature_power.csv)，同目录各有`heat_components.csv`、`final_heat_J.csv`及`run_metadata.toml`。原`multispme_thermal_pyecn_mix`的两倍率原始CSV、分项CSV与metadata共6份文件核对未变。

绘图脚本已从临时repo位置移至[postprocess/plot/plot_jubat_literature_oregan_mix.py](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_literature_oregan_mix.py)，复用现有`plot_paths.py`。输出[1C图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_oregan_mix/temperature_1C.png)、[2C图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_oregan_mix/temperature_2C.png)、[组合图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_literature_oregan_mix/temperature_1C_2C.png)，每张另有SVG/PDF；[绘图长表CSV](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_literature_oregan_mix/temperature_comparison.csv)与[来源/样本/坐标manifest](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_literature_oregan_mix/plot_manifest.json)按现有postprocess目录约定保存。

沿用既有文献仿真提取数据及用户确认的(0 s,25°C)起点，文献核心/表面为红/深绿虚线，JuBat全域Tmax/Tmin为浅红/浅绿实线。1C坐标x=[−500,4000] s、y=[22.5,47.5]°C；2C坐标x=[−100,2000] s、y=[20,90]°C。保留所有接受点及各自真实终点，不平滑、不重采样、不外推；越界点数0。三张PNG已实际查看，坐标、图例与脚注完整。JuBat全域极值不是文献同位置核心/表面传感器温度；本图仍是不同模型与边界的对照，不宣称已复现论文。

### 新熵系数运行后的剩余温差来源（2026-11-04）

**范围：** 用户继续询问差距来源。仅审计本批已完成CSV、旧零熵CSV及既有固定源热诊断，复核当前相关源码和[Shen Li2024正式论文](https://pure.coventry.ac.uk/ws/portalfiles/portal/94810489/Amietszajew2024VoR.pdf)；未改生产源码/参数，未新增电化学或热求解。新[离线审计脚本](../../../output/postprocess/audit_oregan_temperature_gap.py)真实退出0，[执行记录](output/audit_oregan_temperature_gap/execution_record.json)、[报告](output/audit_oregan_temperature_gap/report.txt)、[输入身份与统计口径](output/audit_oregan_temperature_gap/manifest.json)均已保存。数值是同一物理时刻的支持域内线性插值，不比较两个不同结束时刻，不外推。

| 工况与时刻 | JuBat Tmax/Tmin（°C） | 文献core/surface（°C） | JuBat全域跨度 / 文献两点温差（K） |
|---|---:|---:|---:|
| 1C，3400 s | 37.306376 / 36.218743 | 41.554861 / 37.605611 | 1.087633 / 3.949250 |
| 2C，1650 s | 60.005740 / 56.929676 | 66.047151 / 53.523242 | 3.076064 / 12.523909 |

2C最高温仍低6.041411 K、最低温已高3.406434 K。现有温度场内换节点无法同时覆盖文献两点；单纯统一增热不能由此解释两端相反方向的偏差。两点平均不是体积平均，不能将“总热决定均温、导热率决定温差”当成严格解耦。全局跨度、完整弧均温差和文献同高度传感器温差是不同观测，表格仅用于判断当前场的覆盖能力。

**熵热已生效，但热源时序没有等同论文：** 本次1C/2C总热相对旧轨迹分别增加254.642349/297.311423 J，其中熵热为250.135700/269.683537 J；mix、反应和电解液项亦随温度反馈变化。这是分项账目，不是熵热单因素因果量，因为外边界也已修复。1C六个600 s窗口（最后一窗3000 s至实际终点）的熵热平均功率分别为−0.100340、−0.068784、−0.034719、+0.025861、+0.109378、+0.502672 W。新1C FE均温最大回落为0.087020 K（1919.500036–2349.500036 s），旧值0.613319 K；新源在1200–1800/1800–2400/2400–3000 s的均功率为1.156479/1.117172/1.178107 W，中段弱化仍存在。ORegan LG M50熵拟合与Chen2020基础动力学不是论文M50T的电学与熵标定。[源能量分窗](output/audit_oregan_temperature_gap/source_windows_new_vs_old.csv)保留原BE/CN整步能量，窗界落步内时按该步平均功率分摊，属于子区间统计近似。

**明确的电学路径缺项：** `CallModel.jl:47–48`仍按箔厚构造穿厚电阻，`ThermalDistributed.jl:316–317`按实际分流计算I²R；没有沿箔到极耳的电势/电阻网络。共同1C区间0–3579.500036 s，本地PyECN总热5201.914263 J减新JuBat4382.430999 J为819.483264 J；按同一账目拆为金属+800.640823 J、熵热+385.282846 J、非金属非熵−366.440405 J。金属是一个已定位的差异，不得将800.64 J直接补到热源并宣称复现：其空间分布、分流及电压降也需一致，本地PyECN普通preset仍不是已确认的论文图4配置。[对应账目](output/audit_oregan_temperature_gap/local_pyecn_1C_account.csv)。

**径向bulk物性不是倍数差：** 论文Table1双面重复层的厚度PE/NE/SP/Al/Cu为77.03/86.15/14/16.33/27 μm；当前为75.6/85.2/12/16/12 μm。按同一串/并联平均可得论文径向1.170797、沿层37.90519 W/(m·K)，吻合正文p7的1.17/37.91；当前为1.153377/24.139829。径向仅低约1.49%，不能据此把当前小温差归因为bulk径向热导率过高；沿层差异明显，但当前二维周向传热不等于论文真实轴向路径。论文p3假定箔–电极完美热接触，未给额外壳–卷芯空气隙热阻，不应凭温差反推并追加此项。Table1推得两套bulk体积热容仅差约0.57%，仍不能认为含壳体/中心隔膜/极耳的整芯热容相等。

**已知数值和端面影响不足以单独锁定剩余原因：** 旧均匀固定源、完整外弧的nθ20→160使2C末态完整弧温差增加0.464956 K，80→160仅增0.025253 K；不能把这些历史量直接变成新耦合轨迹的修正值。旧固定源n80、2C1650 s去除均匀端面冷却后，FE均温55.235486→59.281367°C，完整弧温差3.097798→3.526056 K，仍远小于文献12.523909 K。这支持继续核对结构/源空间分布，而非仅调整nθ或cool_method。[旧数值变化表](output/audit_oregan_temperature_gap/frozen_numerical_changes.csv)、[冷却同刻表](output/audit_oregan_temperature_gap/frozen_cooling_snapshots.csv)。

论文图4的三维域包含轴向、金属壳和中央隔膜，核心为轴心中高处，表面为中高壳面；侧面h30，B/G极耳实测温度为Dirichlet边界（p2–6）。当前环域排除中心且无壳/轴向温度，`surface`在整个截面施加等效双端面2h/H项（`ThermalDistributed.jl:125–150`）。这些路径和测点不能由同名h对齐，偏差方向及份额还取决于实际空间热源和B/G热流。论文电阻为SOC/T/I辨识网络；现有材料未提供图4数字LUT、分项/空间热源与B/G完整时序，不能唯一判定结构与源分布谁占主导。

**下一步最小可辨识对照（尚未执行）：** 让JuBat与PyECN热求解器使用同一几何、同一已给定总功率及空间分布、同一侧冷却和无端面热流，再比较温度场；这可分开热求解/降维差异与电学产热差异。若该理想化对照一致，再逐一恢复壳/轴向/实际边界与沿箔源；要复现论文则另需对应输入。未将本轮结果作为调低径向热导率、再加正热源或新增三维模型的授权。

### 共同环域、给定均匀源与仅侧冷却的纯热对照（2026-11-04）

**授权与范围：** 用户随后明确批准上述纯热对照，并指定数据放`D:/OneDrive/Desktop/output/data`、绘图脚本放`D:/OneDrive/Desktop/output/postprocess`。本批已真实完成PyECN径向65节点及JuBat周向160/320段、径向40单元的0–3600 s纯热推进、稳态解和绘图。未修改两库生产源码、参数或原预设，未推进电化学。所有输入/CSV/运行身份/日志在[数据根目录](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/)，[README](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/README.md)记录实际命令与复用路径；不同于原论文及生产螺旋几何对照。

**共同连续问题：** 内半径1.92 mm、外半径10.15 mm、高65 mm，均匀体积热容2851344.282655 J/(m³ K)，径向热导率1.153377150574、物理周向/轴向热导率24.139828693790 W/(m K)。初温/环境298.15 K，仅外侧物理h=30 W/(m² K)，内侧与上下端绝热，无壳、中心填充或极耳额外域。取`q=1/[π(Ro²−Ri²)H]=49298.04141755433 W/m³`，从t=0恒定施加3600 s；两边输入相同q，不按各自离散体积另归一。固定dt=1 s，首步也为CN。输入唯一源是[shared_config.toml](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/shared_config.toml)，两边各保存同一配置身份。

**真实调用与适配边界：** [JuBat入口及两档网格的恢复说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-pure-thermal.md>)复用`SetCase`初始化参数/网格容器，换入原生`ring_mesh`与恒定五层权重，再调用生产`initialize_thermal_matrices!`、`ThermalDistributed2D`及`ThermalDistributed2D_BC`；未调用Solve/CallModel。PyECN原生构网是spiral且包含中心域，没有直接配置为该无额外域圆环的入口，因此[PyECN入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-pure-thermal.md>)通过明确的环形控制体度量，调用未修改的`fun_MatrixCN`、`fun_VectorCN_preTp`、`fun_VectorCN`、`fun_Thermal`，不调用原生构网/整模型run。其轴对称及轴向均匀降维由本算例的源/材料/几何/边界对称性成立，不能检验非均匀轴向、周向传热。

PyECN原生x/y/z分别是周向/轴向/径向。控制体`Vi=π(rplus²−rminus²)H`，`Aminus=2πrminus H`，native径向delta总和取`2Vi/Aminus`；该系数2来自原生CN约定。周向等效宽度为`2πrminus`，真实相邻径向距离不变，外边界native h取`30 Ro/rminus_last`使物理导纳仍为`30×2πRoH`。这些是明示的几何度量变换，不是拟合温度或修改材料参数；独立面导热系数核对后，原生矩阵乘热容量确实得到`kr Aface/Δr`和外侧hA。完整推导及额外域为空的含义见[适配说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/example/pyecn_pure_thermal.md>)。它替换了PyECN原生几何路径，因此本结果不能据此验证或排除原生spiral/core/can构网的差异。

**稳态独立参照：** 使用内侧绝热、外侧Robin、均匀体热源的解析式

$$T_s=T_a+\frac{q(R_o^2-R_i^2)}{2hR_o},\qquad T(r)=T_s+\frac{q}{4k_r}\left[R_o^2-r^2+2R_i^2\ln(r/R_o)\right].$$

| 离散 | 实际源/W | 热容/J·K⁻¹ | 外侧hA/W·K⁻¹ | 3600 s内侧/°C | 外侧/°C | 体积均温/°C | 最大稳态解析差/K |
|---|---:|---:|---:|---:|---:|---:|---:|
| PyECN环形适配，65径向节点 | 1.000000000 | 57.83889584 | 0.124359945 | 33.965291 | 33.035653 | 33.531470 | 0.000014187 |
| JuBat，160×40 | 0.999742999 | 57.82403118 | 0.124351955 | 33.961172 | 33.034118 | 33.528476 | 0.004139887 |
| JuBat，320×40 | 0.999935746 | 57.83517946 | 0.124357948 | 33.964371 | 33.035269 | 33.530718 | 0.000951295 |

JuBat160/320的体积偏差分别为−0.0257001%/−0.0064254%，外侧面积偏差为−0.0064254%/−0.0016064%；相同解析域经不同离散并不具有严格相同的积分体积。真实Q/C/G已分别核对，未通过重新归一源功率掩盖此差。仅细化周向，内侧相对PyECN的全程最大绝对差由0.004118377降到0.000920204 K，外侧由0.001534558降到0.000383612 K，体积均温由0.002994706降到0.000752053 K；本批这些最大值均在3600 s。剩余偏差随周向细化缩小，不追加无目标的径向或时间细化批次，也不自定完整物理验收阈值。

**能量与身份：** PyECN实际装配面导纳恒等式误差2.13e−14 W/K，最大累计能量余额6.80e−9 J；JuBat320最大单步余额7.93e−11 J、累计余额2.10e−7 J，均保留原CN边界热流积分。三个成功求解进程及绘图均退出0，源码/共享配置各自运行前后SHA一致。JuBat为本仓库HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加原dirty，PyECN为`32540fe0819bfc4d099bcd601d1ab0625cb524a3`加原dirty，不能用HEAD替代实际源码身份。160与320入口仅CLI网格选择/输出目录不同；160实际driver已原样留档并核对，未重跑160。JuBat首次尝试因Julia点运算符解析错误在装配前退出1，修正诊断脚本语法后真实重跑，失败记录独立保留，不修改任何生产公式或放宽检查。

**产物与结论：** [JuBat160数据](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/jubat_n160_nr40/)、[JuBat320数据](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/jubat_n320_nr40/)、[PyECN数据](D:/OneDrive/Desktop/output/data/jubat_pyecn_pure_thermal/pyecn_nr65/)包含每秒温度/能量、径向数据与元数据。[绘图脚本](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_pyecn_pure_thermal.py)已迁移到用户指定目录体系；[对照图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_pure_thermal/comparison.png)另有SVG/PDF，[绘图表格及来源](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pyecn_pure_thermal/)包含逐秒精确对齐数据、差值、稳态径向数据及manifest。PNG已实际查看，四面板坐标/图例/范围说明完整，数值曲线使用全部保存点无平滑；解析曲线独立标识。

本次共同圆环径向问题下，原生热算子与解析解接近，未见倍数级归一化或源功率装配差异；此范围内的数值差远小于原文献温差。但本批绕过两边实际螺旋域和PyECN额外结构，不证明原生构网、三维非均匀传热、电化学源或论文工况正确。原差距后续应沿实际几何/边界/空间源映射继续定位，不据此补热或改导热率。未运行或重冻延期文字基线。

### 原耦合1C产热与散热同尺度对照（2026-11-04）

用户明确选择原电化学–热耦合放电的实际产热，不使用上节共同环域纯热数据。本批使用两库原几何和边界，仅补导出散热通量；本地可用PyECN参考为1C，因此绘制1C对照。JuBat保持`Jellyroll_pyecn`、mix ON、ORegan熵系数、h30、surface、nθ20和2.5 V截止；PyECN保持原1C、dt1 s、can AllConv h30、SepAir、固定3600步配置，未修改生产源码或参数。两模型原配置仍不同，图不是同物理条件验证。

旧CSV没有完整节点温度和边界散热，因此必要地各重跑一次。新[JuBat导出器（归档与版本说明）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-coupled-heat-balance.md>)复用`run_case`，公共示例函数仅增加成功后的`(case,result,runtime)`返回；旧源身份逐项匹配，删除这行返回后helper文本SHA也与旧版一致。1C原始温度/功率、分项热和最终热量三份CSV逐列及字节完全相同。新[PyECN导出器（归档原件与恢复说明）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-coupled-heat-balance.md>)用现有observer，不改库内源码；全3600步原五项温度/热指标在既有1e−11核对精度下重现，源码/配置SHA前后相同。两求解进程均退出0，PyECN本次实测174.23 s；未补跑2C或无关基线。

JuBat散热直接由生产外弧及双端面边界算子积分，储热采用真实FE质量矩阵和全部节点温度；PyECN采用完整1267热节点（含壳和中心）的容量及实际对流面`hA(T−Tamb)`，不是卷芯普通均温近似。PyECN397个有效对流面的native面积与求解器有效面积最大差1.69e−21 m²，通量全程最大差2.11e−15 W。原metadata全空间面积差为NaN，原因是无效内部面delta含NaN；另存`geometry_audit.json`说明有效边界核对，不覆盖实际执行driver和原记录。

功率使用各自真实时间区间的平均值；JuBat首步BE、后续CN，PyECN源在每1 s区间保持原施加值、散热使用CN左右端点平均。累计热量保留这些真实积分；初始未定义区间值不补零。储热及完整节点状态已保存，以后此类后处理不需再次推进模型。

| 模型 | 各自末时/s | 累计产热/J | 累计散热/J | 全域储热/J |
|---|---:|---:|---:|---:|
| JuBat | 3579.500036 | 4382.430999 | 3637.366801 | 745.064199 |
| PyECN | 3600 | 5260.314815 | 4294.660205 | 965.750816 |

上表是各自结束时刻，不作严格同刻差值。JuBat散热中外弧3158.320469 J、两端479.046332 J；按统一`Egen−Eout−ΔU`定义余额约4.39e−8 J，计入内部导热数值净项后原导出残差为−2.95e−9 J（原残差符号定义相反）。PyECN统一余额−0.096206 J，占产热−1.83e−5；完整保留，未通过修改散热强制闭合，也未扩展为本次残差根因调查。

PyECN旧固定步输出在3395 s首次低于其配置2.7 V，但仍运行到3600 s；图以灰色区标出该尾段。JuBat按自身2.5 V事件停止，未延伸到3600 s。汇总表另列共同有效上限3394 s之前各自最后原生样本，并保留各自采样时间，不冒充同刻对照。

数据、节点状态、运行日志与身份记录置于[指定数据目录](D:/OneDrive/Desktop/output/data/jubat_pyecn_coupled_heat_balance/)；[绘图脚本](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_pyecn_coupled_heat_balance.py)复用`plot_paths.py`。[组合图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_coupled_heat_balance/comparison.png)、独立功率图及累计热量图均另有SVG/PDF；[绘图CSV及manifest](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pyecn_coupled_heat_balance/)保留全部原生区间、来源和变换。红色为产热、蓝色为散热，JuBat实线、PyECN虚线；每面板共享一个从零开始的W或J轴，无平滑、重采样或终点外推。组合PNG已实际查看，图例、单位、截止区段及配置差异说明完整。

### 原1C热源空间分布导出与三组图（2026-11-04）

**授权与实施范围：** 用户批准按原1C工况和参数补导出空间源、绘制径向分布、横截面及PyECN径向–轴向三组图并更新记录，数据和绘图仍用指定外部目录。本次仅新增[JuBat空间导出入口（归档与版本说明）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-spatial-heat.md>)、[PyECN空间导出入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-spatial-heat-pair.md>)及外部绘图脚本，没有修改生产源码、参数、原几何或示例helper。JuBat复用前次已返回`case/result/runtime`的`run_case`；原`Jellyroll_pyecn`、mix、ORegan熵、h30/surface、nθ20、5 A、默认初态和截止保持。PyECN保持原1C、dt1、CN、SepAir/can AllConv h30及固定3600步。两侧分别只补跑一次，进程均退出0，PyECN实测176.56 s；未运行2C或无关测试/基线。

JuBat为HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加既有dirty，PyECN为`32540fe0819bfc4d099bcd601d1ab0625cb524a3`加既有dirty；本轮沿用各自原始运行的实际源码和配置SHA，不用HEAD代替未提交源码身份。驱动运行中未编辑，源码/配置前后检查通过。

**保存的真实源与验收：** [JuBat数据](D:/OneDrive/Desktop/output/data/jubat_pyecn_spatial_heat/jubat_1C/)包含420单元×371接受态的真实`heat_source_fields*scale.q`总源和15分项、370个BE/CN实际施加区间、441节点/Q4连接、各层体积分数及1680个积分点的物理坐标和体积；CSV与`spatial_history.jls`均保留。旧三份全局CSV逐列和字节完全一致，局部源积分恢复全局功率最大差1.78e−15 W、累计热量最大差1.82e−12 J，末时仍3579.500036 s，累计4382.431 J。分项均已按层权重折到完整热单元体积，不是显式微观层内部源密度。

[PyECN数据](D:/OneDrive/Desktop/output/data/jubat_pyecn_spatial_heat/pyecn_1C/)包含3601×1267的完整总源W、不可逆/可逆源和实际源密度，875卷芯、5中心、387壳节点的真实坐标、材料、体积、原生拓扑和stencil支持；`spatial_heat.npz`、`geometry.csv`、`native_topology.npz`与`global.csv`可重复后处理。每步原五项温度/产热指标按既有1e−11标准重现，每节点`Q=qV`和此前全域总源按1e−12核对。t=0未计算源保持NaN；没有以温度余额反推或补造局部源。

**比较口径：** 取[590,610]、[1790,1810]、[2390,2410]、[3290,3310] s四个共同窗，按实际施加区间与窗口的交叠时长加权；所有窗口均在PyECN首次低于2.7 V的3395 s之前。空间主比较限卷芯，两边按共同径向边界[0,4,6,8,12] mm及5个周向块体积加权混合箔/电极，保留材料体积分数。JuBat用真实Q4积分点，PyECN用真实螺旋节点及native stencil体积；这是守恒的离散分箱近似，不是精确曲面交叠积分、完整重复层对齐或新构网。空箱保持缺失，不以零填补。窗口源积分对先前独立全局源的最大差1.78e−14 J。

径向图包含绝对源密度、按各自卷芯体积均值归一的源密度和累积源占比。横截面图对PyECN沿高度体积加权，JuBat画实际Q4多边形、PyECN画真实节点位置；其5条采样射线不是电池物理域的星形轮廓。多边形上的粗分箱再平均仅供显示，统计仍用原始分箱积分。第三图仅对PyECN做周向平均，采用4径向箱×原生5轴向层；矩形表示分箱均值，不声称精确螺旋控制体。两模型角度相位未配准，未给JuBat虚构轴向自由度。全部有符号总源直接使用，mix/熵热不重复叠加。

**本批直接观测：** 两原配置的离散卷芯体积分别为JuBat `1.9003796927502587e−5 m³`、PyECN `2.328739618464801e−5 m³`。JuBat真实节点半径1.92–10.1392 mm（统计积分点1.9864–9.9740 mm）；PyECN节点半径1.94065–11.28223 mm，stencil支持1.92–11.31638 mm。PyECN stencil支持不等于严格曲面控制体体积，统计唯一使用原生体积。未把两者外径强行缩放一致。

| 窗口中心/s | JuBat卷芯平均源/kW·m⁻³ | PyECN卷芯平均源/kW·m⁻³ | JuBat总源/W | PyECN总源/W |
|---|---:|---:|---:|---:|
| 600 | 55.754 | 47.229 | 1.059533 | 1.099832 |
| 1800 | 60.327 | 63.352 | 1.146437 | 1.475298 |
| 2400 | 59.168 | 68.248 | 1.124418 | 1.589320 |
| 3300 | 104.819 | 89.387 | 1.991952 | 2.081579 |

因此总W较大不能直接解释成单位卷芯体积的源处处较大。在四个共同径向箱下，JuBat体积加权径向CV为0.164%–0.306%、周向CV为0.0037%–0.0092%；PyECN径向CV为4.73%–8.45%、周向CV为1.05%–2.28%、轴向CV为1.51%–2.96%。CV定义为`√[ΣV(q/qmean−1)²/ΣV]`，是本次观测分辨率的分布指标，含实际源、材料占比及分箱影响，不是微观峰值或温差因果份额。尚未将其归因于单一沿箔汇流机制，也不能据此排除轴向冷却造成的温度梯度。

**交付与复用（本段为原nx5结果）：** [冻结的原绘图脚本、数据及manifest](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pyecn_spatial_heat/theta5/)；[径向分布](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/theta5/radial_distribution.png)、[横截面源图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/theta5/cross_section_sources.png)、[PyECN径向–轴向源图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/theta5/pyecn_axial_sources.png)，均另有SVG/PDF。数据包含径向/横截面/轴向分箱、每窗口原生源、材料比例、窗口功率恢复与`spatial_metrics.csv`。输入、驱动及软件身份、时间/空间聚合、源定义与适用边界均记录。绘图真实执行退出0；已检查渲染图，修正轴向图说明与色条的布局重叠，未为此重跑仿真。原路径在下述nx20批次中更新，以上链接已指向经过逐项哈希核对的nx5备份。

### PyECN周向加密与填色云图替换（2026-11-04，已完成）

用户要求真实重跑以增加周向采样，随后用云图替换原散点图；明确纠正为周向而非径向加密。经说明默认负极连接会随末节点从288°移到342°后，用户选择沿用原生规则。采用`nx: 5 → 20`，保持`ny=5、nstack=9、nRC=3`、1C/5 A、dt1、CN、初态、材料、h30和原冷却模式；新TOML与旧配置逐字段比较，唯一输入变化是`model.nx`。不调整生产求解器、选点规则或物理源项。JuBat复用原空间源历史，不重跑。

新增[周向20点导出入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-spatial-heat-pair.md>)，复用原`capture_geometry`，输出到[独立候选目录](D:/OneDrive/Desktop/output/data/jubat_pyecn_spatial_heat/pyecn_1C_theta20/)。原5点原始数据保留；原9份图件、9份派生表/manifest及绘图脚本共19个文件已按明确清单复制并逐项校验SHA256，保存在[旧图目录](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/theta5/)与[旧表、脚本和归档清单](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pyecn_spatial_heat/theta5/)。

本次构网已实测5047个热节点（3500卷芯、5中心、1542壳），原为1267；卷芯体积增加约1.1380%，全域体积增加约1.3974%，对流面积由0.0054102161增至0.0054825487 m²（约1.3370%）。原生末点派生的can半径增加约0.150888 mm；负极实际角342°、半径11.433119 mm、轴向52 mm，正极仍0°、半径4.958418 mm、轴向0。输入几何/材料参数不变不等于离散几何、端子位置完全不变，本批不属于固定物理连接与几何的严格单因素网格收敛证明。

**执行与证据：** 单次真实1C、3600步已完成，进程退出0，实测2645.667 s（44.09 min）。实际Python为`D:/Graduate student/pyecn/.venv/Scripts/python.exe`，参数为`-u "D:/OneDrive/Desktop/Jubat For Cursor/JuBat/example/export_pyecn_spatial_heat_theta20.py"`，PowerShell用`*>`将输出写入候选目录`run.log`，退出码单独保存为`process_exit_code.txt`，两者现已移至[实验数据目录](<D:/Graduate student/实验数据/JuBat_20261118_workspace/jubat_pyecn_spatial_heat/pyecn_1C_theta20/>)；启动cwd为JuBat，脚本临时切到PyECN并在退出恢复。未额外设置BLAS/OMP/MKL环境变量，不标为单线程耗时。PyECN源码身份仍为`32540fe0819bfc4d099bcd601d1ab0625cb524a3`加原有dirty，源码、输入配置与driver前后SHA检查通过；配置差异严格限定为nx。空间源四个数组均为`3601×5047`，初始源保持未计算的NaN，输出`spatial_heat.npz`（约334 MB）、`geometry.csv`、`native_topology.npz`、`global.csv`、`thermal_weights.npz`、候选TOML和`run_metadata.json`。全3600步逐节点`Q=qV`、全域源积分及保存后的时间轴核对通过，源仍为本步真实施加的区间常值。没有补跑JuBat、2C或无关回归/基线，没有改生产源码。

实际完成态累计产热5316.713136 J、对流散热4343.472810 J、储热973.270978 J，`E_gen−E_loss−ΔE_storage=−0.030651686 J`（产热的约−5.77e−6）原样保留，不作余额校正或严格能量闭合声明。旧nx5在3600 s的产热5260.314815 J；新旧3600 s卷芯体积均温分别311.870204/311.945276 K，差−0.075072 K。这些是强制输出至3600 s的模型结果，包含低于配置截止的末段，不扩大为有效放电范围或物理验收。

**时窗与提示范围：** [本次日志核对](<D:/Graduate student/实验数据/JuBat_20261118_workspace/jubat_pyecn_spatial_heat/pyecn_1C_theta20/cutoff_log_audit.json>)记录首次低于2.7 V为3393 s；普通LUT外推在step1已有初始化提示，后续自3431 s起，dVdT外推自3566 s起。四窗[590,610]、[1790,1810]、[2390,2410]、[3290,3310] s内最小端电压依次3.789775、3.463647、3.316702、2.816347 V，均早于末段截止/外推；不声称它们早于step1初始化提示。完整日志保留，未为消除提示改LUT或求解。

**新版云图与核对：** 共同4径向箱×20周向箱，JuBat真实积分点覆盖80/80箱。PyECN用实际20射线的相邻角中分线形成显示扇区，逐角裁切原生径向stencil支持，色值为全高、全材料的体积加权源均值；不添加插值源点、不以显示扇区面积替代原生积分权重。淡点表示真实采样位置，灰色为均值计算之外的中心/壳节点。当前nx20射线角与共同分箱中心最大偏差2.91e−15 rad，但未改变或配准两模型的物理角度相位。新PyECN源对自身全局CSV的逐区间积分最大差7.11e−15 W、四窗能量恢复最大差1.42e−14 J。JuBat源和径向统计不变，仅周向分箱从5增至20；因此新版周向CV与旧版也有观测分辨率变化，不能全部解释成物理变化。

| 窗口中心/s | PyECN nx5总源/W | PyECN nx20总源/W | 差值/W | nx20卷芯平均源/kW·m⁻³ |
|---|---:|---:|---:|---:|
| 600 | 1.099832 | 1.115651 | +0.015820 | 47.369 |
| 1800 | 1.475298 | 1.490768 | +0.015469 | 63.296 |
| 2400 | 1.589320 | 1.606370 | +0.017050 | 68.204 |
| 3300 | 2.081579 | 2.097600 | +0.016021 | 89.061 |

上述差异包括原生负极选点移动、派生几何/体积/散热面积和离散求解变化，不是纯显示差异，也不是固定几何与端子位置的网格收敛证明。没有仅凭两网格结果宣布已收敛。

**交付：** [云图替换原散点图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/cross_section_sources.png)、[径向图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/radial_distribution.png)、[径向–轴向图](D:/OneDrive/Desktop/output/postprocess/figures/plot_jubat_pyecn_spatial_heat/pyecn_axial_sources.png)均统一更新到nx20并保留PNG/SVG/PDF，旧nx5图留在上述备份目录。新版[绘图表和manifest](D:/OneDrive/Desktop/output/data/plot_tables/plot_jubat_pyecn_spatial_heat/)新增`pyecn_native_angle_sectors.csv`及`theta5_candidate_window_comparison.csv`；辅助温度对照字段为窗内各求解区间右端温度按交叠时长加权的均值，非窗口末端单点温度。运行[绘图脚本](D:/OneDrive/Desktop/output/postprocess/plot/plot_jubat_pyecn_spatial_heat.py)时用`--pyecn-folder pyecn_1C_theta20 --angular-bins 20`，绘图退出0且三张PNG已查看，云图无布局遮挡；本批完成数据导出与绘图任务，不代表完整模型物理验收。
