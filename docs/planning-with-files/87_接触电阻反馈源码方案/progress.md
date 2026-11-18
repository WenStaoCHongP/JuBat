# 方案进度与验证边界

## 2026-11-10 守恒诊断功能移除并备份知识库

按用户明确指令，先将5份生产源码、专用运行示例及实际工作区离线校验器备份至[知识库恢复包](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/diagnostics/2026-11-10-current-conservation-diagnostics/README.md>)并核对SHA/字节，随后删除 `current_conservation_diagnostics`、SetCase专属模式限制、诊断字段分配与SI导出、Solve诊断写入/源时刻/步号/相位历史及专用运行入口。5份src删除136行，专用示例删除514行；前像保存了当时实际dirty内容，不以HEAD替代。

生产的 `left_sources`、`phase_budget`、接触损伤及左源刷新、真实F/K与时间权重、候选/接受态发布、转移电量及集流体/接触耗散能继续保留。`example/run_czm_current_audit.jl`、独立物理测试、历史输出和 `tools/validate_contact_current_csv.py` 未改。工作区校验器与KB既有canonical版本不同，恢复包另存当前副本，未覆盖旧版。

恢复包共17文件：before六原件、after五源码、support一工具、两份manifest、删除清单、中文README与feature-only `restore.patch`。补丁只恢复5源码片段和专用示例；在删后树通过 `git apply --check -p1`（完整CRLF选项见README），在独立副本应用后六原件SHA/字节全部相同。KB原9文件不重写，新8文件追加后全部17份与来源核对一致，索引和日志已登记，保留其他dirty与原暂存工具。

GPT-6.1sol执行与独立静态审阅完成：5源码解析、前像差异、活动旧诊断符号零引用及恢复检查通过。JuBat HEAD仍为 `edfe77f55e730a3355b1dfe6c36a7807b43aa631`，index未变；KB HEAD仍为 `cad07acea013fa05bea07f0010b2aad58293ddbc`，index未变。未运行模型/测试、未提交/推送；当前删除候选的数值回归延期，原CSV通过记录不转称本批重新验收。

## 2026-11-04 合成损伤重分布验证完成

用户后续明确授权修改界面参数制造自然演化的损伤并重新绘图；依据前轮GP驱动首试仅PCC强度−5%（6.97→6.6215 MPa），K/G、NCC及原工况/混合热OFF/容差不变。两组各4800 s完成，C1面Dmax0.341904、53次损伤左源刷新及原守恒门通过；相位末同态D0反事实证明充电时144损伤单元少承载10.568 mA、276未损伤单元补偿，单支路最大变化0.418418 mA。CSV、损伤/电流云图及时间曲线已生成并核看，详细路径、误差、参数/尺度和时间层见 [damage_validation.md](damage_validation.md)。本轮无生产src增量，原21/21证据经输入身份核同后复用，未重跑Julia基线；没有Git/KB操作。G6仅新增实测损伤刷新覆盖，断路/回滚/特殊双极事件及事件步长收敛未闭环，父任务不归档。

## 2026-11-04 执行验证计划（本轮限定范围完成）

用户已明确“执行验证计划”。本轮从src提交edfe77f5开始；按原计划继续断路零反应但保留内部扩散，不实施未选择的浓度冻结方案。独立执行者分别负责src诊断、n20 runner/导出/Julia运行、Python校验和原后处理复用；主代理负责合同/评审/记录。具体运行与证据由 [execution.md](execution.md) 累积，新结果不得沿用上节“仅计划”的状态。

本批诊断默认OFF，启用时记录真实接受库存和实际边界载荷；新增开关只控制观测，不改变物理方程或时间步。发现当前Jellyroll熵热参数与3006e08冻结不同，适用文字对照按validation_plan执行前补充采用固定edfe77f5参照与最终候选，不重冻。

- 5份src仅新增136行观测接口。真实生产路径局部5114/5114通过，包括开关OFF/ON最终物理状态精确相同、正负/零流、真实F与独立库存、BE/CN及稀疏输出预算。n20前60 s的C0/C1接口门随后通过；这些不代替长程证据。
- 完整C0/C1各一次均正常完成4800 s、四相位、各602条时间记录、420热单元，充/放各2.5 Ah；运行前后源码身份一致。数据目录 `D:/OneDrive/Desktop/output/data/contact_current_n20_20261104_161800_703_full/`。
- 全程CSV门通过：总流最大残差8.881784197001252e−15 A，实际F通量折算支路电流最大残差1.0408340855860843e−17 A，独立库存逐步电量最大残差6.067021884881285e−14 C。两组fresh初态N/T及网格/极耳完全一致；具体位置、逐组值及同态对照见 `output/validate_contact_current_csv/full_report.json`。
- 首轮checker因累计电量差分未计观测舍入链而失败，保留 `full_first_checker_failure.json`。按实际无量纲加法、两次尺度乘法和差分前向界修正checker，未改src/runner或重跑仿真；独立库存仍对真实源dtI按原4096eps门验收。新增精确源时间/used损伤与电导及C0端压核对只重读已有CSV。
- 两组Dmax=0、无断路，S1各相位末无损反事实差均0；不得据此关闭G6动态事件缺口。同一真实接受态将接触电阻加倍的S2最大支路变化3.2332316470132585e−6 A（充电末4200 s），是接触参数灵敏度，不是损伤事件证据。
- 最终候选唯一60 s文字门与精确edfe77f5参照21/21字段一致，终点/time_limit及前后75输入身份核对通过，未重冻。局部/全程已覆盖新增正常观测路径，不为阶段结束追加旧整套测试。已有事务失败证据不扩大为新增诊断失败注入已测。
- 正式云图、瞬时通量/电流、累计电量/库存及残差曲线已从已通过CSV生成，主代理核看电量曲线、残差和S2充电末云图。图目录 `D:/OneDrive/Desktop/output/postprocess/figures/contact_current_n20_20261104_161800_703_full/`；派生表及含最终验收结果的 `plot_manifest.json` 位于 `D:/OneDrive/Desktop/output/data/plot_tables/contact_current_n20_20261104_161800_703_full/`。末端全局库存残差绝对值最高2.4832728234835955e−10 C，按实际支路吞吐归一化约1.38e−14，仍有非零浮点累计误差，不能称绝对精确。
- 本轮n20单周期数据、限定守恒验收及后处理完成。父任务仍有G6等未覆盖项，不归档父任务，不提交本次新src差异；新工具按单文件同步KB，记录见execution。

## 2026-11-04 验证计划交付（未执行）

- 用户要求基于 cycling_n20 基准、关闭混合热、外部 CSV/既有后处理，并追加通量—电量一致性的时间曲线。
- 已只读核对基准 Case 2、接触分流/通量/预算时序、当前专项和外部后处理；新增 [validation_plan.md](validation_plan.md)，在原父任务下继续记录，未另建平行计划目录。
- 计划明确 C0/C1 同初态完整循环和固定 Rcc 的 S1/S2 同态归因；识别并记录接受端点库存缺失、现有历史时间层混合、旧图脚本 q_e 单位标签、cohesive/热单元 ID 区分四项交付前必须处理的接口问题。
- 本次只改计划文书和父索引，未改 src/example/test/tools 或外部数据/绘图脚本；未运行 Julia/测试/仿真/绘图，未生成 CSV，未提交。已有历史验证不重复运行，也不据本次文书更新标为已完成生产验收。
- 后续实施入口：按 validation_plan 第5节完成最小观测与导出、短程数据验证、C0/C1、S1/S2、最终 CSV/图像。父任务及本验证尚未完成，保留本地；文书新页与父索引沿现有 ignore 规则未跟踪。
- 文书验收：三份跟踪文书定向 `git diff --check` 退出0（仅LF→CRLF提示）；新计划及索引新增行的相对链接存在，代码围栏配对、无冲突标记/尾随空白。只核本次文书范围。独立只读科学评审要求左右源分别记录时间，已补齐；实际通量明确取 F_old/F_new，无需额外 CallModel。

---

**后续授权（2026-11-03）**：用户已明确要求“修复源码重新验证”。本轮仅修正GSweight四点规则的两个外节点，补独立多项式积分回归，沿原参数与库存容差重跑专项、受影响回归及最终60s文字运行；原失败证据保留。执行结果见文末后续节，不将下面首次验证失败记录删除或倒写为通过。

**修复后最新结果**：接触专项890/890、受影响既有回归179/179均退出0；唯一一次60s实际到达终点、time_limit结束，21/21文字指标与原参考一致，身份核对退出0，未重冻基线。此修复及已列验证完成；F10仍保留G6动态事件等未覆盖边界，不归档整个父任务。

**首次验证状态（2026-11-03，历史）**：3项现有回归179/179通过，新接触专项482通过/336失败，库存门未过；当时定位到旧SetMesh四点Gauss外节点错误，未修生产、未放宽容差，暂停60s。用户随后授权修复后的890/890结果及其他重验见文末，不能继续把此前库存失败当作当前候选结果。执行身份仍为OneDrive JuBat、codex/src-physics-modularization、HEAD 2d469b3957e8ce3c41dd99ed2059d5cff2040199加当前dirty。

更新至2026-11-03：F1历史核对完成，F2–F9接触/整厚金属/电热/缓存/输出候选已形成；C1筛选已移除，PhaseResult两个重复Bool已删除，日志/CSV由真实端电压推导。接触/金属计算链和接受步积分已无量纲化，热功率归ThermalDistributed，物理结果只在PostProcessing还原。求解出口仍区分有限定义电压、合法未定义NaN和数值失败。用户明确不处理新提出的浓度域/abs问题。当前增量已静态审阅，测试与基线延期统一验证；不是数值/生产物理验收通过。各阶段历史及实际结果保留于下文。

## 原方案阶段已完成（历史）

- 核读现行旧变量检查、Theory05/06、此前A回退状态及适用基线说明。
- 确认HEAD 64e882bc4097cfdb7910eef3c91b589baa936c7c、分支codex/src-physics-modularization和既存dirty。
- 两个独立只读审计覆盖分流/SPMe/参数、热源/CZM/状态/消费者；另做数值/边界独立评审。
- 形成参数、q/β、接触电压、热、断路、θ缓存、输出迁移及验收方案。
- 已完成保存后独立只读复审，修正参数数值合法性与实验标定身份的区别、局部/母线电压有效性，以及参数重复归一化风险；未由文书评审扩大为代码或数值验收。

## 原方案文书保存范围（历史）

本目录task_plan.md、findings.md、progress.md及父任务索引；不修改src、parameters、example、test或既有理论正文。旧A记录不覆写，LG M50入库待办不混入本方案保存。

## 原方案阶段证据限制（历史）

- 只读源码审计和推导，不是Julia运行、模型参数标定或科学验收。
- 未运行Julia、单元测试、基线或长循环；未暂存、提交、推送。
- 原方案形成时，src/CouplingState.jl、CzmSolveArcLength.jl、SPMe.jl、ThermalDistributed.jl、Variables.jl、材料配置以及Theory/测试/示例存在其他修改；这是当时范围记录，不代表当前工作区仍有这些未提交差异。本方案不授予覆盖无关修改的权限。
- 只有接触参数与已选模型/验收条件明确后才进入生产使用；合成测试值不填入M50材料数据库。

## 下一步

F2–F9及C1筛选移除已形成待用户评审的源码候选；按约定下一阶段统一执行F10的适用测试、解析不变量与最终文字基线，不逐项补跑。3006e08的OFF参考保留为修正前来源及差异定位，不要求新metal复制旧错误热；对C1原筛选触发情形按新连通/端压合同判定，不用旧status5结果冒充验收，不自动重冻。父任务继续保留本地，不归档为已完成。

## 首次文书保存记录（历史）

建立/更新：2026-11-02；Git修改次数：0；跟踪状态：本地方案，源码未实施。保存后仅检查本批文书内容、链接和差异，不扩大到科学验证。

三份主记录的本地Markdown链接已逐项检查可解析；父索引已登记。目录受仓库既有`.gitignore`中`docs/`规则忽略，文件已在本地保存，本轮未强制加入Git。

## 同日工作区提交整理

用户随后要求验证当前未提交修改并提交。选择性提交范围包括本方案三份主记录及其直接引用的旧变量核对文档，不包含整个被忽略的规划目录、旧任务或备份。接触电阻源码仍未实施；其他既存源码改动的验证见`docs/validation/workspace_20261102.md`，其通过不能作为本方案实现或验收证据。

## 按有限元建模流程拆分（2026-11-02）

- 用户要求将本任务拆为多个子任务。本次在原 task_plan §8 用 F1–F10 取代 B1–B6：物理合同、几何/映射、参数本构、方程/离散、初边值/载荷、局部装配、全局求解、时间耦合、后处理、分层验证。每项写明依赖、交付物和完成判据；未新增任务目录。
- §1–7 保留为技术规格，既有 G1–G7 和延期验证约定继续适用；不新增电势有限元场、真实四面电阻网络、接触摩擦模型或默认网格扫描。拆分保存时F1–F10均未执行，拆分完成不等于源码实现或科学验收。
- 拆分前核对：工作区 D:/OneDrive/Desktop/Jubat For Cursor/JuBat，分支 codex/src-physics-modularization，HEAD 2d469b3957e8ce3c41dd99ed2059d5cff2040199，Git 跟踪工作区干净。64e882b + dirty 保留为原方案的历史审计身份；本轮没有重新审计全部源码。
- Git 历史显示三份主记录已在 3006e08 纳入跟踪，累计文书提交 1 次；上述“本地忽略/0 次”是首次方案保存时状态。此次文书修改尚未提交，父索引仍为本地忽略文件，不强制加入 Git。
- 本次仅修改 task_plan、findings、progress 与父索引；核对任务覆盖、依赖、状态和相关链接，不运行 Julia、测试、基线或仿真，不暂存/提交/推送。未完成父任务继续保留本地。
- 拆分时的文书检查结果：F1–F10 共 10 项且全部待执行，依赖无环；G1–G7 与修改前逐行一致；三份主记录的 8 个相对 Markdown 链接及父索引本任务链接可解析；git diff --check 通过。跟踪差异仅三份主记录，父索引受忽略规则管理，源码无差异；本结果仅为文书核对。

## F1执行结果（2026-11-02）

- 用户授权范围：核对当前源码与模型合同、参考基线适用性并更新任务记录。完成相关参数/分流/SPMe/拓扑、热/时间缓存/输出及基线来源的只读核对；F1勾选完成，F2–F10保持待执行。
- 源码身份：codex/src-physics-modularization，HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`；只保留/继续编辑本任务三份既存文书及本地父索引。生产源码与测试未改，未暂存/提交/推送；累计文书提交仍为1次，本轮0次。
- 模型结论：保持固定完整材料、四面最大不可逆损伤粗化接触路线。当前旧面积分流、热口径、有限端电压门和θ旧缓存仍需F2–F9迁移，无要求改选路线的新矛盾。已列变量/单位、真实输入输出、保留机制、排除范围、当前差距及其责任任务。
- 合同澄清：C1实际含当前浓差/适用应力项，拟新增诊断字段改为零电流诊断电压，原截止公式不变，疑义已闭环。材料实际入口是src/parameters，原计划路径已更正。四面实际覆盖计数仍待F2/F10，R_ref仍待标定。
- 参考裁决：当前49项源码/材料/依赖声明/入口均匹配保存run_sha，当前HEAD blob均对应3006e08（35项规范原字节、14项仅EOL）；原/冻结日志一致、退出0，9项产物清单通过。既有60s门可作接触OFF的未来回归参考，包含多SPMe/二维热、颗粒none，不能代替G1–G6或full/长循环验收。完整证据及对照边界见findings的F1节。
- 当前shell未设置固定线程/绘图环境，本次未执行Julia，也未核验所有依赖安装内容；未来实际运行须显式设定并记录环境。本轮只运行只读身份/链接/文书检查，不运行Julia、单元测试、基线、仿真或参数标定，不重冻结。既有21/21转录未冒称新增独立运行。
- F1文书核对通过：恰有F1一项勾选，F2–F10未勾选；三份文书32个相对Markdown链接及父索引本任务链接可解析；git diff --check退出0。跟踪差异仅三份主记录，src暂存/未暂存/未跟踪差异均为空。核对后仅澄清历史轮次措辞并记录本结果，不重复科学验证。

## F2初版执行结果（2026-11-02，后续评审修订见下）

- 用户明确授权复用现有映射、必要最小改动及更新任务记录，测试/基线按约定延期。GPT-6.1sol执行源码，主代理评审窄方案和实际差异；状态为“已修改，待用户评审/统一验证”，F2验收框未勾选。
- 起点仍为codex/src-physics-modularization、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`，保留原三份文书差异。新增源码范围仅CallModel.jl、Solve.jl及Jellyrollmodel.jl一行注释，51增6删；未暂存/提交，HEAD/index未改。
- 已接通首次装配前集中四面检查：同热父、无向host对唯一、真实材料配对与每热单元2PE_PCC+2NE_NCC。公开损伤归约遇到未覆盖热单元明确失败；原D检查、GP面平均及最大值规则保留。
- 已明确β/A0/V_th的现有面积与有量纲参数来源及生命周期；未加类型、字段、同义映射、缓存或新网格。新接触开关/参数及缺CZM入口要求留F3，分流/热/时间时序留后续任务。
- 静态调用/合同核对与源码差异审查完成，源码git diff --check退出0。没有执行Julia、加载模块、构网、测试、基线或仿真；实际四面计数、定向非法映射、GP聚合与G5/适用回归已列入findings F2延期清单，不宣称通过。
- 三份主记录和父索引同步更新；累计文书提交仍为1次，本轮0次。父任务未完成，保留本地。
- 最终窄核对：文书范围git diff --check退出0；F1勾选、F2验收未勾选及延期状态一致；Git仅三份主记录和批准三份源码有差异，test无修改、src/test无未跟踪文件，HEAD/index不变。已有源码差异检查与链接存在证据复用，未追加运行验证。

## F2评审修订：删除Solve重复拓扑检查（2026-11-02）

- 用户要求核对构网保证，能由构网保证的关系不在Solve中再查。源码静态复核确认：共享seg生成相同热父；唯一共边只生成一个cohesive；标签直接来自真实材料；固定八层序列产生2PE_PCC+2NE_NCC，同材细分和Φ配对不增加这四类真实面。具体源码位置与实际入口证据见findings F2 §3。
- GPT-6.1sol精确删除本轮新增validate_czm_thermal_mapping与Solve调用；没有搬移检查或新增状态。Solve与HEAD一致，最终源码仅CallModel.jl及Jellyrollmodel.jl注释有差异，9增6删。原三份文书修改保留，未暂存/提交。
- 保留公开损伤归约的缺覆盖失败：ne_thermal是独立调用参数，检查的是本次max归约是否完整赋值，不重查固定四面/标签/唯一性。原动态D和缺submesh等检查不变。任务计划同步删除运行时重查要求及其手造损坏拓扑测试清单。
- 源码差异审查与git diff --check通过；Solve对HEAD差异检查退出0，src无validator残留。仍未运行Julia、加载模块、构网、测试、基线或仿真；F2状态为已按评审修改、待统一验证，验收框未勾选，F3–F10未实施。
- 三份任务记录与父索引同步更新；累计文书提交仍为1次，本轮0次。未完成任务继续留在本地。

## F3参数归属修订与实验借用小批次（2026-11-02）

- 用户要求在Jellyroll补充PCC/NCC界面接触电阻参数，已提供参数的有限性和正值由操作人员保证；后续明确可查实验文献先借用NMC532值。已按此撤销计划中的Cell字段与新增数值校验要求，没有搬到SetCase。
- 核实Vogel2022原Table 2：压延90% NMC532为0.48±0.03、压延石墨为0.31±0.01 Ω·cm²，±为95%置信区间；原PDF第6/10页文字与视觉核表，第7页干态方法。PCC/NCC分别采用4.8e-5/3.1e-5 Ω·m²，按用户授权标注实验借用而非本型号标定。
- GPT-6.1sol仅修改src/SetParams.jl与src/parameters/Jellyroll.jl：CurrentCollector新增rho_contact；NormaliseParam对已有值按R_cell*有量纲cell.area转换，nothing保持未配置；Jellyroll分别赋值并附引文。没有新增数值检查、函数、缓存、开关或Cell参数。
- 主代理核对实际源码差异及量纲。此批13增1删，连保留F2共4源码22增7删；源码diff检查通过，未暂存/提交，HEAD/index不变。三份任务记录及父索引同步修订，文书提交次数仍为1。
- F3只完成参数部分，仍需明确比电阻到原粗化R_ref的面积/端口合成关系；未改接触损伤模型或提前相加四面电阻。旧面积开关及消费路线与F6/F7同批迁移，本轮不暴露未接通的新开关或临时启用门。
- 测试与基线继续延期。没有运行Julia、加载模块、构网、测试、仿真或重冻结；F3验收未勾选，F4–F10未启动，父任务继续保留本地。
- 用户随后要求去掉接触参数的_ref后缀；实际字段统一为rho_contact，定义、PCC/NCC赋值、归一化与文书同步。仅机械改名，数值、单位及原粗化R_ref理论符号不变；不添加兼容别名，不重跑测试或基线。

## 金属箔穿厚压降与热一致性：仅文书纳入（2026-11-02）

- 用户仅要求将本轮集流体欧姆热发现加入现有接触电阻反馈方案，后续批次实现；本轮没有金属源码修正授权。沿用现有planning-with-files三件套与父索引，保留既有F2/F3 dirty候选，不新建任务目录。
- 修改前四文书原样复制到`output/collector_ohmic_kb_update/plan-before/{task_plan,findings,progress,index}.md`，用于区分本轮增量和原有未提交文书修改。复制首次遇目录写权限拒绝，按工具要求升级后完成；未移动或删除原件。
- task_plan将金属穿厚压降/热闭合显式加入F4–F10：V0/C5保持原基础定义，独立r_cc与contact系数；局部电压/分流/导数、Q4热映射、时间层与输出同源。保留电极1/3，不建立沿箔网络，不改一热单元一SPMe、Dstar/R_ref或借用接触参数。Dstar=1时q及两类局部耗散为0，扩散/断路合同不变。
- findings记录已核代码Git历史、旧手册解释错误与恒j/常σ解析式和单位。ell_cc、A_perp、双面理想汇流端口及路径/热层体积尚不唯一，登记CC-01待F3/F4闭环；没有现在默认全厚/半厚或把热截面/tH当法向有效面积。
- G5扩充恒j解析φ/热/符号、P_cc=I_bΔV_cc、Q4积分、R_cc→0、电极1/3回归及几何因子；G1接触解析前提补充金属系数均匀或隔离。G7及CC-02明确3006e08是修正前OFF历史/差异定位来源：contact OFF仍可因metal修正改变，实施前确定单因素对照及解析验收；接触ON/OFF固定同一metal实现，不自动重冻或放宽指标。
- F1历史状态保留；F2/F3已有源码仍待统一验证，F4–F10未实施。本轮仅核对文书增量与差异：三份跟踪文书git diff --check退出0，父索引因忽略规则另用before/current的git diff --no-index --check，无空白错误诊断（退出1表示存在文书差异）；四文书本轮增量已与before核对。不运行Julia、模块加载、构网、测试、仿真或基线，不暂存/提交/推送；累计文书提交仍为1次，不能将文书纳入称为科学修正或验收通过。
- 知识库笔记与canonical已入库；复用执行者published局部检查：7个目标SHA与已评审候选一致，21个新增Markdown目标及1个来源路径可达。两wiki verified保持旧值，旧raw不动；不把局部发布检查扩大为整篇验证或科学验收。方案本身仍未实施，本子任务不重新核验KB、不提交。

## 两极接触本构定稿与旧面积反馈退役（2026-11-02）

- 用户裁决：PCC/NCC分别用两侧初始界面电阻算术平均作基准，各自取两面GP平均不可逆D的最大值，以1-D折减接触面积；本期不考虑压闭恢复电导。用户随后允许移除旧面积路线源码依赖，并在KB开发记录标明被界面接触电阻路线取代。
- 本构及合同已写入task_plan与findings：A=初始cohesive.length×scale.L×cell.width；R=R_p0/(1-D_p)+R_n0/(1-D_n)，任一极D=1先判开路。无额外R_ref；r=beta R/R_cell不能一般抵消beta。同步两极损伤输出、F8缓存比较及G1适用条件；压闭复接无本期状态/参数/代码。
- GPT-6.1sol执行源码，主代理与独立代理静态评审。源码身份仍为codex/src-physics-modularization、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`。本批前保留F2/F3四源码22增7删及Theory11/任务文书dirty；未修改Theory11或金属物理项，HEAD/index未改。
- **实际生产清理**：Option删除area_loss_enabled；CallModel删除旧D_elem传递；Parallelsolution固定beta用于初值、Newton、总流复核及I_b=I_typ beta I_e，删除A_eff/gamma、面积活动集和纯面积status4；ThermalDistributed的Q_EL直接使用固定beta。Variables/PostProcessing/Solve同步移除纯面积输出与特判，Materialmatrix/JuBat删除无调用effective_area_factor及export。保留真实电压截止、静置均衡、收敛失败、全单元SPMe推进、机械接受事务和公开map/F2缺覆盖失败。
- **接口边界**：branch area factor目前明确为固定beta；当前I_e名称和旧等效电流别名仍保留，后续统一q及输出迁移另做。CZM损伤继续演化，但本候选不再经旧面积路径影响分流/热；新接触电阻、开路、热、缓存及新输出尚未接通，不能称为新接触模型已实现或F6–F9已完成。
- **活动例子**：静态迁移czm_cycling、check_selected_boundary_multicycle、check_mechanical_boundary_branches、check_czm_n20_arc_cycle、check_czm_n20_gp_off_cycle、check_czm_n20_gp_off_fixed5_cycle、check_czm_mesh_refinement_off、pyecn_comparison、run_czm_current_audit共9份。原仅由面积ON/OFF区分的工况合并为BRIDGE_1/MAIN_5/MAIN_12，不保留伪ON/OFF别名；电流审计保留真实电流CSV，删除1-a/a0反推损伤、gamma列及旧面积反事实。run_boundary_current_clouds仅有明确历史说明，无活动旧字段调用，保持原件。
- **测试/工具只改调用，不运行**：7份test为test_case_batch_c、test_czm_arc_failure_20261025、test_czm_options78、test_dirty_fallbacks、test_multispme_output、test_review_p1_activity、test_review_p1_voltage_consistency；工具为tools/validate_case_batch_c_trace.jl。删除纯面积断言/反事实，迁移必要接口，保留真实GP推进、状态保持、电压失败原子性及正常分流回归。不新增测试；旧序列化/冻结输入在删字段后是否兼容、能否逐值重放仍待F10，不能补缺参伪造兼容。
- **静态证据**：本批实际26文件（9src、9例子、7test、1tools），连此前保留的F2/F3共29源码/例子/test/tools文件，93增325删。执行者实际差异审查及`git diff --check -- src example test tools`退出0；独立生产核心只读评审未发现本轮新增必修问题，主代理核对现有测试/工具及审计例子差异。上述均非运行验证；没有Julia、模块加载、构网、测试、仿真或基线，不重冻、不提交/推送。
- KB开发记录与上述8份test/tools按项归档已于2026-11-03发布。既有restore-from-kb.jl只支持整个test/tools分类同步，无逐文件参数；本次逐项核对/复制，不整类覆盖或扩改同步脚本。写入位于沙箱外，执行者通过正常工具提权完成；发布结果如下。

### KB发布结果（2026-11-03）

- 新增[路线裁决原件](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/notes/2026-11-02-jubat-contact-resistance-route-decision.md>)，文件名保留11-02决定日期，登记11-03发布；明确旧面积路线退役、新接触尚未接通。局部更新既有[开发建议](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/wiki/topics/jubat-dev-suggestions.md>)与[分流求解器](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/wiki/concepts/jubat-branch-current-solver.md>)入口，以及notes索引、根索引、log共6份文书。两wiki保留原verified，旧raw历史原件不改，未做无关全库级联。
- 8份test/tools中6份KB原件与本批HEAD逐字节相同；test_czm_arc_failure_20261025.jl原归档缺失，本次新增，以上7份与本地当前源精确同步。test_multispme_output.jl已有独立chemical_step_observer/真实左端采样检查，未整件覆盖；仅移除其旧面积属性赋值，保留这部分KB与本地的既有差异，不声称8份档案全部与本地一致。
- 14目标写前通过原件/候选/源哈希保护，写后14/14 SHA256与各自已审候选一致；执行者[逐项报告](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/jubat_contact_retirement_draft/published_verification.json>)保留实际明细。文书22个新改相对链接可达；这些是局部文书/复制检查，不是测试通过或科学验收。未运行Julia、测试、仿真、基线，未提交/推送。
- 三份主记录及本地父索引同步更新，任务Git修改次数仍为1（本批未提交）；父任务未完成，继续保留本地。旧面积退役已修改待统一验证，F3接触真实消费与后续F4–F10仍待完成。

## 接触、金属穿厚及近断路求解集成（2026-11-03，源码候选已形成）

- 用户同意扩展现有映射为两极基准电阻/最大损伤、近断路电导表达与尺度Schur/下降线搜索、金属整层厚度及两侧阻值平均；同意按完整金属层体积分配功率，接触OFF仍保留金属基础物理。CC-01及数值/几何疑义已在task_plan闭环。
- 修改前身份仍为codex/src-physics-modularization、HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`，已有29份source/example/test/tools差异、Theory11及三件套保留。使用subagent-driven-development流程，GPT-6.1sol分别负责Parallelsolution、其余耦合集成与Theory局部同步，主代理处理合同/任务记录，独立代理静态审查数学及状态时序；共享文件职责分开，不创建新框架/网格。
- 固定几何补充已确定：CZM关闭时无cohesive，setup_thermal2D_mesh沿真实热Q4径向边按既有层序插值出四面初始弦长，缓存两极平均倒物理面积供金属使用；接触map继续从真实cohesive.length归约。缓存有真实ON/OFF消费者，生命周期随现有热几何，不进入checkpoint。
- 分流子候选已完成静态审查：必需electrical=(Rcc_p,Rcc_n,contact)，ON用导纳残量，OFF保留含独立金属的电压方程。Schur同号尺度化、下降线搜索、活动集内计算，保留25次Newton/12次线搜预算和原绝对电压/总流容差；移除导数伪替代、固定小分母阈值及人工电流幅值限制。全断路零流的NaN仅用于无定义电压观测，物理电流/功率有限。执行者diffcheck及主代理/独立代理只读数学审阅未发现新增必修问题；尚无数值结果。
- 集成路径已接通映射/参数模式、局部SPMe电压一致性、真实分侧金属功率与接触热、两极损伤缓存事件、有效性输出/循环摘要及必要调用者。旧frozen测试的逐值物理相等不适用于新金属模型，具体适用边界已写入task_plan；不重生成参考、不删真实失败、不将接口迁移当测试通过。
- 核心稳定路径独立静态评审确认初始几何/单位、P到FEM的单次映射、V0减两压降、观测NaN隔离及phase有效性来源未见必修错误。指出F8首版仅存Dpair、未保留刷新后实际左q/P来源；已裁定补充局部left_sources及相位内累计电量/金属和接触耗能三个诊断，沿既有history保存全部接受区间预算，不新增物理历史或observer。返工后定向复审，其余审阅证据复用。
- **源码收口**：F2–F9一致候选已形成。F8增量独立定向复审确认真实左右源/θ/h单位、首次BE、manual完整接受区间及拒步/机械失败不累计符合静态合同，原来源缺口闭合；无待处理必修。Parallelsolution及核心集成既有审阅证据复用，未重复运行检查。
- **实际本批差异**：12份src、12份example、7份test，tools无本批增量；连此前F2/F3/退役累计src/example/test/tools共39文件（执行者收口统计604增569删），该累计数不代表本批净改动。7test为case_batch_b、case_batch_c、cycling_csv_timeline、czm_options78、multispme_output、review_p1_activity、review_p1_voltage_consistency。example/verification/coupled_spme_thermal改用真实支路A求和比总流，soc_n+soc_p改标普通诊断，未冒充锂守恒判据。
- **文书及接口**：Theory04/05/06/07/08与README局部同步，保留无关Theory11差异；三件套和父索引同步源码候选状态，验收勾选仍留空。findings新增方程/算子、工况/时间层表与证据范围；完整理论单文件未定位，未声称完成该同步。
- **验证边界**：执行者对新增差异运行`git diff --check -- src example test tools`退出0；HEAD仍2d469b3、index空。未运行Julia/模块加载/测试/仿真/基线，未提交/推送。当前状态为“已修改、已静态审阅，待用户评审/统一数值验证”，不是收敛或生产物理验收通过。
- **记录审阅**：三件套新增差异`git diff --check`退出0，父索引及当前F2–F9/F10状态已窄审；修正一处“正在接通”的旧语态，保留有明确日期的历史阶段结论，不覆盖既有证据。

### 本批KB发布（2026-11-03）

- 新增[接触与金属集成候选记录](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/notes/2026-11-03-jubat-contact-collector-integration-candidate.md>)，局部更新原开发建议/分流求解器两wiki、notes/根索引和log，共6份文书；11-02原件及两wiki整篇verified保持。候选文书20个新增/改动链接可达，未扩大其他知识页或全库统计。
- 7份本批test按项归档：5份目标原件匹配上批发布SHA，batch_b/cycling_csv两份原件匹配HEAD。6份候选与当前本地源精确一致；multispme在KB现件只重放历史门说明和3处键名迁移，保留独立observer/左采样测试，不回拷repo、不声称与本地源完全相同。tools无本批增量，不再写入。
- 执行者通过正常require_escalated、原生逐项复制发布13目标；写前原件/候选/7本地源SHA及旧raw保护通过，写后13/13 SHA与已审候选一致。保留[逐项报告](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/jubat_contact_integration_draft/published_verification.json>)及[准确清单](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/jubat_contact_integration_draft/publication_manifest.json>)。这些仅证明范围内文书/复制一致性，不证明测试或物理通过。
- 主任务未完成，F10继续延期，三件套保留本地；Git修改次数仍为1。本批无Julia/模块加载/测试/仿真/基线，无暂存/提交/推送。

## 移除C1支路筛选（2026-11-03，已修改/静态审阅完成，待统一验证）

- 用户授权移除按C1/总流方向筛除支路的旧逻辑及相关状态/输出，保留真实断路、公共端压截止和局部状态有效性。真实连接支路全部参与等压/总流，允许反向均衡；本轮裁决覆盖此前“保留原C1政策”，物理推导见findings最新节。
- 修改前实际工作区及HEAD仍为本任务OneDrive克隆、`2d469b3957e8ce3c41dd99ed2059d5cff2040199`；保留此前接触/metal/F8等所有dirty候选及Theory11无关差异。GPT-6.1sol负责必要src/现有test，另一执行者只改Theory05/07的3处合同表述；主代理更新三件套，独立代理只审本批清理增量，不复审已稳定的Newton/heat/F8。
- 已明确旧initial status5测试不能强留：Solve原入口仅定义/有限性门，原公共端压窗口在候选接受流程终止相位。迁移为正常装配、端压截止及真实发布行为，不新加入口越界失败门、不改步长/容差/预算。测试和基线均延期，现有test只静态迁移。
- **实际改动**：6src（Parallelsolution、CallModel、Solve、Variables、PostProcessing、CyclePostProcess）删除C1专属筛选、status5、统计及消费者；1test（test_review_p1_activity）迁移旧筛空/假失败断言，覆盖真实连接、总流/等压、正负带载反向均衡、公共端压终止/接受发布。example/tools无本批增量；element OCV因真实零流恒等式诊断消费者保留，不新增别名。
- **审阅和修正**：独立代理只审本批增量，确认全部连接支路纳入、无符号钳制，真实开路/端压/局部检查保持。主审发现测试SetCase后写param，执行者改为构造前设窗口并重建case/y，独立小复审通过。生产未因该fixture修订再次修改或重复验证。
- **静态证据**：本批7文件`git diff --check`退出0；执行者before逐段核对既有局部系数/电压、初始化、全局窗口、Newton/线搜及有效性检查原段保持，实际源码与活动调用者无旧C1截止消费者。材料为[incremental.diff](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/c1_filter_removal/incremental.diff>)、[静态检查记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/c1_filter_removal/static-review.json>)及同目录before原件；Theory05/07仅3处必要句子且差异格式检查通过。无Julia/模块加载/测试/基线，无暂存/提交/推送；状态仍为待用户评审/统一数值验证。
- **记录收口**：三件套差异格式检查退出0；窄审后纠正progress顶部/下一步残留的旧未接通状态，原方案保存范围与限制标明历史，父索引同步本批状态。任务Git修改次数仍为1，未新增计划目录。
- **测试归档**：唯一目标KB raw/repos/jubat/test/test_review_p1_activity.jl原件与上批发布SHA一致，无独立KB差异。经正常require_escalated执行原件/候选/当前源保护和原生逐项复制，写后SHA与候选及本地源精确一致，[单项报告](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/c1_activity_archive_draft/published_verification.json>)保留明细。两KB活动入口未发现当前C1筛选主张，本轮未扩改KB文书或历史raw；归档校验不代表运行测试通过，未提交/推送。

## PhaseResult有效性重复存储简化（2026-11-03）

- 用户明确“浓度域/abs不动”，仅省去PhaseResult的V_start_valid/V_end_valid，保留求解出口对未定义电压与数值失败的区别。本轮没有实施此前只读核对建议，不将其作为默认新增源码批次。
- GPT-6.1sol修改CycleSolver/CyclePostProcess两文件：删除两个结构字段、默认参数、phase_data赋值/返回及无消费者提取；既有日志函数直接据isfinite(V)格式化。9份活动example CSV消费者同样即时推导，列名和顺序保持。test/tools及Theory无本批修改，不触发KB测试同步。
- 合同核对：Solve.require_terminal_voltage仅放行有限定义电压，或status4/零流/NaN的合法未定义观测；该出口、公开cell voltage valid历史、真实断路和数值失败门均保持。非detailed保留的V_start/V_end足以推导，无需附加Bool或兼容属性。默认占位不会被现有日志/CSV消费。
- 本批11文件增量审阅完成，15字段/15默认参数一致，实际src/example/test无遗留字段访问；git diff --check通过，主代理审阅[incremental.diff](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/phase_voltage_simplification/incremental.diff>)无待处理问题。三件套和父索引同步当前裁决，历史两Bool方案保持历史身份。
- 未运行Julia、模块加载、测试、仿真或基线，未暂存/提交/推送。状态为已修改、待用户评审/统一验证；Git修改次数仍为1，父任务保留本地。

## 集流体热源先计算后分配（2026-11-03）

- 按用户选中代码，仅重排ThermalDistributed.compute_heat_sources：在层热源计算区先计算完整箔层Q_pcc/Q_ncc（W/m³），再由q_pcc/q_ncc乘各自fks并除以scale.q。保留原功率/体积定义及乘后除尺度的数值运算顺序，q_contact和末尾FEM尺度处理不变，不新增函数或检查。
- 执行者单文件git diff --check通过，主代理核对实际代码；未运行Julia、测试或基线，未暂存/提交。该局部整理不改变F10延期验收状态。

## 热功率计算迁移到热模块（2026-11-03）

- 用户要求集流体热功率归ThermalDistributed，Parallelsolution只负责分流和压降。为落实该职责，既有接触热功率一起局部迁移；不改物理模型、参数或求解算法。
- 仅改Parallelsolution/CallModel/ThermalDistributed三文件。两次compute_heat_sources调用复用同次electrical；热模块使用已求实际I_branch和Rcc_p/Rcc_n计算金属功率，连接支路用已有接触压降计算接触功率，OFF/断路保持零。有限非负功率门随计算移动；原电压/电流有效性门、四功率键、先Q_pcc/Q_ncc后分配及末尾FEM尺度不变。
- 静态追溯确认Solve的初始/刷新/接受源均在完整CallModel之后消费，现有独立分流调用者只消费电流/电压；Variables/PostProcessing和F8不需改动，test/tools/example无本批增量。执行者三文件git diff --check通过，主代理已审[增量差异](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/resistive_power_relocation/incremental.diff>)，未发现待处理问题。
- 任务合同与findings同步计算归属。未运行Julia、模块加载、测试、仿真或基线，未暂存/提交/推送；无新增KB同步项，F10仍延期统一验证。

## 电阻与热源计算链无量纲化（2026-11-03）

- 用户进一步要求参与计算的量均无量纲，物理还原只在PostProcessing。沿同一HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`和既存dirty继续窄改；源码由GPT-6.1sol执行，另一执行者只读核对消费者与增量，主代理更新原三件套。
- 已修改7src：CallModel、Jellyrollmodel、Parallelsolution、ThermalDistributed、Variables、PostProcessing、Solve。复用既有rho/sigma/长度归一化，界面几何存A_cell/A，电阻直接形成R/R_cell；电流、压降、功率及相位电量/耗能均无量纲。热功率仍归热模块，Q_pcc/Q_ncc仍先算再按fks分配；Q_EL去掉物理功率往返。无新参数、尺度字段或helper。
- PostProcessing统一还原A/V/W/S/C/J，公开结果键/单位保持。内部element OCV改无量纲，后处理保持原物理输出；删除无消费者的common voltage V物理影子。Solve截止与有效性使用无量纲端压，外部v_l/v_h输入合同不变，初始化日志改标V*。Newton容差/预算、真实断路、有限非负功率门、接受/拒步和损伤事件来源不变；未触及用户拒绝的浓度域/abs。
- 必要接口迁移为6现有test（case_batch_b/c、czm_options78、multispme_output、review_p1_activity、review_p1_voltage_consistency）和1example（check_selected_boundary_multicycle）；测试只改真实raw键、map的param参数及原重复尺度，不新增或运行。读取公开物理结果的其余消费者保留。测试KB按项同步另记下文。
- 执行者14路径git diff --check通过；[增量差异](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/resistive_dimensionless/incremental.diff>)与before原件保留。独立增量静态审阅覆盖7src及最终6test/1example，未发现必修项；主代理核对尺度推导、后处理及接受步来源，未扩展为数值结论。
- 6test已按项同步KB：仅将本轮before→当前源的差异重放到KB原件，保留multispme独立observer/左采样测试。经正常权限逐项复制，写前原件/本地源/候选SHA核对，写后6目标与批准候选一致，101个未涉及KB文件路径/哈希不变；[归档校验记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/resistive_dimensionless_archive/published_verification.json>)保留。未改KB文书或提交，归档不代表测试通过。
- 未运行Julia、模块加载、测试、仿真或基线，未暂存/提交/推送；仍为已修改、待用户评审/统一验证。F2–F9验收框与F10延期状态不变。

## 授权执行验证（2026-11-03，发现库存失败，尚未验收）

- 用户后续要求运行脚本，覆盖本批必要验证，不再沿用此前“不运行”的阶段约定。环境为Julia1.11.2、`-t1 --startup-file=no --project=.`、`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`。HEAD仍为2d469b3加当前dirty；保留源码差异和本批身份记录，不暂存/提交。
- 三项现有真实回归已执行：`test/test_review_p1_activity.jl` 75/75、`test/test_case_batch_c.jl` 92/92、`test/test_czm_options78.jl` 12/12，均退出0，合计179个断言。覆盖接触OFF分流/反向均衡/公共端压与接受发布、通用状态所有权/回滚/损伤继承以及映射接口，不能替代新接触开启的物理验收。日志和退出信息在[本批证据目录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/contact_validation_20261103/>)。
- case_c首次因output外部junction创建目录EACCES而未进入测试；正常权限重试原命令后完整通过，未调整参数或输出位置。case_b缺历史reference.bin，旧voltage脚本强等历史Vc/I，multispme旧父版精确门需要专门参数且物理参考不适用，均未盲跑或伪造参考。
- 当前现有脚本没有接触开启/功率/预算断言，按已定G1–G5/F8真实缺口新增`test/test_contact_current_inventory.jl`；只调用生产实现及独立几何、Q4装配、物理库存判据。G6接触损伤事件及事件步长收敛须单独核对，不以通用状态回归代替。
- 最终60s入口仅补真实结果的终止时间与time_limit断言，物理配置和21字段/打印精度不变。专项完成且源码一致后运行一次；旧3006e08保留为整个候选相对历史的差异定位，不能把全部动态变化归因metal或接触，也不重冻或放宽指标。
- **新专项实际结果**：`test/test_contact_current_inventory.jl`固定环境退出1，482通过、336失败、0错误。G1真实两侧面积/平均电阻/损伤30，G2非均匀正负/零流13，G3精确/近断路30，G4小分母2，G5端口功率/Q4装配/金属极限/电极1/3计23，均通过；F8的PP单位与累计量等382项通过，336个正极库存断言失败。nθ8、168热单元、0.03s、合成rho=(2e-5,3e-5) Ωm²，电化学网格用Option默认gsorder4、热/CZM网格gsorder2，不能扩展为nθ20生产验收。脚本先修复新测试自身浮点字面量语法及SparseArrays导入，再正常权限处理output外部写入，未以改工况修复物理失败。
- 原始失败已在后续修复重跑前逐字备份校验，见[failing-before.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/before/failing-before.log>)；完整专项/诊断外层日志在[contact_validation_20261103.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/contact_validation_20261103.log>)和[contact_inventory_diagnostic.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/contact_inventory_diagnostic.log>)。独立诊断采用同一0.03s正负载荷，直接积分Δc仍有约5.85e-7的相对库存偏差，排除仅N1-N0取消误差；两极都有同类测度误差，负极因较大库存对应的绝对浮点门未报失败，不据此称负极完全无误差。
- **根因与范围**：`src/SetMesh.jl:488–489`的四点Gauss外节点为±0.861134311594053，Legendre P4解析根应为±0.86113631159405257。当前规则对x²积分为0.66666427026594344，偏离精确2/3；真实粒子质量矩阵与解析r²体积不符。git blame显示该常数自08fe276（2022年导入）存在，本轮SetMesh无修改。没有发现F/t0/首步BE/θ来源不一致；不调整库存门掩盖通用积分缺陷。修正应作为明确的通用积分小批次，再按真实影响补验证。
- **尚未执行/覆盖**：最终60s未启动，不能声称旧文字门通过；G6两极损伤事件、全局max不变时刷新、断路后一段零源、事件预算与回滚及事件步长收敛仍未验收。现有外力维持损伤夹具无法直接证明生产F_ext=0路径的新损伤事件，未新增observer或替换求解器。G1未强套βR=C对称解析夹具，G5未单独验非零浓差热积分。父任务和F2–F10验收框保留，未归档计划或提交。
- **失败回归归档**：仅新增KB `raw/repos/jubat/test/test_contact_current_inventory.jl`，写前确认目标缺席、源/候选SHA一致，正常权限复制后SHA为47493A6BBF99168081CFFCA3097E947BC78AD67A07A56C4AFE9CBFA0E5871DCF；107个未涉及KB文件未变。保留[单项报告](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/contact_validation_archive_20261103/published_verification.json>)，明确归档的是482通过/336失败版本，未改失败日志、生产源码或提交。

## 四点高斯节点修复与重验（2026-11-03，用户明确授权）

- 仅修改`src/SetMesh.jl:488–489`两个四点外节点为±0.861136311594053，其他节点/权重、积分分支、物理模型及预算/容差保持。修前SetMesh、专项脚本及失败日志均备份并校对SHA；生产源码增量确为2行替换，未触及浓度域/abs或其他既有dirty。
- 在原专项加入真实GSweight(4,1)/(4,2)的72项解析多项式矩检验：1D 0–7次，2D每轴0–7次，以偶次2/(k+1)、奇次0为独立预期。新矩检查预先取128eps的舍入界，原库存4096eps、rtol=0和全部原夹具参数未变。修前窄回归实际54通过/18失败，见[gauss4-before.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/gauss4-before.log>)，证明测试对原错误敏感。
- 修后完整`test/test_contact_current_inventory.jl`固定环境退出0，**890/890通过**（原818项加72项）；原336个库存失败在原判据下全部恢复。日志[contact-after.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/contact-after.log>)，命令/环境/身份见[contact-after-evidence.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/contact-after-evidence.json>)。SetMesh SHA为83D786BEA691E043ABCEF27FE9DD2D5A5411A0B802830A7F137F306E1523915F，专项SHA为33D3E5DC115E96D9F0A7D5316583575DAEF6A4D1AE70F11E14FA55BF838C25DE。
- 独立增量评审核对解析根、实际调用者、新矩测试独立性和原判据未变，无必修发现；主代理已读取修后实际日志。既有3回归的化学网格使用默认4点规则，受此次修复影响，按原工况重跑；60s入口显式2点，不受这两个节点直接影响，但仍是整批接触/金属候选尚待执行的最终文字门。
- 仅更新KB归档`test_contact_current_inventory.jl`到上述33D3E5DC…838C25DE候选，写前原件SHA匹配上轮47493A6B…5871DCF，旧失败版/证据另存保留。正常权限复制后目标核同，107个未涉及KB文件未变；[归档核对记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_test_archive_20261103/published_verification.json>)保留。未提交或改其他KB内容，归档检查不新增数值验证次数。
- 修复后受影响3回归实际再次完成：activity75/75、case_c92/92、options78 12/12，均退出0；三项前后51个实际源码/依赖/入口文件SHA及HEAD/branch/index/srcdiff一致，[existing-identity-check.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/existing-identity-check.json>)通过。连同接触专项，本轮共1069个断言通过，没有因复核阶段再重复测试。
- **最终60s已执行且通过**：`julia -t1 --startup-file=no --project=. example/testexample.jl`，Julia1.11.2、BLAS1/GKSwstype100，nθ20、420热单元、441节点、5A、CN/auto、mix/basic、geo/J2 ON及原容差/预算不变。实际到达60s且termination_reason=time_limit（两条新增断言通过）；记录20时刻，容量0.0833Ah。仿真/运行身份/原文字比较器退出码分别0/0/0；49个实际src/参数include、Project/Manifest和入口运行前后身份一致。
- [baseline-comparison.json](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/baseline-comparison.json>)对3006e08参考的21/21字段按原保存精度一致，refrozen=false；[baseline60s.log](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/gauss4_fix_20261103/baseline60s.log>)及同目录before/after/identity/result/exit文件保留。外层耗时39.96s、Solve打印19.256s，仅供参考。未生图、未跑couple_example或长循环、未重冻、未暂存/提交。
- **结论边界**：原高斯常数缺陷在独立解析矩和原库存判据下修复，相关实际回归及该60s文字门通过。60s为contact OFF、gsorder2，21字段相同不等于完整轨迹逐值相同，亦不代表G6动态损伤事件、事件步长收敛、βR=C专用对称夹具或非零浓差热独立积分已验收；这些仍保留在F10，不扩写为全工况科学通过。

## 端口压降按接触开关启停（2026-11-03，用户明确授权）

- 最新范围：ON扣金属及接触两项端口压降；OFF恢复原SPMe电压公式。用户随后明确OFF仍保留当前I²R金属热，因此OFF不要求金属功率与端口采用的零压降满足P=IΔV。此决定覆盖此前OFF保留独立metal压降的设计，历史证据不改写。
- 本轮生产源码只改`src/Parallelsolution.jl`：派生r_collector经过原结果检查后，OFF显式置零；collector_drop直接复用r_collector*q，残量/导数/初值/端压核对同源。真实electrical.Rcc、CallModel、ThermalDistributed及PostProcessing均无需改动；不改容差、预算、其他物理语义或原有dirty。主代理已读本轮增量和真实调用者，无必修发现。
- 替换现有专项的旧OFF高sigma极限夹具为普通有限sigma正负电流，核精确V0/零collector采用量及非零I²R热与Q4积分；删除该夹具不再使用的sigma_factor参数，不增加框架。完整`test/test_contact_current_inventory.jl`在Julia1.11.2、`-t1 --startup-file=no --project=.`、BLAS1/GKSwstype100下退出0，**903/903通过**；原ON检查及72个Gauss矩检查保留通过。
- [本轮增量](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/incremental.diff>)、before原件及旧专项日志均保留；[专项日志](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/contact-after.log>)、[命令/环境/身份](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/contact-after-evidence.json>)可追溯。HEAD仍为2d469b3，分支codex/src-physics-modularization；Parallelsolution SHA为08024A27B0A1F0113BD18AEC86D513E8A80C0A8165A04C3538FDACAA214603FA，专项SHA为9E2EA5F1DA0A203E8672305328CD71D03D95B92899CA0B925750D89094EFD52D。
- 上一候选的数值证据不自动覆盖本轮电压公式变更。受影响OFF分流activity75/75、真实耦合/输出/接受态case_c92/92已重跑，均退出0；两项前后50文件身份一致，[身份记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/existing-identity-check.json>)通过。连同专项本轮1070项通过；options78无相关合同变化，不为阶段切换重复运行或计入本轮断言数。
- 仅将已测专项同步至KB `raw/repos/jubat/test/test_contact_current_inventory.jl`，正常权限发布后与上述9E2EA5F1…94EFD52D候选相同；旧33D3E5DC…838C25DE版备份保留，107个未涉及KB文件路径/SHA不变。[单项同步记录](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_archive_20261103/published_verification.json>)可追溯，未提交KB或其他修改。
- **本次候选唯一60s门完成**：固定Julia1.11.2单线程/BLAS1/GKSwstype100，原nθ20、5A、420热单元/441节点、gsorder2、CN/auto及mix/basic、geo/J2 ON，入口/物理配置/预算/容差不变。运行真实到60s/time_limit，两条终点断言通过，20记录时刻、0.0833Ah。[运行结果](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/baseline-result.json>)的仿真/身份/比较退出码为0/0/0，前后49份源码/参数include/Project/Manifest/入口身份一致；[原文字比较](<C:/Users/user/.codex/visualizations/2026/11/02/01a19bc3-8d0f-7fe2-bf01-cf5a04e00c50/voltage_switch_20261103/baseline-comparison.json>)为21/21、refrozen=false。外层31.378s、Solve14.540s，仅供参考。日志、前后身份及退出码均在同一证据目录，主代理已读报告及实际日志。
- 本轮源/测试/记录差异检查通过；未暂存/提交，原有dirty保留。本次完成电压开关修订及适用验证，OFF热的约定不等于端口电热闭合；60s仍为contact OFF，G6真实动态损伤事件等父任务缺口未因此验收，父任务不归档。
