# JuBat 弧长法加卸载复现试件

> 2026-10-29 当前入口范围：保留真实生产求解的外部载荷目标、解析对照、目标残差、损伤历史不可逆及实际求解失败时的外部状态检查。新输出的 `accepted_points.csv` / `gp_history.csv` 只含外部 endpoint；不再导出私有弧长子步、候选/停止轨迹，也不再注入观察回调异常。下文原运行次数、私有点与回滚注入结论属于历史证据，不能作为本次删改后的验证。[删改前原件归档](../docs/planning-with-files/60_代码简化续议/observer_cleanup_originals_20261029.zip) 保留于 ZIP 的 `worktree/example/`；历史 output 未改。

> 归档路径映射（2026-10-25）：原 `.codex-build/<相对路径>` 已整体迁至 `D:/Graduate student/实验数据/JuBat_workspace_cleanup_20261025_e204f97/workspace/.codex-build/<相对路径>`。历史日志原字节保留；下方绘图命令使用实际归档数据路径。

`czm_arc_load_unload.jl` 使用当前工作树的 `solve_czm_step`、
`CzmOptions(iter_method="arc_length", geo_nonlinear=false)`，验证指定节点力
加载、卸载、旧峰值内重加载及超旧峰值重加载。没有另写弧长求解器。

## 外部来源与复现范围

检索得到的几个开源示例分别覆盖不同合同，不把它们拼成一个不存在的
“全程弧长、循环损伤、同参数”参考算例：

- [FEniCS Lee frame，固定提交](https://github.com/pprachas/fenics_arclength/blob/31271f69b3a9f493b0c66ffda7dd0961af6ce963/validation/validate_leeframe.py)：MIT 项目，验证几何极限点路径；没有本例的循环损伤。
- [UAL 一维局部损伤刚度，固定提交](https://github.com/roshanphilip/UAL-codes/blob/dba8cf427981ea0e772a6e6657d76a267852a1f6/Unified%201D%20Codes/func_Elstiff_local.m)：不可逆损伤历史；对应 `FEM_Main_Script_1D.m` 在收敛后提交历史，没有显式循环。未找到明确许可文本，本例没有复制其代码。
- [OpenSees 官方 procRC.tcl 循环示例](https://opensees.berkeley.edu/OpenSees/manuals/usermanual/1180.htm)：指定 `0 → +x → −x → 0` 路径，以 DisplacementControl 为主，失败时切换 ArcLength。它不是全程弧长循环；没有为该官方网页虚构 GitHub 提交。

本例据此建立 JuBat 自己的载荷反向、损伤不可逆和接受态合同回归。
**它不是 Lee frame 或 UAL 的同几何、同参数数值复现，也不验证 snap-back。**

## 试件与解析参照

沿用 JuBat `create_unit_czm_strip`：8 个 Q4、4 个 COH2D4、2 点内聚
Newton–Cotes 积分。选择第 1 个 PE/PCC 界面，只释放其外侧两个节点，
其余节点全部固定；两个自由节点受相等正法向力。该人工夹持使相邻 PCC
体单元成为与界面并联的弹性恢复支路，稳定材料软化，目的为隔离算法和
历史合同。它不代表完整电池的机械边界或实测材料标定。

令界面宽度为 `W`，外侧 PCC 层厚度为 `h`，两个自由节点的法向位移均为
`v`、切向位移为 `(-a,+a)`，`Λ=L/δ_czm`。平面应力材料常数
`C0=E/(1-ν²)`、`G=E/[2(1+ν)]`，有

```text
A = 4 C0 h/(3 W) + G W/(3 h) + Kt Λ W
B = -ν C0
C = C0 W/h
kb = C - B²/A
P(v,D) = kb v + W (1-D) Kn Λ v
```

Q4 体单元采用高斯积分。内聚 `NCweight(2)` 的点为 `[-1,+1]`、权为
`[1,1]`，故其离散切向能量的系数是 `Kt Λ W`；连续积分会得到 `W/3`，
不能拿它冒充本离散参照。`E` 使用 `moduli_of(param,:PCC)` 返回的集流体
连续层模量及 CZM 应力归一化；J2 塑性关闭，因此这里检验弹性体与界面损伤。

初始试件设计曾选择第 2 界面外侧 PE，原参数得到 `kb=66.2261838487`、
`ksoft=-539.5479618492`，不满足“并联后稳定软化”的设计前提。
脚本在调用求解器前显式失败，并保留为 `initial_pe_design_check.log` 和
`initial_pe_design_check_status.toml`。最终选择第 1 界面外侧 PCC，
`kb=22368.8088584206`、`ksoft=21763.0347127227>0`；材料、容差、预算均未改。
这属于试件设计前置检查失败，不是求解器失败，不计入最终统计。

`model1` 法向损伤只取正开口，切向刚度不退化。令历史最大开口为
`κ=max(Λ v)`，独立参照为

```text
D(κ) = 0,                              κ ≤ δ0
     = δc(κ-δ0)/[κ(δc-δ0)],            δ0 < κ < δc
     = 1,                              κ ≥ δc
kunload = kb + W(1-Dmax) Kn Λ
```

无损起始力为 `P0=[kb+W Kn Λ] δ0/Λ`。全程指定节点力方向不变，外部
总力按脚本给出的 `P/P0` 序列升、降、再升；卸载不要求把力降到负值。
这是真正的外部人为减载，与单调开口后自然峰后承载力下降不同。本试件
并联总切线保持正值，所以没有结构极限点。

## 验证与输出

运行环境：Julia 1.11.2，`-t1 --startup-file=no`，
`OPENBLAS_NUM_THREADS=1`，`GKSwstype=100`。不调用全电池仿真。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia --project=. -t1 --startup-file=no example/czm_arc_load_unload.jl --case damage --output-dir .codex-build/czm_arc_load_unload/damage
julia --project=. -t1 --startup-file=no example/czm_arc_load_unload.jl --case elastic --output-dir .codex-build/czm_arc_load_unload/elastic
```

本工作区 `output/` 是指向 `D:/Graduate student/实验数据/JuBat_20261020_aa69a5b/output`
的 junction，自动审批拒绝本次向该外部目标写入。按审批建议使用真实工作区内
`.codex-build/czm_arc_load_unload/{damage,elastic}/`；上面是本次可安全复运行的命令。脚本默认
仍为 `@__DIR__/../output/czm_arc_load_unload/<case>`，通过 `--output-dir` 显式选择
本次输出目录，没有变更或删除 junction，也没有写外部目标。

每个外部目标从上一步真实 `MechState` 接受态续算。脚本对比上述独立力–
开口及损伤公式，重新装配检查自由 DOF 残差，检查 GP 历史不减、卸载/
旧峰内重加载损伤不增，以及观察器在真实接受弧长子步时外部状态尚未发布。
另在一个真实接受子步后中断，检验原接受态序列化字节不变；这是发布原子性
检查，不冒称数值失败恢复测试。

`damage` 是默认部分损伤目标路径。`elastic` 从独立零初态出发，保持相同
网格、材料、求解器、容差和预算，仅把最大载荷限制在 `P/P0=0.9<1`，
专门检验弹性加载、卸载和重加载；其通过不能代替损伤循环验证。

输出：`endpoints.csv`（成功发布的外部目标，最多 14 个）、`accepted_points.csv`（内部接受
弧长点及各终点）、`gp_history.csv`（所有点、界面、GP 历史）、
`solver_stops.csv`（结束原因）、`configuration.toml`（参数与汇总）、
`source_identity.toml`（运行前后源码、依赖、脚本 SHA-256）、
`git_status.txt`（脏工作树身份）、`run_status.toml`（先 RUNNING，最终 PASS
或 FAIL，避免复跑遗留 PASS 混淆）。`run.log` 由运行命令重定向保存。
`accepted_points.csv` 的 `published=true` 仅用于终点，弧长子步一律是
`published=false` 的私有延拓点。未收敛立刻终止，不写虚假发布终点、不运行
后续阶段；此时还保存 `failed_target.toml` 和实际可重放输入
`failed_input.bin`。`configuration.toml` 在失败时标 FAIL。

位移 `_nd` 除 `L`；`opening_czm` 除 `δ_czm`；`opening_m` 为米。
`total_force_nd` 为单位高度节点力之和，物理换算是 `σ_czm L` N/m。
卸载刚度是上述无量纲总力对无量纲开口的导数。内部 `lambda` 是从该阶段
参考内力到指定目标力的延拓比例；阶段序号、`lambda` 和弧长均不表示物理秒。
黏性关闭，不能把该结果延伸为真实时间黏性、疲劳或完整电池物理验收。

## 修复前运行结果（2026-10-25，历史证据）

| 独立用例 | 外部已发布目标 | 真实接受弧长子步 | 结果 |
|---|---:|---:|---|
| elastic | 14/14 | 65 | PASS，519/519，退出 0 |
| damage | 4/14 | 67，其中失败目标内 52 | FAIL，436 通过、1 失败、1 显式终止错误，退出 1 |

弹性全过程真实执行了减载和再加载，卸载及重加载各非零目标均有真实
`:arc_substep`。最大独立解析总力误差 `4.440892098500626e-16`，
最大终点自由 DOF 残差 `2.220446181599207e-16`，损伤始终为零。

损伤路径在第 5 目标 `P/P0=1.002` 未收敛，停止原因
`target_not_converged`，100 次总修正后结果残差
`0.0011718680135289479`。末个私有接受点 `λ=0.9970191825102955`、
`D=0.06021029764730493`，独立解析力误差 `4.440892098500626e-16`；
该点自身平衡，但整个目标未达到。原外部接受态序列化字节完全不变，
仍为第 4 目标 `P/P0=0.75`、`D=0`。其卸载、重加载及部分损伤卸载
刚度门均未到达，**不能声称损伤循环通过**。本任务保留此真实失败，未修改
生产源码、容差、预算或材料参数；停止原因尚不等于已确定根因。

本次实际运行 HEAD 为 `e204f97aecc4a4b340bf9efef3ad808f08011aa2`，
与交接初始 `fad98ae3d6441b49e4e7da2ae76e2efd084a2786` 不同；这次提交
不是本任务执行者创建的。两个最终用例的 50 份源码/参数源码、
`Project.toml`、`Manifest.toml` 和脚本的 SHA-256 映射完全相同，且各自
运行前后完全相同，因此它们是同源对照，不因 HEAD 元数据变化补跑。
脚本 SHA-256 为
`0170d2bdcf938fa8f73dca4ca0feb5e517139d09a959aa2e19081950dbeb8c13`。

根目录中 `initial_pcc_failure_unfiltered.*` 是早期测试脚本未及时终止后
产生的连带记录，含未收敛阶段后的无效终点，保留供追溯但不作验收；
最终判断只读取 `damage/` 和 `elastic/` 的独立产物。本次没有运行
60 s 全电池基线，没有提交 JuBat 或同步 KB。

## 社区经验与修复候选

后续用户授权修复后，参考了三条可追溯的处理方式：

- [FEniCS force-control solver，固定提交](https://github.com/pprachas/fenics_arclength/blob/31271f69b3a9f493b0c66ffda7dd0961af6ce963/arc_length/force_control_solver.py#L125)：首次初始化路径步长，后续利用已接受增量与方向推进，成功/失败调节路径步长；载荷参数可以下降。
- [PETSc SNES arc-length，固定提交](https://github.com/petsc/petsc/blob/d27b0ab43dfae268981ce2460ba360608c2e0c32/src/snes/impls/al/al.c#L355)及[手册](https://petsc.org/main/manual/snes/#newton-with-arc-length-continuation)：路径长度独立于剩余载荷距离；到达最大载荷参数时仍需重算残差并完成 Newton 平衡。[社区讨论](https://lists.mcs.anl.gov/pipermail/petsc-dev/2025-March/028949.html)提供终点处理背景。
- [OpenSees ArcLength，固定提交](https://github.com/OpenSees/OpenSees/blob/a3ece539b412d760cfba400de0a17a3986a687e5/SRC/analysis/integrator/ArcLength.cpp#L130)：路径约束和根方向独立维护，不把单调正载荷增量当作跨极限点的前提。

JuBat 沿用自己的柱面约束、根选择和逐 GP 历史，没有照搬这些库的完整求解器。
生产源码修改仅为 `CzmSolveArcLength.jl` 与 `Materialmatrix.jl`：

1. `delta_nom_current=step_size`，不再用 `1-λ` 裁剪路径尺度。
2. 首次仍由当前切线初始化半径；后续半径取
   `previous.radius × step_size/previous.nominal_increment`，按同一正比例缩放
   当前预测的 `Δu/Δλ`，保留其符号。现有损伤加载分支只选择方向，继续使用
   该路径半径。成功放大、失败缩小策略不变，不除以可能为零的 `Δλ`。
3. 平衡路径越过目标后，沿用严格的固定目标 Newton 收尾；预算耗尽时不再
   发起 `max_iter=0` 的空目标调用。没有在每个接受点提前做目标 Newton。
4. 本构 `visc_beta==1` 时精确赋值 `D_visc=D_eq`；其余 β 保留原松弛公式。
   这是速率无关物理极限的恒等式。首个仅修步幅的候选已到达部分损伤目标，
   但原式 `old+1×(new-old)` 留下 1 ulp 差异，下一阶段被严格滞后历史检查
   拒绝。该中间候选保存在 `candidate1_clip_only_damage/`；未放宽检查或容差。

最终候选输出独立保存于 `.codex-build/czm_arc_load_unload_fix/`，不覆盖上述
修复前证据。脚本、材料、`max_iter=50`、`load_steps=8`、`tol=1e-9` 均保持
原复现配置：

| 验证 | 最终候选结果 |
|---|---|
| damage | 544/544，14/14 目标，69 个真实弧长子步，退出 0 |
| elastic | 441/441，14/14 目标，52 个真实弧长子步，退出 0 |
| 现有 arc_path76 | 229/229，退出 0 |
| 现有 constitutive_physics | 190/190，退出 0 |
| 现有 arc_gp_history | 201/201，退出 0 |

损伤第 5 目标从原100次修正未完成，变为9次修正完成；接受
`D=0.093058086074...`。卸载和旧峰内重加载损伤保持，超旧峰后增至
`D=0.170279099...`。最大终点残差 `1.2718718071287048e-14`，
独立解析力误差 `1.8207657603852567e-14`；历史、卸载刚度及中断回滚门通过。
`arc_path76` 的折叠负 `Δλ` 帮助函数检查保留通过，不等于新增完整 FE
snap-back 物理验收。

现有 GP 专项只有保存失败快照的输出目录进行了 `include_string` 精确替换；
原 filename、相对源码 include、测试源码文件、物理配置均不变，替换 receipt
保存在 `contracts/gp_history_output_redirect.toml`。两个最终试件的50份
源码/参数、依赖及脚本 hash 映射相同，运行前后及检查时当前文件均相同。

另用原失败输入做一次低预算诊断（仅诊断选项 `max_iter=1/load_steps=1`，
不作物理验收），实测8次修正后正确停止为 `correction_budget`，接受态字节
不变，预算耗尽后没有空目标调用。首次诊断断言把“合法目标修正恰好耗尽
预算”的失败误判为空调用，原始 `6 pass/1 fail` 日志原字节保留；修正判据后
只读取已保存事件核验，通过且没有重跑求解。详细区别见
`budget/verification_receipt.toml`，只读检查器 `budget/verify_saved.py` 失败时
非零退出。

最终候选评审后执行了一次实际 60 s `example/testexample.jl` 文字基线，
仅精确重定 debug 日志路径，物理配置、原 filename 和源码 include 保持不变。
运行退出 0，网格/记录时刻为 nθ20、420单元、441节点、20时刻。
与75正式基线严格比较为 **20/21，未通过**：唯一差异为最终环向应力最小值
`-1.9297e+00 → -1.9299e+00 MPa`。不能以数值接近代替通过，未重冻结，
没有追加重跑。该基线使用 `basic + geo + J2`；差异来自本轮还是既有父版本
与75冻结版本间变化，当时尚未建立归属，不能默认排除；后续父版本控制见下。

证据在 `baseline/{run.log,exit_code.txt,comparison75.json,source_identity.toml,redirect_receipt.toml}`。
入口包装器首次曾在物理运行前因 `identity()` 名称遮蔽失败，错误日志保留于
`initial_wrapper_error.log`；修正包装器名称后才执行上述唯一实际60s运行。
基线源码前后相同，与两个已过小试件共享的49份源码/参数及依赖映射也相同。
此时状态为针对性检查通过、75应力文字差异待归属，未宣布全部科学验收完成。

为定位该唯一差异，随后经评审批准，从 Git 提交 `e204f97` 导出50份必需
源码/参数、入口及依赖到 `parent_control/source/`，用独立进程执行一次相同
60 s 父版本控制；当前工作树源码、HEAD和index未切换。实际加载路径由
`parent_control/source_identity.toml` 记录，指向该隔离父源码，而不是当前候选。
除日志重定外物理配置完全相同。结果：

- 父版本运行退出0；父版与75正式基线仍为 **20/21**，同一环向应力最小值
  `-1.9299e+00` 与参考 `-1.9297e+00 MPa` 不同。
- 父版本与本候选全部21项文字指标 **21/21精确相同**。

因此本修复没有新增该配置的文字指标回归；75应力差异已经存在于父版本。
75正式基线仍保持原字节，20/21差异不改写为通过、不重冻结。本任务不继续
扩大调查历史75差异，也不将局部修复扩称为全循环或所有生产物理验收。

导出还有一项过程问题完整保留：Git blob为LF，而当前7份未修改源码为CRLF，
使初始“仅两处raw SHA不同”断言失败；编排仍启动了父控制，不能声称运行前
已通过该断言。父控制完成后逐文件只读核对证明50份导出均与原Git blob逐字
相同；raw九处不同恰为两处本次算法修改加七处纯行尾差异。归一行尾后只有
`CzmSolveArcLength.jl` 和 `Materialmatrix.jl` 不同，参数、依赖及入口均相同。
评审接受该后验身份核对，未重跑父控制。七路径及raw/归一SHA完整记录于
`parent_control/export_receipt.json`，两项精确比较分别为
`comparison75.json` 和 `comparison_candidate.json`。

## 独立绘图

绘图仅消费上述已完成运行的 CSV/TOML，不再次运行 Julia：

修复后两例均为 **PASS**，对应现有绘图命令：

```powershell
python example/plot_czm_arc_load_unload.py --data-dir "D:/Graduate student/实验数据/JuBat_workspace_cleanup_20261025_e204f97/workspace/.codex-build/czm_arc_load_unload_fix/damage"
python example/plot_czm_arc_load_unload.py --data-dir "D:/Graduate student/实验数据/JuBat_workspace_cleanup_20261025_e204f97/workspace/.codex-build/czm_arc_load_unload_fix/elastic"
```

修复后 PNG/SVG 分别为：

- `.codex-build/czm_arc_load_unload_fix/damage/figures/czm_arc_load_unload.png`
- `.codex-build/czm_arc_load_unload_fix/damage/figures/czm_arc_load_unload.svg`
- `.codex-build/czm_arc_load_unload_fix/elastic/figures/czm_arc_load_unload.png`
- `.codex-build/czm_arc_load_unload_fix/elastic/figures/czm_arc_load_unload.svg`

以下原始图保留为**修复前历史证据**，其中损伤失败图不代表修复后结果：

```powershell
python example/plot_czm_arc_load_unload.py --data-dir "D:/Graduate student/实验数据/JuBat_workspace_cleanup_20261025_e204f97/workspace/.codex-build/czm_arc_load_unload/elastic"
python example/plot_czm_arc_load_unload.py --data-dir "D:/Graduate student/实验数据/JuBat_workspace_cleanup_20261025_e204f97/workspace/.codex-build/czm_arc_load_unload/damage"
```

两图分别写入 `.codex-build/czm_arc_load_unload/elastic/figures/czm_arc_load_unload.png`
和 `.codex-build/czm_arc_load_unload/damage/figures/czm_arc_load_unload.png`；同目录
另有可编辑文字 SVG、PDF 及记录输入与输出 SHA-256 的 `manifest.json`。
实心标记是已发布外部终点，空心标记是未向外部发布的私有弧长延拓点；
损伤失败图显式标注第 5 目标失败、尚未进入卸载，不续接未执行的阶段。

局部法向牵引按 `model1` 关系 `T_n=(1-D_visc)K_n δ_n`，从记录的
`opening_czm` 与目标界面逐 GP 的 `D_visc` 重构，图中除以 `K_n δ_0`；
它不是直接导出的求解器牵引，也不是独立观测。灰线是按配置参数独立计算的
解析参照。外力沿法向施加，但自由节点具有凝聚后的非零切向响应；
图中“法向开口均匀”不表示切向位移或剪切恒为零。
