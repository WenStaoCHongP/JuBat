# 输出与验证资料迁移总索引

[历史力学边界并行重放专项验证](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/mechanical-boundary-parallel-replays.md>)已归档。恢复说明关联第 12 个脚本、冻结输入包、正式重放和单步烟测记录。

[历史 CZM 循环支路电流审计](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/czm-current-audit.md>)已归档。恢复说明列出当前导出字段、四组旧版工况数据及无效 h=30 工况的标记。

[历史力学边界与支路电流分布专项验证](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/boundary-current-clouds.md>)已归档。恢复时需一并取回第 12 个力学边界辅助脚本。六组工况的运行状态见归档说明。

[历史 JuBat–PyECN 纯热专项验证：PyECN 同心圆环入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-pure-thermal.md>)已将脚本、几何适配说明和配置成组归档，与 JuBat 侧入口共用同一份物理配置。

[历史 JuBat–PyECN 电热对照工况](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/pyecn_comparison/README.md>)已成对归档脚本与配套说明。该次放电在 3564 s 触发低压截止，[工况数据](<D:/OneDrive/Desktop/output/data/jubat/output/pyecn_comparison/>)保留实际终点。

[混合热开启的 1C／2C 电热对照工况](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_pyecn_mix.md>)已归档，说明中列出了两个运行版本的入口、预检和公共求解依赖。

[O’Regan 参数预检与 1C 电热工况入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_pyecn.md>)已归档。恢复说明记录了公共求解依赖，以及历史热物性对照与当前电化学参数预检的版本差异。

[O’Regan 混合热倍率对照工况](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_oregan_mix.md>)已归档，说明中列有当前入口的两层依赖、历史运行所用的三个脚本和两档工况数据。

[多 SPMe 1C 混合热工况入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_mix.md>)已归档。说明列出了当前入口的依赖，以及历史 Jellyroll 工况实际使用的两个脚本。

[多 SPMe 热耦合倍率对照入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/电化学-热耦合验证/multispme_thermal_comparison.md>)已归档。运行依赖此入口的混合热或 PyECN 参数示例前，先将原件恢复至 `example/multispme_thermal_comparison.jl`。

[JuBat 同心圆环纯热专项验证](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-pure-thermal.md>)已归档，说明中分别列出周向 160、320 两档网格所用的入口版本，并关联共享配置和 PyECN 配套入口。

[Jellyroll_pyecn 全耦合放电示例](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/examples-archive/jellyroll_pyecn_full_coupling.md>)已归档至知识库的示例目录。运行前按说明恢复入口。

[固定总热源下的周向热网格收敛诊断](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/fixed-source-thermal-convergence.md>)已归档。该版本也是端面冷却对照所用的依赖，归档说明列出两次早期收敛运行的版本差异。

[固定总热源下的端面冷却对照](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/fixed-source-cooling.md>)已按历史热诊断归档，说明中列有重放依赖、两组工况数据、图表及运行证据。

[PyECN 1C 空间热源导出器（原周向网格与 20 点网格）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-spatial-heat-pair.md>)已成对归档。运行 20 点入口时，须将两个原件按原文件名恢复到同一 `example` 目录。

[PyECN 1C 耦合放电热收支](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-coupled-heat-balance.md>)已按历史热诊断归档。归档入口与历史运行清单的脚本哈希一致。

[PyBaMM 1C 颗粒混合热开关对照](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pybamm-mixing-1c.md>)已按历史热诊断归档。[工况包](<D:/OneDrive/Desktop/output/data/jubat/output/export_pybamm_mixing_1c/20261103T114655475453Z/>)含当时实际使用的生成脚本和原始结果。

[旧版 JuBat 1C 空间热源导出器](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-spatial-heat.md>)已按历史热诊断归档。说明中列出了恢复位置、历史运行入口哈希、工况数据和验证日志。

[O’Regan 1C 空间热源导出器](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/oregan-heat-export.md>)已归档。恢复说明列出了原路径、脚本哈希及两组历史工况的数据目录。

[JuBat 1C 耦合放电热收支导出器](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/jubat-coupled-heat-balance.md>)已按历史热诊断归档。[工况数据](<D:/OneDrive/Desktop/output/data/jubat_pyecn_coupled_heat_balance/jubat_1C/>)及[验证日志](<D:/Graduate student/实验数据/JuBat_20261118_workspace/jubat_pyecn_coupled_heat_balance/jubat_1C_run.log>)位于工作区外。

历史热诊断：[Jellyroll 多 SPMe 的 1C 放电热收支](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/multispme-heat.md>)和 [PyECN 原生回放的 R0、RC 热收支](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/pyecn-heat-gap.md>)。保存的[多 SPMe 轨迹](<D:/OneDrive/Desktop/output/data/jubat/example/output/diagnose_multispme_heat/>)、[早期运行](<D:/OneDrive/Desktop/output/data/jubat/output/diagnose_multispme_heat/>)和 [PyECN 回放结果](<D:/OneDrive/Desktop/output/data/jubat/output/diagnose_pyecn_heat_gap/>)均直接从数据目录读取。

历史专项：[两种材料的单界面加载、卸载与再加载](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/single-element-cycle.md>)。归档入口同时指向 Julia 脚本及配套说明原件。

历史专项：[CZM 弧长力控制加载、卸载与再加载](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/arc-load-unload.md>)；脚本和说明成对归档。

历史专项：[机械边界独立重放与专属测试退役](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/mechanical-boundary-branches.md>)。原调用方中的[选定边界多循环入口](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/selected-boundary-multicycle.md>)已另行归档；重放它时须恢复两份原件。Batch B 其余回归保留。

历史专项：[Case 2 gp_basic 无黏性、步长固定 5 s 的对照](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/gp-off-fixed5-cycle-n20.md>)。重放所需的两份历史初态见归档说明。

历史专项：[Case 2 弧长法的 gp_basic 无黏性对照](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/gp-off-cycle-n20.md>)。

历史专项：[Case 2 弧长法完整循环（nθ20，黏性关闭）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/arc-cycle-n20.md>)。重放任何使用原弧长身份清单的入口时，还须将此脚本恢复至原路径供哈希核验。

历史专项：[Case 2 热–CZM 周向网格细化（黏性关闭）](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/historical-checks-20261118/mesh-refinement-off.md>)。归档记录含原入口、SHA-256 和重放依赖。

任务 63 的 nθ80 完整循环计时工具（Julia 入口、PowerShell 启动器）已[成对归档至知识库](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/development-helpers-20261118/task63-timing.md>)，不属于当前验证基线。

历史弧长验证入口及失败回归：运行前按[知识库单文件恢复说明](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/development-helpers-20261118/README.md>)恢复 `example/arc_validation_identity_20261025.jl`；源码身份门不变。

2026-11-18 的[源码修改验证证据与迁移清单](<D:/Graduate student/实验数据/JuBat_20261118_workspace/README.md>)记录了工况数据的原路径和迁移位置。实际数据位于 [Desktop/output/data/jubat](<D:/OneDrive/Desktop/output/data/jubat>)。

迁移日期：2026-10-30

归档根目录：[JuBat_output_validation_20261030_145448](<D:/Graduate student/实验数据/JuBat_output_validation_20261030_145448>)

| 原工作区位置 | 迁移位置 | 顶层项目数 |
| --- | --- | ---: |
| `output/` | [归档 output](<D:/Graduate student/实验数据/JuBat_output_validation_20261030_145448/output>) | 273 |
| `docs/validation/` | [归档 docs/validation](<D:/Graduate student/实验数据/JuBat_output_validation_20261030_145448/docs/validation>) | 33 |

`output` 原为 Junction，目录入口已保留；原实际目标 `D:\Graduate student\实验数据\JuBat_20261020_aa69a5b\output` 的内容已随本次迁移移出。
