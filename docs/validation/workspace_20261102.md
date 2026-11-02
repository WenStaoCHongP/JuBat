# 当前工作区提交前验证（2026-11-02）

本批验证对象为 `codex/src-physics-modularization`、父提交 `64e882bc4097cfdb7910eef3c91b589baa936c7c` 加本次工作区候选。接触电阻方案仅有理论/计划，未作为源码实现或验证对象。原始日志、命令、环境和输入 SHA256 见 [output/validate_workspace_20261102](../../output/validate_workspace_20261102/)。

## 验证口径与输入合同

用户本轮明确“这些输入层面就能保证正确”，因此不恢复被删除的内部长度/类型检查或极耳零参数分支，不用人为非法形状/参数作为本批提交门。本批只验证正确入口构造的状态；不再承诺非法长度/类型输入时历史更新的原子失败。

只读源码审查确认：`StandardVariables` 按当前网格维数建立 history；单体 `SPMe_variables` 和多体 `CallModel` 使用同一维数合同；多体按固定化学块填入真实局部变量，`Solve` 按连续列写 history。Jellyroll 明确提供正的极耳几何、电导率与厚度，`SetParams` 直接归一化。此结论限于这些实际入口，不扩展为任意外部输入都合法。

运行环境为 Julia 1.11.2，`--project=. -t1 --startup-file=no`，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`。候选实际运行前后源码/依赖/入口身份一致，见 `identity_before.json`、`identity_after.json`；历史更新及诊断测试对应首次记录保留于 `preimage/runs.json`。

## 结果

| 入口或检查 | 结果 | 范围 |
|---|---|---|
| `test/test_history_update.jl` | 12/12，退出 0 | 缺键时不发布已有 history |
| `test/test_debug_coupling_base_migration.jl` | 68/68 + 6/6，退出 0 | 现行诊断行为及真实短程 Solve |
| `focused_full_tab.jl`：SPMe full | 32/32，退出 0 | 单/多体、update/constant、当前温度与独立 Arrhenius/应力扩散倍率；已有缓存不阻止重装 |
| `focused_full_tab.jl`：nθ20 极耳 | 6/6，退出 0 | 实际网格的总 I²R 功率及电流加倍时四倍热源 |
| `test/test_czm_arc_path76.jl` | 149/149，退出 0 | 连续 split、弧长精度及真实数值拒绝回滚等现行断言 |
| `example/czm_single_element_cycle.jl` | PE/NE 各 113/113，退出 0 | 每材料 18 个外部加载/卸载/重载目标及独立解析/残差/历史不可逆性检查 |
| 绘图 Python 静态检查 | `compile` 通过 | 只读语法及 `__main__`/CSV 入口核对，无 pycache、未生图 |
| `example/testexample.jl` | 退出 0；旧冻结 15/21 | nθ20、60s、420 热单元、441 节点、20 记录时刻；父版隔离对照另记 |
| `git diff --check` | 通过 | 当前候选差异 |

命令由 `run_validation.py` 保存至 `runs.json` 和 `preimage/runs.json`。其 Julia 子命令为上述入口加共同启动参数；focused 入口传入仓库绝对路径，单界面入口用 `--output-dir output/validate_workspace_20261102/single_element`，其他物理设置不变。绘图静态检查通过 `compile(Path(...).read_text(encoding="utf-8-sig"), path, "exec")`，没有执行绘图函数。

极耳 nθ20 总功率为 `0.012641494942811242 W`，独立物理 I²R 预期 `0.012641494942811233 W`。最先尝试的 nθ8 并未通过：正极耳组含 2 节点、负极耳组为空，实际仅注入正极耳 `0.007922535211267616 W`。这是现有角窗选点/空组跳过路径在粗网格的真实覆盖限制，不把该配置标成非法输入，也未修改几何、断言或阈值。nθ20 正/负耳分别为 3/1 节点，nθ40 为 6/2；原 nθ8 失败日志和清单保留在 `preimage/`，诊断见 `tab_mesh_diagnostic.txt`。其临时程序后来按用户要求删除，不再作为现行验证项；原结果仅为历史证据，压缩备份位置见下文。

## 旧冻结差异与隔离父版

旧门为 `Simplify/baseline/testexample_czm_arcfix_20261025/metrics.toml`，使用既有只读比较器 `tools/verify_coupling_time75.py text --reference ... --candidate ... --exit-code ...`，不重冻、不改指标。候选 15/21，6 项差异如下；电压、容量、温度、网格、记录数、损伤及退出码均一致。

| 字段 | 旧冻结 | 当前候选 |
|---|---|---|
| 最大有效分离 / m | 1.7886e-12 | 1.7015e-12 |
| 最终环向应力最小 / MPa | -1.9299e+00 | -1.9682e+00 |
| 最终环向应力最大 / MPa | 6.7378e+00 | 7.1654e+00 |
| 最终切向剪应力最小 / MPa | -1.0095e+00 | -3.8800e-01 |
| 最终切向剪应力最大 / MPa | 1.1720e+00 | 3.5797e-01 |
| 全时域最大 GP von Mises / MPa | 6.7985e+00 | 7.1711e+00 |

发现正式比较失败后停止后续提交，保留候选唯一一次运行。经 root 确认，仅增加一次必要的精确父提交隔离参考：全部 `src`、`Project.toml`、`Manifest.toml` 和入口由 `git show 64e882b:<path>` 原字节恢复，不用 dirty 树补源。入口与当前 `example/testexample.jl` 字节一致，SHA256 为 `7d0d25d47dd90766ab39784f3e6f6ba7cfb8b3baff468b6c5762486d43251546`；无输出路径替换，参考自身 `@__DIR__` 使 debug 输出落到隔离树。参考清单/命令见 `head_reference_manifest.json`、`head_reference_run.json`。

隔离参考退出 0、输入身份不变，对旧冻结同为 15/21，且与候选是同六项差异；候选对父版 21/21 精确一致。机器结果分别为 `head_vs_frozen.json`、`candidate_vs_head.json`。`head_run_metrics.toml` 仅是从此次父版日志提取的临时对照表，不替换现行冻结。本批未提交变化的同条件文字回归通过；旧冻结门仍未通过，不据此宣称原门已通过。

父提交已包含 `bfce2d9` 的统一力学边界及候选右端状态载荷；与旧冻结的边界/采样时层已有变化。隔离对照证明上述六项差异在本批未提交变化之前已存在；未将已迁移的历史混合工作树结果当成本次父版实测，也没有重跑当前候选。

## 源码差异与 fallback 审查

提交前逐项审查全部当前未提交 `src/` 差异：

- `CzmSolveArcLength.jl`：新增 `nothing` 为不可构造路径/不可解校正的失败信号；不发布成功。精度不足保留当前 corrector 继续推进，在提交 GP 历史前通过固定目标或增广校正精度门。只有残差及约束严格为零的齐次方程才定义零校正；缓存仅复用同一当前线性系统的校正。没有缺失状态补零、旧状态替代或吞异常继续成功。
- `SPMe.jl`：full 模式直接传递真实当前温度；constant 模式不复用不适用的旧 full 扩散矩阵。没有参数缺失默认来源。
- `Variables.jl`：按用户裁决保留入口固定形状合同及现行准备/发布流程；删除检查不是新增 fallback。现行缺键失败和合法正常列由本批测试覆盖，不据此声称任意非法列原子性。
- `ThermalDistributed.jl`、`parameters/Jellyroll.jl`：直接使用 Jellyroll 的正极耳参数计算 I²R；没有新补值来源。空组/零权重 `continue` 是 HEAD 既有行为，其 nθ8 覆盖限制已单列。
- `SetParams.jl`：仅将三条“0=不产热”旧注释改为“0=未配置，tab 产热入口须提供正值”；未新增检查或改运行参数。
- 本批整理还移除 `CouplingState.jl` EOF 多空行（整理后不再有该文件差异），并修正 SPMe 新增行行尾/一行尾空格；调整前曾将原件保留在 `preimage/`，后按用户要求清理了可由Git读取规范源码的三份格式备份，原SHA和恢复依据见下文。

此审查与局部门只覆盖本次候选和实际配置，不是自动无错保证；没有恢复已丢失物理历史、跳过未收敛步或放宽科学阈值。

## 归档与科学边界

三份修改测试与 KB 同名归档原件不同，核查时三目标路径无未提交差异；仅对 `raw/repos/jubat/test/{test_czm_arc_path76.jl,test_debug_coupling_base_migration.jl,test_history_update.jl}` 原字节同步并独立提交 `1088930937477d5f214db53646eba9692e95e7b5`，未推送。同步前保留原件，后核对本地/KB 字节一致、其他 KB status 字节及 index 条目原样保留；回执见 `kb_sync/receipt.json`。KB 旧 HEAD 为 `0e5c092981fc330a80876e0d404a2b4134b45fd2`，没有整目录同步或覆盖其他 KB 改动。

单界面例为两真实弹性 Q4 宿主支撑的一 COH2D4 稳定软化支；当前入口不再主动注入中断，不能沿用历史 836/776 计数或宣称本次主动中断回滚通过。回滚证据仅来自现行 path76 的真实数值拒绝断言。未运行完整电池循环、snap-back、长循环、绘图或 GUI；未实施接触电阻反馈源码。本报告与全部结果均不扩大为生产物理验收。

## 后续用户授权冻结与临时程序删除

提交 `3006e0821e74b1d1340388ff0e980fa10bf3218e` 完成后，用户明确要求“重冻基线，顺便删除nθ=8 极耳测试”。据此新建 [testexample_20261102_3006e08](../../Simplify/baseline/testexample_20261102_3006e08/README.md)，从原候选 `baseline60s.log` 及退出码冻结21字段；不使用隔离HEAD参考日志，没有新运行 Julia。49份实际60s输入SHA与记录的run前/run后及冻结时一致；35份与3006提交blob字节一致，14份仅行尾不同。冻结时保存过实际运行字节并记录精确Git身份；源码副本随后按下文新授权清理。21/21为同一来源日志的转录一致性，不是独立重跑。冻结阶段确认旧冻结、halfcycle75及旧15/21比较的179份保护文件字节不变；后续源码清理不倒写该历史结果。`.gitattributes` 仅新增新冻结目录的 `-text` 规则，保留日志/身份记录的Git字节保护。

删除仅限本次 `output/validate_workspace_20261102/preimage/focused_full_tab.jl` 旧nθ8混合临时程序，不删除 `preimage/` 目录、不删除nθ20程序或其他nθ8力学/网格回归。删除前已列单文件清单，确认联接最终物理路径位于本次验证目录内，并将原字节存入 `output/freeze_baseline_20261102_3006e08/removed_n8_program_backup.zip`，校验压缩项与原件SHA一致后删除。该压缩备份随后按下一轮清理授权移除；当时备份和删除成功的历史回执不改写。失败日志、runs、identity及诊断继续作为历史原件保留；不把历史限制描述为已修复。清单和冻结/删除回执位于 `output/freeze_baseline_20261102_3006e08/`。本轮没有修改源码、测试或example，没有KB同步。

## 后续冗余源码副本清理

用户随后要求“删除不需要的源码备份，如有需要可以直接用git命令实现对比”。按明确清单删除293份Git可恢复副本：新冻结49份、旧arcfix50份、halfcycle75的72份、隔离HEAD参考74份（包括顺带导出的25份数据文件）、最近格式preimage3份，以及pre_a准备目录的45份HEAD导出。已有Git对象及原manifest/hash作为备份依据，不再复制另一套完整源码。

新冻结的源码由 `3006e08:<source_path>` 读取，保留49项运行SHA、精确Git blob与35项字节一致/14项仅EOL差异的身份记录；Git恢复的是规范源码，不承诺已删除的原run字节副本仍存在。旧arcfix/halfcycle的122份则从 `3006e08:Simplify/baseline/<目录>/source_snapshot/<path>` 精确恢复，其原manifest、artifact_manifest和冻结receipt保留历史原值，`snapshot_path` 指Git内归档路径。隔离参考用64e882b，pre_a HEAD导出用bfce2d9；3份格式preimage的差异限于EOL、末尾空行或尾空格，规范源码恢复依据逐项记录。

另单独清理已退役nθ8临时程序的冗余压缩备份 `removed_n8_program_backup.zip`，不把该zip计入293份Git可恢复项，也不声称可由Git重建。日志、21指标、旧15/21比较、原始身份及nθ20程序保留；未删除隔离参考根目录，未修改生产src/test/example，未运行Julia、未暂存或提交。清单和回执为 `output/freeze_baseline_20261102_3006e08/source_cleanup_{manifest,receipt}.json`。

常规只读比较：`git diff 64e882b 3006e08 -- src`；查看具体版本：`git show 3006e08:src/SPMe.jl`。需要重放时才按恢复清单写出文件，避免重新积累源码副本。
