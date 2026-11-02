# 代码简化文字行为参照

## 当前基线

- 当前60s文字门：[2026-11-02提交3006e08基线](baseline/testexample_20261102_3006e08/README.md)。用户明确授权重冻，复用 `output/validate_workspace_20261102/baseline60s.log` 的候选成功运行，不使用隔离父版日志，不重跑 Julia。实际运行为 `64e882b` 加候选，随后提交为 `3006e0821e74b1d1340388ff0e980fa10bf3218e`；49份实际源码/依赖/入口与运行前后及冻结时SHA一致。后按用户要求移除冗余源码快照，保留运行SHA及精确commit/path/blob；以后用Git读取规范源码，14份原运行行尾差异仍记录，但不承诺已删除副本的原始字节仍持久化。
- 历史60s文字冻结：[2026-10-25弧长修复候选基线](baseline/testexample_czm_arcfix_20261025/README.md)。日志、指标、原始身份和历史receipt保持；50份冗余源码副本已移除，可从固定 `3006e08` 下本目录的归档路径精确读取，已不作为当前候选的同条件门。
- 保留的独立半循环门：[75 Case2放电–静置基线](baseline/czm_cycling_n20_halfcycle75/README.md)。日志、指标、原始身份与历史manifest保留；72份冗余源码副本已移除，按固定Git中的本目录归档路径恢复，详见README。本轮没有运行或重冻半循环，不把旧配置证据扩展为当前所有源码及完整循环验收。

60s固定口径：Julia1.11.2，`-t1 --startup-file=no --project=.`，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`；nθ20、60s、420热单元、441节点、20记录时刻；原mix/basic、geo/J2 ON、材料/容差/预算均沿保存入口。纯文字21字段精确比较，耗时不作指标；不生图、不运行couple_example。

新基线与同一来源日志的21/21只验证冻结转录一致，不是独立重跑或新增物理验证；没有改动指标字段、打印精度或容差。

源码直接只读比较可用 `git diff 64e882b 3006e08 -- src`，查看单文件用 `git show 3006e08:src/SPMe.jl`。只有确实需要重放时再恢复文件，不默认生成另一套源码目录。旧两门须读取其Git内归档路径，而非用现生产src替代。

```powershell
python tools/verify_coupling_time75.py text --reference Simplify/baseline/testexample_20261102_3006e08/metrics.toml --candidate path/to/run.log --exit-code path/to/exit_code.txt
```

## 冻结来源与历史比较

2026-11-02提交前：父提交 `64e882bc4097cfdb7910eef3c91b589baa936c7c` 已包含 `bfce2d9` 的统一力学边界和候选右端状态载荷，相对2026-10-25冻结的边界/采样时层已有变化。候选及精确 `git show` 隔离父版各自对旧冻结均为15/21，同六项分离/应力指标不同；候选对父版21/21。上次提交时未重冻，该历史状态不改写；其后用户明确授权本次新冻结。原始比较保留于 `output/validate_workspace_20261102/{comparison_60s,head_vs_frozen,candidate_vs_head}.json`，限定结论见[本次验证](../docs/validation/workspace_20261102.md)。这不是完整物理验收。

2026-10-25历史：原75比较仍为20/21，唯一环向应力最小值 `-1.9297e+00 → -1.9299e+00 MPa`；当时隔离父版也20/21且父/候选21/21。原冻结及比较保留，不将本次授权倒写为当时或提交3006e08前已经重冻。

## 历史基线归档映射

历史目录按原结构迁至用户指定的 `D:/Graduate student/` 父目录，原日志/README/指标/源码原字节保留：

- `Simplify/baseline/archive` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/archive>)
- `Simplify/baseline/czm_cycling_n20_halfcycle` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/czm_cycling_n20_halfcycle>)
- `Simplify/baseline/rearchitecture-preflight` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/rearchitecture-preflight>)
- `Simplify/baseline/testexample` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/testexample>)
- `Simplify/baseline/testexample_czm73` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/testexample_czm73>)
- `Simplify/baseline/testexample_czm75` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/testexample_czm75>)
- `Simplify/baseline/testexample_soc065_60s` → [归档目录](<D:/Graduate student/JuBat_obsolete_baselines_20261025_e204f97/workspace/Simplify/baseline/testexample_soc065_60s>)

活跃halfcycle75原README中的旧72半循环历史链接，由本地仅存的“已迁移”README指针转到上述归档；其原件没有被改写。其他历史记录相对路径以本映射为准，恢复原目录结构后才能原样复查，不把归档当独立运行包。

固定旧HEAD的历史批次wrapper已按原字节移至KB归档：[verify_multispme_output.py](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/worktree/tools/verify_multispme_output.py>)、[verify_entry_history_cleanup.py](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/worktree/tools/verify_entry_history_cleanup.py>)。保留formal75含义；重放须恢复对应历史checkout和旧基线，不能把其formal75重指向新门。通用比较器 `verify_coupling_time75.py --reference` 不变。
