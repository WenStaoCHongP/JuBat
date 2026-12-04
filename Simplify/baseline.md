# 代码简化文字行为参照

## 当前基线

当前 60 s 文字门：[2026-11-18 工作树基线](baseline/testexample_20261118_edfe77f/README.md)。旧的 2026-10-25 和 2026-11-02 两版 60 s 文字基线已按要求从工作区删除，未另作备份。

当前半循环门为[任务 9 的 nθ=20 Case 2 半循环](baseline/case2_pyecn_mix_on_20261203/README.md)。2026-12-03 按用户授权直接冻结源码为 `1bc5831a59cf3488e29a012ae32e2bfab5318077` 的已完成运行。使用 `Jellyroll_pyecn`、原界面强度、颗粒混合热开启，覆盖 1800 s 放电与 600 s 静置，全程未起损。

[2026-11-18 Case 2 冻结](baseline/case2_pyecn_mix_on_20261118/README.md)作为历史参照。同版 `Jellyroll_pyecn` 初态下，混合热 OFF/ON 的半循环峰温分别为 304.8581 K / 306.9804 K，两组接受步均未起损。降低界面强度的独立起损试验及其证据见该历史记录。旧 75 基线及 72 迁移指针已删除。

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

旧 72 半循环的外部归档未改写。历史记录相对路径以本映射为准，恢复原目录结构后才能原样复查，不把归档当独立运行包。

固定旧HEAD的历史批次wrapper已按原字节移至KB归档：[verify_multispme_output.py](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/worktree/tools/verify_multispme_output.py>)、[verify_entry_history_cleanup.py](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/worktree/tools/verify_entry_history_cleanup.py>)。保留formal75含义；重放须恢复对应历史checkout和旧基线，不能把其formal75重指向新门。通用比较器 `verify_coupling_time75.py --reference` 不变。
