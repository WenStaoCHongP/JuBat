# 代码简化文字行为参照

## 当前基线

- 当前60s文字门：[2026-10-25弧长修复候选基线](baseline/testexample_czm_arcfix_20261025/README.md)。源码为 `e204f97` 加已评审的弧长路径尺度及β=1本构恒等模式修复；复用已完成的实际运行，50份源码/依赖/入口与当前字节一致。
- 保留的独立半循环门：[75 Case2放电–静置基线](baseline/czm_cycling_n20_halfcycle75/README.md)。原件及102份目录文件保持字节不变；本轮没有运行或重冻半循环，不把旧配置证据扩展为当前所有源码及完整循环验收。

60s固定口径：Julia1.11.2，`-t1 --startup-file=no --project=.`，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`；nθ20、60s、420热单元、441节点、20记录时刻；原mix/basic、geo/J2 ON、材料/容差/预算均沿保存入口。纯文字21字段精确比较，耗时不作指标；不生图、不运行couple_example。

原75比较仍为20/21，唯一环向应力最小值 `-1.9297e+00 → -1.9299e+00 MPa`；隔离父版也20/21且父/候选21/21，差异继承自父版。人类现已明确授权当前候选独立新冻结，原比较不改写。新基线与来源日志的21/21只验证冻结转录一致，不是又一次独立物理运行。

```powershell
python tools/verify_coupling_time75.py text --reference Simplify/baseline/testexample_czm_arcfix_20261025/metrics.toml --candidate path/to/run.log --exit-code path/to/exit_code.txt
```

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
