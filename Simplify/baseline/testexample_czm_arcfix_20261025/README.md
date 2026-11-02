# 2026-10-25 当前60s文字基线

> 2026-11-02 源码副本清理：原 `source_snapshot/` 的50份文件已确认与提交 `3006e0821e74b1d1340388ff0e980fa10bf3218e` 中本目录同名归档路径逐字节一致，故按用户要求删除本地冗余副本。需要时用 `git show 3006e08:Simplify/baseline/testexample_czm_arcfix_20261025/source_snapshot/<path>` 读取，不能改用当前生产 `src/<path>` 代替旧归档。下文冻结时的快照描述以及原manifest、artifact_manifest、receipt保留历史含义；其中 `snapshot_path` 现在表示该固定Git提交内的归档路径，非现存磁盘路径。日志、指标、授权、身份与比较原件未改。

用户本轮明确授权重冻当前60s文字门；复用已完成成功运行，不重新仿真。源码为e204f97加已评审的弧长尺度和β=1恒等模式两处未提交修复，50份实际输入字节与来源run前后及冻结时当前文件一致。

固定配置：Julia1.11.2，-t1、--startup-file=no、OPENBLAS_NUM_THREADS=1、GKSwstype=100；Jellyroll5A、nθ20、60s、420热单元/441节点、20记录时刻，多SPMe/二维热、mix/basic、geo/J2 ON；dt=[0.5,10] CN/auto、load_steps10、tol1e-3，材料和其余选项沿固定Git归档中的source_snapshot/example/testexample.jl。日志只精确重定输出路径，原filename/物理配置保持，见run_output_redirect.toml。

metrics.toml保留17科学结果＋3网格＋退出码共21字段，精确打印字符串，耗时不作指标。transcription_check.json的21/21是与同一来源日志的冻结转录一致性，不冒称独立重跑。原75比较仍20/21，唯一环向应力最小值-1.9297e+00→-1.9299e+00 MPa；隔离父版也20/21且父/候选21/21，因此差异继承自父版。旧比较和原日志原字节保留。

```powershell
python tools/verify_coupling_time75.py text --reference Simplify/baseline/testexample_czm_arcfix_20261025/metrics.toml --candidate path/to/run.log --exit-code path/to/exit_code.txt
```

source_manifest.tsv和固定Git归档中的source_snapshot锁定当时实际输入；candidate_source.diff记录父提交到当时两源码修复；freeze_authorization.json记录冻结时人类授权。原始run保存于 D:\Graduate student\实验数据\JuBat_workspace_cleanup_20261025_e204f97\workspace\.codex-build\czm_arc_load_unload_fix\baseline。本冻结只覆盖该固定60s文字配置，不等于弧长完整电池循环或全部物理验收；冻结当时halfcycle75原件未改、未运行、未重冻。
