# 2026-11-02 当前60s文字冻结

用户明确授权“重冻基线，顺便删除nθ=8 极耳测试”。本目录复用已成功完成的候选 `output/validate_workspace_20261102/baseline60s.log`，不是 `head_reference60s.log`；本轮未运行 Julia。

实际运行时为父提交 `64e882bc4097cfdb7910eef3c91b589baa936c7c` 加未提交候选，随后提交为 `3006e0821e74b1d1340388ff0e980fa10bf3218e`。49份实际60s输入（46份src Julia源码、Project/Manifest、testexample入口）在运行前后及冻结时SHA256逐项一致。冻结时保存过实际字节，其中35份与3006提交blob字节一致，14份仅行尾不同。按用户后续清理要求，49份冗余源码副本现已删除；`source_manifest.tsv` 保留运行SHA、Git commit/path/blob及精确blob SHA。以后用Git读取规范源码作对比，不承诺14份被删除副本的原始运行行尾仍持久化。

固定配置：Julia1.11.2，`--project=. -t1 --startup-file=no`、BLAS1、GKSwstype100；Jellyroll5A、nθ20、60s、420热单元、441节点、20记录时刻，多SPMe/二维热，surface cooling，mix/basic，geo/J2 ON，dt=[0.5,10]、CN/auto、load_steps10、tol1e-3；材料和其他选项沿保存入口。未替换输出路径，源日志、退出码、环境与命令原件身份均记录。

`metrics.toml` 保留原21字段及精确打印字符串，耗时不是门。`transcription_check.json` 的21/21仅证明新冻结与同一来源日志的转录一致，不是独立重跑或新增物理验证。未改阈值或重新仿真。

旧20261025冻结与halfcycle75的日志、指标、原始身份清单及历史receipt保留；其冗余源码副本也已改为固定Git归档路径恢复，详见各自README。原候选对旧冻结15/21、精确父版对旧冻结15/21、候选对父版21/21的历史比较不改写。新指向是用户在确认当前候选后的显式冻结，不把原有旧门失败改成当时通过。

本冻结仅覆盖此60s文字配置，不等于完整电池循环、snap-back、生产物理或绘图验收。nθ8临时程序的删除与历史限制见[本次验证报告](../../../docs/validation/workspace_20261102.md)；保留nθ20 focused检查和原nθ8失败日志/诊断。

```powershell
python tools/verify_coupling_time75.py text --reference Simplify/baseline/testexample_20261102_3006e08/metrics.toml --candidate path/to/run.log --exit-code path/to/exit_code.txt
```

源码直接只读对比：

```powershell
git diff 64e882b 3006e08 -- src
git show 3006e08:src/SPMe.jl
```

仅确实需要重放时再按清单恢复文件，不默认生成另一套目录。`source_before_after.json` 是冻结时的历史身份记录，不是当前磁盘仍有源码快照的声明。清理清单及回执在 `output/freeze_baseline_20261102_3006e08/source_cleanup_{manifest,receipt}.json`。
