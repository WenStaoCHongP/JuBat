# 2026-11-18 · 60 s 文字行为基线

来源为 `codex/src-physics-modularization` 的 `edfe77f55e730a3355b1dfe6c36a7807b43aa631` **加运行时未提交修改**，不能仅用该提交代替。运行前后对整个 `src/`（含参数数据）、Project、Manifest 及算例入口取 SHA-256，清单一致。[运行日志](<D:/Graduate student/实验数据/JuBat_refreeze_20261118_edfe77f/run.log>)、[输入清单](<D:/Graduate student/实验数据/JuBat_refreeze_20261118_edfe77f/identity_before.csv>)及退出码在同一实验数据目录。哈希用于识别输入，不是源码备份。

Julia 1.11.2；项目根目录执行 `julia -t1 --startup-file=no --project=. example/testexample.jl`，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`。Jellyroll、5 A、60 s、nθ=20、二维分布式表面冷却、CZM mix/basic、几何非线性和 J2 开启。420 热单元、441 节点、20 个记录时刻，退出码 0。不生图，不以耗时作指标。

按[冻结指标](metrics.toml)的打印精度逐字段比较；原比较器及容差未改：

```powershell
python tools/verify_coupling_time75.py text --reference Simplify/baseline/testexample_20261118_edfe77f/metrics.toml --candidate path/to/run.log --exit-code path/to/exit_code.txt
```

相对 2026-11-02 的 21 项，11 项相同，10 项不同：初始电压、最终电压、电压降、最高温度、最大有效分离位移、环向和切向应力各自的最小及最大值、最大 von Mises 应力。这次按授权冻结当前行为，不代表解释了各差异的成因或通过旧门。与来源日志的比较仅核验转录，不是独立复跑、半循环或完整物理验收。
