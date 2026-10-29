# JuBat / PyECN 电热对照输出

`pyecn_comparison.jl` 仿照同目录 `testexample.jl`，使用 Jellyroll、SPMe、逐热单元 SPMe、二维热模型和 surface 散热，电流为 5 A，角向节点参数 nθ=20。设置终止时间 3600 s、固定主步长 1 s、h=30 W/(m²·K)，关闭 CZM、渐进面积损伤、J2 塑性和几何非线性。保留原电压窗口 2.5–4.2 V；若触发截止，仅导出实际计算数据，并以非零退出码标记未完成 3600 s。

从项目根目录运行：

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. example/pyecn_comparison.jl
```

输出位于项目根目录 `output/pyecn_comparison/`：

- `thermal_comparison.csv`：实际整数秒状态，可按 `time_s` 与 PyECN 数据对齐。
- `thermal_comparison_raw.csv`：全部实际输出，包括原求解器的 0.000036 s BE 启动子步，以及浮点舍入产生的极小对齐子步。第一秒由启动子步及余下区间组成，之后主步长为 1 s。按求解器的无量纲时间精确匹配请求的整数秒输出点，不插值；还原为秒后，极小对齐子步可能显示为重复时间。
- `heat_components_W.csv`：各电极、隔膜、集流体等原生热源分项，单位 W。
- `run_metadata.toml`：完成状态、实际终止时间、配置、源码/CSV 哈希及定义。
- `source_snapshot/`、`source_worktree.patch`：本次实际使用的源码和相对 HEAD 的源码差异。

主要数据列：

| 列 | 定义 |
|---|---|
| `T_jellyroll_volume_avg_K` | 从求解后温度节点场按 FE 积分得到的卷芯体积平均温度 |
| `Q_reversible_W` | 正负极可逆热的体积积分 |
| `Q_irreversible_W` | 总热源减去可逆热源 |
| `Q_total_W` | 原生总发热功率 |
| `q_jellyroll_volume_avg_W_m3` | 总发热功率除以卷芯网格总体积 |
| `Q_applied_interval_avg_W` | CN 对相邻原生热源取半和后的区间平均功率；启动 BE 使用当前源；初始行为空 |
| `heat_interval_start_s` | 当前原始计算区间的起点；初始行为空 |
| `cell_voltage_V`, `cell_current_A` | 原生电压、电流输出 |
| `solver_time_normalized`, `solver_interval_dt_s` | 生产 `variables["history"]["time"]` 的原始无量纲接受时刻及其差分乘 `t0`，保留极小子步的信息 |

`Q_applied_interval_avg_W` 和 `heat_interval_start_s` 在两份温度/热源文件中均指最后一个实际内部区间；若整数秒前存在极小对齐子步，该值不是此前完整一秒的平均功率。实际区间长度见 `solver_interval_dt_s`。

时间口径：温度为区间末的接受态；原生热源由接受的左端状态计算，CN 实际使用新旧热源的半和。原生电压也随该次模型评估记录。JuBat 的 t=0 热源由初始模型真实计算，PyECN 导出器的 t=0 热源未评估、为空，两者不可把空值都视为零。

改变 h 并未匹配两库的壳体/三维边界、材料参数、初始 SOC 或熵热模型。本数据可作曲线比较，不能单凭曲线差异判定任一库有误。

2026-10-29：时间列直接取 `outputType="auto"` 的生产历史有效列，首行为初态、后续包含 BE 首区间；不从秒单位时间回除。整数采样与极小对齐步计数保留，原观察回调与历史之间的独立一致性校验随回调退役。
