# Case 2 半循环基线（2026-12-03）

按用户授权，直接冻结任务 9 的[已完成运行](<D:/OneDrive/Desktop/output/data/case2_20261203_1bc5831_clean/>)。运行 ID 为 `case2_20261203_1bc5831_clean`，源码为 `1bc5831a59cf3488e29a012ae32e2bfab5318077`，运行前后工作树干净。本次冻结复用该运行及其读回证据。旧工况及独立起损试验见 [2026-11-18 历史冻结](../case2_pyecn_mix_on_20261118/README.md)。

冻结变化的提交追溯和任务 8、任务 9 的逐项等价证据见[任务 92 半循环补充验收](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/planning-with-files/92_代码风格统一/task_plan.md#case-2-半循环补充验收>)及[任务 8/9 对照](<D:/Graduate student/实验数据/JuBat_case2_20261203_0454e79_vs_task9/case2_threeway_comparison.md>)。

## 工况

- `Jellyroll_pyecn`，初始 SOC 0.65，nθ=20，逐单元 SPMe 和二维热模型，颗粒混合热开启。5 A 放电 1800 s，随后以零电流静置 600 s。相位步长范围 1–10 s。
- 极耳冷却，箔汇流和 CZM 接触电阻反馈关闭。CZM 使用 `mix/gp_basic`、物理时间黏性 5 s。PE–PCC 和 NE–NCC 的法向及切向强度分别为 6.97 MPa、7.82 MPa。
- Julia 1.11.2，`-t1 --startup-file=no --project=.`，`OPENBLAS_NUM_THREADS=1`，`GKSwstype=100`。实际配置见[运行元数据](run_metadata.toml)和[量纲参数与选项](<D:/OneDrive/Desktop/output/data/case2_20261203_1bc5831_clean/configuration.txt>)。89 项源码和环境文件的 SHA-256 见[源码清单](source_manifest.csv)。

## 冻结和验收口径

实际退出码为 `0`，完成标记记录放电和第一次静置均已完成。两个相位均以 `time_limit` 结束，到达全局 1800 s 和 2400 s。[相位汇总](phase_summary.csv)各有 23 列。峰温取热单元平均温度场在相内各保存时刻的最大值，两相均为 310.67956750465567 K。放电末电压为 3.1768602144407523 V。相位汇总各记录 200、75 个时刻，含各相初态。逐步力学表含全局初态 `step=0`，另有放电 199 个、静置 74 个正时长接受步。

8 项文字门仍覆盖退出码、完成标记、相位汇总、三份状态文本及两相末高斯点表。本目录的 [cohesive_gp_history.csv](cohesive_gp_history.csv) 保存原始逐步 GP CSV 的表头和相末 `step=199`、`step=273` 共 6,720 行。各行按原字节抽取，位移直接用原始米制列。两相通过 [mechanical_steps.csv](mechanical_steps.csv) 的真实步号和 [element_map.csv](element_map.csv) 的界面归属识别。比较器按记录精度检查 46 个相位字段值、21 个状态字段值和两相 67,200 个相末 GP 字段值，并核对相末步、时刻及 GP 键覆盖。转录文件来源及 SHA-256 见[冻结文件清单](frozen_files_sha256.csv)。

同工况复验在项目根目录执行。把 `NEW_RUN_ID` 换为未占用的 ID，直接保存进程退出码。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:GKSwstype = '100'
$runId = 'NEW_RUN_ID'
julia -t1 --startup-file=no --project=. example/check_czm_n20_halfcycle.jl $runId --mix-heat
$exitCode = $LASTEXITCODE
$candidate = Join-Path (Get-Location).Path "output/check_czm_n20_halfcycle/$runId"
[IO.File]::WriteAllText((Join-Path $candidate 'exit_code.txt'), "$exitCode`n")
$reference = 'Simplify/baseline/case2_pyecn_mix_on_20261203'
python -B tools/verify_czm_halfcycle_baseline.py --reference $reference --candidate $candidate --candidate-source-root .
```

同工况使用原强度，即启动参数只有运行 ID 和 `--mix-heat`。比较器接受新版逐步 CSV，也可读取历史逐相 GP 文件并按照该组元数据换算到米。候选源码用候选执行时的检出目录核验。若同时核验参考源码，`--reference-source-root` 指向能复现 `source_manifest.csv` 的任务 9 源码目录。源码哈希记录运行身份，科学字段按各自数值逐项比较。

## 全程读回

任务 9 的 273 个正时长接受步均收敛，每步完整记录 1,680 个内聚单元和 3,360 个高斯点。放电与静置分别读取 668,640、248,640 条 GP 记录。单元和 GP 的 `D`、`D_visc`、`accumulated_damage` 始终为 0，断裂记录数为 0。初始步记录已有的单元状态，真实 GP 历史从第一个正时长接受步开始。

两相、两极的混合热均实际非零。读回两份 `*_phase_result.bin` 中 `solve_result` 的 `thermal2D Q_mix_NE [W/m3]` 及 `thermal2D Q_mix_PE [W/m3]`，其形状为放电 `420×200` 和静置 `420×75`。逐步读回及混合热极值见[冻结读回](mixing_damage_readback.json)与[任务 9 运行证据](<D:/Graduate student/实验数据/JuBat_case2_20261203_1bc5831_clean/>)。

全程核验以候选原始输出为输入。运行 `python -B tools/validate_cycling_csv_outputs.py $candidate` 核对接受步及机械字段覆盖，再核对 `cohesive_damage.csv`（单元）及 `cohesive_gp_history.csv`（GP）的 `D`、`D_visc`、`accumulated_damage` 和 `fractured`。读取候选相位结果中上述两个混合热字段，对照保存时刻、形状、极值和非零计数。8 项文字门用于比较相位及相末记录，全程损伤和混合热由这些独立证据核验。此门用于同工况半循环回归。
