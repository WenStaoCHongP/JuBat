# Case 2 半循环基线：Jellyroll_pyecn、颗粒混合热 ON

2026-11-18 按用户指定，直接冻结[已完成运行](<D:/Graduate student/实验数据/JuBat_20261020_aa69a5b/output/check_czm_n20_halfcycle/20261118_pyecn_mix_on_edfe77f/>)。11 份记录与来源逐文件 SHA-256 相等，原始二进制仍在实验数据目录。本次不重跑、不调整指标、不以起损为通过条件。

源码身份为 `edfe77f55e730a3355b1dfe6c36a7807b43aa631` 加运行时工作树；以 [source_manifest.csv](source_manifest.csv) 和原运行目录的 `source.diff` 为准。Julia 1.11.2，`OPENBLAS_NUM_THREADS=1`、`GKSwstype=100`，项目根目录执行：

```powershell
julia -t1 --startup-file=no --project=. example/check_czm_n20_halfcycle.jl NEW_RUN_ID --mix-heat
```

使用未占用的运行 ID；不要传 `--damage-onset`。SOC 0.65、nθ20、5 A 放电 1800 s → 零电流静置 600 s；CZM mix/gp_basic、τ=5 s。PE–PCC 和 NE–NCC 的法向/切向强度分别为 6.97、7.82 MPa；其余参数见 [run_metadata.toml](run_metadata.toml) 和原始 configuration。仅用于同工况回归，不用于材料标定或完整循环验收。

验收时查实际退出码、完成标记和两相的 `time_limit`。对照 [phase_summary.csv](phase_summary.csv) 全部列（含电压有效标志），三个状态文本及两份相末高斯点 CSV；同工况须按记录精度相等，不能只比峰温或损伤最大值。运行身份分开核对，不把源码哈希当成科学指标。原运行有 200＋76 个接受步机械快照，覆盖两相全部接受端点；逐步高斯点损伤、黏性损伤和单元损伤最大值均为零。热源实际非零，峰温 306.9804130178477 K。见[快照与热源读回](mixing_damage_comparison.log)。

以下命令在相同输出格式下精确对照保存的状态和数值。先把候选运行的实际退出码保存到其 `exit_code.txt`；读回全程快照另核对每个接受步的损伤，不能用两相末表代替。

```powershell
$reference = 'Simplify/baseline/case2_pyecn_mix_on_20261118'
$candidate = 'output/check_czm_n20_halfcycle/NEW_RUN_ID'
foreach ($file in 'exit_code.txt','completion.txt','phase_summary.csv','initial_state.txt','discharge_state.txt','rest1_state.txt','discharge_gp.csv','rest1_gp.csv') {
    if ((Get-FileHash "$reference/$file" -ErrorAction Stop).Hash -ne (Get-FileHash "$candidate/$file" -ErrorAction Stop).Hash) { throw "半循环基线差异：$file" }
}
```

## 独立起损对照（不属于冻结指标）

命令在 `--mix-heat` 之外增加 `--damage-onset`，并使用不同的运行 ID。原运行 PE–PCC 的归一化有效分离历史峰值为 1.94029e-5；按原参考分离位移还原并乘弹性刚度，对应约 6.76 MPa。为跨过起损阈值，只将 PE–PCC 法向/切向强度从 6.97 降至 6.60 MPa，由同一公式重算起始及完全分离位移、参考尺度；两向刚度、断裂能、NE–NCC 参数和求解预算不变。这是数值敏感性工况，不是实验标定。

两组初始接受态文件哈希相同。对照完整运行至 2400 s 并退出 0；放电段未起损，静置段在全局 2008.000036 s 首次记录非零高斯点损伤（前一接受点 1998.000036 s）。静置末 PE–PCC 有 648 个损伤高斯点，最大 D=0.66567649、最大黏性损伤=0.65753287，NE–NCC 未起损，两个界面均无断裂点。见[接受态读回](<D:/Graduate student/实验数据/JuBat_20261020_aa69a5b/output/check_czm_n20_halfcycle/20261118_pyecn_mix_on_pcc660_edfe77f/onset_readback.log>)。
