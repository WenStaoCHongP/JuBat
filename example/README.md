# JuBat

JuBat 用 Julia 和二阶有限元求解电池电化学模型。卷绕电芯示例耦合逐热单元 SPMe、二维热传导和内聚区模型（CZM）。

## 启动

安装 Julia **1.11.2**。在仓库根目录打开 PowerShell，用 `example/` 中的锁定环境安装依赖并运行文字示例。

```powershell
julia --version
$env:JULIA_LOAD_PATH = '@;@stdlib'
$env:OPENBLAS_NUM_THREADS = '1'
$env:GKSwstype = '100'
julia -t1 --startup-file=no --project=example -e 'using Pkg; Pkg.instantiate()'
julia -t1 --startup-file=no --project=example example/testexample.jl
```

`example/Project.toml` 声明运行依赖，`example/Manifest.toml` 锁定解析结果。脚本通过 `src/JuBat.jl` 加载 JuBat，依赖可在首次安装后从本机 Julia 缓存读取。源码所需参数和示例输入在 `src/parameters/` 与 `src/data/`。

`testexample.jl` 使用 nθ=20 的 Jellyroll 网格，在 5 A 表面冷却工况推进 60 s，向终端打印电压、容量、温度、损伤和应力范围。耦合日志写入 `output/testexample/`。如需留档，可重定向终端输出。输出目录由脚本创建，随运行生成。

## 固定工况

从仓库根目录使用 `julia -t1 --startup-file=no --project=example example/<脚本名>`。以下两项用作发布回归，其余为可调用的示例预设。文字门检查 60 s 指标，半循环门检查 Case 2 的两相输出与续算状态。

| 脚本 | 工况 | 输出位置 |
| --- | --- | --- |
| `testexample.jl` | Jellyroll，多 SPMe、二维热和 CZM，nθ=20、5 A、60 s | 终端、`output/testexample/` |
| `check_czm_n20_halfcycle.jl` | Jellyroll_pyecn，Case 2，nθ=20、初始 SOC 0.65、颗粒混合热开启，5 A 放电 1800 s 后静置 600 s | `output/check_czm_n20_halfcycle/<RUN_ID>/`，也可给定绝对目录 |
| `czm_cycling_n20.jl` | Jellyroll，Case 2 极耳冷却，nθ=20、初始 SOC 0.65、5 A，一个完整放充循环 | `output/czm_cycling_n20/<JUBAT_RUN_TAG>/` |
| `czm_cycling.jl` | Jellyroll，接触电阻反馈开启，nθ=80、初始 SOC 0.65、5 A，表面冷却 | `output/czm_cycling/<JUBAT_RUN_TAG>/` |
| `couple_example.jl` | Jellyroll，nθ=80、5 A、60 s，绘制温度和应力场 | `output/couple_example/` |
| `minimal_example.jl` | LG M50，P2D，5 A 放电 | `output/minimal_example/` |
| `change_model.jl` | LG M50，5 A，比较 SPM、SPMe、P2D 端压及随附参考数据 | `output/change_model/` |
| `change_time_step.jl` | LG M50，SPM，5 A，比较固定和自适应时间步 | `output/change_time_step/` |
| `change_current.jl` | LG M50，SPMe，读取随附 UDDS 电流及参考端压 | `output/change_current/` |
| `thermal_example.jl` | LG M50，P2D 加集总热，5 A 放电 | `output/thermal_example/` |
| `mechanical_example.jl` | LG M50，SPM 加颗粒应力，5 A 放电 | `output/mechanical_example/` |

Case 2 半循环使用 `--mix-heat` 和一个新运行 ID。也可以把运行 ID 写成带引号的绝对目录，直接保存结果到该目录。该入口需在 Git 检出中运行，以便写入源码、环境和运行身份。

```powershell
julia -t1 --startup-file=no --project=example example/check_czm_n20_halfcycle.jl case2_run --mix-heat
```

完整循环使用各脚本自己的预设。在独立 PowerShell 会话运行以下命令，避免继承之前实验的 `JUBAT_*` 设定。

```powershell
$env:JUBAT_TAB_CASES = '2'
$env:JUBAT_CZM_METHOD = 'gp_basic'
$env:JUBAT_CZM_TAU_SECONDS = '5'
$env:JUBAT_RUN_TAG = 'case2_cycle'
julia -t1 --startup-file=no --project=example example/czm_cycling_n20.jl

$env:JUBAT_CYCLES = '1'
$env:JUBAT_RUN_TAG = 'contact_cycle'
julia -t1 --startup-file=no --project=example example/czm_cycling.jl
```

`cycling_csv_time.jl` 是循环脚本共用的导出代码。材料参数和网格扫描、`--damage-onset` 对照以及主动更改换热或求解预算等用法用于开发研究。

## CZM 与续算

- 关闭 CZM 时设置 `opt.czm.enabled=false`，使用 `czm_enabled=false` 建网，沿用接触电阻反馈默认关闭状态。需要反馈时，同时启用 CZM、用 `czm_enabled=true` 建立实际内聚力网格，再显式设置 `opt.czm.contact_resistance_enabled=true`。
- 开启物理时间黏性且 `opt.czm.viscous_tau > 0` 时使用 `opt.czm.iter_method="gp_basic"`，使黏性损伤随接受时间步松弛。n20 固定预设为 `viscous_enabled=true`、`viscous_tau=5.0` 秒和 `gp_basic`。率无关弧长使用关闭物理时间黏性的工况。
- 续算使用同一 case 配置和上一相位或运行返回的 `final_state`，保留温度、力学状态及损伤历史。极耳锚点使用各自链的累计卷绕角，宽度窗口须完整落在对应链内。

## 非几何弧长失败快照

`czm_cycling.jl` 的 `arc_length` 工况将失败快照保存为当次运行目录下的 `arc_failure.bin`。重放只使用目标运行由 `save_czm_step_snapshot` 生成的原始 v3 文件，以及生成时的 Git 提交、`src/` 工作区内容、项目环境和 Julia 版本。当前保存器随快照记录格式和来源。旧快照使用各自的生成版本与环境。

```powershell
julia -t1 --startup-file=no --project=example -e 'include("src/JuBat.jl"); result, state = JuBat.replay_czm_step_snapshot(only(ARGS)); display(result)' '/absolute/path/to/arc_failure.bin'
```

## 许可与引用

完整许可证见 [`src/LICENSE`](../src/LICENSE)。电化学有限元方法见 W. Ai 和 Y. Liu, *Improving the convergence rate of Newman’s battery model using 2nd order finite element method*, Journal of Energy Storage 67 (2023), 107512. [论文 DOI](https://doi.org/10.1016/j.est.2023.107512)
