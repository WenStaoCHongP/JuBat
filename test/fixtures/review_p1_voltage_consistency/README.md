# P1-V01 分流电压一致性

## 历史端压重放

`state.jls` 是 Julia 1.11.2 序列化的纯数据，包含初态、失败前的接受态、分流求解实际消费的事件、评价与候选时刻，以及来源字符串。

- 文件大小 728139 字节。SHA-256 为 `14b45ad178102ea21c3caa2093cbd365971bc6799291e43a08cab58f29ef7f5f`。
- 数据从 2026-10-23 的 `output/test_review_p1_voltage_consistency/failure_state.bin` 解码提取。原始文件 SHA-256 为 `d8bc1a2d002240ae726d4112df3e767012801618b6c097ea58fb57b894a2ac7e`。保存的 `y`、`Vc` 和 `I_e` 均来自原始事件。
- 原捕获源码为 `0818e08` 加 T01a/T03a 候选。捕获时 `Parallelsolution.jl` 的 SHA-256 为 `d7a677efbe325c559bb641c6d5496fedc797962b7d5a84c26925770f5aa82687`，当时分流系数 `C1` 尚未包含颗粒应力电压项。完整身份记录见原任务的 `source_capture3_before/after.json`。
- 原工况采用 nθ=40、841 个热单元、882 个热节点和长度为 48 的 SPMe 化学块，共 41250 个状态量。工况为 5 A、初始 SOC 0.65、极耳冷却，颗粒力学模式为 `full`，关闭 CZM。首放电目标为 0.01 s，步长范围为 [0.01, 0.01] s，使用原 `auto`、`update` 和 Crank–Nicolson 设置。
- 原失败发生在第 2 次试步。接受态为 3.6×10⁻⁵ s，评价和候选端点为 0.01 s，局部电压残差为 `6.87549288613809e-8`。历史测试在 `none` 模式重建接受态的分流，并逐位比较事件中的端电压和支路电流。

从仓库根目录用 Julia 1.11.2 执行 [历史重放入口](../../test_review_p1_voltage_history.jl)。

```powershell
julia -t1 --startup-file=no --project=. test/test_review_p1_voltage_history.jl
```

入口从本地 Git 固定读取 `b1a92580972adaa7dc961622e7eaeb655743b88f` 的 `src/`、`Project.toml`、`Manifest.toml` 和原测试脚本，校验工作树夹具的 SHA-256，再在隔离目录单线程运行该提交原生的 `regression`，BLAS 线程数固定为 1。该提交已验证可逐位重现冻结值。隔离目录及旧测试生成的指标随过程退出清理。需要本地 Git 对象及归档 Manifest 所列的本地依赖。浅克隆缺少该提交或归档对象时，使用含完整对象的本地仓库。运行过程使用本地档案和已安装依赖。

原 `failure_state.bin` 内含 `Case` 与闭包，原有 `capture`、`replay` 和 `prepare-fixture` 属于捕获与提取诊断。复核该二进制文件应使用与原捕获一致的源码和环境。

## 当前模型回归

从仓库根目录执行 [当前回归测试](../../test_review_p1_voltage_consistency.jl)。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. test/test_review_p1_voltage_consistency.jl regression
```

当前回归通过工作树的 Jellyroll/SPMe 入口构造均匀（`uniform`）、负极颗粒内部扰动（`heterogeneous`）和带温度与浓度梯度（`gradient`）三类状态。每类分别采用颗粒力学模式 `full` 和 `none`，共六个固定状态，均在初始时刻检验分流电流闭合、局部端压、零流电压和颗粒应力电压关系。

在 `uniform_full` 和 `gradient_full` 的首支路，另用有量纲材料参数独立计算开路电位、反应过电位、电解液浓差、欧姆压降及颗粒应力电压，并将总电压以伏特与模型结果比较。

默认指标文件为 `output/test_review_p1_voltage_consistency/regression_metrics.toml`，包含六个状态的诊断及两组首支路的有量纲分项。历史入口将其指标写在自己的临时目录内，冻结文件 `state.jls` 供历史入口使用。
