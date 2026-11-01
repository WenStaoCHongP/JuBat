# P1-V01分流电压一致性：纯数据冻结态

此fixture是Julia1.11.2的Serializer数据，只包含初态、真实失败接受态、实际分流消费事件、评价／候选时刻及来源字符串；不包含Case、函数闭包或源码副本。它是必要的局部回归输入，不是科学基线重冻结，也不是完整循环验收。

- 文件：state.jls；大小：728139字节；SHA256：14b45ad178102ea21c3caa2093cbd365971bc6799291e43a08cab58f29ef7f5f。
- 来源：2026-10-23的output/test_review_p1_voltage_consistency/failure_state.bin；原件SHA256：d8bc1a2d002240ae726d4112df3e767012801618b6c097ea58fb57b894a2ac7e。原件保持，纯数据从其解码提取，未重新求解或修改y／实际Vc／I_e。
- 源码：HEAD0818e08加T01a/T03a候选；捕获时Parallelsolution SHA为d7a677efbe325c559bb641c6d5496fedc797962b7d5a84c26925770f5aa82687，尚未补颗粒应力C1项。完整身份在同任务source_capture3_before/after.json。
- 真实配置：nθ40，841热单元／882节点，SPMe化学块48、全态41250；5A、SOC0.65、tab冷却、mechanicalmodel=full、CZM关闭；首放电目标0.01s、dt=[0.01,0.01]s、原auto/update/Crank-Nicolson。
- 失败点：trial2，接受态t=3.6e-5s，评价／候选端点t=0.01s；原局部电压残差6.87549288613809e-8。旧None比较精确值保存在实际消费事件，不另造数值参照。

恢复时须同时保留[test_review_p1_voltage_consistency.jl](../../test_review_p1_voltage_consistency.jl)、本state.jls及本说明。按仓库现行Project/Manifest、Julia1.11.2、单线程和原源码运行，缺fixture直接失败，不自动重建历史态。普通回归命令从仓库执行：

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:GKSwstype='100'
julia -t1 --startup-file=no --project=. test/test_review_p1_voltage_consistency.jl regression
```

regression明确重建相同真实材料／网格，在ChooseCell后、SetCase前用compute_cs0_from_soc(p,0.65)配置两极cs0，再消费保存的原始y／分流事件。uniform正例使用保存初态；异质正例只对branch1负极颗粒内部加1e-6×(1−(r/r_s)²)，表面浓度、电解液、T及真实几何权重不变，且浓度有限并在(0,1)。这个受控夹具改变该支路库存，不是循环推进；full／none用完全相同输入比较应力偏移、电流守恒及方向，不能把它当质量守恒算法。

脚本的capture/replay/prepare-fixture属于修前诊断／一次提取入口；不是当前候选的正常验收命令。正常回归不读原含Case闭包bin，不依赖它跨会话加载。原失败bin及夹具准备错误日志保留在任务输出，不冒充物理红灯或局部回归通过。
