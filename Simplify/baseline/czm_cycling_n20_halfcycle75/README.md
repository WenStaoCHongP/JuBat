# 75真实时间层与接受态：Case2放电–静置正式基线

> 2026-11-02 源码副本清理：原 `source_snapshot/` 现存72份文件已确认与提交 `3006e0821e74b1d1340388ff0e980fa10bf3218e` 中本目录同名归档路径逐字节一致，按用户要求删除本地冗余副本。需要时用 `git show 3006e08:Simplify/baseline/czm_cycling_n20_halfcycle75/source_snapshot/<path>` 读取旧源码，不用当前生产src替代。原manifest/artifact_manifest/receipt仍为冻结时历史记录，`snapshot_path` 指固定Git中的归档路径，非现存磁盘路径。artifact_manifest历史上含73个snapshot记录、本地此次只删除72文件，该已有差异未改写。日志、指标、原始身份、授权及比较不变，未重跑半循环。

用户于2026-10-23明确授权新建75独立基线。仅复用已完成唯一成功半循环，不重跑物理、不进入充电/rest2。旧72半循环、73精确等价记录和所有差异保留；本目录用于相同配置的75后续回归，不等于完整循环或全部物理验收。

Case2原共享setup：nθ20、SOC0.65、初温/环境298.15K、5A放电1800s→零电流静置600s；dt_cycle[1,10]s、CN/auto；gp_basic、mix、黏性ON、τ5s、update_interval1、tol1e-3、max_iter100、load_steps10；强度×0.085、刚度×0.1、Gc×2。geo/J2/area_loss/continuous_feedback/winding_prestress OFF。原边界不变；[实际配置](configuration.txt)及[运行元数据](run_metadata.toml)为准。

Julia1.11.2、`-t1 --startup-file=no --project=.`、OPENBLAS_NUM_THREADS=1、GKSwstype=100；实际命令：`example/check_czm_n20_halfcycle.jl 20261023_task75_final --source-metadata-only`。入口仅证据模式CLI改变，科学build/求解循环/统计原样。外部原件仅保存hash/配置/数值/日志，不保存源码diff或父脚本；源码现在从上述固定Git归档的source_snapshot读取，完整diff历史上只留工作区docs/validation/task75。

[metrics.toml](metrics.toml)、[phase_summary.csv](phase_summary.csv)、两份GP CSV及界面统计保持保存数据原字节。两阶段均time_limit，实际全局0–1800–2400s、退出0；初态GP历史缺席如实保存，应力未求解初列NaN保存在raw PhaseResult。当前放电/静置记录数211/97，真实机械数210/96；每阶段第一接受区间36µs，全部快照端点与时间历史逐位相等；静置首列应力精确继承放电末列，见[saved_time_stress_contracts.toml](saved_time_stress_contracts.toml)。静置末单元Dmax=0.317507803018804，GP Dmax=0.635015606037608，Dvmax=0.6267632905604835；PE_PCC10损伤单元/10GP、NE_NCC0，fractured均0。首次记录非零损伤2011.000036s，不是精确连续起裂时刻。

原旧正式[72基线](../czm_cycling_n20_halfcycle/README.md)仍保留；73 final与它全部科学/GP指标精确相等，74不改gp_basic路由，可作适用父证据，本次没有新跑ce6父版。原始比较保持：metrics 77/114叶、phase_summary 7/21字段、GP放电7/10字段和静置4/10字段相同，所有不同保存在comparison JSON，不把小差异称为原门通过。用户批准的是已审核75合同的新独立冻结，不改旧指标。新增BE/时钟/成功应力来源有直接保存证据；没有声称把所有浮点数值变化的唯一机制做过额外数值隔离。

raw configuration/accepted/PhaseResult/snapshots二进制保留在output/check_czm_n20_halfcycle/20261023_task75_final，以[artifact_manifest.csv](artifact_manifest.csv)锁定，不复制大型二进制。旧Serialization不迁移；新保存结果由运行同版源码注册闭包读回生成统计，没有调用求解器。源为ce6ae09加75六源码与证据CLI，运行前后身份相同；[source_manifest.tsv](source_manifest.tsv)锁定当时副本及其固定Git归档，并匹配实际run清单。

[冻结授权](freeze_authorization.json)及[receipt](freeze_receipt.json)记录2026-10-23人类授权、无物理重跑、复制后精确相等、旧72/73与AGENTS原字节不变。完整范围/变化归因仍见output/test_coupling_time75/implementation_report.md；J2原49/1既有失败不被此基线解决。
