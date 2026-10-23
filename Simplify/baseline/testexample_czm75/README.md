# 75真实时间层与接受态：60秒正式基线

用户于2026-10-23明确授权新建75独立基线。仅复用已完成唯一成功运行，未重跑物理；旧73、72半循环与全部历史差异保留。本目录为后续适用的75版60s文字门，不等于完整物理验收。

入口 `example/testexample.jl`，Julia1.11.2、`-t1 --startup-file=no --project=.`、OPENBLAS_NUM_THREADS=1、GKSwstype=100，nθ20、60s、多SPMe/二维热、原mix/basic、geo/J2 ON。配置/容差/预算及材料沿保存入口和源码原件；不生图、不调用couple_example。

冻结[metrics.toml](metrics.toml)原21项，包括20记录时刻、17结果/3网格/退出码的既有字段定义，耗时不参与。成功[run.log](run.log)及[退出码](exit_code.txt)保持已完成运行原字节。

原始[与73比较](comparison_to_73.json)仍为20/21、refrozen=false：只有time_steps 19→20，原因是保留真实t0初态列并将36µs BE计为独立物理接受步。用户后续批准新75冻结，不回写原比较，也不声称原对照21/21。[旧73基线](../testexample_czm73/README.md)保持全部原字节；74父候选此前与它21/21，是适用父证据。

源为ce6ae09255fd3fe03a2490c6c9094ae1db9541c8加75六源码候选。运行前source_before记录及运行后身份核验在本目录；[源码清单](source_manifest.tsv)所列实际60s依赖和入口均从未变当前字节复制，并与运行前hash精确核对。副本是运行后相等性证明，不冒称运行前副本。source_before还记录当时未消费的旧halfcycle runner hash；该证据入口后来仅新增metadata-only选项，60s所需全部src/参数/依赖/入口未变。工作区完整diff仅保留docs/validation/task75/candidate_final.diff，不导出外部。

[冻结授权](freeze_authorization.json)、[工件清单](artifact_manifest.csv)、[冻结校验receipt](freeze_receipt.json)记录复制一致、旧基线及AGENTS未变；数据原运行位于output/test_coupling_time75/20261023_final。审批最初拒绝外部源码副本导出，使用metadata-only安全证据路径；本目录源码副本位于用户本地工作区内。
