# 测试入口维护

2026-10-26：geo C1测试合入 `test_czm_j2_integration.jl`，共保留原小变形极限与geo=false两次一致性的3个断言，复用同一夹具。整套J2测试有历史49通过/1失败记录，本次未重跑整套，不能据此判断当前整套结果；本次只执行合并相关两testset。

测试是否保留取决于当前接口与回归合同；历史编号和一次使用记录不能单独证明测试已过时。其他测试、fixture与诊断未作清理。

[本次原件与映射](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/README.md>)。
