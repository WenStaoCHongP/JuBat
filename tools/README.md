# 工具入口维护

现有 `verify_coupling_time75.py` 接受显式reference与candidate，是当前文字/CSV/TOML比较入口；`validate_cycling_csv_outputs.py` 从它的同一PATTERNS读取指标，并保留原CSV schema检查。

2026-10-26退役8个绑定旧HEAD、旧输出或固定白名单的历史wrapper；[三来源原件与完整映射](<D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/validation/script_cleanup_20261026/README.md>)已保留。历史重放须恢复对应checkout、基线与输出，不重写formal75含义。其余工具保留，名称含历史编号不自动判为过时。
