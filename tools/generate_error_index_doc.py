"""Generate the JuBat src error-index markdown document.

Merges sites.json (from extract_error_index.py) with hand-written trigger
annotations (annotations*.py) into one markdown file with a global E-XXX
index and per-file tables.  Fails loudly on missing/extra annotations.

Usage: python tools/generate_error_index_doc.py
Inputs:  output/extract_error_index/{sites.json,annotations*.py}
Output:  output/extract_error_index/jubat-src-error-index.md
"""

from __future__ import annotations

import glob
import importlib.util
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "output" / "extract_error_index"

HEADER_TMPL = """# JuBat src 抛错检查全量索引

日期 {date}。作者：zcode（用户委托）。性质：参考索引文档（登记于讨论区，非多模型讨论问题、非裁决）。

## 目的与范围

对 JuBat `src/` 全部 `.jl` 源码中的显式抛错点建立逐条索引：`error(...)`、`throw(...)`（含 DomainError/ArgumentError/DimensionMismatch 等异常类型）与 `@assert`。共 **{total}** 处，分布于 **{nfiles}** 个文件。每条注明所在函数、报错信息原文与触发条件（何种输入/状态会触发）。

不在索引内：

- 依赖库（LinearAlgebra/SuiteSparse 等）内部抛错；
- `rethrow()` 转发（8 处，见[附注](#附注rethrow-转发与奇异异常回退)）；
- 注释与字符串中的示例文本（提取时已剥离）。

## 源码身份

- 分支 `codex/src-physics-modularization`，HEAD `edfe77f`（2026-11-04）。
- 工作树含 26 个 `src/` 未提交修改文件；本索引按**当前工作树状态**提取，行号为该状态下的行号。后续提交或改动会使行号漂移，索引需重新生成对齐。

## 提取方法

- 提取脚本：JuBat 仓库 `tools/extract_error_index.py`（KB 归档 `raw/repos/jubat/tools/` 同步；正则定位 + 注释/字符串剥离 + 多行语句括号配平 + 就近函数头归属）。
- 触发条件为逐条人工注解，依据每处守卫上下文写成；个别内部闭包的函数归属已人工核实修正。
- 生成脚本：JuBat 仓库 `tools/generate_error_index_doc.py`（KB 同步；本文件由其产出，注解与站点数一致性强制校验）。

## 使用说明

- 索引 `E-001` … `E-{total}`，按文件字母序、行序全局连续编号。
- 表列：索引｜行｜所在函数｜形式｜报错信息（源码原文，含插值占位）｜触发条件（注解）。
- 同一守卫族（如有限性检查）在多处以相同模式出现，触发条件按各处实际变量名描述。
"""

FOOTNOTE = """## 附注：rethrow 转发与奇异异常回退

以下 8 处 `catch`/`rethrow()` 不属于新抛错点，未计入索引：

- `src/CzmSolveArcLength.jl:514,560,597,843,1093,1376`、`src/CzmSolveBasic.jl:92`：线性求解 `A\\rhs` 捕获 `SingularException`/`ZeroPivotException` 后吞掉并返回 `nothing` 走回退分支；其余异常 `rethrow()` 原样上抛。
- `src/CzmSolve.jl:175`：`_solve_czm_step_impl` 的 catch 在按需保存失败快照后 `rethrow()` 转发原始求解异常。

另注意 `src/CzmSolve.jl:172`（{e172}）是“求解失败 + 快照保存又失败”时合并两条错误的显式 error，属于索引内条目。
"""


def load_annotations():
    merged = {}
    for path in sorted(glob.glob(str(WORK / "annotations*.py"))):
        spec = importlib.util.spec_from_file_location(Path(path).stem, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        for k, v in mod.ANNOTATIONS.items():
            if k in merged:
                raise SystemExit(f"duplicate annotation key {k} in {path}")
            merged[k] = v
    return merged


def first_string(stmt: str) -> str:
    """First double-quoted literal in the statement, escapes kept verbatim."""
    m = re.search(r'"(?:[^"\\]|\\.)*"', stmt)
    return m.group(0) if m else ""


def md_escape(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def main() -> int:
    sites = json.loads((WORK / "sites.json").read_text(encoding="utf-8"))
    ann = load_annotations()

    keys = {(s["file"], s["line"]) for s in sites}
    missing = keys - set(ann)
    extra = set(ann) - keys
    if missing:
        raise SystemExit(f"missing annotations for: {sorted(missing)}")
    if extra:
        raise SystemExit(f"orphan annotations for: {sorted(extra)}")

    def fix_fn(s):
        a = ann[(s["file"], s["line"])]
        if "fn" in a:
            return a["fn"]
        if s["file"] == "src/CzmSolveArcLength.jl" and 1666 <= s["line"] <= 1930:
            return "solve_czm_arc_geo_step"
        return s["function"]

    by_file = {}
    for s in sites:
        by_file.setdefault(s["file"], []).append(s)
    for f in by_file:
        by_file[f].sort(key=lambda s: s["line"])

    lines = []
    n = 0
    file_ranges = {}
    for f in sorted(by_file):
        start = n + 1
        for s in by_file[f]:
            n += 1
            s["eid"] = f"E-{n:03d}"
        file_ranges[f] = (start, n)

    date = "2026-11-18"
    head = HEADER_TMPL.format(date=date, total=n, nfiles=len(by_file))
    body = [head, "", "## 总览", "",
            "| 文件 | 站点数 | 索引区间 | 形式分布 |", "|---|---:|---|---|"]
    for f in sorted(by_file):
        grp = by_file[f]
        kinds = {}
        for s in grp:
            k = "assert" if s["kind"] == "assert" else s["kind"]
            kinds[k] = kinds.get(k, 0) + 1
        dist = "、".join(f"{k}×{v}" for k, v in sorted(kinds.items()))
        a, b = file_ranges[f]
        body.append(f"| {f} | {len(grp)} | E-{a:03d}–E-{b:03d} | {dist} |")
    body.append("")

    kind_total = {}
    for s in sites:
        kind_total[s["kind"]] = kind_total.get(s["kind"], 0) + 1
    body.append(f"形式合计：error×{kind_total.get('error', 0)}、"
                f"throw×{kind_total.get('throw', 0)}、@assert×{kind_total.get('assert', 0)}。")
    body.append("")

    for f in sorted(by_file):
        a, b = file_ranges[f]
        body.append(f"## {f}（{len(by_file[f])} 处，E-{a:03d}–E-{b:03d}）")
        body.append("")
        body.append("| 索引 | 行 | 所在函数 | 形式 | 报错信息 | 触发条件 |")
        body.append("|---|---:|---|---|---|---|")
        for s in by_file[f]:
            form = {"error": "error()", "assert": "@assert"}.get(
                s["kind"], f"throw({s['exception'] or '…'})")
            msg = first_string(s["statement"])
            if not msg:
                if s["kind"] == "assert":
                    msg = s["statement"].replace("@assert ", "")
                else:
                    msg = s["statement"]
            trigger = ann[(s["file"], s["line"])]["trigger"].strip()
            fn = fix_fn(s)
            body.append(f"| {s['eid']} | {s['line']} | `{fn}` | {form} |"
                        f" {md_escape(msg)} | {md_escape(trigger)} |")
        body.append("")

    body.append(FOOTNOTE.format(e172=next(
        s["eid"] for s in by_file.get("src/CzmSolve.jl", []) if s["line"] == 172)))

    out = WORK / "jubat-src-error-index.md"
    out.write_text("\n".join(body), encoding="utf-8", newline="\n")
    print(f"wrote {out}: {n} sites, {len(by_file)} files, {len(ann)} annotations")
    return 0


if __name__ == "__main__":
    sys.exit(main())
