"""Extract every explicit throw site in src/ for documentation.

Scans all .jl files under src/, locates `error(`, `throw(` and `@assert`
sites outside comments/strings, captures the full statement (multi-line
paren balance), the nearest enclosing function header, and surrounding
context lines.  Emits sites.json (structured) plus draft.md (per-file
blocks for manual trigger-condition annotation).  Read-only w.r.t. src/.

Usage: python tools/extract_error_index.py
Output: output/extract_error_index/{sites.json,draft.md,summary.txt}
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
OUT = ROOT / "output" / "extract_error_index"

THROW_RE = re.compile(r"(?<![\w.!?])throw\(")
ERROR_RE = re.compile(r"(?<![\w.!])error\(")
ASSERT_RE = re.compile(r"(?<![\w.])@assert\b")
EXC_TYPES = (
    "DomainError",
    "ArgumentError",
    "DimensionMismatch",
    "ErrorException",
    "InexactError",
    "KeyError",
    "TypeError",
    "MethodError",
    "StateError",
    "BoundsError",
    "LoadError",
    "InitError",
)

# Headers that open a named scope whose `end` we must respect while walking up.
FUNC_HEADER_RE = re.compile(
    r"^\s*(?:@[\w.]+\s+)*function\s+([A-Za-z_\u4e00-\u9fff][\w!\u4e00-\u9fff.]*)"
)
SHORT_FUNC_RE = re.compile(
    r"^\s*([A-Za-z_\u4e00-\u9fff][\w!\u4e00-\u9fff.]*)\s*\([^()]*\)\s*(?:::[\w{}.\s]+)?=(?!=)"
)
BLOCK_OPEN_RE = re.compile(
    r"^\s*(?:@[\w.]+\s+)*(?:function|module|struct|mutable\s+struct|macro|begin|let|quote|if|for|while|try|do)\b"
)


def strip_line(line: str) -> str:
    """Remove comments and string literals so pattern matching cannot hit them.

    Handles triple-quoted strings crudely by tracking a persistent state flag
    for \"\"\" blocks; single-line strings are blanked segment by segment.
    """
    global in_triple_quote
    text = line
    if in_triple_quote:
        idx = text.find('"""')
        if idx == -1:
            return ""
        in_triple_quote = False
        text = text[idx + 3 :]
    out = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if text.startswith('"""', i):
            global_open = text.find('"""', i + 3)
            if global_open == -1:
                in_triple_quote = True
                break
            i = global_open + 3
            out.append(" ")
            continue
        if ch == '"':
            j = i + 1
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text[j] == '"':
                    break
                j += 1
            out.append('""')
            i = j + 1
            continue
        if ch == "#":
            break
        out.append(ch)
        i += 1
    return "".join(out)


in_triple_quote = False


def find_matches(stripped: str):
    """Yield (col, kind) for each throw site on a stripped line."""
    sites = []
    for m in THROW_RE.finditer(stripped):
        sites.append((m.start(), "throw"))
    for m in ERROR_RE.finditer(stripped):
        sites.append((m.start(), "error"))
    for m in ASSERT_RE.finditer(stripped):
        sites.append((m.start(), "assert"))
    sites.sort()
    return sites


def full_statement(lines: list[str], stripped: list[str], ln: int, col: int) -> str:
    """Return the complete statement text starting at lines[ln][col:].

    Consumes until parentheses balance (or the statement clearly ends),
    joining continuation lines with a single space.
    """
    parts = []
    depth = 0
    started = False
    i = ln
    j = col
    while i < len(lines):
        raw = lines[i][j:]
        parts.append(raw.strip())
        for ch in raw:
            if ch == "(":
                depth += 1
                started = True
            elif ch == ")":
                depth -= 1
        j = 0
        i += 1
        if depth <= 0 and started:
            break
        if depth <= 0 and not started and raw.strip():
            break
    text = " ".join(p for p in parts if p)
    return re.sub(r"\s+", " ", text).strip()


def enclosing_function(stripped: list[str], ln: int):
    """Nearest function header above line ln, respecting block `end`s.

    Walks upward counting `end` (entering nested blocks) and block openers
    (leaving them); the first `function` header met at negative depth is the
    enclosing scope.  Falls back to the nearest header regardless of depth.
    """
    depth = 0
    fallback = None
    for i in range(ln - 1, -1, -1):
        s = stripped[i]
        if not s.strip():
            continue
        m = FUNC_HEADER_RE.match(s)
        if m:
            if depth <= 0:
                return m.group(1)
            if fallback is None:
                fallback = m.group(1)
        ms = SHORT_FUNC_RE.match(s)
        if ms and depth <= 0:
            return ms.group(1)
        depth += len(re.findall(r"(?<![\w.])end(?![\w.!])", s))
        depth -= sum(
            1 for _ in BLOCK_OPEN_RE.finditer(s)
        )
    return fallback


def exception_kind(stmt: str) -> str:
    for t in EXC_TYPES:
        if re.search(r"(?<![\w.])" + t + r"\s*\(", stmt):
            return t
    return ""


def scan_file(path: Path):
    global in_triple_quote
    in_triple_quote = False
    raw_lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    stripped = [strip_line(l) for l in raw_lines]
    sites = []
    for ln, s in enumerate(stripped):
        for col, kind in find_matches(s):
            stmt = full_statement(raw_lines, stripped, ln, col)
            sites.append(
                {
                    "file": path.relative_to(ROOT).as_posix(),
                    "line": ln + 1,
                    "kind": kind,
                    "exception": exception_kind(stmt) if kind == "throw" else "",
                    "function": enclosing_function(stripped, ln) or "(top-level)",
                    "statement": stmt,
                    "context_above": raw_lines[max(0, ln - 4) : ln],
                    "context_below": raw_lines[ln + 1 : ln + 3],
                }
            )
    return sites


def main() -> int:
    if not SRC.is_dir():
        print(f"missing src dir: {SRC}", file=sys.stderr)
        return 1
    OUT.mkdir(parents=True, exist_ok=True)
    all_sites = []
    for jl in sorted(SRC.rglob("*.jl")):
        all_sites.extend(scan_file(jl))
    (OUT / "sites.json").write_text(
        json.dumps(all_sites, ensure_ascii=False, indent=1), encoding="utf-8"
    )

    by_file = {}
    for s in all_sites:
        by_file.setdefault(s["file"], []).append(s)

    lines = ["# 抛错点提取草稿（供人工注解触发条件）", ""]
    for f in sorted(by_file):
        lines.append(f"## {f} ({len(by_file[f])} sites)")
        lines.append("")
        for s in by_file[f]:
            lines.append(
                f"### L{s['line']} [{s['kind']}"
                + (f"/{s['exception']}" if s["exception"] else "")
                + f"] fn={s['function']}"
            )
            for c in s["context_above"]:
                lines.append(f"  up| {c}")
            lines.append(f"  >>| {s['statement']}")
            for c in s["context_below"]:
                lines.append(f"  dn| {c}")
            lines.append("")
    (OUT / "draft.md").write_text("\n".join(lines), encoding="utf-8")

    summary = [
        f"total sites: {len(all_sites)}",
        f"files with sites: {len(by_file)}",
    ]
    for f in sorted(by_file, key=lambda k: -len(by_file[k])):
        summary.append(f"{len(by_file[f]):4d}  {f}")
    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
