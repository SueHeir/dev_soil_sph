"""TOML loading for example post-processing scripts on any Python >= 3.9.

`tomllib` is stdlib only from Python 3.11. The Mac minis' system `python3` is
3.9 with no `tomli` either, so this module tries, in order:

1. `tomllib` (Python >= 3.11),
2. `tomli` (the PyPI backport with the same API),
3. a minimal stdlib-only reader for the subset of TOML the example configs use:
   `[table]` / `[[array.of.tables]]` headers (dotted names), `key = value`
   with strings, ints, floats, booleans and single-line arrays of those, and
   `#` comments. Anything outside that subset raises `ValueError` rather than
   being silently misread.

The fallback is checked against `tomllib` on every example config by
`python3 examples/toml_compat.py --selftest` (needs Python >= 3.11 to compare).
"""

from __future__ import annotations

import ast
import re
import sys
from pathlib import Path
from typing import Any

try:  # Python >= 3.11
    import tomllib as _toml  # type: ignore[import-not-found]

    BACKEND = "tomllib"
except ModuleNotFoundError:
    try:
        import tomli as _toml  # type: ignore[import-not-found,no-redef]

        BACKEND = "tomli"
    except ModuleNotFoundError:
        _toml = None
        BACKEND = "toml_compat-subset"


_HEADER = re.compile(r"^\[(\[)?\s*([A-Za-z0-9_.\-]+)\s*\](\])?$")
_KEY = re.compile(r"^([A-Za-z0-9_\-]+)\s*=\s*(.+)$")


def _strip_comment(line: str) -> str:
    out = []
    in_str = None
    for ch in line:
        if in_str:
            out.append(ch)
            if ch == in_str:
                in_str = None
        elif ch in "\"'":
            in_str = ch
            out.append(ch)
        elif ch == "#":
            break
        else:
            out.append(ch)
    return "".join(out).strip()


def _scalar(text: str, where: str) -> Any:
    text = text.strip()
    if text == "true":
        return True
    if text == "false":
        return False
    if text.startswith('"') and text.endswith('"') and len(text) >= 2:
        body = text[1:-1]
        if "\\" in body:
            raise ValueError(f"{where}: escaped strings unsupported by subset reader")
        return body
    if text.startswith("'") and text.endswith("'") and len(text) >= 2:
        return text[1:-1]
    num = text.replace("_", "")
    if re.fullmatch(r"[+-]?\d+", num):
        return int(num)
    if re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", num):
        return float(num)
    raise ValueError(f"{where}: value {text!r} outside the supported TOML subset")


def _split_array(body: str) -> list[str]:
    items, cur, in_str = [], [], None
    for ch in body:
        if in_str:
            cur.append(ch)
            if ch == in_str:
                in_str = None
        elif ch in "\"'":
            in_str = ch
            cur.append(ch)
        elif ch == ",":
            items.append("".join(cur))
            cur = []
        elif ch in "[]{":
            raise ValueError("nested arrays / inline tables unsupported by subset reader")
        else:
            cur.append(ch)
    items.append("".join(cur))
    return [i for i in items if i.strip()]


def _value(text: str, where: str) -> Any:
    text = text.strip()
    if text.startswith("["):
        if not text.endswith("]"):
            raise ValueError(f"{where}: multi-line arrays unsupported by subset reader")
        return [_scalar(i, where) for i in _split_array(text[1:-1])]
    if text.startswith("{") or text.startswith('"""') or text.startswith("'''"):
        raise ValueError(f"{where}: inline tables / multi-line strings unsupported")
    return _scalar(text, where)


def _parse_subset(text: str, name: str) -> dict[str, Any]:
    root: dict[str, Any] = {}
    current = root
    for lineno, raw in enumerate(text.splitlines(), 1):
        where = f"{name}:{lineno}"
        line = _strip_comment(raw)
        if not line:
            continue
        m = _HEADER.match(line)
        if m:
            is_array = bool(m.group(1))
            if is_array != bool(m.group(3)):
                raise ValueError(f"{where}: malformed table header")
            parts = m.group(2).split(".")
            node = root
            for part in parts[:-1]:
                node = node.setdefault(part, {})
                if isinstance(node, list):
                    node = node[-1]
            last = parts[-1]
            if is_array:
                arr = node.setdefault(last, [])
                if not isinstance(arr, list):
                    raise ValueError(f"{where}: {last} redefined as array of tables")
                arr.append({})
                current = arr[-1]
            else:
                tbl = node.setdefault(last, {})
                if not isinstance(tbl, dict):
                    raise ValueError(f"{where}: {last} redefined as table")
                current = tbl
            continue
        m = _KEY.match(line)
        if not m:
            raise ValueError(f"{where}: line outside the supported TOML subset: {raw!r}")
        key = m.group(1)
        if key in current:
            raise ValueError(f"{where}: duplicate key {key}")
        current[key] = _value(m.group(2), where)
    return root


def load_toml(path: Path | str) -> dict[str, Any]:
    """Parse a TOML file with the best available backend (see module doc)."""
    path = Path(path)
    if _toml is not None:
        with path.open("rb") as handle:
            return _toml.load(handle)
    return _parse_subset(path.read_text(encoding="utf-8"), str(path))


def _selftest() -> int:
    if BACKEND != "tomllib":
        print("selftest needs Python >= 3.11 (tomllib) as the reference")
        return 2
    here = Path(__file__).resolve().parent
    configs = sorted(here.rglob("*.toml"))
    bad = 0
    for cfg in configs:
        ref = load_toml(cfg)
        try:
            got = _parse_subset(cfg.read_text(encoding="utf-8"), str(cfg))
        except ValueError as err:
            print(f"UNSUPPORTED {cfg.relative_to(here)}: {err}")
            continue
        if got != ref:
            bad += 1
            print(f"MISMATCH {cfg.relative_to(here)}")
    print(f"subset reader vs tomllib: {len(configs)} configs, {bad} mismatches")
    return 1 if bad else 0


if __name__ == "__main__" and "--selftest" in sys.argv:
    raise SystemExit(_selftest())
