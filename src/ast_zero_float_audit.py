"""AST zero-float audit for exact verification modules and tests.

Verifies that neither `src/exact_verify.py` nor `tests/test_su2_haar_exact.py`
contains any floating-point literals, float() coercions, or numeric-approximation
library imports (math, cmath, numpy, scipy, mpmath, decimal).
"""
from __future__ import annotations

import ast
import pathlib
import sys

FORBIDDEN_IMPORTS = {"math", "cmath", "numpy", "scipy", "mpmath", "decimal"}
FORBIDDEN_CALLS = {"float", "evalf", "N"}
EXEMPT_FILES = {"ast_zero_float_audit.py"}


def audit_file(path: pathlib.Path) -> list[str]:
    source = path.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(path))
    errors: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            errors.append(f"{path}:{node.lineno}: float literal {node.value!r}")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    errors.append(f"{path}:{node.lineno}: forbidden import '{alias.name}'")
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            if mod in FORBIDDEN_IMPORTS:
                errors.append(f"{path}:{node.lineno}: forbidden from-import '{node.module}'")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                errors.append(f"{path}:{node.lineno}: forbidden call '{node.func.id}()'")
            elif isinstance(node.func, ast.Attribute) and node.func.attr in FORBIDDEN_CALLS:
                errors.append(f"{path}:{node.lineno}: forbidden method call '.{node.func.attr}()'")
    return errors


def main() -> int:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    targets: list[pathlib.Path] = []
    for folder in ("src", "tests"):
        d = repo_root / folder
        if d.is_dir():
            for py in sorted(d.glob("*.py")):
                if py.name not in EXEMPT_FILES:
                    targets.append(py)
    if not targets:
        print("AST ZERO-FLOAT AUDIT FAILED: no target files found", file=sys.stderr)
        return 1

    all_errors: list[str] = []
    for t in targets:
        all_errors.extend(audit_file(t))

    if all_errors:
        for e in all_errors:
            print(f"FAIL: {e}", file=sys.stderr)
        return 1

    print(
        f"AST ZERO-FLOAT AUDIT PASSED ({len(targets)} files: "
        f"{', '.join(t.name for t in targets)})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
