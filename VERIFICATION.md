# Verification Report — ARR-2026-2FKPJ10YES8A0TWE (v2)

- **Lean 4 Toolchain:** `leanprover/lean4:v4.36.0` (standalone zero-Mathlib, imports `Init.Grind.Ring` and `Init.Grind.Ordered` only)
- **Compiler Flags:** `-DwarningAsError=true` (0 errors, 0 warnings, 0 `sorry`, 0 `native_decide`)
- **Axiom Audit (`lean/AuditAxioms.lean`):** All 36 audited headline theorems depend strictly on subsets of `[propext, Classical.choice, Quot.sound]`, with 0 `sorryAx`, 0 `Lean.ofReduceBool`, and 0 `Lean.trustCompiler`.
- **Exact Zero-Float Python/SymPy Suite:** `src/ast_zero_float_audit.py` confirms 0 float literals and 0 float imports across `src/exact_verify.py` and `tests/test_su2_haar_exact.py`; `pytest -W error -v` passes 10/10 tests and regenerates `data/exact_certificates.json`.
- **PDF Presentation & Hygiene Gate:** `paper.pdf` (A4, 0 legacy archive tokens, >= 10 canonical `airr.science` links, bold vertical Page-1 left-margin `AIRR.SCIENCE` stamp) passes `check_pdf_presentation.py` with 0 errors.
