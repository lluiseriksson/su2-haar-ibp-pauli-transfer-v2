# Machine-Checked Haar Integration by Parts on Finite SU(2) Edge Spaces (v2)

**AIRR.SCIENCE Record:** [`ARR-2026-2FKPJ10YES8A0TWE`](https://airr.science/papers/ARR-2026-2FKPJ10YES8A0TWE/) (Version 2)  
**Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden; `editor@airr.science`)  
**License:** MIT (code) · CC-BY-4.0 (manuscript) · CC0-1.0 (metadata & certificates)

## Overview

This repository is the self-contained verification and manuscript archive for Version 2 of `ARR-2026-2FKPJ10YES8A0TWE`:
*"Machine-Checked Haar Integration by Parts on Finite SU(2) Edge Spaces: One-Parameter Pauli Subgroups, Exact Polynomial Haar Algebra, Casimir Spectrum, and Ordered Two-Generator Transfer."*

It provides:
1. **Standalone Zero-Mathlib Lean 4.36.0 Formalization** (`lean/SU2HaarIBP.lean` + `lean/AuditAxioms.lean`):
   36 audited headline theorems across 6 layers (importing only `Init.Grind.Ring` and `Init.Grind.Ordered`), compiled with `-DwarningAsError=true`, 0 `sorry`, 0 `admit`, 0 `native_decide`, all strictly within `[propext, Classical.choice, Quot.sound]`.
2. **AST-Audited Zero-Float Exact Python/SymPy Suite** (`src/ast_zero_float_audit.py`, `src/exact_verify.py`, `tests/test_su2_haar_exact.py`):
   Exact `fractions.Fraction` / `sympy.Rational` verification of all algebraic identities, 210 coordinate monomials of total degree <= 6, Chebyshev Casimir eigenvalues through `n = 10` (`j = 5`), Peter--Weyl orthogonality through `n = 6`, degree-`d` sup-norm majorants on exact rational `S^3` points, non-subgroup `(1 + 2t)` reparametrization defect, non-commuting order-sensitivity witness (`±1/48`, gap `1/24`), and concrete 2-edge figure-eight crossing transfer (`-3/16`), exporting `data/exact_certificates.json`.
3. **Canonical Stamped PDF & LaTeX Source** (`paper.pdf`, `paper.tex`, `references.bib`, `figures/`).

## Reproducibility

```bash
# 1. Standalone Zero-Mathlib Lean 4.36.0 build & axiom audit
cd lean
lean -DwarningAsError=true -o SU2HaarIBP.olean SU2HaarIBP.lean
LEAN_PATH=. lean -DwarningAsError=true AuditAxioms.lean > audit_axioms.log
! grep -E "sorryAx|Lean\.ofReduceBool|Lean\.trustCompiler" audit_axioms.log
cd ..

# 2. AST zero-float audit, exact rational verification, and pytest
python src/ast_zero_float_audit.py
python src/exact_verify.py
pytest -W error -v
```

## Canonical AIRR.SCIENCE Companion Records

- Record page: <https://airr.science/papers/ARR-2026-2FKPJ10YES8A0TWE/>
- Weyl integration & Migdal invariance: <https://airr.science/papers/ARR-2026-1DNF7Z9F579X8SQA/>
- Positive-area SU(2) heat kernel: <https://airr.science/papers/ARR-2026-4H8JZ663XA9XCBMN/>
- Finite-SU(2) trace--skein closure: <https://airr.science/papers/ARR-2026-7C7E7PRA1Y8MNAWK/>
- Extended gauge invariance at an SU(2) crossing: <https://airr.science/papers/ARR-2026-0JTZHGRV1C8G98TM/>
