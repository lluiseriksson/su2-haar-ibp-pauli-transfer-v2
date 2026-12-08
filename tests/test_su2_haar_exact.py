"""Zero-float pytest suite for ARR-2026-2FKPJ10YES8A0TWE (v2)."""
from __future__ import annotations

from fractions import Fraction
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import exact_verify as ev  # noqa: E402


def test_su2_parametrization_and_fierz_identities() -> None:
    res = ev.verify_su2_and_fierz()
    assert res["casimir_fundamental"] == "-3/4"
    assert res["fierz_split_coeffs"] == ["-1/2", "1/4"]
    assert res["fierz_merge_coeffs"] == ["-1/2", "1/4"]


def test_pauli_subgroups_global_ode_and_non_subgroup_defect() -> None:
    res = ev.verify_subgroups_and_non_subgroup_counterexample()
    assert res["subgroup_law_verified"] is True
    assert res["global_ode_verified"] is True
    assert res["non_subgroup_samples"]["0"]["phi_prime"] == "1"
    assert res["non_subgroup_samples"]["1/2"]["phi_prime"] == "2"
    assert res["non_subgroup_samples"]["1/2"]["autonomous_defect_factor"] == "1"
    assert res["non_subgroup_samples"]["1"]["autonomous_defect_factor"] == "2"


def test_left_right_vector_fields_commutators_and_casimir() -> None:
    res = ev.verify_vector_fields_and_casimir()
    assert res["tangency_all_6"] is True
    assert res["commuting_LR_pairs"] == 9
    evs = res["casimir_chebyshev_eigenvalues"]
    assert evs["n=0 (j=0)"] == "0"
    assert evs["n=1 (j=1/2)"] == "-3/4"
    assert evs["n=2 (j=1)"] == "-2"
    assert evs["n=3 (j=3/2)"] == "-15/4"
    assert evs["n=4 (j=2)"] == "-6"
    assert evs["n=10 (j=5)"] == "-30"


def test_universal_s3_haar_moments_and_monomial_annihilation() -> None:
    res = ev.verify_polynomial_haar_and_witnesses()
    assert res["checked_monomials_deg_le_6"] == 210
    assert res["moments"]["1"] == "1"
    assert res["moments"]["x0^2"] == "1/4"
    assert res["moments"]["x0^4"] == "1/8"
    assert res["moments"]["x0^2 x1^2"] == "1/24"
    assert res["moments"]["x0^6"] == "5/64"


def test_peter_weyl_chebyshev_orthogonality() -> None:
    for m in range(7):
        for n in range(7):
            val = ev.haar_poly_exact(ev.sp.chebyshevu(m, ev.x0) * ev.sp.chebyshevu(n, ev.x0))
            assert val == (Fraction(1) if m == n else Fraction(0))


def test_non_commuting_order_sensitivity_witness() -> None:
    res = ev.verify_polynomial_haar_and_witnesses()["order_sensitivity_witness"]
    assert res["I_rho_X1_X2_f"] == "1/48"
    assert res["I_rho_X2_X1_f"] == "-1/48"
    assert res["commutator_gap"] == "1/24"


def test_all_four_side_two_generator_transfers() -> None:
    pairs = ev.verify_polynomial_haar_and_witnesses()["all_four_side_transfers"]
    assert set(pairs.keys()) == {"L1_L2", "L1_R2", "R1_L2", "R1_R2"}


def test_two_edge_figure_eight_crossing_transfer_witness() -> None:
    w = ev.verify_polynomial_haar_and_witnesses()["two_edge_crossing_witness"]
    assert w["axis_contributions"] == ["-1/16", "-1/16", "-1/16"]
    assert w["I_rho_TrU1TrU2"] == "2/3"
    assert w["I_rho_TrU1U2"] == "7/12"
    assert w["transfer_value"] == "-3/16"


def test_degree_d_sup_norm_majorants_on_rational_sphere_points() -> None:
    # Exact rational points on S^3 via Pythagorean quadruples:
    # (1,0,0,0), (1/2,1/2,1/2,1/2), (2/3,2/3,1/3,0), (6/7,3/7,2/7,0)
    pts = [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3), Fraction(0)),
        (Fraction(6, 7), Fraction(3, 7), Fraction(2, 7), Fraction(0)),
    ]
    for pt in pts:
        assert sum(c * c for c in pt) == Fraction(1)
        subs = {ev.x0: ev.sp.Rational(pt[0].numerator, pt[0].denominator),
                ev.x1: ev.sp.Rational(pt[1].numerator, pt[1].denominator),
                ev.x2: ev.sp.Rational(pt[2].numerator, pt[2].denominator),
                ev.x3: ev.sp.Rational(pt[3].numerator, pt[3].denominator)}
        for a, b, c, d in [(1, 0, 0, 0), (2, 0, 0, 0), (1, 1, 0, 0), (2, 1, 1, 0), (3, 1, 1, 1)]:
            deg = a + b + c + d
            mono = ev.x0**a * ev.x1**b * ev.x2**c * ev.x3**d
            for coeffs in ev.XL_COEFFS + ev.XR_COEFFS:
                val = ev.apply_vf(coeffs, mono).subs(subs)
                rat = sp_to_frac(val)
                assert abs(rat) <= Fraction(deg, 2)


def sp_to_frac(val) -> Fraction:
    r = ev.sp.Rational(val)
    return Fraction(int(r.p), int(r.q))


def test_full_certificate_bundle_consistency() -> None:
    certs = ev.run_all()
    assert certs["record_id"] == "ARR-2026-2FKPJ10YES8A0TWE"
    assert certs["version"] == "v2"
