import SU2HaarIBP

/-!
# Axiom Audit for `SU2HaarIBP` (ARR-2026-2FKPJ10YES8A0TWE v2)

Prints `#print axioms` for every main theorem across all 6 layers (36 audited theorems).
CI enforces zero `sorryAx`, zero `Lean.ofReduceBool`, and zero `Lean.trustCompiler`.
-/

-- Layer 1: Abstract Bilinear IBP and Non-Commuting Two-Generator Transfer (5)
#print axioms SU2HaarIBP.abstract_ibp_skew
#print axioms SU2HaarIBP.abstract_two_gen_transfer
#print axioms SU2HaarIBP.abstract_commutator_transfer_defect
#print axioms SU2HaarIBP.abstract_sum_two_gen_transfer
#print axioms SU2HaarIBP.abstract_laplacian_self_adjoint_and_dirichlet

-- Layer 2: Concrete SU(2) Matrix Algebra, Pauli Brackets, and Fierz Laws (7)
#print axioms SU2HaarIBP.su2_param_unitary_and_det
#print axioms SU2HaarIBP.su2_mul_hom_and_norm_mul
#print axioms SU2HaarIBP.pauli_lie_brackets
#print axioms SU2HaarIBP.pauli_casimir_matrix
#print axioms SU2HaarIBP.fierz_splitting_identity
#print axioms SU2HaarIBP.fierz_merging_identity
#print axioms SU2HaarIBP.fierz_single_trace_casimir

-- Layer 3: One-Parameter Pauli Subgroups, Global ODE, and Non-Subgroup Defect (5)
#print axioms SU2HaarIBP.pauli_curves_in_su2_and_identity
#print axioms SU2HaarIBP.pauli_curves_subgroup_law
#print axioms SU2HaarIBP.pauli_curves_global_ode
#print axioms SU2HaarIBP.pauli_curves_tangent_at_zero
#print axioms SU2HaarIBP.non_subgroup_reparam_defect

-- Layer 4: Left/Right Vector Fields, Lie Brackets, Casimir, and Chebyshev Spectrum (7)
#print axioms SU2HaarIBP.left_right_vf_tangent_s3
#print axioms SU2HaarIBP.left_vf_lie_brackets
#print axioms SU2HaarIBP.right_vf_lie_brackets
#print axioms SU2HaarIBP.left_right_vf_commute
#print axioms SU2HaarIBP.casimir_left_eq_right_eq_spherical
#print axioms SU2HaarIBP.casimir_class_function_ode
#print axioms SU2HaarIBP.chebyshev_character_eigenvalue_all_n

-- Layer 5: Universal Exact S^3 Polynomial Haar Functional & Universal IBP (6)
#print axioms SU2HaarIBP.haar_mono_normalization
#print axioms SU2HaarIBP.haar_mono_rotation_zero
#print axioms SU2HaarIBP.haar_mono_XL_zero
#print axioms SU2HaarIBP.haar_mono_XR_zero
#print axioms SU2HaarIBP.haar_poly_ibp_all_sides
#print axioms SU2HaarIBP.haar_poly_two_gen_transfer_all_sides

-- Layer 6: Concrete SU(2)^E Majorants, Witnesses, Orthogonality, and 2-Edge Transfer (6)
#print axioms SU2HaarIBP.monomial_degree_d_majorant
#print axioms SU2HaarIBP.order_sensitivity_witness_exact
#print axioms SU2HaarIBP.chebyshev_peter_weyl_orthogonality
#print axioms SU2HaarIBP.two_edge_mixed_fierz_merging
#print axioms SU2HaarIBP.two_edge_mixed_fierz_splitting_and_LR
#print axioms SU2HaarIBP.two_edge_crossing_transfer_witness
