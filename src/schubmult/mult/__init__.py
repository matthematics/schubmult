"""
Multiplication algorithms for Schubert polynomials.

This module provides kernels for computing products of Schubert polynomials
in various settings:

- schubmult_py: Ordinary (single) Schubert polynomial multiplication
- schubmult_double: Double Schubert polynomial multiplication
- schubmult_q: Quantum Schubert polynomial multiplication
- schubmult_q_double: Quantum double Schubert polynomial multiplication
- grothmult_double: Double Grothendieck multiplication
- grothmult_q_double: Quantum double Grothendieck multiplication
- grothmult_q: Quantum (single) Grothendieck multiplication
- schubmult_classical_double: Type B/C/D (double) Schubert multiplication via Ikeda–Mihalcea–Naruse polynomials
- schubmult_classical_py: Single type B/C/D Schubert multiplication from Pieri vehicles
- schubmult_classical_q: Fixed-rank B/C/D quantum products via Sage-free Peterson localization
- grothmult_classical: Type B/C/D K-theoretic (single and double Grothendieck) multiplication via Kirillov–Naruse polynomials

Also includes positivity utilities (posify, compute_positive_rep, groth_posify, groth_posify_many) for root-based and FGL representations.
Exports resolve lazily (PEP 562) so that importing one kernel does not load all the others.
"""

_exports = {
    "grothmult_classical": ("classical_groth", "grothmult_classical"),
    "k_stanley_expansion": ("classical_groth", "k_stanley_expansion"),
    "classical_localization": ("classical_double", "classical_localization"),
    "classical_mixed_expansion": ("classical_double", "classical_mixed_expansion"),
    "mixed_to_classical": ("classical_double", "mixed_to_classical"),
    "schubmult_classical_double": ("classical_double", "schubmult_classical_double"),
    "classical_elem_sym_pieri": ("classical_single", "classical_elem_sym_pieri"),
    "classical_theta_pieri": ("classical_single", "classical_theta_pieri"),
    "schubmult_classical_py": ("classical_single", "schubmult_classical_py"),
    "schubmult_classical_q": ("quantum_classical", "schubmult_classical_q"),
    "quantum_classical_structure_constants": ("quantum_classical", "quantum_classical_structure_constants"),
    "stanley_q_expansion": ("classical_double", "stanley_q_expansion"),
    "stanley_d_expansion": ("classical_double", "stanley_d_expansion"),
    "p_product": ("schur_q", "p_product"),
    "q_product": ("schur_q", "q_product"),
    "mult_poly_double": ("double", "mult_poly_double"),
    "schubmult_double": ("double", "schubmult_double"),
    "grothmult_py": ("groth", "grothmult_py"),
    "mult_poly_groth": ("groth", "mult_poly_groth"),
    "grothmult_q": ("groth_quantum", "grothmult_q"),
    "grothmult_q_dict": ("groth_quantum", "grothmult_q_dict"),
    "grothmult_q_pieri": ("groth_quantum", "grothmult_q_pieri"),
    "compute_positive_rep": ("positivity", "compute_positive_rep"),
    "groth_posify": ("positivity", "groth_posify"),
    "groth_posify_many": ("positivity", "groth_posify_many"),
    "posify": ("positivity", "posify"),
    "schubmult_q": ("quantum", "schubmult_q"),
    "factor_out_q": ("quantum_double", "factor_out_q"),
    "schubmult_q_double": ("quantum_double", "schubmult_q_double"),
    "separated_descents_grothmult_double": ("separated_descents", "grothmult_double"),
    "separated_descents_coeffs": ("separated_descents", "separated_descents_coeffs"),
    "mult_poly_py": ("single", "mult_poly_py"),
    "schubmult_py": ("single", "schubmult_py"),
    "pipe_dream_count": ("transition", "pipe_dream_count"),
    "schubmult_py_hybrid": ("transition", "schubmult_py_hybrid"),
    "schubmult_py_transition": ("transition", "schubmult_py_transition"),
    "transition_monomials": ("transition", "transition_monomials"),
}
_exports.update(
    {
        name: ("groth_double", name)
        for name in (
            "elem_sym_perms_groth",
            "epsilon_chain",
            "groth_elem_sym_poly",
            "grothmult_double",
            "grothmult_double_block",
            "grothmult_double_pieri",
            "monk_chain",
            "mult_poly_groth_double",
            "one_plus_beta_x_groth",
            "single_variable_groth",
        )
    },
)
_exports.update(
    {
        name: ("groth_quantum_double", name)
        for name in (
            "groth_elem_sym_poly_q",
            "grothmult_q_double",
            "grothmult_q_double_dict",
            "grothmult_q_double_pieri",
            "grothmult_q_double_top",
            "lm_quantize",
            "qgroth_poly",
            "quantum_elem_sym",
            "quantum_pieri_chains",
        )
    },
)


def __getattr__(name):
    if name not in _exports:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    import importlib

    modname, attr = _exports[name]
    val = getattr(importlib.import_module(f"{__name__}.{modname}"), attr)
    globals()[name] = val
    return val


def __dir__():
    return sorted(set(globals()) | set(__all__))


__all__ = [
    "classical_elem_sym_pieri",
    "classical_localization",
    "classical_mixed_expansion",
    "classical_theta_pieri",
    "compute_positive_rep",
    "elem_sym_perms_groth",
    "epsilon_chain",
    "factor_out_q",
    "groth_elem_sym_poly",
    "groth_elem_sym_poly_q",
    "groth_posify",
    "groth_posify_many",
    "grothmult_classical",
    "grothmult_double",
    "grothmult_double_block",
    "grothmult_double_pieri",
    "grothmult_py",
    "grothmult_q",
    "grothmult_q_dict",
    "grothmult_q_double",
    "grothmult_q_double_dict",
    "grothmult_q_double_pieri",
    "grothmult_q_double_top",
    "grothmult_q_pieri",
    "k_stanley_expansion",
    "lm_quantize",
    "mixed_to_classical",
    "monk_chain",
    "mult_poly_double",
    "mult_poly_groth",
    "mult_poly_groth_double",
    "mult_poly_py",
    "one_plus_beta_x_groth",
    "p_product",
    "pipe_dream_count",
    "posify",
    "q_product",
    "qgroth_poly",
    "quantum_classical_structure_constants",
    "quantum_elem_sym",
    "quantum_pieri_chains",
    "schubmult_classical_double",
    "schubmult_classical_py",
    "schubmult_classical_q",
    "schubmult_double",
    "schubmult_py",
    "schubmult_py_hybrid",
    "schubmult_py_transition",
    "schubmult_q",
    "schubmult_q_double",
    "separated_descents_coeffs",
    "separated_descents_grothmult_double",
    "single_variable_groth",
    "stanley_d_expansion",
    "stanley_q_expansion",
    "transition_monomials",
]
