import random

import pytest

from schubmult.combinatorics.permutation import Permutation as P
from schubmult.combinatorics.signed_permutation import SignedPermutation as SP
from schubmult.mult._classical_double_pieri import _evaluate_at_point, _nonzero_coefficients
from schubmult.mult.classical_double import _classical_product, _single_product, classical_localization, classical_mixed_expansion, schubmult_classical_double, stanley_q_expansion
from schubmult.mult.classical_single import classical_elem_sym_pieri, classical_theta_pieri, schubmult_classical_py
from schubmult.mult.schur_q import p_monomial_coefficient, q_product
from schubmult.symbolic import S, Symbol, expand
from schubmult.symbolic.poly.schub_poly import complete_sym_poly
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet

t = GeneratingSet("t")


def _t(i):
    return t[i] if i > 0 else -t[-i]


def test_complete_sym_poly_uses_bounded_memoized_recursion():
    x = GeneratingSet("x")
    expected = (x[1] - t[1]) * (x[1] - t[2])
    assert complete_sym_poly(2, 1, [x[1]], [t[1], t[2]]) == expected
    assert complete_sym_poly(2, 1, (x[1],), (t[1], t[2])) == expected


def test_exact_support_evaluation_matches_symbolic_substitution():
    z = GeneratingSet("z")
    expr = (t[1] + z[1]) ** 2 + t[2] * z[1] / 2
    point = {t[1]: 1, t[2]: 2, z[1]: -1}
    memo = {}

    assert _evaluate_at_point(expr, point, memo) == -1
    assert expr.xreplace(point) == -1


def test_exact_support_evaluation_keeps_unassigned_symbol_coefficients():
    y = GeneratingSet("y")
    z = GeneratingSet("z")
    external = Symbol("external")
    coefficient = external * (y[1] - 1)

    assert _nonzero_coefficients({SP([-1]): coefficient}, y, z) == {SP([-1]): coefficient}


def _billey_localizations(v, typ):
    # AJS/Billey: sigma_w|_v = sum over reduced subwords of a reduced word of v of prod_j b_1...b_{j-1}(alpha_{b_j})
    states = {SP([]): S.One}
    prefix = SP([])
    for b in v.reduced_word():
        beta = (2 if typ == "C" else 1) * _t(prefix(1)) if b == 0 else _t(prefix(b + 1)) - _t(prefix(b))
        for w, p in list(states.items()):
            if (w2 := w.mul_simple(b)).inv > w.inv:
                states[w2] = states.get(w2, S.Zero) + p * beta
        prefix = prefix.mul_simple(b)
    return states


def test_schur_q_products_and_monomials():
    assert q_product((1,), (1,)) == {(2,): 2}
    assert q_product((2,), (1,)) == {(3,): 2, (2, 1): 1}
    assert q_product((2, 1), (1,)) == {(3, 1): 2}
    assert p_monomial_coefficient((2, 1), (1, 1, 1)) == 2


def test_stanley_functions():
    for lam in [(1,), (3, 1), (4, 2, 1)]:
        assert stanley_q_expansion(SP.grassmannian(lam)) == {lam: 1}
    assert stanley_q_expansion(SP([2, 1])) == {(1,): 1}
    assert stanley_q_expansion(SP.w0(3)) == {(5, 3, 1): 1}


def test_low_degree_polynomials():
    assert classical_mixed_expansion(SP([2, 1]), t) == {((1,), P([])): 1, ((), P([2, 1])): 1, ((), P([])): -t[1]}
    assert classical_mixed_expansion(SP([-2, 1]), t) == {((2,), P([])): 1, ((1,), P([])): -t[1]}


@pytest.mark.parametrize("typ", ["B", "C"])
def test_localization_and_structure_constants_match_gkm(typ):
    W = SP.all_permutations(2)
    loc = {v: _billey_localizations(v, typ) for v in W}
    for w in W:
        for v in W:
            assert expand(classical_localization(w, v, t, typ) - loc[v].get(w, S.Zero)) == 0
    random.seed(0)
    W3 = SP.all_permutations(3)
    loc3 = {v: _billey_localizations(v, typ) for v in W3}
    pairs = [(u, u2) for u in W for u2 in W] + [tuple(random.sample(W3, 2)) for _ in range(6)]
    for u, u2 in pairs:
        prod = schubmult_classical_double({u: 1}, u2, t, typ)
        for v in W3:
            lhs = loc3[v].get(u, S.Zero) * loc3[v].get(u2, S.Zero)
            rhs = sum((c * loc3[v].get(w, S.Zero) for w, c in prod.items()), S.Zero)
            assert expand(lhs - rhs) == 0, (u, u2, v)


@pytest.mark.parametrize("pieri", [classical_theta_pieri, classical_elem_sym_pieri])
def test_pieri_rejects_negative_k(pieri):
    with pytest.raises(ValueError, match="k must be nonnegative"):
        pieri(SP([1]), -1, 1)
    assert pieri(SP([1]), 0, 0) == {SP([1]): 1}


def test_pieri_vehicles():
    assert classical_theta_pieri(SP.grassmannian((1,)), 0, 1) == {SP.grassmannian((2,)): 2}
    # x_1 = C_{s_1} - C_{s_0} = B_{s_1} - 2 B_{s_0}, and x_1 = D_{s_1} - D_{s_1'} with s_1' the fork reflection
    assert classical_elem_sym_pieri(SP([]), 1, 1) == {SP([2, 1]): 1, SP([-1]): -1}
    assert classical_elem_sym_pieri(SP([]), 1, 1, "B") == {SP([2, 1]): 1, SP([-1]): -2}
    assert classical_elem_sym_pieri(SP([]), 1, 1, "D") == {SP([2, 1]): 1, SP([-2, -1]): -1}
    assert classical_elem_sym_pieri(SP([3, 1, 2]), 1, 2) == {}


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_pieri_kernel_matches_mixed_basis_kernel(typ):
    W3 = [w for w in SP.all_permutations(3) if typ != "D" or w.sign_changes % 2 == 0]
    random.seed(1)
    W4 = [w for w in SP.all_permutations(4) if typ != "D" or w.sign_changes % 2 == 0]
    pairs = [(u, v) for u in W3 for v in W3] + [tuple(random.sample(W4, 2)) for _ in range(4)]
    for u, v in pairs:
        assert schubmult_classical_py({u: 1}, v, typ) == _single_product(u, v, typ), (u, v)
    if typ == "D":
        perm_dict, v = {SP([-2, -1, 3]): 3, SP([1, -3, -2]): -2}, SP([-1, 3, -2])
    else:
        perm_dict, v = {SP([2, -1]): 3, SP([-1, 3, 2]): -2}, SP([1, -2])
    assert schubmult_classical_py(perm_dict, v, typ) == schubmult_classical_double(perm_dict, v, None, typ)


def test_single_constants_are_the_equivariant_ones_at_zero():
    u, v = SP([2, -1]), SP([-2, 1])
    single = schubmult_classical_double({u: 1}, v, None, "B")
    double = schubmult_classical_double({u: 1}, v, t, "B")
    assert single == {w: c.subs({t[1]: 0, t[2]: 0, t[3]: 0}) for w, c in double.items() if w.inv == u.inv + v.inv}
    assert all(c.is_Integer for c in single.values())


def test_type_b_mixed_product_has_integral_coefficients_without_expanding():
    z = GeneratingSet("z")
    u, v, w = SP([-1]), SP([-1, 3, 2]), SP([-2, 1])
    factor = (t[3] - z[3]) ** 2
    product = schubmult_classical_double({u: factor}, v, t, "B", coeff_genset2=z)
    assert product[w] == factor * (t[1] + t[2] - (z[1] + z[2]))


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_factorial_pieri_matches_mixed_basis(typ):
    # A two-part P/Q Pfaffian together with a nontrivial type A v-path.
    u = SP([1, -3, -2])
    v = SP([-3, -2, 4, 1]) if typ == "D" else SP([-2, -1, 4, 3])
    z = GeneratingSet("z")
    for left, right in ((t, z), (t, t), (None, z), (t, None)):
        reference = _classical_product(u, v, left, right, typ)
        expected = {w: e for w, c in reference.items() if (e := expand(c)) != 0}
        # A caller's scalar can vanish at the support test point without being zero.
        scalar = t[1] - 1
        got = schubmult_classical_double({u: scalar}, v, left, typ, coeff_genset2=right if right is not None else ZeroGeneratingSet())
        assert got.keys() == expected.keys()
        assert all(expand(got[w] - scalar * c) == 0 for w, c in expected.items())


def test_spinor_factorial_row():
    z = GeneratingSet("z")
    u, w, row = SP([-1, 2, -3, 4]), SP([-2, 1, -4, 3]), SP.type_d_grassmannian((3,))
    # A double deletion with ordinary multiplicity two, one degree below the top.
    got = schubmult_classical_double({u: 1}, row, t, "D", coeff_genset2=z)
    assert expand(got[w] - 2 * (sum(t[1:5]) - sum(z[1:4]))) == 0
    # This endpoint disappears when z=y although its deletion weights need not vanish separately.
    u, w = SP([-1, -2]), SP([-3, -2, 1])
    assert w in schubmult_classical_double({u: 1}, row, t, "D", coeff_genset2=z)
    assert w not in schubmult_classical_double({u: 1}, row, t, "D")


def test_type_d4_products_against_billey():
    # Billey's reduced-subword formula along a reduced word for the longest element of D4.
    # This oracle uses only signed permutation composition and the D4 simple roots.
    fork, s1, s2, s3 = reflections = (SP([-2, -1]), SP.simple(1), SP.simple(2), SP.simple(3))
    pairs = [(fork, s1), (fork * s2, s3 * s2), (s2 * fork, s2 * s1)]
    products = [schubmult_classical_double({u: 1}, w, t, "D") for u, w in pairs]
    v = SP([])
    loc = {v: S.One}
    for i in (3, 2, 1, 0, 2, 3, 2, 1, 0, 2, 1, 0):
        root = _t(v(1)) + _t(v(2)) if i == 0 else _t(v(i + 1)) - _t(v(i))
        for w, c in list(loc.items()):
            ascent = w(1) + w(2) > 0 if i == 0 else w(i) < w(i + 1)
            if ascent:
                ws = w * reflections[i]
                loc[ws] = loc.get(ws, 0) + c * root
        v = v * reflections[i]
        for (u, w), prod in zip(pairs, products):
            assert expand(sum(c * loc.get(k, 0) for k, c in prod.items()) - loc.get(u, 0) * loc.get(w, 0)) == 0
        for w in (fork, s1, s2 * fork, SP([-4, -3, -2, -1])):
            assert expand(classical_localization(w, v, t, "D") - loc.get(w, 0)) == 0
    assert v == SP([-1, -2, -3, -4])
