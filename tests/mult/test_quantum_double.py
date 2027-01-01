"""Tests for ``schubmult.mult.quantum_double`` (quantum double Schubert polynomial multiplication)."""

import itertools

import pytest
import sympy

import schubmult.mult.quantum_double as qdouble
from schubmult import Permutation
from schubmult.abc import x, y, z
from schubmult.mult.double import schubmult_double
from schubmult.mult.quantum import schubmult_q, schubmult_q_fast
from schubmult.mult.quantum_double import factor_out_q, mult_poly_q_double, q_posify, schubmult_q_double, schubmult_q_double_fast, schubpoly_quantum, single_variable
from schubmult.symbolic import S, sympify_sympy
from schubmult.symbolic.poly.schub_poly import _vars
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet

q = _vars.q_var
zero = ZeroGeneratingSet()
S3 = [Permutation(list(p)) for p in itertools.permutations(range(1, 4))]
sp = sympify_sympy


def _same(d1, d2, subs1=None, subs2=None):
    for w in set(d1) | set(d2):
        a, b = sp(d1.get(w, 0)), sp(d2.get(w, 0))
        if subs1:
            a = a.xreplace(subs1)
        if subs2:
            b = b.xreplace(subs2)
        if sympy.expand(a - b) != 0:
            return False
    return True


def test_schubmult_q_double_identity_v_empty():
    d = {Permutation([2, 1]): S.One, Permutation([1, 3, 2]): 2}
    assert _same(schubmult_q_double(d, Permutation([]), y, z), d)
    assert _same(schubmult_q_double(d, Permutation([1, 2]), y, z), d)


@pytest.mark.parametrize("multiply", [schubmult_double, schubmult_q_double, schubmult_q_double_fast])
def test_double_default_alphabets(multiply):
    u = Permutation([2, 1])
    expected = {u: y[2] - z[1], Permutation([3, 1, 2]): 1}
    if multiply is not schubmult_double:
        expected[Permutation([])] = q[1]
    assert multiply({u: 1}, [2, 1]) == expected
    assert multiply({u: 1}, u, var2=zero) == {**expected, u: -z[1]}
    assert multiply({u: 1}, u, var3=zero) == {**expected, u: y[2]}


def test_quantum_double_pair_default_alphabets():
    u = Permutation([2, 1])
    assert qdouble.schubmult_q_double_pair(u, u) == schubmult_q_double_fast({u: 1}, u, y, z, q)


def test_schubmult_q_double_fast_matches_reference():
    for u in S3:
        for v in S3:
            assert _same(schubmult_q_double_fast({u: S.One}, v, y, z), schubmult_q_double({u: S.One}, v, y, z)), (u, v)


def test_schubmult_q_double_reduces_to_schubmult_double_at_q0():
    q0 = {sp(q[i]): 0 for i in range(1, 8)}
    for u in S3:
        for v in S3:
            assert _same(schubmult_q_double({u: S.One}, v, y, z), schubmult_double({u: S.One}, v, y, z), subs1=q0), (u, v)


def test_schubmult_q_double_reduces_to_schubmult_q_at_yz0():
    yz0 = {sp(y[i]): 0 for i in range(1, 8)} | {sp(z[i]): 0 for i in range(1, 8)}
    for u in S3:
        for v in S3:
            assert _same(schubmult_q_double({u: S.One}, v, y, z), schubmult_q({u: S.One}, v), subs1=yz0), (u, v)


def test_schubpoly_quantum_polynomial_identity():
    # S^q_u(x; y) S^q_v(x; z) = sum_w c^w_{u,v}(y, z) S^q_w(x; y).
    for u in S3:
        for v in S3:
            prod_dict = schubmult_q_double({u: S.One}, v, y, z)
            lhs = sp(schubpoly_quantum(u, x, y, q)) * sp(schubpoly_quantum(v, x, z, q))
            rhs = sum((sp(c) * sp(schubpoly_quantum(w, x, y, q)) for w, c in prod_dict.items()), sympy.Integer(0))
            assert sympy.expand(lhs - rhs) == 0, (u, v)


def test_single_variable_matches_schubmult_q_double_v_zero_alphabet():
    # S^q_{21}(x, 0) = x_1, so multiplying by it is exactly the equivariant quantum Monk rule.
    for u in S3:
        d = {u: S.One}
        assert _same(single_variable(d, 1, y), schubmult_q_double(d, Permutation([2, 1]), y, zero))


def test_mult_poly_q_double_matches_single_variable_chain():
    for u in S3:
        d = {u: S.One}
        direct = mult_poly_q_double(d, x[1] * x[2], x, y)
        expected = single_variable(single_variable(d, 2, y), 1, y)
        assert _same(direct, expected), u


def test_mult_poly_q_double_alt_preserves_coefficient_denominator():
    u = Permutation([2, 1])
    assert qdouble.mult_poly_q_double_alt({u: S.One}, 1 / y[1], x, y) == {u: 1 / y[1]}


@pytest.mark.parametrize("q_var", [q, GeneratingSet("p")], ids=["default", "custom"])
def test_peterson_woodward_uses_quantum_alphabet(q_var):
    s1 = Permutation([2, 1])
    full_flag = schubmult_q_fast(schubmult_q_fast({s1: 1}, s1, q_var), s1, q_var)
    assert qdouble.apply_peterson_woodward(full_flag, [2], q_var=q_var, n=3) == {Permutation([]): q_var[1]}


def test_peterson_woodward_custom_alphabet_coeff_map():
    p = GeneratingSet("p")
    s1 = Permutation([2, 1])
    coeff = y[1] + q[1]
    calls = []

    def coeff_map(w, monomial, coefficient):
        calls.append((w, monomial, coefficient))
        return 2 * coefficient

    result = qdouble.apply_peterson_woodward({s1: p[2] * coeff}, [1], q_var=p, n=3, coeff_map=coeff_map)
    assert result == {Permutation([]): 2 * p[1] * coeff}
    assert calls == [(s1, p[2], coeff)]


@pytest.mark.parametrize("q_var", [q, GeneratingSet("p")], ids=["default", "custom"])
def test_finite_full_flag_discards_quantum_parameters_outside_rank(q_var):
    from schubmult import Permutation
    from schubmult.mult.quantum_double import apply_peterson_woodward

    # Identity coefficient in the stable product S_21^6.
    identity = Permutation([])
    stable = {identity: q_var[1]**3 + q_var[1]**2 * q_var[2]}
    assert apply_peterson_woodward(stable, [], q_var=q_var, n=2) == {identity: q_var[1]**3}


def test_factor_out_q_roundtrip():
    poly = 3 * q[1] ** 2 * y[1] + 5 * q[2] + 7
    q_dict = factor_out_q(poly)
    total = sum((sp(k) * sp(v) for k, v in q_dict.items()), sympy.Integer(0))
    assert sympy.expand(total - sp(poly)) == 0


def _manifestly_positive(expr):
    # a minus sign is only allowed directly in front of a z-variable term
    import re

    return re.search(r"-\s*(\d+\*)?[y(]", str(expr)) is None


def test_q_posify_regression_one_dominates_cases():
    # These triples route through posify's one-dominates recursion (shifted alphabet) and
    # previously either raised or produced an expression not equal to the raw coefficient.
    cases = [
        ([2, 4, 3, 1], [1, 4, 3, 2], [3, 4, 5, 1, 2]),
        ([2, 4, 3, 1], [3, 1, 4, 2], [3, 5, 2, 1, 4]),
        ([4, 2, 3, 1], [4, 1, 3, 2], [3, 4, 5, 1, 2]),
    ]
    for u, v, w in cases:
        u, v, w = Permutation(u), Permutation(v), Permutation(w)
        val = schubmult_q_double_fast({u: S.One}, v, y, z)[w]
        positive = q_posify(u, v, w, val, y, z, q, False)
        assert sympy.expand(sp(positive) - sp(val)) == 0, (u, v, w)
        assert _manifestly_positive(positive), (u, v, w, positive)


@pytest.mark.parametrize(
    ("u", "v", "w", "q_var", "k"),
    [
        ([1, 4, 3, 2], [1, 4, 3, 2], [], q, 2),
        # Move 1 from position 2 to 1, then peel again at positive degree.
        ([1, 2, 5, 4, 3], [2, 1, 5, 4, 3], [2, 1], GeneratingSet("degree"), 3),
    ],
)
def test_q_posify_peels_before_lp(monkeypatch, u, v, w, q_var, k):
    u, v, w = map(Permutation, (u, v, w))
    degree = q_var[k] * q_var[k + 1]
    raw = schubmult_q_double_fast({u: S.One}, v, y, z, q_var)[w]
    piece = factor_out_q(raw, q_var)[degree]
    monkeypatch.setattr(qdouble.pos, "compute_positive_rep", lambda *args: pytest.fail("peel should not need the LP"))
    result = q_posify(u, v, w, degree * piece, list(y[:12]), list(z[:12]), q_var, False)
    assert sympy.expand(sp(result) - sp(degree * piece)) == 0
    assert _manifestly_positive(result)


def test_q_peel_vanishing_requires_a_clear_strip_and_one_domination():
    # The missing descent in v forces zero only AFTER checking the hypotheses.
    u, v, w = map(Permutation, ([2, 1, 3], [], [2, 3, 1]))
    for degree in ([1], [0, 1], [0, 0, 1]):  # d_{a-1}, d_a, d_b with a=2, b=3
        assert qdouble._q_one_domination_peel(u, v, w, degree, y, z, q, False) is None
    clear = [0, 0, 0, 1]
    assert qdouble._q_one_domination_peel(u, v, w, clear, y, z, q, False) == 0
    assert qdouble._q_one_domination_peel(w, v, u, clear, y, z, q, False) is None  # b < a
    assert qdouble._q_one_domination_peel(Permutation([1, 3, 2]), v, w, clear, y, z, q, False) is None  # descent in u


def test_q_posify_reconstructs_raw_value_for_s4():
    S4 = [Permutation(list(p)) for p in itertools.permutations(range(1, 5))]
    for u in S4:
        for v in S4:
            for w, val in schubmult_q_double_fast({u: S.One}, v, y, z).items():
                positive = q_posify(u, v, w, val, y, z, q, False)
                assert sympy.expand(sp(positive) - sp(val)) == 0, (u, v, w)
                assert _manifestly_positive(positive), (u, v, w, positive)
