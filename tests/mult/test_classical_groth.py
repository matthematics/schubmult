"""K-theoretic type B/C/D products (Kirillov–Naruse, arXiv:1504.08089) against an independent localization oracle.

The oracle evaluates Def. 9 of Kirillov–Naruse directly: at the torus fixed point v the class ``G_w`` is the coefficient
of ``w`` in a product of 0-Hecke factors ``1 + x u_i`` (``u_i^2 = beta u_i``), in exact rational arithmetic, and the
equivariant structure constants follow from triangularity. Kernel coefficients are rational functions in ``y``, so
kernel and oracle are compared at random rational points.
"""

import itertools
import random
from fractions import Fraction
from functools import cache

import pytest

from schubmult.combinatorics.signed_permutation import SignedPermutation as SP
from schubmult.mult.classical_double import schubmult_classical_double
from schubmult.mult.classical_groth import grothmult_classical, k_stanley_expansion
from schubmult.symbolic import S, expand, sympify
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet

y = GeneratingSet("y")
z = GeneratingSet("z")
t = GeneratingSet("t")


def _step(w, i, typ):
    w = list(w)
    if i == 0 and typ == "D":
        w[0], w[1] = -w[1], -w[0]
    elif i == 0:
        w[0] = -w[0]
    else:
        w[i - 1], w[i] = w[i], w[i - 1]
    return tuple(w)


class _Localization:
    def __init__(self, n, typ, beta, b):
        self.n, self.typ, self.beta = n, typ, Fraction(beta)
        self.b = {i: Fraction(v) for i, v in enumerate(b, 1)}
        identity = tuple(range(1, n + 1))
        self.length = {identity: 0}
        frontier = [identity]
        while frontier:
            frontier2 = []
            for w in frontier:
                for i in range(n):
                    w2 = _step(w, i, typ)
                    if w2 not in self.length:
                        self.length[w2] = self.length[w] + 1
                        frontier2.append(w2)
            frontier = frontier2
        self.fixed_points = sorted(self.length, key=self.length.get)
        self.identity = identity

    def bar(self, x):
        return -x / (1 + self.beta * x)

    def oplus(self, x, x2):
        return x + x2 + self.beta * x * x2

    def signed(self, k):
        return self.b[k] if k > 0 else self.bar(self.b[-k])

    def times(self, element, i, x):
        # element * (1 + x u_i), with u_i^2 = beta u_i
        out = dict(element)
        for w, c in element.items():
            w2 = _step(w, i, self.typ)
            if self.length[w2] > self.length[w]:
                out[w2] = out.get(w2, 0) + c * x
            else:
                out[w] = out.get(w, 0) + c * x * self.beta
        return out

    def row(self, element, x):
        # F_n(x) = h_{n-1} ... h_1 h_0 h_1 ... h_{n-1}; h_0 is squared in type C and the fork replaces it (with no h_1 after) in type D
        n = self.n
        for i in range(n - 1, 0, -1):
            element = self.times(element, i, x)
        element = self.times(element, 0, self.oplus(x, x) if self.typ == "C" else x)
        for i in range(2 if self.typ == "D" else 1, n):
            element = self.times(element, i, x)
        return element

    def localize(self, v):
        # {w: G_w localized at v}
        n = self.n
        element = {self.identity: Fraction(1)}
        for i in range(n - 1, 0, -1):
            for k in range(i, n):
                element = self.times(element, k, self.b[i])
        for value in v:
            if value < 0:
                element = self.row(element, self.signed(value))
        for i in range(1, n):
            for k in range(n - 1, i - 1, -1):
                element = self.times(element, k, self.bar(self.signed(v[i - 1])))
        return element

    @cache
    def table(self):
        return {v: self.localize(v) for v in self.fixed_points}

    def constants(self, u, v):
        table = self.table()
        found = {}
        for point in self.fixed_points:
            at = table[point]
            rest = at.get(u, 0) * at.get(v, 0) - sum(c * at.get(w, 0) for w, c in found.items())
            found[point] = rest / at[point]
        return {w: c for w, c in found.items() if c}

    __hash__ = object.__hash__


@cache
def _oracle(n, typ, beta, seed):
    rng = random.Random(seed)
    values = rng.sample([Fraction(p, q) for p in range(1, 9) for q in range(1, 6)], n)
    return _Localization(n, typ, beta, values)


def _kernel_at(result, oracle):
    point = {y[i]: S(oracle.b[i].numerator) / oracle.b[i].denominator for i in range(1, oracle.n + 1)}
    found = {}
    for w, c in result.items():
        if w.rank > oracle.n:
            continue
        value = Fraction(str(sympify(c).subs(point)))
        if value:
            found[tuple(w(i) for i in range(1, oracle.n + 1))] = value
    return found


def _group(n, typ):
    return [w for w in SP.all_permutations(n) if typ != "D" or not w.sign_changes % 2]


def _check_pairs(pairs, typ, beta, n=3, seeds=(0, 1)):
    for u, v in pairs:
        result = grothmult_classical({u: 1}, v, y, typ, beta)
        for seed in seeds:
            oracle = _oracle(n, typ, beta, seed)
            key = lambda w: tuple(w(i) for i in range(1, n + 1))  # noqa: E731
            assert _kernel_at(result, oracle) == oracle.constants(key(u), key(v)), (typ, beta, u, v, seed)


@pytest.mark.parametrize(("typ", "beta"), [("B", 1), ("B", 3), ("C", 1), ("C", 2), ("D", 1), ("D", 2)])
def test_products_of_rank_two_elements_match_localization(typ, beta):
    W = [w for w in _group(2, typ) if w.inv]
    _check_pairs(itertools.product(W, W), typ, beta)


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_products_of_rank_three_elements_match_localization(typ):
    W = [w for w in _group(3, typ) if w.inv]
    pairs = [(u, v) for u, v in itertools.combinations_with_replacement(W, 2) if typ == "D" or u.inv + v.inv <= 6]
    if typ != "D":
        pairs = random.Random(0).sample(pairs, 40)
    _check_pairs(pairs, typ, 2 if typ == "C" else 1)


def test_single_products_are_the_equivariant_ones_at_zero():
    zero_y = {y[i]: 0 for i in range(1, 8)}
    for typ in "BCD":
        W = [w for w in _group(2, typ) if w.inv]
        for u, v in itertools.product(W, W):
            single = grothmult_classical({u: 1}, v, None, typ, 1)
            at_zero = {w: sympify(c).subs(zero_y) for w, c in grothmult_classical({u: 1}, v, y, typ, 1).items()}
            assert single == {w: c for w, c in at_zero.items() if c != 0}
            assert all(c.is_Integer and c > 0 for c in single.values())


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_beta_zero_is_the_cohomological_product_with_negated_alphabet(typ):
    # as grothmult_double against schubmult_double: the K-theoretic y is the negative of the cohomological t at beta = 0
    flip = {t[i]: -y[i] for i in range(1, 8)}
    W = [w for w in _group(3, typ) if w.inv]
    rng = random.Random(1)
    pairs = [(u, v) for u, v in itertools.product([w for w in W if w.rank < 3], repeat=2)]
    pairs += rng.sample([(u, v) for u, v in itertools.product(W, repeat=2) if u.inv + v.inv <= 6], 12)
    for u, v in pairs:
        k = {w: expand(d) for w, d in grothmult_classical({u: 1}, v, y, typ, 0).items()}
        c = {w: expand(d.subs(flip)) for w, d in schubmult_classical_double({u: 1}, v, t, typ).items()}
        assert {w: d for w, d in k.items() if d != 0} == {w: d for w, d in c.items() if d != 0}, (u, v)
        assert grothmult_classical({u: 1}, v, None, typ, 0) == schubmult_classical_double({u: 1}, v, None, typ)


def test_single_products_carry_the_expected_powers_of_beta():
    beta = sympify("beta")
    out = grothmult_classical({SP([-1]): 1}, SP([-1]), None, "C", beta)
    assert out == {SP([-2, 1]): 2, SP([-3, 1, 2]): beta, SP([-2, -1]): beta, SP([-3, -1, 2]): beta**2}
    out = grothmult_classical({SP([-1]): 1}, SP([2, 1]), None, "B", beta)
    assert out == {SP([2, -1]): 1, SP([-2, 1]): 1, SP([1, -2]): beta, SP([-2, -1]): beta, SP([-1, -2]): beta**2}
    assert grothmult_classical({SP([-2, -1]): 1}, SP([-2, -1]), None, "D", beta) == {SP([-3, -1, 2]): 1}


def test_linear_combinations_and_identity():
    u, v = SP([2, 1]), SP([-1])
    for typ in "BC":
        assert grothmult_classical({u: 1}, SP([]), y, typ) == {u: 1}
        a, b = grothmult_classical({u: 1}, v, y, typ, 1), grothmult_classical({SP([-2, 1]): 1}, v, y, typ, 1)
        both = grothmult_classical({u: 2, SP([-2, 1]): -3}, v, y, typ, 1)
        point = {y[1]: S(2) / 3, y[2]: S(5) / 7, y[3]: S(1) / 4}
        for w in set(a) | set(b) | set(both):
            assert sympify(2 * a.get(w, 0) - 3 * b.get(w, 0) - both.get(w, 0)).subs(point) == 0


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_alphabets_specialize_consistently(typ):
    # distinct alphabets that agree numerically give the shared product, and a zero alphabet is the single class
    beta = 2
    point = {y[i]: S(i + 2) / (i + 5) for i in range(1, 8)}
    point_z = {z[i]: S(i + 2) / (i + 5) for i in range(1, 8)}
    zero_z = dict.fromkeys(point_z, 0)
    zero_y = dict.fromkeys(point, 0)

    def at(result, *points):
        out = {}
        for w, c in result.items():
            value = sympify(c)
            for p in points:
                value = value.subs(p)
            if value != 0:
                out[w] = value
        return out

    W = [w for w in _group(2, typ) if w.inv]
    for u, v in itertools.product(W, W):
        shared = at(grothmult_classical({u: 1}, v, y, typ, beta), point)
        assert at(grothmult_classical({u: 1}, v, y, typ, beta, coeff_genset2=z), point, point_z) == shared
        right_single = grothmult_classical({u: 1}, v, y, typ, beta, coeff_genset2=ZeroGeneratingSet())
        assert at(right_single, point) == at(grothmult_classical({u: 1}, v, y, typ, beta, coeff_genset2=z), point, zero_z)
        left_single = grothmult_classical({u: 1}, v, None, typ, beta, coeff_genset2=z)
        assert at(left_single, point_z) == at(grothmult_classical({u: 1}, v, y, typ, beta, coeff_genset2=z), zero_y, point_z)


@pytest.mark.parametrize("typ", ["B", "C"])
def test_stanley_expansion_of_grassmannian_elements_is_the_schur_function(typ):
    # Ikeda–Naruse, Lemma 7: F_{w_lambda} is GP_lambda (type B) or GQ_lambda (type C)
    for lam in [(1,), (2,), (2, 1), (3, 1), (4, 2, 1)]:
        assert k_stanley_expansion(SP.grassmannian(lam), typ) == {lam: 1}
