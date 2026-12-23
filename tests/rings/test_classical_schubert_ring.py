import sys

import pytest

from schubmult import ClassicalSchubertRing, DSBx, DSCx, DSDx, SBx, SCx, SDx, SignedPermutation
from schubmult.combinatorics.permutation import Permutation as P
from schubmult.mult import classical_double
from schubmult.symbolic import Symbol, expand
from schubmult.symbolic.poly.variables import GeneratingSet

x = GeneratingSet("x")
y = GeneratingSet("y")
z = GeneratingSet("z")


def test_products():
    s0, s1 = DSCx([-1]), DSCx([2, 1])
    R = s0.ring
    assert s0 * s0 == 2 * R([-2, 1]) + 2 * y[1] * s0
    assert s0 * s1 == R([-2, 1]) + R([2, -1])
    assert DSBx([-1]) * DSBx([-1]) == DSBx([-2, 1]) + y[1] * DSBx([-1])
    assert SCx([-1]) ** 2 == 2 * SCx([-2, 1])
    assert SBx([-1]) ** 2 == SBx([-2, 1])


@pytest.mark.parametrize(("ring", "u", "w", "c"), [(SBx, [-1], [-2, 1], 1), (SCx, [-1], [-2, 1], 2), (SDx, [-2, -1], [-3, -1, 2], 1)])
def test_single_ring_products_bypass_mixed_basis_reference(ring, u, w, c, monkeypatch):
    monkeypatch.setattr(classical_double, "_single_product", lambda *_: pytest.fail("ordinary product used the mixed-basis reference"))
    factor = (y[1] - z[1]) ** 2
    assert (factor * ring(u)) * ring(u) == (c * factor) * ring(w)


@pytest.mark.parametrize("X", [DSCx, DSBx])
def test_mixed_coefficient_products(X, monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    a, b = X([-1]), X([2, 1], z)
    prod = a * b
    assert prod.ring == a.ring
    assert prod == X([-2, 1]) + X([2, -1]) + (y[1] - z[1]) * a
    assert b * a == X([-2, 1], z) + X([2, -1], z)
    factor = (y[2] - z[2]) ** 3
    assert ((factor * a) * b)[SignedPermutation([-2, 1])] == factor


@pytest.mark.parametrize("single,X", [(SCx, DSCx), (SBx, DSBx)])
def test_mixed_single_and_double_products(single, X):
    a, b = single([-1]), X([2, 1])
    assert a * b == single([-2, 1]) + single([2, -1]) - y[1] * a
    assert b * a == X([-2, 1]) + X([2, -1])
    assert single.one * b == single([2, 1]) - y[1] * single.one
    assert b.ring.one * single([2, 1]) == b + y[1] * b.ring.one


@pytest.mark.parametrize("other", [ClassicalSchubertRing(z, y, "C"), ClassicalSchubertRing(x, y, "B")])
def test_mixed_products_reject_different_primary_alphabet_or_type(other):
    with pytest.raises(TypeError, match="Cannot multiply"):
        DSCx([-1]) * other([-1])


def test_multiplication_by_z_localizes_correctly():
    for typ in ("B", "C"):
        R = ClassicalSchubertRing(x, y, typ)
        elem = R([2, -1]) + y[2] * R([-1])
        prod = elem * (x[1] - x[2] * x[1])
        for v in SignedPermutation.all_permutations(3)[::7]:
            z = {i: y[abs(v(i))] * (1 if v(i) > 0 else -1) for i in (1, 2)}
            assert expand(prod.localize(v) - (z[1] - z[2] * z[1]) * elem.localize(v)) == 0


def test_mixed_expansion_round_trip():
    R = ClassicalSchubertRing(x, y, "B")
    w = R([3, -1, 2])
    assert R.from_mixed(w.as_mixed()) == w
    assert DSBx([-2, 1]).as_mixed() == {((2,), P([])): 1, ((1,), P([])): -y[1]}
    assert R(x[1]).as_mixed() == {((), P([2, 1])): 1}


def test_expand_without_sage(monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    Q, P = DSCx([]).ring.schur_ring, SBx([]).ring.schur_ring
    assert Q[1] ** 2 == 2 * Q[2]
    assert P[1] ** 2 == P[2]
    assert DSCx([2, 1]).expand() == Q[1] + (x[1] - y[1]) * Q.one
    assert DSBx([-2, 1]).expand() == P[2] - y[1] * P[1]
    assert str(SBx([-1]).expand()) == "P[1]"
    a, b = Symbol("a"), Symbol("b")
    assert expand(Q[1].specialize([a, b]) - 2 * (a + b)) == 0
    with pytest.raises(ImportError, match="SageMath"):
        SCx([-1]).to_sage()
    with pytest.raises(ValueError, match="strict partition"):
        Q[1, 1]
    with pytest.raises(ValueError, match="Addition"):
        Q[1] + P[1]


@pytest.mark.parametrize(
    "left,right",
    [(SCx([-1, -3, 4, 2]), SCx([-1, -3, 4, 2])), (SBx([2, -3, 1]), DSBx([-2, 1], z)), (DSCx([2, -3, 1]), DSCx([-2, 1])), (DSDx([-3, -1, 2]), DSDx([2, -3, -1], z))],
)
def test_expand_is_multiplicative(left, right, monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    product = (left * right).expand()
    assert product == (left.expand() * right.expand()).expand()
    values = [Symbol("a"), Symbol("b"), Symbol("c")]
    assert expand(product.specialize(values) - left.expand().specialize(values) * right.expand().specialize(values)) == 0


def test_printing():
    assert str(DSCx([-2, 1]) + 3 * DSCx([1, -2])) == "DSCx((-2, 1), y) + 3*DSCx((1, -2), y)"
    assert str(SBx([-1])) == "SBx((-1,))"


def test_type_d_fork_products_without_sage(monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    fork = DSDx([-2, -1])
    assert str(fork) == "DSDx((-2, -1), y)"
    assert fork.as_mixed() == {((1,), P([])): 1}
    assert SDx([-2, -1]) ** 2 == SDx([-3, -1, 2])
    assert fork**2 == DSDx([-3, -1, 2]) + (y[1] + y[2]) * fork
    assert fork * DSDx([2, 1], z) == DSDx([-1, -2]) + (y[1] - z[1]) * fork
    assert SDx.one * DSDx([2, 1]) == SDx([2, 1]) - y[1] * SDx.one
    assert fork.expand() == fork.ring.schur_ring[1]
    for i in (1, 2, 3):
        elem = fork * x[i]
        v = SignedPermutation([-4, 3, 2, -1])
        assert expand(elem.localize(v) - fork.localize(v) * (y[abs(v(i))] if v(i) > 0 else -y[-v(i)])) == 0


def test_type_d_mixed_basis_and_even_indices():
    # Three nonzero parts need a fourth negative entry, -1, to make the index even.
    lam = (3, 2, 1)
    assert SDx.from_mixed({(lam, ()): 1}) == SDx([-4, -3, -2, -1])
    a = DSDx([-2, 4, -1, 3])
    assert (a.ring.from_mixed(a.as_mixed()) - a).expand(deep=False) == a.ring.zero
    with pytest.raises(ValueError, match="even"):
        SDx([-1])
    with pytest.raises(ValueError, match="even"):
        DSDx(SignedPermutation([-2, 1]))
    with pytest.raises(ValueError, match="even"):
        a.localize([-1])
    with pytest.raises(TypeError, match="Cannot multiply"):
        a * DSCx([-2, -1])
