import sys

import pytest

from schubmult import Bx, ClassicalSchubertRing, Cx, DBx, DCx, DDx, Dx, SignedPermutation
from schubmult.symbolic import expand
from schubmult.symbolic.poly.variables import GeneratingSet

x = GeneratingSet("x")
y = GeneratingSet("y")
z = GeneratingSet("z")


def test_products():
    s0, s1 = DCx([-1]), DCx([2, 1])
    R = s0.ring
    assert s0 * s0 == 2 * R([-2, 1]) + 2 * y[1] * s0
    assert s0 * s1 == R([-2, 1]) + R([2, -1])
    assert DBx([-1]) * DBx([-1]) == DBx([-2, 1]) + y[1] * DBx([-1])
    assert Cx([-1]) ** 2 == 2 * Cx([-2, 1])
    assert Bx([-1]) ** 2 == Bx([-2, 1])


@pytest.mark.parametrize("X", [DCx, DBx])
def test_mixed_coefficient_products(X, monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    a, b = X([-1]), X([2, 1], z)
    prod = a * b
    assert prod.ring == a.ring
    assert prod == X([-2, 1]) + X([2, -1]) + (y[1] - z[1]) * a
    assert b * a == X([-2, 1], z) + X([2, -1], z)
    factor = (y[2] - z[2]) ** 3
    assert ((factor * a) * b)[SignedPermutation([-2, 1])] == factor


@pytest.mark.parametrize("single,X", [(Cx, DCx), (Bx, DBx)])
def test_mixed_single_and_double_products(single, X):
    a, b = single([-1]), X([2, 1])
    assert a * b == single([-2, 1]) + single([2, -1]) - y[1] * a
    assert b * a == X([-2, 1]) + X([2, -1])
    assert single.one * b == single([2, 1]) - y[1] * single.one
    assert b.ring.one * single([2, 1]) == b + y[1] * b.ring.one


@pytest.mark.parametrize("other", [ClassicalSchubertRing(z, y, "C"), ClassicalSchubertRing(x, y, "B")])
def test_mixed_products_reject_different_primary_alphabet_or_type(other):
    with pytest.raises(TypeError, match="Cannot multiply"):
        DCx([-1]) * other([-1])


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
    assert DBx([-2, 1]).as_mixed() == {((2,), ()): 1, ((1,), ()): -y[1]}
    assert R(x[1]).as_mixed() == {((), (2, 1)): 1}


def test_expand_without_sage_points_to_as_mixed(monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    with pytest.raises(ImportError, match="as_mixed"):
        Cx([-1]).expand()


def test_printing():
    assert str(DCx([-2, 1]) + 3 * DCx([1, -2])) == "DCx((-2, 1), y) + 3*DCx((1, -2), y)"
    assert str(Bx([-1])) == "Bx((-1,))"


def test_type_d_fork_products_without_sage(monkeypatch):
    monkeypatch.setitem(sys.modules, "sage", None)
    fork = DDx([-2, -1])
    assert str(fork) == "DDx((-2, -1), y)"
    assert fork.as_mixed() == {((1,), ()): 1}
    assert Dx([-2, -1]) ** 2 == Dx([-3, -1, 2])
    assert fork**2 == DDx([-3, -1, 2]) + (y[1] + y[2]) * fork
    assert fork * DDx([2, 1], z) == DDx([-1, -2]) + (y[1] - z[1]) * fork
    assert Dx.one * DDx([2, 1]) == Dx([2, 1]) - y[1] * Dx.one
    with pytest.raises(ImportError, match="as_mixed"):
        fork.expand()
    for i in (1, 2, 3):
        elem = fork * x[i]
        v = SignedPermutation([-4, 3, 2, -1])
        assert expand(elem.localize(v) - fork.localize(v) * (y[abs(v(i))] if v(i) > 0 else -y[-v(i)])) == 0


def test_type_d_mixed_basis_and_even_indices():
    # Three nonzero parts need a fourth negative entry, -1, to make the index even.
    lam = (3, 2, 1)
    assert Dx.from_mixed({(lam, ()): 1}) == Dx([-4, -3, -2, -1])
    a = DDx([-2, 4, -1, 3])
    assert (a.ring.from_mixed(a.as_mixed()) - a).expand(deep=False) == a.ring.zero
    with pytest.raises(ValueError, match="even"):
        Dx([-1])
    with pytest.raises(ValueError, match="even"):
        DDx(SignedPermutation([-2, 1]))
    with pytest.raises(ValueError, match="even"):
        a.localize([-1])
    with pytest.raises(TypeError, match="Cannot multiply"):
        a * DCx([-2, -1])
