import sys

import pytest

from schubmult import Bx, ClassicalSchubertRing, Cx, DBx, DCx, SignedPermutation
from schubmult.symbolic import expand
from schubmult.symbolic.poly.variables import GeneratingSet

x = GeneratingSet("x")
y = GeneratingSet("y")


def test_products():
    s0, s1 = DCx([-1]), DCx([2, 1])
    R = s0.ring
    assert s0 * s0 == 2 * R([-2, 1]) + 2 * y[1] * s0
    assert s0 * s1 == R([-2, 1]) + R([2, -1])
    assert DBx([-1]) * DBx([-1]) == DBx([-2, 1]) + y[1] * DBx([-1])
    assert Cx([-1]) ** 2 == 2 * Cx([-2, 1])
    assert Bx([-1]) ** 2 == Bx([-2, 1])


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
