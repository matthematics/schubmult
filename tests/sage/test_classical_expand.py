"""``ClassicalSchubertElement.expand()``: type B/C/D Schubert polynomials in Sage's Schur Q-/P-functions."""

import pytest

pytest.importorskip("sage.all")

from schubmult import Bx, ClassicalSchubertRing, Cx, DBx, DCx, DDx, Dx  # noqa: E402


def test_low_degree_expansions():
    Q = DCx([2, 1]).expand().parent()
    x, y = Q.base_ring().gens()
    assert DCx([2, 1]).expand() == Q[1] + (x[1] - y[1]) * Q[[]]
    P = DBx([-2, 1]).expand().parent()
    assert DBx([-2, 1]).expand() == P[2] - y[1] * P[1]
    assert str(Bx([-1]).expand()) == "HLP[1]"


@pytest.mark.parametrize("X", [Cx, Bx, Dx])
def test_expand_is_multiplicative(X):
    a = X([-1, -3, 4, 2])
    assert (a**2).expand() == a.expand() ** 2


@pytest.mark.parametrize("X", [DCx, DBx])
def test_double_expand_is_multiplicative(X):
    u, v = X([2, -3, 1]), X([-2, 1])
    assert (u * v).expand() == u.expand() * v.expand()


@pytest.mark.parametrize("typ", ["B", "C"])
@pytest.mark.parametrize("left,right", [("y", "z"), (None, "z"), ("y", None)])
def test_mixed_coefficients_expand(typ, left, right):
    R, T = ClassicalSchubertRing("x", left, typ), ClassicalSchubertRing("x", right, typ)
    a, b = R([-2, 1]), T([2, -3, 1])
    result = (a * b).expand()
    F = result.parent()
    assert result == F(a.expand()) * F(b.expand())
    assert F((b * a).expand()) == result


def test_type_d_mixed_polynomials_in_sage():
    a, b = DDx([-3, -1, 2]), DDx([2, -3, -1], "z")
    product = (a * b).expand()
    P = product.parent()
    assert P(DDx([-2, -1]).expand()) == P[1]
    assert product == P(a.expand()) * P(b.expand())
    assert (b * a).expand() == product
