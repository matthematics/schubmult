"""``ClassicalSchubertElement.expand()``: type B/C Schubert polynomials in Sage's Schur Q-/P-functions."""

import pytest

pytest.importorskip("sage.all")

from schubmult import Bx, Cx, DBx, DCx  # noqa: E402


def test_low_degree_expansions():
    Q = DCx([2, 1]).expand().parent()
    x, y = Q.base_ring().gens()
    assert DCx([2, 1]).expand() == Q[1] + (x[1] - y[1]) * Q[[]]
    P = DBx([-2, 1]).expand().parent()
    assert DBx([-2, 1]).expand() == P[2] - y[1] * P[1]
    assert str(Bx([-1]).expand()) == "HLP[1]"


@pytest.mark.parametrize("X", [Cx, Bx])
def test_expand_is_multiplicative(X):
    a = X([-1, -3, 4, 2])
    assert (a**2).expand() == a.expand() ** 2


@pytest.mark.parametrize("X", [DCx, DBx])
def test_double_expand_is_multiplicative(X):
    u, v = X([2, -3, 1]), X([-2, 1])
    assert (u * v).expand() == u.expand() * v.expand()
