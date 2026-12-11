"""``ClassicalSchubertElement.to_sage()``: type B/C/D Schubert polynomials in Sage's Schur Q-/P-functions."""

import pytest

pytest.importorskip("sage.all")

from sage.all import Partition  # noqa: E402

from schubmult import ClassicalSchubertRing, DSBx, DSCx, DSDx, SBx, SCx, SDx  # noqa: E402
from schubmult.mult.schur_q import p_product, q_product, strict_partitions  # noqa: E402
from schubmult.sage._classical import gamma_parent  # noqa: E402


@pytest.mark.parametrize("typ,product", [("C", q_product), ("B", p_product)])
def test_sage_free_gamma_products_match_sage(typ, product):
    F = gamma_parent(("x",), typ)
    for size in range(7):
        for n in range(size + 1):
            for lam in strict_partitions(n):
                for mu in strict_partitions(size - n):
                    expected = F[Partition(list(lam))] * F[Partition(list(mu))]
                    assert expected == F.sum_of_terms(((Partition(list(nu)), c) for nu, c in product(lam, mu).items()), distinct=True)


def test_low_degree_expansions():
    Q = DSCx([2, 1]).to_sage().parent()
    x, y = Q.base_ring().gens()
    assert DSCx([2, 1]).to_sage() == Q[1] + (x[1] - y[1]) * Q[[]]
    P = DSBx([-2, 1]).to_sage().parent()
    assert DSBx([-2, 1]).to_sage() == P[2] - y[1] * P[1]
    assert str(SBx([-1]).to_sage()) == "HLP[1]"


@pytest.mark.parametrize("X", [SCx, SBx, SDx])
def test_to_sage_is_multiplicative(X):
    a = X([-1, -3, 4, 2])
    assert (a**2).to_sage() == a.to_sage() ** 2


@pytest.mark.parametrize("X", [DSCx, DSBx])
def test_double_to_sage_is_multiplicative(X):
    u, v = X([2, -3, 1]), X([-2, 1])
    assert (u * v).to_sage() == u.to_sage() * v.to_sage()


@pytest.mark.parametrize("typ", ["B", "C"])
@pytest.mark.parametrize("left,right", [("y", "z"), (None, "z"), ("y", None)])
def test_mixed_coefficients_to_sage(typ, left, right):
    R, T = ClassicalSchubertRing("x", left, typ), ClassicalSchubertRing("x", right, typ)
    a, b = R([-2, 1]), T([2, -3, 1])
    result = (a * b).to_sage()
    F = result.parent()
    assert result == F(a.to_sage()) * F(b.to_sage())
    assert F((b * a).to_sage()) == result


def test_type_d_mixed_polynomials_in_sage():
    a, b = DSDx([-3, -1, 2]), DSDx([2, -3, -1], "z")
    product = (a * b).to_sage()
    P = product.parent()
    assert P(DSDx([-2, -1]).to_sage()) == P[1]
    assert product == P(a.to_sage()) * P(b.to_sage())
    assert (b * a).to_sage() == product


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_from_sage_inverts_classical_and_schur_expansions(typ):
    R, T = ClassicalSchubertRing("x", "y", typ), ClassicalSchubertRing("x", "z", typ)
    a = R([-2, -1]) * T([2, 1])
    image = a.to_sage()
    assert R.from_sage(image).almosteq(a)
    assert R.schur_ring.from_sage(image).almosteq(a.expand())
    assert a.expand().to_sage() == image
    assert R.to_sage(R.zero) == R.to_sage().zero()
    F = R.schur_ring.to_sage()
    with pytest.raises(ValueError, match="strict partition"):
        R.schur_ring.from_sage(F[1, 1])
    with pytest.raises(TypeError, match="Hall-Littlewood"):
        R.from_sage(ClassicalSchubertRing("x", None, "B" if typ == "C" else "C").to_sage().one())


def test_schur_conversion_has_a_common_coefficient_parent():
    f = ClassicalSchubertRing("z", "a", "C")([2, 1])
    assert f.to_sage() == f.expand().to_sage()
