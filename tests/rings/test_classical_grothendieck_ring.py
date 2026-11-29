import sys

import pytest

from schubmult import (
    ClassicalGrothendieckElement,
    ClassicalGrothendieckRing,
    ClassicalSchubertRing,
    DGBx,
    DGCx,
    DGDx,
    DGx,
    GBx,
    GCx,
    GDx,
    Permutation,
    SignedPermutation,
)
from schubmult.abc import beta, x, y, z
from schubmult.mult.classical_groth import grothmult_classical
from schubmult.symbolic import S, latex, pretty, sstr, sympify, sympify_sympy
from schubmult.symbolic.poly.variables import ZeroGeneratingSet


def assert_same_coefficients(actual, expected):
    for w in actual.keys() | expected.keys():
        assert sympify_sympy(actual.get(w, 0) - expected.get(w, 0)).cancel() == 0, w


@pytest.mark.parametrize("typ,single,double", [("B", GBx, DGBx), ("C", GCx, DGCx), ("D", GDx, DGDx)])
def test_public_constructors(typ, single, double):
    from schubmult.rings import schubert

    assert getattr(schubert, double.__name__) is double
    assert getattr(schubert, f"G{typ}x") is single
    assert schubert.ClassicalGrothendieckRing is ClassicalGrothendieckRing
    elem = double([2, 1])
    assert isinstance(elem, ClassicalGrothendieckElement)
    assert elem.ring.beta == beta
    assert elem.ring.typ == typ
    assert elem == double(Permutation([2, 1])) == double(SignedPermutation([2, 1]))
    assert elem.ring(elem) is elem
    assert elem.ring(0) == elem.ring.zero
    assert elem.ring(1) == elem.ring.one
    assert elem.ring.from_dict({(2, 1): 1, (): 0}) == elem
    assert single([2, 1]) == double([2, 1], None) == double([2, 1], "0") == double([2, 1], ZeroGeneratingSet())
    assert elem == double([2, 1], "y") == ClassicalGrothendieckRing("x", "y", typ.lower())([2, 1])
    assert "ClassicalGrothendieckRing" in repr(elem.ring)
    assert f"Type {typ} double Grothendieck" in str(elem.ring)


@pytest.mark.parametrize("typ", ["B", "C", "D"])
@pytest.mark.parametrize("value", [None, -1, 0, sympify("1/2")])
def test_ring_products_use_kernel_without_expansion(typ, value, monkeypatch):
    import schubmult.rings.schubert.classical_grothendieck_ring as module

    def forbid_expansion(*args, **kwargs):
        pytest.fail("Ring multiplication must not expand or simplify polynomials")

    monkeypatch.setitem(sys.modules, "sage", None)
    monkeypatch.setattr(module.ClassicalGrothendieckElement, "expand", forbid_expansion)
    monkeypatch.setattr(module.ClassicalGrothendieckElement, "simplify", forbid_expansion)
    ring = ClassicalGrothendieckRing(x, y, typ, value)
    u = SignedPermutation([-2, -1] if typ == "D" else [-1])
    v = SignedPermutation([2, 1])
    assert_same_coefficients(ring(u) * ring(v), grothmult_classical({u: 1}, v, y, typ, ring.beta))


def test_single_products_keep_stable_terms_and_beta_powers():
    assert GCx([-1]) ** 2 == 2 * GCx([-2, 1]) + beta * GCx([-3, 1, 2]) + beta * GCx([-2, -1]) + beta**2 * GCx([-3, -1, 2])
    assert GBx([-1]) ** 2 == GBx([-2, 1])
    assert GDx([-2, -1]) ** 2 == GDx([-3, -1, 2])


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_mixed_alphabet_linear_combinations_in_both_orders(typ):
    left, right = ClassicalGrothendieckRing(x, y, typ, -1), ClassicalGrothendieckRing(x, z, typ, -1)
    fork = [-2, -1] if typ == "D" else [-1]
    factor = (1 + y[2] - z[2]) ** 3
    a = factor * left(fork) + 2 * left.one
    b = (z[1] + 1) * right([2, 1]) - right(fork)
    for lhs, rhs in [(a, b), (b, a)]:
        actual = lhs * rhs
        assert actual.ring is lhs.ring
        expected = {}
        for v, cv in rhs.items():
            for w, c in grothmult_classical(lhs, v, lhs.ring.coeff_genset, typ, -1, coeff_genset2=rhs.ring.coeff_genset).items():
                expected[w] = expected.get(w, S.Zero) + cv * c
        assert_same_coefficients(actual, expected)
    assert (a * b)[SignedPermutation([2, 1])] != 0


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_identity_transports_between_coefficient_alphabets(typ):
    left, right = ClassicalGrothendieckRing(x, y, typ), ClassicalGrothendieckRing(x, z, typ)
    for lhs, rhs, a, b in [(left, right, y, z), (right, left, z, y)]:
        actual = lhs.one * rhs([2, 1])
        expected = (1 + beta * b[1]) / (1 + beta * a[1]) * lhs([2, 1]) + (b[1] - a[1]) / (1 + beta * a[1]) * lhs.one
        assert actual.ring is lhs
        assert_same_coefficients(actual, expected)
        assert_same_coefficients(rhs.one * actual, rhs([2, 1]))


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_single_double_mixed_products(typ):
    single, double = ClassicalGrothendieckRing(x, None, typ), ClassicalGrothendieckRing(x, y, typ)
    fork = [-2, -1] if typ == "D" else [-1]
    for lhs, rhs in [(single, double), (double, single)]:
        a, b = lhs(fork), rhs([2, 1])
        actual = a * b
        assert actual.ring is lhs
        assert_same_coefficients(actual, grothmult_classical(a, SignedPermutation([2, 1]), lhs.coeff_genset, typ, beta, coeff_genset2=rhs.coeff_genset))
    assert_same_coefficients(single.one * double([2, 1]), (1 + beta * y[1]) * single([2, 1]) + y[1] * single.one)
    assert_same_coefficients(double.one * single([2, 1]), 1 / (1 + beta * y[1]) * (double([2, 1]) - y[1] * double.one))


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_beta_zero_matches_classical_schubert_ring_with_negated_alphabets(typ):
    k_left, k_right = ClassicalGrothendieckRing(x, y, typ, 0), ClassicalGrothendieckRing(x, z, typ, 0)
    c_left, c_right = ClassicalSchubertRing(x, y, typ), ClassicalSchubertRing(x, z, typ)
    fork = [-2, -1] if typ == "D" else [-1]
    flip = {genset[i]: -genset[i] for genset in [y, z] for i in range(1, 5)}
    expected = {w: c.subs(flip) for w, c in (c_left(fork) * c_right([2, 1])).items()}
    assert_same_coefficients(k_left(fork) * k_right([2, 1]), expected)


@pytest.mark.parametrize("typ", ["B", "C", "D"])
def test_associativity_with_three_coefficient_alphabets(typ):
    a = ClassicalGrothendieckRing(x, y, typ, -1)([-2, -1] if typ == "D" else [-1])
    b = ClassicalGrothendieckRing(x, z, typ, -1).one
    c = ClassicalGrothendieckRing(x, None, typ, -1)([2, 1])
    assert_same_coefficients((a * b) * c, a * (b * c))


def test_arithmetic_and_equal_ring_instances():
    ring = DGCx([]).ring
    equal_ring = ClassicalGrothendieckRing(x, y, "C")
    a, b = ring([-1]), equal_ring([2, 1])
    assert a == equal_ring([-1])
    assert not a != equal_ring([-1])
    assert a != b
    assert ring == equal_ring and hash(ring) == hash(equal_ring)
    scalar = (1 + y[1] - z[1]) ** 2
    assert a * scalar == scalar * a == a.mult_poly(scalar)
    assert ring(scalar) == scalar * ring.one
    assert a * ring.one == ring.one * a == a
    assert a * ring.zero == ring.zero * a == ring.zero
    assert a**0 == ring.one
    assert a - a == ring.zero
    assert_same_coefficients((a + b) * a, a * a + b * a)
    assert (a * scalar).expand(deep=False).ring is ring


@pytest.mark.parametrize(
    "other",
    [
        ClassicalGrothendieckRing(x, y, "B")([2, 1]),
        ClassicalGrothendieckRing(x, y, "C", 0)([2, 1]),
        ClassicalGrothendieckRing(z, y, "C")([2, 1]),
        ClassicalSchubertRing(x, y, "C")([2, 1]),
        DGx([2, 1]),
    ],
)
def test_incompatible_products_are_rejected(other):
    with pytest.raises(TypeError, match="Cannot multiply"):
        DGCx([2, 1]) * other


@pytest.mark.parametrize("operation", ["add", "sub", "convert"])
@pytest.mark.parametrize("other", [DGCx([2, 1], "z"), DGCx([2, 1], beta=0), DGBx([2, 1])])
def test_incompatible_bases_are_not_silently_combined(operation, other):
    elem = DGCx([2, 1])
    with pytest.raises(ValueError):
        if operation == "add":
            elem + other
        elif operation == "sub":
            elem - other
        else:
            elem.ring(other)


def test_indices_and_type_are_validated():
    with pytest.raises(ValueError, match="type must"):
        ClassicalGrothendieckRing(x, y, "A")
    with pytest.raises(ValueError, match="even"):
        DGDx([-1])
    with pytest.raises(ValueError, match="even"):
        GDx.from_dict({SignedPermutation([-2, 1]): 1})
    with pytest.raises(ValueError, match="one-line"):
        DGBx([1, 1])
    ring = DGCx([]).ring
    assert ring.from_dict({(): 2, (1,): 3}) == 5 * ring.one


@pytest.mark.parametrize("operation", ["construct", "right_multiply", "left_multiply", "mult_poly", "expand", "as_polynomial"])
def test_unimplemented_polynomial_operations_fail_explicitly(operation):
    elem = DGCx([-1])
    with pytest.raises(NotImplementedError, match="not implemented"):
        if operation == "construct":
            elem.ring(x[1])
        elif operation == "right_multiply":
            elem * x[1]
        elif operation == "left_multiply":
            x[1] * elem
        elif operation == "mult_poly":
            elem.mult_poly(x[1])
        elif operation == "expand":
            elem.expand()
        else:
            elem.as_polynomial()


@pytest.mark.parametrize("typ,single,double", [("B", GBx, DGBx), ("C", GCx, DGCx), ("D", GDx, DGDx)])
def test_printing(typ, single, double):
    elem = double([2, 1])
    assert str(elem) == f"DG{typ}x((2, 1), y)"
    assert str(single([2, 1])) == f"G{typ}x((2, 1))"
    assert f"DG{typ}x" in sstr(elem.as_expr())
    assert "\\mathfrak{G}" in latex(elem) and typ in latex(elem)
    assert typ in pretty(elem)
    assert str(elem.ring.zero) == "0"
    assert str(elem.ring.one) == "1"
    assert elem.as_expr() != double([-2, -1]).as_expr()
    assert elem.as_expr() != double([2, 1], "z").as_expr()
    assert elem.as_expr() != single([2, 1]).as_expr()
    assert elem.as_expr() != double([2, 1], beta=-1).as_expr()
    assert double([2, 1], beta=0).as_expr() != double([2, 1], beta=-1).as_expr()
    assert "beta=-1" in str(double([2, 1], beta=-1))
    assert len((elem + double([-2, -1])).as_expr().args) == 2
