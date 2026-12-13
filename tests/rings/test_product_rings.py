import pytest

from schubmult import DSx, Sx
from schubmult.abc import y
from schubmult.rings.direct_product_ring import DirectProductRing
from schubmult.symbolic import S, Symbol, sympify_sympy


@pytest.fixture(params=["tensor", "direct_product"])
def product_element(request):
    first, second = Sx([2, 1]), DSx([2, 1])
    if request.param == "tensor":
        elem = first @ second
    else:
        ring = DirectProductRing(first.ring, second.ring)
        elem = ring(first, second)
    return elem + elem.ring.one


def test_right_scalar_multiplication(product_element):
    ring = product_element.ring
    for elem in (ring.one, product_element, ring.zero):
        original = dict(elem)
        for scalar in (0, 2, -1, S.Half, (y[1] + 1) * (y[2] - 1)):
            result = elem * scalar
            assert result == scalar * elem
            assert result == elem * (scalar * ring.one)
            assert result.ring is ring
        assert dict(elem) == original


def test_right_scalar_multiplication_rejects_invalid_operand(product_element):
    with pytest.raises(TypeError):
        product_element * object()


def test_scalar_division_preserves_product_ring(product_element):
    result = product_element / 2
    assert result == S.Half * product_element
    assert result.ring is product_element.ring


def test_simplify_preserves_parent_and_input(product_element):
    ring = product_element.ring
    a = sympify_sympy(Symbol("a"))
    coefficient = (a**2 - 1) / (a - 1)
    keys = list(product_element)
    original = {key: coefficient if i == 0 else 3 for i, key in enumerate(keys)}
    elem = ring.from_dict(original)

    result = elem.simplify()

    assert result.ring is ring
    assert result is not elem
    assert dict(result) == {key: a + 1 if i == 0 else 3 for i, key in enumerate(keys)}
    assert dict(elem) == original

    zero = ring.from_dict({keys[0]: coefficient - a - 1}).simplify()
    assert zero == ring.zero
    assert zero.ring is ring
    assert zero.simplify().ring is ring
