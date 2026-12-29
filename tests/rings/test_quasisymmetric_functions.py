import pytest

from schubmult import QSym
from schubmult.abc import x
from schubmult.symbolic import Integer


def test_empty_composition_is_the_multiplicative_identity():
    ring = QSym()
    a = ring(1)
    for unit in (ring.one, a**0):
        assert isinstance(next(iter(unit)), tuple)
        assert dict(unit) == {(): 1}
        assert unit * a == a * unit == a
        assert unit.expand(0) == unit.expand(2) == 1
    assert (a + 1) * a == a * a + a


@pytest.mark.parametrize(("parts", "n"), [((1,), 0), ((1, 1), 1), ((2, 1, 3), 2)])
def test_expansion_needs_one_variable_per_part(parts, n):
    assert QSym()(*parts).expand(n) == 0


def test_only_terms_that_fit_contribute_to_a_finite_alphabet():
    ring = QSym()
    f = ring() + ring(1) + ring(2, 1)
    assert f.expand(0) == 1
    assert f.expand(1) == 1 + x[1]
    assert f.expand(Integer(2)) == 1 + x[1] + x[2] + x[1] ** 2 * x[2]


@pytest.mark.parametrize(("n", "error"), [(-1, ValueError), (1.5, TypeError), (True, TypeError)])
def test_invalid_variable_count(n, error):
    ring = QSym()
    for element in (ring(1), ring(), ring.zero):
        with pytest.raises(error):
            element.expand(n)
