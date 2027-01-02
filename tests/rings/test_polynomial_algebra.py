import operator
from unittest.mock import patch

import pytest


def test_polynomial_basis_interning():
    from schubmult.abc import beta, x, y, z
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, GrovePolyBasis, MonomialBasis

    assert MonomialBasis(x) is MonomialBasis(genset=x)
    assert MonomialBasis(x) is not MonomialBasis(y)
    assert GrovePolyBasis(x) is GrovePolyBasis(genset=x, beta=1)
    assert GrovePolyBasis(x, beta) is not GrovePolyBasis(x)

    basis = DoubleForestPolyBasis(x, y)
    assert basis is DoubleForestPolyBasis(n=None, coeff_genset=y, genset=x)
    assert basis is not DoubleForestPolyBasis(z, y)
    assert basis is not DoubleForestPolyBasis(x, z)
    assert basis is not DoubleForestPolyBasis(x, y, n=3)


def test_polynomial_basis_ring_aliases():
    from schubmult import DSx, Gx, Sx
    from schubmult.abc import x
    from schubmult.rings.polynomial_algebra import CompositionSchubertPolyBasis, GrothendieckPolyBasis, SchubertPolyBasis, SepDescPolyBasis
    from schubmult.rings.polynomial_algebra.anti_schubert_poly_basis import AntiSchubertPolyBasis

    double = DSx([]).ring
    for basis in (SchubertPolyBasis, AntiSchubertPolyBasis, CompositionSchubertPolyBasis):
        assert basis() is basis(x) is basis(Sx) is basis(ring=Sx)
        assert basis(x, ring=double) is basis(double)
        assert basis(double) is not basis(Sx)
    assert CompositionSchubertPolyBasis(x) is not SchubertPolyBasis(x)
    assert GrothendieckPolyBasis() is GrothendieckPolyBasis(x)
    assert GrothendieckPolyBasis(Gx) is GrothendieckPolyBasis(ring=Gx)
    assert GrothendieckPolyBasis(Gx) is not GrothendieckPolyBasis(x)
    assert SepDescPolyBasis(2) is SepDescPolyBasis(k=2, ring=Sx)
    assert SepDescPolyBasis(2) is not SepDescPolyBasis(3)
    assert SepDescPolyBasis(2) is not SepDescPolyBasis(2, double)


def test_basis_subclass_uses_its_own_constructor_parameters():
    from schubmult.abc import x
    from schubmult.rings.polynomial_algebra import SchubertPolyBasis

    class FlaggedBasis(SchubertPolyBasis):
        def __init__(self, genset, *, flag=1):
            super().__init__(genset)
            self.flag = flag

    assert FlaggedBasis(x) is FlaggedBasis(genset=x, flag=1)
    assert FlaggedBasis(x) is not FlaggedBasis(x, flag=2)


def test_mutable_alphabets_are_not_interned():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import MonomialBasis, PolynomialAlgebra

    variables = [0, x[1], x[2]]
    first = PolynomialAlgebra(MonomialBasis(variables))
    second = PolynomialAlgebra(MonomialBasis(genset=variables.copy()))
    variables[2] = y[2]
    assert first(0, 1).expand() == y[2]
    assert second(0, 1).expand() == x[2]


def test_basic_forest():
    from schubmult.rings.polynomial_algebra import ForestPoly
    from schubmult.abc import x

    assert (ForestPoly(0, 2, 0, 1).expand() - (x[2] ** 2 * x[4] + x[1] * x[2] * x[4] + x[1] ** 2 * x[4] + x[2] ** 2 * x[3] + x[1] * x[2] * x[3] + x[1] ** 2 * x[3] + x[1] ** 2 * x[2] + x[1] * x[2] ** 2)).expand() == 0


@pytest.mark.parametrize("key", [(0, 1), (0, 0, 2)])
def test_grove_monomial_conversion_preserves_beta(key):
    from schubmult.abc import beta, x
    from schubmult.rings.polynomial_algebra import GrovePolyBasis, MonomialBasis, PolynomialAlgebra

    monomials = MonomialBasis(x)
    for b in (0, 1, beta):
        grove = PolynomialAlgebra(GrovePolyBasis(x, beta=b))(*key)
        converted = grove.change_basis(monomials)
        assert dict(converted) == monomials.from_expr(grove.expand(), length=len(key))


def test_grove_product_preserves_beta():
    from schubmult.abc import beta, x
    from schubmult.rings.polynomial_algebra import GrovePolyBasis, PolynomialAlgebra

    for b in (1, beta, 0, -1):
        grove = PolynomialAlgebra(GrovePolyBasis(x, beta=b))
        square = grove(0, 1) * grove(0, 1)
        expected = {(0, 2): 1, (1, 1): 1}
        if b != 0:
            expected.update({(1, 2): b, (2, 1): b, (2, 2): b**2})
        assert dict(square) == expected


def test_grove_product_scales_multiplicities():
    from schubmult.abc import beta, x
    from schubmult.rings.polynomial_algebra import GrovePolyBasis, PolynomialAlgebra

    grove = PolynomialAlgebra(GrovePolyBasis(x, beta=beta))
    product = (3 * grove(0, 2)) * grove(0, 1)
    assert product[2, 2] == 6 * beta


def test_forest_slide_expansion():
    from schubmult.rings.polynomial_algebra import ForestPoly, FSlide
    from schubmult import Permutation

    n = 5
    perms = Permutation.all_permutations(n)
    for perm in perms:
        assert (ForestPoly(*perm.code).change_basis(FSlide._basis).expand() - ForestPoly(*perm.code).expand()).expand() == 0


def test_schubert_expansion():
    from schubmult.rings.polynomial_algebra import ForestPoly, Schub
    from schubmult import Permutation

    n = 5
    perms = Permutation.all_permutations(n)
    fbasis = ForestPoly._basis
    for perm in perms:
        forestish = Schub(perm).change_basis(fbasis)
        base_expand = Schub(perm).expand()
        assert (forestish.expand().expand() - base_expand.expand()).expand() == 0


def test_forest_product():
    from schubmult.rings.polynomial_algebra import ForestPoly

    prod = ForestPoly(0, 2, 0, 1) * ForestPoly(2, 0, 0, 2)
    expected_result = (
        ForestPoly(2, 2, 0, 3)
        + ForestPoly(2, 2, 1, 2)
        + ForestPoly(2, 2, 2, 1)
        + ForestPoly(2, 3, 0, 2)
        + ForestPoly(2, 3, 1, 1)
        + ForestPoly(2, 4, 0, 1)
        + ForestPoly(3, 1, 0, 3)
        + ForestPoly(3, 1, 1, 2)
        + ForestPoly(3, 1, 2, 1)
        + 2 * ForestPoly(3, 2, 0, 2)
        + 2 * ForestPoly(3, 2, 1, 1)
        + 2 * ForestPoly(3, 3, 0, 1)
        + ForestPoly(4, 0, 0, 3)
        + ForestPoly(4, 0, 1, 2)
        + ForestPoly(4, 0, 2, 1)
        + ForestPoly(4, 1, 0, 2)
        + ForestPoly(4, 1, 1, 1)
        + 2 * ForestPoly(4, 2, 0, 1)
        + ForestPoly(5, 0, 0, 2)
        + ForestPoly(5, 0, 1, 1)
        + ForestPoly(5, 1, 0, 1)
        + ForestPoly(6, 0, 0, 1)
    )

    assert prod == expected_result
    assert (prod.expand() - expected_result.expand()).expand() == 0
    assert ((ForestPoly(0, 2, 0, 1).expand() * ForestPoly(2, 0, 0, 2).expand()).expand() - expected_result.expand()).expand() == 0


@pytest.mark.parametrize("operation", [operator.add, operator.sub])
def test_mixed_basis_add_sub(operation):
    from schubmult.abc import x, z
    from schubmult.rings.polynomial_algebra import DoubleForest, DoubleForestPolyBasis, ForestPoly, Monomial, PolynomialAlgebra
    from schubmult.symbolic import expand

    dz = PolynomialAlgebra(DoubleForestPolyBasis(x, z))
    for a, b in ((Monomial(0, 1), ForestPoly(0, 1)), (DoubleForest(1), dz(1))):
        for lhs, rhs in ((a, b), (b, a)):
            result = operation(lhs, rhs)
            assert result.ring is lhs.ring
            assert dict(result) == dict(operation(lhs, rhs.change_basis(lhs.ring._basis)))
            assert expand(result.expand() - operation(lhs.expand(), rhs.expand())) == 0


@pytest.mark.parametrize("operation", [operator.add, operator.sub])
def test_mixed_basis_add_sub_reject_incompatible_operands(operation):
    from schubmult import Sx
    from schubmult.abc import x, z
    from schubmult.rings.polynomial_algebra import ElemSymPolyBasis, ForestPoly, Monomial, MonomialBasis, PolynomialAlgebra

    for other in (PolynomialAlgebra(MonomialBasis(z))(0, 1), Sx([2, 1])):
        with pytest.raises(TypeError):
            operation(Monomial(0, 1), other)

    elementary = PolynomialAlgebra(ElemSymPolyBasis(x))((0, 1), 2)
    with pytest.raises(TypeError, match="ElemSymPolyBasis.*ForestPolyBasis"):
        operation(ForestPoly(0, 1), elementary)


def test_product_in_different_bases_over_the_same_generators():
    from schubmult.abc import x
    from schubmult.rings.polynomial_algebra import ForestPoly, Monomial

    monomial, forest = Monomial(0, 1), ForestPoly(0, 1)
    expected = x[2] * (x[1] + x[2])
    for lhs, rhs in [(monomial, forest), (forest, monomial)]:
        result = lhs * rhs
        assert result.ring is lhs.ring
        assert (result.expand() - expected).expand() == 0


def test_double_forest_mixed_coefficient_generators():
    from schubmult.abc import x, y, z
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, PolynomialAlgebra

    dy = PolynomialAlgebra(DoubleForestPolyBasis(x, y))
    dz = PolynomialAlgebra(DoubleForestPolyBasis(x, z))
    a, b = dy(0, 1, 2), dz(1, 0, 0)

    # The one-node forest in the z alphabet is x_1 - z_1, not x_1 - y_1.
    expected_poly = a.expand() * (x[1] - z[1])
    with patch.object(b, "change_basis", wraps=b.change_basis) as convert:
        product = a * b
    convert.assert_called_once_with(dy._basis)
    assert dict(product) == {(0, 1, 2): y[1] - z[1], (1, 1, 2): 1, (2, 0, 2): 1}
    for result, ring in [(product, dy), (b * a, dz)]:
        assert result.ring is ring
        assert (result.expand() - expected_poly).expand() == 0


def test_double_forest_mixed_product_with_unit_and_zero():
    from schubmult.abc import x, y, z
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, PolynomialAlgebra

    dy = PolynomialAlgebra(DoubleForestPolyBasis(x, y))
    dz = PolynomialAlgebra(DoubleForestPolyBasis(x, z))
    rhs = 2 * dz(1, 0, 0) + dz.one
    assert ((dy.one * rhs).expand() - (2 * (x[1] - z[1]) + 1)).expand() == 0
    assert dy.zero * rhs == dy.zero


def test_double_forest_conversion_preserves_ambient_lengths():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, Monomial

    basis = DoubleForestPolyBasis(x, y)
    short, long = Monomial(1), Monomial(1, 0)
    element = Monomial.one + short - long
    converted = element.change_basis(basis)
    assert converted == Monomial.one.change_basis(basis) + short.change_basis(basis) - long.change_basis(basis)
    assert converted.change_basis(Monomial._basis) == element


def test_double_forest_mixed_product_distributes_over_lengths():
    from schubmult.abc import x, y, z
    from schubmult.rings.polynomial_algebra import DoubleForest, DoubleForestPolyBasis, PolynomialAlgebra

    dz = PolynomialAlgebra(DoubleForestPolyBasis(x, z))
    a, b, c = DoubleForest(1), dz(1), dz(1, 0)
    product = a * (b + c)
    assert product.ring is DoubleForest
    assert dict(product) == dict(a * b + a * c) == {(2,): 1, (1,): y[2] - z[1]}


def test_double_forest_same_coefficient_generators():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, PolynomialAlgebra

    dy = PolynomialAlgebra(DoubleForestPolyBasis(x, y))
    other = PolynomialAlgebra(DoubleForestPolyBasis(genset=x, coeff_genset=y))
    a, b = dy(0, 1, 2), other(1, 0, 0)
    for lhs, rhs in [(a, b), (b, a)]:
        with patch.object(rhs, "change_basis", wraps=rhs.change_basis) as convert:
            result = lhs * rhs
        convert.assert_not_called()
        assert result.ring is lhs.ring
        assert result == dy(1, 1, 2) + dy(2, 0, 2)


def test_double_forest_cached_expansions_are_isolated():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, ForestPolyBasis, PolynomialAlgebra

    basis = DoubleForestPolyBasis(x, y, n=3)
    key = (1, 0)
    expected = {(0, 0): -y[1], key: 1}
    for _ in range(2):
        row = basis.basis_forest_expansion(key, length=2)
        assert row == expected
        row.clear()

    with patch.object(DoubleForestPolyBasis, "__init__", side_effect=AssertionError("reinitialized basis")):
        other = DoubleForestPolyBasis(x, y, 3)
    assert other is basis
    assert dict(PolynomialAlgebra(other)(key).change_basis(ForestPolyBasis(x))) == expected


def test_double_forest_square_straightens_once():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis

    basis = DoubleForestPolyBasis(x, y)
    key = (0, 0, 2)
    with patch.object(basis, "from_forest_dict", wraps=basis.from_forest_dict) as straighten:
        square = basis.product(key, key)
    assert straighten.call_count == 1
    assert (basis.expand(square) - basis.basis_polynomial(key) ** 2).expand() == 0


def test_double_forest_straightening_updates_only_touched_coefficients():
    from itertools import product

    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import double_forest_poly_basis as df

    basis = df.DoubleForestPolyBasis(x, y)
    forest = {k: 1 for k in product(range(4), repeat=4) if sum(k) == 3}
    original = dict(forest)
    basis.from_forest_dict(forest, 4)
    rows = {k: dict(v) for k, v in basis._basis_forest_cache.items()}

    with patch.object(df, "expand", wraps=df.expand) as ex, patch.object(basis, "_basis_forest_expansion", wraps=basis._basis_forest_expansion) as row:
        result = basis.from_forest_dict(forest, 4)

    assert len(forest) == 20
    assert len(result) == 35
    assert forest == original
    assert basis._basis_forest_cache == rows
    assert row.call_count == len(result)
    # One normalization per input entry and per off-diagonal row update, not per residual entry per pivot.
    assert ex.call_count <= len(forest) + sum(len(rows[k, 4]) - 1 for k in result)
    round_trip = {k: df.expand(v) for k, v in basis.transition_forest(result).items()}
    assert {k: v for k, v in round_trip.items() if v != 0} == forest


def test_double_forest_straightening_combines_keys_and_cancels_symbolically():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis
    from schubmult.symbolic import expand

    basis = DoubleForestPolyBasis(x, y)
    forest = {(1,): 1, (1, 0): -1, (0, 1): 1}
    assert basis.from_forest_dict(forest, 2) == {(0, 1): 1, (0, 0): y[1] + y[2]}
    assert forest == {(1,): 1, (1, 0): -1, (0, 1): 1}
    assert basis.from_forest_dict({(2,): y[1], (2, 0): y[2]}, 2) == basis.from_forest_dict({(2, 0): y[1] + y[2]}, 2)

    key = (0, 1, 1)
    row = basis.basis_forest_expansion(key, 3)
    assert len(row) > 1
    coeff = (y[1] - y[2]) * (y[1] + y[3])
    forest = {k: coeff * v for k, v in row.items()}
    forest[(1,)] = (y[1] + y[2]) ** 2
    forest[(1, 0, 0)] = -(y[1] ** 2) - 2 * y[1] * y[2] - y[2] ** 2
    assert basis.from_forest_dict(forest, 3) == {key: expand(coeff)}
    assert basis.basis_forest_expansion(key, 3) == row


@pytest.mark.parametrize(
    ("forest", "row"),
    [
        ({(0, 1, 0): 1}, None),
        ({(1, 0): 1}, {(1, 0): 1, (0, 1): 1}),
        ({(1, 0): 1}, {(1, 0): 2}),
    ],
)
def test_double_forest_straightening_fails_without_progress(forest, row):
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis

    basis = DoubleForestPolyBasis(x, y)
    if row is None:
        with pytest.raises(RuntimeError, match="straightening stalled"):
            basis.from_forest_dict(forest, 2)
        return
    with patch.object(basis, "_basis_forest_expansion", return_value=row), pytest.raises(RuntimeError, match="straightening stalled"):
        basis.from_forest_dict(forest, 2)


def test_default_product_matches_pairwise_transitions():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis, KeyPolyBasis
    from schubmult.symbolic import S, expand
    from schubmult.utils.perm_utils import add_perm_dict

    key = (0, 1, 0)
    for basis in (DoubleForestPolyBasis(x, y), KeyPolyBasis(x)):
        monom = basis.monomial_basis
        for a, b in [(key, key), ((), key), (key, ()), ((), ()), (key, (0, 1))]:
            left = basis.transition(monom)({a: -2})
            right = basis.transition(monom)({b: S.One})
            expected = {}
            for i, u in left.items():
                for j, v in right.items():
                    expected = add_perm_dict(expected, monom.transition(basis)(monom.product(i, j, u * v)))
            actual = basis.product(a, b, coeff=-2)
            assert all(expand(actual.get(k, 0) - expected.get(k, 0)) == 0 for k in actual.keys() | expected.keys())


def test_default_product_keeps_ambient_lengths_separate():
    from schubmult.abc import x, y
    from schubmult.rings.polynomial_algebra import DoubleForestPolyBasis

    basis = DoubleForestPolyBasis(x, y)
    # Simulate an expansion containing the same monomial in two ambient lengths.
    with patch.object(basis, "transition_monomial", side_effect=[{(1,): 1, (1, 0): -1}, {(): 1}]):
        result = basis.product((1,), ())
    assert result == {(1,): 1, (0,): y[1], (1, 0): -1, (0, 0): -y[1]}


def test_fundamental_slide_change_basis():
    from schubmult.rings.polynomial_algebra import FundamentalSlidePolyBasis, SchubertPolyBasis, MonomialBasis
    from schubmult import Sx, Permutation, PolynomialAlgebra

    n = 5
    perms = Permutation.all_permutations(n)
    fslide = PolynomialAlgebra(FundamentalSlidePolyBasis(Sx.genset))
    for perm in perms:
        assert (fslide(*perm.code).change_basis(SchubertPolyBasis(Sx)).expand() - fslide(*perm.code).expand()).expand() == 0
        assert (fslide(*perm.code).change_basis(SchubertPolyBasis(Sx)).change_basis(FundamentalSlidePolyBasis(Sx.genset)).expand() - fslide(*perm.code).expand()).expand() == 0
        assert (fslide(*perm.code).change_basis(MonomialBasis(Sx.genset)).expand() - fslide(*perm.code).expand()).expand() == 0


def test_fundamental_slide_product():
    from schubmult.rings.polynomial_algebra import FundamentalSlidePolyBasis, MonomialBasis
    from schubmult import Sx, Permutation, PolynomialAlgebra

    n = 4
    perms = Permutation.all_permutations(n)
    fslide = PolynomialAlgebra(FundamentalSlidePolyBasis(Sx.genset))
    for perm1 in perms:
        for perm2 in perms:
            a, b = fslide(*perm1.code), fslide(*perm2.code)
            assert dict((a * b).change_basis(MonomialBasis)) == dict(a.change_basis(MonomialBasis) * b.change_basis(MonomialBasis))


def test_standalone_slide_and_glide_products_pad_shorter_keys():
    from schubmult.rings.polynomial_algebra.fundamental_slide_poly_basis import slide_product
    from schubmult.rings.polynomial_algebra.glide_poly_basis import glide_product

    for product in (slide_product, glide_product):
        assert product((1,), (1, 0)) == product((1, 0), (1,)) == {(2, 0): 1}


def test_monomial_from_expr():
    from schubmult.rings.polynomial_algebra import PolynomialAlgebra, MonomialBasis
    from schubmult.symbolic import expand
    from schubmult.abc import x

    monom = PolynomialAlgebra(MonomialBasis(x))
    test_poly = (x[1] ** 2 + 2 * x[1] * x[2] + x[2] ** 2) ** 2
    assert expand(monom.from_expr(test_poly).expand() - expand(test_poly)) == 0


def test_monomial_product():
    from schubmult.rings.polynomial_algebra import PolynomialAlgebra, MonomialBasis
    from schubmult.abc import x

    monom = PolynomialAlgebra(MonomialBasis(x))
    poly1 = x[1] ** 2 + 2 * x[1] * x[2] + x[2] ** 2
    poly2 = x[1] + x[2]
    result = poly1 * poly2
    monom1 = monom.from_expr(poly1)
    monom2 = monom.from_expr(poly2)
    result_monom = monom.from_expr(result)
    assert (monom1 * monom2).almosteq(result_monom)
    assert ((monom1 * monom2).expand() - result_monom.expand()).expand() == 0


def test_schubert_key_expansion():
    from schubmult.rings.polynomial_algebra import SchubertPolyBasis, KeyPolyBasis
    from schubmult import Sx, Permutation, PolynomialAlgebra
    from schubmult.symbolic import expand

    n = 5
    perms = Permutation.all_permutations(n)
    sch = PolynomialAlgebra(SchubertPolyBasis(Sx))
    for perm in perms:
        assert expand(sch(perm).change_basis(KeyPolyBasis(Sx.genset)).expand() - sch(perm).expand()) == 0

from schubmult.rings.polynomial_algebra import PolynomialAlgebra, MonomialBasis, SchubertPolyBasis, CompositionSchubertPolyBasis, ElemSymPolyBasis, FundamentalSlidePolyBasis, ForestPolyBasis, MonomialSlidePolyBasis, KeyPolyBasis, GrothendieckPolyBasis, GrovePolyBasis, GlidePolyBasis, LascouxPolyBasis

@pytest.mark.parametrize("basis", [
    MonomialBasis, 
    SchubertPolyBasis, 
    CompositionSchubertPolyBasis,
    ElemSymPolyBasis, 
    FundamentalSlidePolyBasis, 
    ForestPolyBasis, 
    MonomialSlidePolyBasis, 
    KeyPolyBasis,
    GrothendieckPolyBasis,
    GrovePolyBasis,
    GlidePolyBasis,
    LascouxPolyBasis,
    ])
def test_monomial_basis_transitions(basis):
    from schubmult.abc import x

    PA = PolynomialAlgebra(MonomialBasis(x))

    # degree 6: one degree higher makes the Lascoux round trip ~6x slower for no extra coverage
    monom_elem = PA(1, 2, 1, 1) + PA(2, 1, 0, 2) + PA(0, 1, 3, 0)
    monom_elem2 = monom_elem.change_basis(basis).change_basis(MonomialBasis(x))
    assert monom_elem2.almosteq(monom_elem)

@pytest.mark.parametrize("basis", [
    MonomialBasis, 
    SchubertPolyBasis, 
    CompositionSchubertPolyBasis,
    ElemSymPolyBasis, 
    FundamentalSlidePolyBasis, 
    ForestPolyBasis, 
    MonomialSlidePolyBasis, 
    KeyPolyBasis,
    GrothendieckPolyBasis,
    GrovePolyBasis,
    GlidePolyBasis,
    LascouxPolyBasis,
    ])
def test_schubert_basis_transitions(basis):
    from schubmult.abc import x
    from schubmult import uncode

    Schub = PolynomialAlgebra(SchubertPolyBasis(x))

    monom_elem = Schub(uncode([2, 0, 1, 2])) - Schub(uncode([1, 0, 1]), 4)
    monom_elem2 = monom_elem.change_basis(basis).change_basis(SchubertPolyBasis)
    assert monom_elem2.almosteq(monom_elem)


@pytest.mark.parametrize("source", [MonomialBasis, SchubertPolyBasis, GrothendieckPolyBasis, KeyPolyBasis, ElemSymPolyBasis])
def test_composition_schubert_receives_composition_keys(source):
    """Transitions into the composition-indexed Schubert basis must produce Lehmer codes, not the
    ``(perm, length)`` keys of ``SchubertPolyBasis`` (regression: ``from_expr`` used to leave those in place,
    which then broke every transition out of the ring)."""
    from schubmult import uncode
    from schubmult.abc import x
    from schubmult.symbolic import expand

    comp_basis = CompositionSchubertPolyBasis(x)
    Comp = PolynomialAlgebra(comp_basis)
    Schub = PolynomialAlgebra(SchubertPolyBasis(x))
    elem = (Schub(uncode([2, 0, 1, 2])) + 3 * Schub(uncode([1, 0, 1]), 4)).change_basis(source)
    comp = elem.change_basis(comp_basis)
    assert all(comp_basis.is_key(k) and all(isinstance(a, int) for a in k) for k in comp), list(comp)
    assert comp == Comp(2, 0, 1, 2) + 3 * Comp(1, 0, 1, 0)
    assert expand(comp.change_basis(MonomialBasis(x)).expand() - elem.expand()) == 0

    parsed = Comp.from_expr(x[1] ** 2 * x[2] + x[1], length=3)
    assert parsed == Comp(2, 1, 0) + Comp(1, 0, 0)
    assert parsed.change_basis(MonomialBasis(x)).change_basis(comp_basis) == parsed


def test_composition_schubert_two_part_keys():
    from schubmult import uncode
    from schubmult.abc import x
    from schubmult.rings.polynomial_algebra import CompositionSchubertPolyBasis, PolynomialAlgebra, SchubertPolyBasis

    comp_basis = CompositionSchubertPolyBasis(x)
    Comp = PolynomialAlgebra(comp_basis)
    Schub = PolynomialAlgebra(SchubertPolyBasis(x))
    expected = Comp(uncode([0, 1]), 2)

    assert Comp(0, 1) == expected
    assert Comp((0, 1)) == expected
    assert Comp(1, 0, 0) == Comp((1, 0, 0))
    assert Comp((uncode([0, 1]), 2)) == expected

    changed = Schub(uncode([0, 1]), 2).change_basis(comp_basis)
    assert changed == expected
    assert str(changed) == str(expected)


@pytest.mark.parametrize("basis", [
    MonomialBasis,
    SchubertPolyBasis,
    ElemSymPolyBasis,
    FundamentalSlidePolyBasis,
    ForestPolyBasis,
    MonomialSlidePolyBasis,
    KeyPolyBasis,
    GrothendieckPolyBasis,
    GrovePolyBasis,
    GlidePolyBasis,
    LascouxPolyBasis,
    ])
def test_basis_product_matches_polynomial_product(basis):
    from schubmult.abc import x
    from schubmult.symbolic import expand

    PA = PolynomialAlgebra(MonomialBasis(x))
    left_monom = PA(1, 0, 2) + 2 * PA(0, 1, 1)
    right_monom = PA(1, 1, 0) - PA(0, 0, 1)
    left = left_monom.change_basis(basis)
    right = right_monom.change_basis(basis)

    prd = left * right
    assert prd.change_basis(MonomialBasis(x)).almosteq(left_monom * right_monom)
    assert expand(prd.expand() - left.expand() * right.expand()) == 0


@pytest.mark.parametrize("basis", [
    MonomialBasis,
    SchubertPolyBasis,
    ElemSymPolyBasis,
    FundamentalSlidePolyBasis,
    ForestPolyBasis,
    MonomialSlidePolyBasis,
    KeyPolyBasis,
    GrothendieckPolyBasis,
    GrovePolyBasis,
    GlidePolyBasis,
    LascouxPolyBasis,
    ])
def test_basis_coproduct_matches_monomial_coproduct(basis):
    from schubmult.abc import x
    from schubmult.rings.polynomial_algebra.base_polynomial_basis import PolynomialBasis

    PA = PolynomialAlgebra(MonomialBasis(x))
    monom_elem = PA(1, 0, 2) + 2 * PA(0, 1, 1) - PA(2, 1, 0)
    cprd = monom_elem.change_basis(basis).coproduct()

    assert PolynomialBasis.change_tensor_basis(cprd, MonomialBasis(x), MonomialBasis(x)).almosteq(monom_elem.coproduct())


@pytest.mark.parametrize("basis", [FundamentalSlidePolyBasis, GlidePolyBasis, GrovePolyBasis, LascouxPolyBasis])
def test_native_product_respects_ambient_length(basis):
    from schubmult.abc import x

    ring = PolynomialAlgebra(basis(x))
    a, b = ring(1), ring(1, 0)
    assert dict(a * b) == dict(b * a) == {}
    assert dict(b * b) == {(2, 0): 1}
    assert dict(ring.one * b) == dict(b * ring.one) == dict(b)


@pytest.mark.parametrize("basis", [GlidePolyBasis, GrovePolyBasis, LascouxPolyBasis])
def test_cached_basis_products_are_isolated(basis):
    from schubmult.abc import x
    from schubmult.symbolic import S

    key = (1, 0)
    b = basis(x)
    elem = PolynomialAlgebra(b)(key)
    b.product(key, key, S.One).clear()
    assert dict(elem * elem) == {(2, 0): 1}


def test_cached_coproduct_uses_the_requesting_parent():
    from schubmult.abc import x

    basis = MonomialBasis(x)
    left, right = PolynomialAlgebra(basis), PolynomialAlgebra(basis)
    key = (1, 0)
    left.coproduct_on_basis(key).clear()
    result = right.coproduct_on_basis(key)
    assert dict(result) == {((), key): 1, ((1,), (0,)): 1, (key, ()): 1}
    assert all(factor is right for factor in result.ring.rings)


def test_monomial_coproduct_deconcatenates():
    from schubmult.abc import x

    PA = PolynomialAlgebra(MonomialBasis(x))
    T = PA @ PA
    expected = T(((), (1, 0, 2))) + T(((1,), (0, 2))) + T(((1, 0), (2,))) + T(((1, 0, 2), ()))
    assert PA.coproduct_on_basis((1, 0, 2)).almosteq(expected)
    assert PA(1, 0, 2).coproduct().almosteq(expected)


def test_grothendieck_product_matches_grothendieck_ring():
    from schubmult import Permutation
    from schubmult.abc import x

    basis = GrothendieckPolyBasis(x)
    n = 3
    for u in Permutation.all_permutations(4):
        for v in Permutation.all_permutations(4):
            expected = {(w, n): c for w, c in basis.ring.mul(basis.ring(u), basis.ring(v)).items() if c != 0}
            assert {k: c for k, c in basis.product((u, n), (v, n)).items() if c != 0} == expected


def test_grothendieck_product_expansion():
    from schubmult import uncode
    from schubmult.abc import x
    from schubmult.symbolic import expand

    G = PolynomialAlgebra(GrothendieckPolyBasis(x))
    left = G(uncode([1, 0, 2]), 3) + 2 * G(uncode([0, 2]), 3)
    right = G(uncode([2, 1]), 3)
    assert expand((left * right).expand() - left.expand() * right.expand()) == 0

