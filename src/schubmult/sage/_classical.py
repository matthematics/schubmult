"""Type B/C double Schubert polynomials expanded in Sage's ring of Schur ``Q``-/``P``-functions.

``ClassicalSchubertElement.expand()`` lands here. An element is ``sum f(t) F_lambda(x) S_b(z)`` (see
``ClassicalSchubertRing.as_mixed``), with ``F = Q`` in type C and ``F = P`` in type B. The ``F_lambda`` are not
algebraically independent (``Q_1^2 = 2 Q_2``), so they cannot be polynomial variables. The expansion lands in
Sage's symmetric functions, which multiply them correctly: the Hall--Littlewood ``Q`` (type C) or ``P`` (type B)
basis at ``t = -1``, whose elements indexed by strict partitions are the Schur ``Q``-/``P``-functions, with
coefficients in ``InfinitePolynomialRing(QQ, [z, t])``. Unlike the rest of ``schubmult.sage``, variables keep
schubmult's 1-based indices: ``x_1`` stays ``x_1``.
"""

from fractions import Fraction
from functools import cache

from sage.all import QQ, InfinitePolynomialRing, Partition, SymmetricFunctions

from schubmult.symbolic.poly.schub_poly import schubpoly
from schubmult.symbolic.poly.variables import poly_genset

from ._convert import symengine_to_sage


@cache
def gamma_parent(letters, typ):
    """Sage's Schur ``Q``-functions (``typ="C"``) or ``P``-functions (``typ="B"``) over ``QQ[letters]``."""
    hall_littlewood = SymmetricFunctions(InfinitePolynomialRing(QQ, list(letters))).hall_littlewood(t=-1)
    return hall_littlewood.Q() if typ == "C" else hall_littlewood.P()


def classical_to_sage(elem):
    """The `ClassicalSchubertElement` ``elem`` as an element of `gamma_parent`."""
    ring = elem.ring
    letters = tuple(label for label in (ring.genset.label, ring.coeff_genset.label) if label is not None)
    F = gamma_parent(letters, ring.typ)
    R = F.base_ring()
    gens = dict(zip(letters, R.gens()))

    def variable(letter, i):
        if letter not in gens:
            raise ValueError(f"cannot expand a coefficient involving {letter}_{i}: it is not a variable of {ring}")
        return gens[letter][i]

    def scalar(n):
        return R(QQ((n.numerator, n.denominator))) if isinstance(n, Fraction) else R(n)

    coeffs = {}
    for (lam, b), f in ring.as_mixed(elem).items():
        term = symengine_to_sage(f, variable, scalar) * symengine_to_sage(schubpoly(b, ring.genset, poly_genset(0)), variable, scalar)
        coeffs[lam] = coeffs.get(lam, R.zero()) + term
    return F.sum_of_terms(((Partition(list(lam)), c) for lam, c in coeffs.items()), distinct=True)
