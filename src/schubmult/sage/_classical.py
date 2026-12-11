"""Type B/C/D double Schubert polynomials converted to Sage's ring of Schur ``Q``-/``P``-functions.

``ClassicalSchubertElement.to_sage()`` lands here. It converts the Sage-free expansion
``ClassicalSchubertRing.as_polynomial``, ``sum c_lambda F_lambda`` with ``F = Q`` in type C and ``F = P`` in
types B/D, to the Hall--Littlewood ``Q`` (type C) or ``P`` (types B/D) basis at ``t = -1``. Its elements indexed
by strict partitions are the Schur ``Q``-/``P``-functions. Coefficients lie in an ``InfinitePolynomialRing`` over
``QQ`` containing the ring's alphabets and any additional coefficient alphabets from mixed products. Unlike the
rest of ``schubmult.sage``, variables keep schubmult's 1-based indices: ``x_1`` stays ``x_1``.
"""

from fractions import Fraction
from functools import cache

from sage.all import QQ, InfinitePolynomialRing, Partition, SymmetricFunctions

from ._convert import _SCHUB_NAME, symengine_to_sage


@cache
def gamma_parent(letters, typ):
    """Sage's Schur ``Q``-functions (type C) or ``P``-functions (types B/D) over ``QQ[letters]``."""
    hall_littlewood = SymmetricFunctions(InfinitePolynomialRing(QQ, list(letters))).hall_littlewood(t=-1)
    return hall_littlewood.Q() if typ == "C" else hall_littlewood.P()


def classical_to_sage(elem):
    """The `ClassicalSchubertElement` ``elem`` as an element of `gamma_parent`."""
    ring = elem.ring
    expansion = ring.as_polynomial(elem)
    letters = (ring.genset.label,) if ring.genset.label is not None else ()
    extra_letters = {ring.coeff_genset.label} if ring.coeff_genset.label is not None else set()
    for coeff in expansion.values():
        for symbol in coeff.free_symbols:
            match = _SCHUB_NAME.match(str(symbol))
            if match is None:
                raise ValueError(f"cannot convert symbol {symbol} to Sage")
            extra_letters.add(match.group(1))
    # Sage cannot coerce between the same alphabets in different orders.
    letters += tuple(sorted(extra_letters.difference(letters)))
    F = gamma_parent(letters, ring.typ)
    R = F.base_ring()
    gens = dict(zip(letters, R.gens()))

    def variable(letter, i):
        if letter not in gens:
            raise ValueError(f"cannot expand a coefficient involving {letter}_{i}: it is not a variable of {ring}")
        return gens[letter][i]

    def scalar(n):
        return R(QQ((n.numerator, n.denominator))) if isinstance(n, Fraction) else R(n)

    return F.sum_of_terms(((Partition(list(lam)), symengine_to_sage(c, variable, scalar)) for lam, c in expansion.items()), distinct=True)
