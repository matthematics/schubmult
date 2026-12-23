"""Type B/C/D double Schubert polynomials converted to Sage's ring of Schur ``Q``-/``P``-functions.

``ClassicalSchubertElement.to_sage()`` lands here. It converts the Sage-free expansion
``ClassicalSchubertRing.as_polynomial``, ``sum c_lambda F_lambda`` with ``F = Q`` in type C and ``F = P`` in
types B/D, to the Hall--Littlewood ``Q`` (type C) or ``P`` (types B/D) basis at ``t = -1``. Its elements indexed
by strict partitions are the Schur ``Q``-/``P``-functions. Indexed coefficients lie in an
``InfinitePolynomialRing`` over ``QQ`` containing the ring's alphabets and any additional alphabets from mixed
products. With unindexed symbols we use the finite polynomial ring in the coefficient variables instead.
Unlike the type A Schubert parents, variables keep schubmult's 1-based indices: ``x_1`` stays ``x_1``.
"""

from functools import cache

from sage.all import QQ, InfinitePolynomialRing, Partition, SymmetricFunctions
from sage.combinat.sf.hall_littlewood import HallLittlewood_p, HallLittlewood_q

from schubmult.rings.schubert.classical_schubert_ring import ClassicalSchubertRing
from schubmult.rings.schubert.schubert_ring import SingleSchubertRing
from schubmult.rings.schur_q_functions import _strict_partition

from ._convert import _SCHUB_NAME, coefficient_from_sage, polynomial_coefficient, polynomial_scalars, symengine_to_sage


@cache
def gamma_parent(letters, typ):
    """Sage's Schur ``Q``-functions (type C) or ``P``-functions (types B/D) over ``QQ[letters]``."""
    R = InfinitePolynomialRing(QQ, list(letters)) if letters else QQ
    hall_littlewood = SymmetricFunctions(R).hall_littlewood(t=-1)
    return hall_littlewood.Q() if typ == "C" else hall_littlewood.P()


def to_sage(ring, elem):
    """Convert a classical Schubert expansion or an element already in the Schur Q/P basis."""
    classical = isinstance(ring, ClassicalSchubertRing)
    basis = ring.schur_ring.basis if classical else ring.basis
    expansion = ring.as_polynomial(elem) if classical and elem is not None else elem
    families = {v.label for v in (ring.genset, ring.coeff_genset) if v.label is not None} if classical else set()
    names = {str(s) for c in expansion.values() for s in c.free_symbols} if expansion is not None else set()
    for name in names:
        match = _SCHUB_NAME.fullmatch(name)
        if match is None:
            R, named = polynomial_scalars(expansion.values())
            H = SymmetricFunctions(R).hall_littlewood(t=-1)
            F = H.Q() if basis == "Q" else H.P()
            return F.sum_of_terms((Partition(lam), polynomial_coefficient(c, R, named)) for lam, c in expansion.items())
        families.add(match[1])
    # Sage cannot coerce the same alphabets in different orders. Use one order for both
    # f.to_sage() and f.expand().to_sage(), even for nondefault primary alphabets.
    letters = tuple(sorted(families, key=lambda a: (a != "x", a)))
    F = gamma_parent(letters, "C" if basis == "Q" else "B")
    if elem is None:
        return F
    R = F.base_ring()
    gens = dict(zip(letters, R.gens()))

    def variable(letter, i):
        return gens[letter][i]

    return F.sum_of_terms((Partition(lam), R(symengine_to_sage(c, variable, R))) for lam, c in expansion.items())


def from_sage(ring, elem):
    """Read strict-partition coordinates at t=-1, then invert the mixed expansion if necessary."""
    classical = isinstance(ring, ClassicalSchubertRing)
    gamma = ring.schur_ring if classical else ring
    parent = elem.parent() if hasattr(elem, "parent") else None
    if not isinstance(parent, HallLittlewood_q if gamma.basis == "Q" else HallLittlewood_p) or parent.t != -1:
        raise TypeError(f"Expected a Sage Hall-Littlewood {gamma.basis} element at t=-1")
    terms = {_strict_partition(lam): coefficient_from_sage(c) for lam, c in elem}
    if not classical:
        return gamma.from_dict(terms)
    A = SingleSchubertRing(ring.genset)
    if any(ring.genset[0] in c.free_symbols for c in terms.values()):
        raise ValueError("The primary alphabet of a classical Schubert polynomial starts at index 1")
    return ring.from_mixed({(lam, w): f for lam, c in terms.items() for w, f in A.from_expr(c).items()})
