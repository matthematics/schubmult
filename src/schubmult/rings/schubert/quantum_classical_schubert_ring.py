"""Finite-rank quantum cohomology of flags in types B/C/D, without Sage.

This is a Schubert-class multiplication API, not a quantum polynomial
presentation. Full flags use quantum Chevalley for divisors and Peterson localization otherwise.
Partial flags use Peterson--Woodward or, for maximal isotropic spaces, classical multiplication.
"""

from functools import cache

from schubmult.combinatorics.affine_signed_permutation import AffineSignedPermutation
from schubmult.combinatorics.permutation import Permutation
from schubmult.mult._classical_parabolic import parabolic_nodes
from schubmult.mult.quantum_classical import _normalize_q_var, schubmult_classical_q
from schubmult.rings.base_ring import BaseRing, BaseRingElement
from schubmult.rings.printing import QuantumClassicalSchubPoly
from schubmult.rings.schubert.base_schubert_ring import BaseSchubertRing, FormalSchubertClassElement
from schubmult.symbolic import CoercionFailed, S
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet


class QuantumClassicalSchubertElement(FormalSchubertClassElement):
    """A dict ``{SignedPermutation: coefficient}`` in finite-rank quantum cohomology."""

    def as_classical(self):
        raise NotImplementedError("quantum B/C/D polynomial-basis conversion is not implemented")

    def as_quantum(self):
        raise NotImplementedError("quantum B/C/D polynomial-basis conversion is not implemented")

    def in_SEM_basis(self, elem_func=None):
        raise NotImplementedError("quantum B/C/D elementary-symmetric expansion is not implemented")


class QuantumClassicalSchubertRing(BaseSchubertRing):
    """``QH*(G/P)`` for type ``typ`` and fixed ``rank``, in the Schubert basis.

    Indices are signed permutations (even sign parity in D). Quantum variables
    ``q_var[1], ..., q_var[rank]`` correspond to finite nodes ``0, ..., rank-1``.
    Thus ``q_var[1]`` is the sign-change coroot in B/C, or the ``[-2, -1]`` fork
    coroot in D; ``q_var[2]`` is the ``[2, 1]`` coroot.

    For partial flags, give the Levi simple nodes as ``parabolic``. Indices must
    have no right descents there. Quantum variables are reindexed consecutively
    starting at 1 on the remaining nodes, in increasing order.

    Supports construction, addition, scalar multiplication and quantum products,
    all Sage-free. ``expand(deep=False)`` expands coefficients only; polynomial
    expansion is not implemented. Localization is best suited to small ranks.
    """

    strict_parent_arithmetic = True

    def __init__(self, rank, typ="C", q_var=None, domain=None, *, parabolic=()):
        identity = AffineSignedPermutation(typ, rank)
        super().__init__(GeneratingSet("x"), ZeroGeneratingSet(), domain)
        self.typ, self.rank = identity.typ, identity.rank
        self.parabolic = parabolic_nodes(self.rank, parabolic)
        self.q_var = _normalize_q_var(q_var)
        self.zero_monom = identity.finite
        self.dtype = type("QuantumClassicalSchubertElement", (QuantumClassicalSchubertElement,), {"ring": self})

    def __eq__(self, other):
        return type(self) is type(other) and (self.typ, self.rank, self.q_var, self.domain, self.parabolic) == (other.typ, other.rank, other.q_var, other.domain, other.parabolic)

    def __hash__(self):
        return hash((type(self), self.typ, self.rank, self.q_var, self.domain, self.parabolic))

    def __str__(self):
        flags = f"parabolic {self.parabolic}" if self.parabolic else "complete-flag"
        return f"Type {self.typ}{self.rank} {flags} quantum cohomology in {self.q_var.label}"

    def __call__(self, value):
        return self.new(value)

    def new(self, value):
        if isinstance(value, Permutation | list | tuple):
            if isinstance(value, Permutation):
                value = tuple(value)
            return self.from_dict({AffineSignedPermutation(self.typ, self.rank, value).finite: S.One})
        if isinstance(value, BaseRingElement):
            if value.ring != self:
                raise ValueError(f"Cannot convert an element of {value.ring} to {self}")
            return self.from_dict(value)
        return self.from_expr(value)

    def from_dict(self, coefficients):
        result = {}
        for w, c in coefficients.items():
            finite = AffineSignedPermutation(self.typ, self.rank, w)
            if not finite.is_minimal(self.parabolic):
                raise ValueError(f"{w} is not minimal modulo the parabolic nodes {self.parabolic}")
            w = finite.finite
            result[w] = result.get(w, S.Zero) + self.domain_new(c)
        return super().from_dict(result)

    def add(self, elem, other):
        if other.ring != self:
            raise ValueError("Addition requires identical quantum classical rings")
        return super().add(elem, other)

    def sub(self, elem, other):
        if other.ring != self:
            raise ValueError("Subtraction requires identical quantum classical rings")
        return super().sub(elem, other)

    def mul(self, elem, other):
        if not isinstance(other, BaseRingElement):
            return BaseRing.mul(self, elem, other)
        if other.ring != self:
            raise TypeError("Multiplication requires identical quantum classical rings")
        result = {}
        for v, cv in other.items():
            for w, c in schubmult_classical_q(elem, v, self.rank, self.typ, self.q_var, parabolic=self.parabolic).items():
                result[w] = result.get(w, S.Zero) + cv * c
        return self.from_dict(result)

    def mul_expr(self, elem, expr):
        try:
            coefficient = self.domain_new(expr)
        except CoercionFailed as error:
            raise NotImplementedError("multiplication by primary-variable polynomials is not implemented") from error
        return self.from_dict({w: coefficient * c for w, c in elem.items()})

    def domain_new(self, element, orig_domain=None):
        # These are formal Schubert classes, with no primary polynomial alphabet.
        return BaseSchubertRing.domain_new(self, element, orig_domain)

    def _is_primary_variable(self, symbol):
        return super()._is_primary_variable(symbol) and symbol not in self.q_var

    def in_classical_basis(self, elem):
        raise NotImplementedError("quantum B/C/D polynomial-basis conversion is not implemented")

    def in_quantum_basis(self, elem):
        raise NotImplementedError("quantum B/C/D polynomial-basis conversion is not implemented")

    def cached_schubpoly(self, k):
        raise NotImplementedError("Quantum B/C/D polynomial expansion is not implemented; use expand(deep=False) for coefficients")

    def printing_term(self, k, _ring=None):
        return QuantumClassicalSchubPoly(k, "x", self.typ, self.rank, self.q_var, self.parabolic)


@cache
def _named_quantum_ring(typ, rank, q_var, nodes):
    return QuantumClassicalSchubertRing(rank, typ, q_var, parabolic=nodes)


def QSBx(w, rank, q_var="q", *, parabolic=()):
    """The type B quantum Schubert class of the signed permutation ``w`` in ``QH*(G/P)`` of rank ``rank``.

    For example ``QSBx(SignedPermutation([-2, 1]), 2)``; its ring is ``QSBx(w, rank).ring``.
    """
    return _named_quantum_ring("B", rank, q_var, parabolic_nodes(rank, parabolic))(w)


def QSCx(w, rank, q_var="q", *, parabolic=()):
    """The type C quantum Schubert class of the signed permutation ``w`` in ``QH*(G/P)`` of rank ``rank``."""
    return _named_quantum_ring("C", rank, q_var, parabolic_nodes(rank, parabolic))(w)


def QSDx(w, rank, q_var="q", *, parabolic=()):
    """The type D quantum Schubert class of the signed permutation ``w`` (even sign parity) in rank ``rank``."""
    return _named_quantum_ring("D", rank, q_var, parabolic_nodes(rank, parabolic))(w)


__all__ = ["QSBx", "QSCx", "QSDx", "QuantumClassicalSchubertElement", "QuantumClassicalSchubertRing"]
