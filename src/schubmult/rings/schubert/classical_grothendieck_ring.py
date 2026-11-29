"""Single and double Grothendieck rings of types B, C and D (Kirillov--Naruse).

Products use ``grothmult_classical`` directly, including distinct coefficient alphabets
and single/double factors, with output in the left operand's basis. The primary and
auxiliary alphabets are shared. No polynomial expansion or simplification is used.

This module supplies the multiplication API, not explicit polynomial expansion,
localization, mixed-basis conversion, or conversion of primary-variable polynomials.
"""

from functools import cache

from schubmult.abc import beta as default_beta
from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.mult import classical_groth as kernel
from schubmult.rings.base_ring import BaseRing, BaseRingElement
from schubmult.rings.printing import ClassicalGrothendieckPoly
from schubmult.rings.schubert.base_schubert_ring import BaseSchubertElement, BaseSchubertRing
from schubmult.symbolic import CoercionFailed, S, sympify, sympy_Add
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet

__all__ = ["ClassicalGrothendieckElement", "ClassicalGrothendieckRing", "DGBx", "DGCx", "DGDx", "GBx", "GCx", "GDx"]

_zero_coeff_genset = ZeroGeneratingSet()


def _coefficient_alphabet(genset):
    if genset is None or isinstance(genset, ZeroGeneratingSet) or genset == "0":
        return _zero_coeff_genset
    return GeneratingSet(genset) if isinstance(genset, str) else genset


class ClassicalGrothendieckElement(BaseSchubertElement):
    """A linear combination ``{SignedPermutation: coefficient}`` of B/C/D Grothendieck classes."""

    def __eq__(self, other):
        return isinstance(other, ClassicalGrothendieckElement) and self.ring == other.ring and dict.__eq__(self, other)

    def __ne__(self, other):
        return not self == other

    def as_expr(self):
        """An expression in display atoms, not an expansion of the basis polynomials."""
        return sympy_Add(*self.as_terms())

    def mult_poly(self, poly):
        """Multiply by a coefficient; primary-variable polynomial conversion is not implemented."""
        return self.ring.mul_expr(self, poly)


class ClassicalGrothendieckRing(BaseSchubertRing):
    """Grothendieck classes of type ``typ`` with deformation parameter ``beta``.

    ``genset`` is the primary alphabet. ``coeff_genset`` is the equivariant alphabet
    (a generating set or label); ``None``, ``"0"`` and ``ZeroGeneratingSet()`` select
    single classes. ``beta=-1`` is ordinary K-theory. At ``beta=0`` the product agrees
    with ``ClassicalSchubertRing`` after negating its coefficient alphabet.

    Construct elements from signed permutations, one-line lists/tuples, ordinary
    permutations, or scalar coefficients. Multiplication allows different coefficient
    alphabets, but requires equal types, primary alphabets and beta. Addition and
    subtraction require the same basis; use ``ring.one * element`` to change alphabets.
    ``expand(deep=False)`` expands coefficients only; full expansion is not implemented.
    """

    def __init__(self, genset, coeff_genset=None, typ="C", beta=None, domain=None):
        if isinstance(genset, str):
            genset = GeneratingSet(genset)
        super().__init__(genset, _coefficient_alphabet(coeff_genset), domain)
        self.typ = kernel._check_type(typ)
        self._beta = default_beta if beta is None else sympify(beta)
        self.zero_monom = SignedPermutation([])
        self.dtype = type("ClassicalGrothendieckElement", (ClassicalGrothendieckElement,), {"ring": self})

    @property
    def beta(self):
        """The K-theoretic deformation parameter."""
        return self._beta

    def __eq__(self, other):
        return (
            type(self) is type(other)
            and self.typ == other.typ
            and self.genset == other.genset
            and self.coeff_genset == other.coeff_genset
            and self.beta == other.beta
        )

    def __hash__(self):
        return hash((type(self), self.typ, self.genset, self.coeff_genset, self.beta))

    def __str__(self):
        if self.coeff_genset.label is None:
            return f"Type {self.typ} Grothendieck polynomial ring in {self.genset.label}"
        return f"Type {self.typ} double Grothendieck polynomial ring in {self.genset.label} and {self.coeff_genset.label}"

    def __repr__(self):
        return f"ClassicalGrothendieckRing({self.genset!r}, {self.coeff_genset!r}, typ={self.typ!r}, beta={self.beta!r})"

    def __call__(self, value):
        return self.new(value)

    def new(self, value):
        """Construct from a permutation, an element of this ring, or a coefficient."""
        if isinstance(value, Permutation | list | tuple):
            return self.from_dict({kernel._index(value, self.typ): S.One})
        if isinstance(value, BaseRingElement):
            if value.ring == self:
                return value
            raise ValueError(f"Cannot convert an element of {value.ring} to {self}; use ring.one * element for compatible alphabets")
        return self.from_expr(value)

    def from_dict(self, coefficients):
        """Normalize signed indices, enforce type D parity, and drop exact zeros."""
        result = {}
        for w, c in coefficients.items():
            w = kernel._index(w, self.typ)
            result[w] = result.get(w, S.Zero) + self.domain_new(c)
        return super().from_dict(result)

    def add(self, elem, other):
        if other.ring != self:
            raise ValueError("Addition requires identical classical Grothendieck rings")
        return super().add(elem, other)

    def sub(self, elem, other):
        if other.ring != self:
            raise ValueError("Subtraction requires identical classical Grothendieck rings")
        return super().sub(elem, other)

    def mul(self, elem, other):
        """Multiply in the left basis, passing both coefficient alphabets to the kernel."""
        if not isinstance(other, BaseRingElement):
            return BaseRing.mul(self, elem, other)
        if (
            not isinstance(other.ring, ClassicalGrothendieckRing)
            or other.ring.typ != self.typ
            or other.ring.genset != self.genset
            or other.ring.beta != self.beta
        ):
            raise TypeError(f"Cannot multiply elements of {self} and {other.ring}: types, primary alphabets and beta must agree")
        result = {}
        for v, cv in other.items():
            terms = kernel.grothmult_classical(elem, v, self.coeff_genset, self.typ, self.beta, coeff_genset2=other.ring.coeff_genset)
            for w, c in terms.items():
                result[w] = result.get(w, S.Zero) + cv * c
        return self.from_dict(result)

    def mul_expr(self, elem, expr):
        """Multiply by a scalar coefficient, refusing primary-variable polynomial conversion."""
        try:
            coefficient = self.domain_new(expr)
        except CoercionFailed as error:
            raise NotImplementedError("Conversion of primary-variable polynomials to the classical Grothendieck basis is not implemented") from error
        return self.from_dict({w: coefficient * c for w, c in elem.items()})

    def cached_schubpoly(self, k):
        raise NotImplementedError("Classical Grothendieck polynomial expansion is not implemented; expand(deep=False) expands coefficients only")

    def printing_term(self, k):
        beta = None if self.beta == default_beta else self.beta
        return ClassicalGrothendieckPoly(k, self.genset.label, self.coeff_genset.label, self.typ, beta)


GBx = ClassicalGrothendieckRing(GeneratingSet("x"), None, "B")
GCx = ClassicalGrothendieckRing(GeneratingSet("x"), None, "C")
GDx = ClassicalGrothendieckRing(GeneratingSet("x"), None, "D")


@cache
def _double_ring(typ, genset, beta):
    return ClassicalGrothendieckRing(GeneratingSet("x"), genset, typ, beta)


def DGBx(w, genset=GeneratingSet("y"), beta=None):
    """Type B double Grothendieck class; ``genset`` selects the coefficient alphabet (``"0"`` for single)."""
    return _double_ring("B", _coefficient_alphabet(genset), default_beta if beta is None else sympify(beta))(w)


def DGCx(w, genset=GeneratingSet("y"), beta=None):
    """Type C double Grothendieck class; ``genset`` selects the coefficient alphabet (``"0"`` for single)."""
    return _double_ring("C", _coefficient_alphabet(genset), default_beta if beta is None else sympify(beta))(w)


def DGDx(w, genset=GeneratingSet("y"), beta=None):
    """Type D double Grothendieck class indexed by an even signed permutation."""
    return _double_ring("D", _coefficient_alphabet(genset), default_beta if beta is None else sympify(beta))(w)
