"""Double Schubert polynomials of types B, C and D (Ikeda–Mihalcea–Naruse).

`ClassicalSchubertRing` has basis ``C_w(z, t; x)`` (type C) or ``B_w = 2^{-s(w)} C_w`` (type B), indexed by
signed permutations ``w``. Here ``z`` is ``genset`` (``x`` by default), ``t`` is ``coeff_genset`` (``y`` by
default, or zero for the single Billey–Haiman polynomials), and ``x`` is the alphabet of the Schur ``Q``- and
``P``-functions. In type D the basis ``D_w`` uses even signed permutations and Schur ``P``-functions.
The structure constants are those of torus-equivariant cohomology of the corresponding complete flag
varieties; see `schubmult.mult.classical_double` for the algorithm.

``expand()`` is Sage-free: it returns an element of `schubmult.rings.schur_q_functions.SchurQFunctionRing`,
whose Schur ``Q``/``P``-functions multiply correctly. ``to_sage()`` converts to Sage's symmetric functions
when SageMath is installed.
"""

import importlib.util
from functools import cache

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.mult import classical_double as kernel
from schubmult.symbolic import Add, Mul, Pow, S, sympify
from schubmult.symbolic.poly.schub_poly import schubpoly
from schubmult.symbolic.poly.variables import GeneratingSet, GeneratingSet_base, poly_genset

from ..base_ring import BaseRing, BaseRingElement
from ..printing import ClassicalSchubPoly
from ..schur_q_functions import schur_q_function_ring
from .base_schubert_ring import BaseSchubertElement, BaseSchubertRing

__all__ = ["ClassicalSchubertElement", "ClassicalSchubertRing", "DSBx", "DSCx", "DSDx", "SBx", "SCx", "SDx"]


class ClassicalSchubertElement(BaseSchubertElement):
    """A linear combination of type B/C/D Schubert polynomials, stored as ``{SignedPermutation: coeff}``."""

    def as_mixed(self):
        """``{(lambda, b): f}`` with ``self = sum f(t) F_lambda(x) S_b(z)``, ``F = Q`` in C and ``P`` in B/D."""
        return self.ring.as_mixed(self)

    def localize(self, v):
        """The restriction to the torus-fixed point indexed by the signed permutation ``v``."""
        return self.ring.localize(self, v)

    def as_polynomial(self):
        """``sum_lambda c_lambda F_lambda`` in the ring of Schur ``Q``-functions (type C) or ``P``-functions
        (types B/D), with unexpanded coefficients ``c_lambda`` in ``genset`` and the coefficient alphabets.
        The ``F_lambda`` multiply as symmetric functions (``Q_1^2 = 2 Q_2``); no SageMath is needed.
        """
        return self.ring.as_polynomial(self)

    def expand(self, deep=True, *args, **kwargs):  # noqa: ARG002
        """With ``deep=True`` (default) `as_polynomial` with expanded coefficients; with ``deep=False``
        only expand each coefficient, keeping the Schubert basis.
        """
        if not deep:
            return super().expand(False, **kwargs)
        return self.as_polynomial().expand(**kwargs)

    def to_sage(self):
        """`as_polynomial` in Sage's symmetric functions (requires SageMath)."""
        return self.ring.to_sage(self)


class ClassicalSchubertRing(BaseSchubertRing):
    """The ring of type ``typ`` (``"B"``, ``"C"`` or ``"D"``) double Schubert polynomials in ``genset`` and ``coeff_genset``.

    Call the ring with a signed permutation (a `SignedPermutation` or its one-line notation, e.g. ``[-2, 1]``) or
    with a polynomial in ``genset`` to construct an element. ``coeff_genset=None`` gives the single
    (Billey–Haiman) polynomials, with integer structure constants.
    """

    def __init__(self, genset, coeff_genset=None, typ="C", domain=None):
        if isinstance(genset, str):
            genset = GeneratingSet(genset)
        if coeff_genset is None:
            coeff_genset = poly_genset(0)
        elif isinstance(coeff_genset, str):
            coeff_genset = GeneratingSet(coeff_genset)
        super().__init__(genset, coeff_genset, domain)
        self.typ = kernel._check_type(typ)
        self.zero_monom = SignedPermutation([])
        self.dtype = type("ClassicalSchubertElement", (ClassicalSchubertElement,), {"ring": self})

    def __eq__(self, other):
        return type(self) is type(other) and self.typ == other.typ and self.genset == other.genset and self.coeff_genset == other.coeff_genset

    def __hash__(self):
        return hash((self.genset, self.coeff_genset, self.typ, "ClassicalSchubert"))

    def __str__(self):
        if self.coeff_genset.label is None:
            return f"Type {self.typ} Schubert polynomial ring in {self.genset.label}"
        return f"Type {self.typ} double Schubert polynomial ring in {self.genset.label} and {self.coeff_genset.label}"

    @property
    def _kernel_genset(self):
        return None if self.coeff_genset.label is None else self.coeff_genset

    def printing_term(self, k):
        """The ``ClassicalSchubPoly`` display symbol for basis element ``k``."""
        return ClassicalSchubPoly(k, self.genset.label, self.coeff_genset.label, self.typ)

    def from_dict(self, element):
        """Construct from basis coefficients; in type D every index must have even sign parity."""
        if self.typ == "D":
            element = {kernel._index(w, "D"): c for w, c in element.items()}
        return super().from_dict(element)

    def new(self, x):
        """Build an element from a signed permutation (or its one-line notation), a `Permutation` (embedded via
        ``S_infinity`` in ``W_infinity``), an element of this ring, or a polynomial expression in ``genset``.
        """
        if isinstance(x, SignedPermutation):
            return self.from_dict({x: S.One})
        if isinstance(x, Permutation):
            return self.from_dict({SignedPermutation.from_permutation(x): S.One})
        if isinstance(x, list | tuple):
            return self.from_dict({SignedPermutation(x): S.One})
        if isinstance(x, BaseRingElement):
            if x.ring == self:
                return x
            raise ValueError(f"Cannot convert an element of {x.ring} to {self}")
        return self.from_expr(x)

    def mul(self, elem, other):
        """Multiply in the left operand's basis, allowing distinct ``coeff_genset`` alphabets.

        Both factors must have the same classical type and primary generating set; the auxiliary
        Schur Q/P alphabet is shared. Scalars and expressions go through `BaseRing.mul`.
        """
        if not isinstance(other, BaseRingElement):
            return BaseRing.mul(self, elem, other)
        if not isinstance(other.ring, ClassicalSchubertRing) or other.ring.typ != self.typ or other.ring.genset != self.genset:
            raise TypeError(f"Cannot multiply elements of {self} and {other.ring}")
        result = {}
        for v, cv in other.items():
            for w, c in kernel.schubmult_classical_double(elem, v, self._kernel_genset, self.typ, coeff_genset2=other.ring.coeff_genset).items():
                result[w] = result.get(w, S.Zero) + cv * c
        return self.from_dict(result)

    @cache
    def _z(self, i):
        if self.typ == "D" and i <= 2:
            # D_hat1 = P_1, D_1 = P_1 + z_1 - t_1, D_2 = 2 P_1 + z_1 + z_2 - t_1 - t_2.
            terms = {SignedPermutation.simple(i): S.One, SignedPermutation([-2, -1]): -S.One, self.zero_monom: self.coeff_genset[i]}
            if i == 2:
                terms[SignedPermutation.simple(1)] = -S.One
            return self.from_dict(terms)
        # z_i = X_{s_i} - X_{s_{i-1}} + t_i, from C_{s_i} = Q_1(x) + sum_{j <= i} (z_j - t_j) and C_{s_0} = Q_1(x)
        lower = 2 * S.One if self.typ == "B" and i == 1 else S.One
        return self.from_dict({SignedPermutation.simple(i): S.One, SignedPermutation.simple(i - 1): -lower, self.zero_monom: self.coeff_genset[i]})

    def mul_expr(self, elem, x):
        """Multiply ``elem`` by a polynomial ``x`` in ``genset`` (the ``z`` variables) with coefficients in ``coeff_genset``."""
        x = sympify(x)
        index = self.genset.index(x)
        if index > 0:
            return self.mul(elem, self._z(index))
        if isinstance(x, Add):
            result = self.zero
            for arg in x.args:
                result += self.mul_expr(elem, arg)
            return result
        if isinstance(x, Mul):
            for arg in x.args:
                elem = self.mul_expr(elem, arg)
            return elem
        if isinstance(x, Pow) and x.args[1].is_Integer and x.args[1] >= 0:
            for _ in range(int(x.args[1])):
                elem = self.mul_expr(elem, x.args[0])
            return elem
        return self.from_dict({k: v * self.domain_new(x) for k, v in elem.items()})

    def as_mixed(self, elem):
        """``{(lambda, b): f}`` with ``elem = sum f(t) F_lambda(x) S_b(z)``, ``F = Q`` in C and ``P`` in B/D."""
        result = {}
        for w, c in elem.items():
            for (lam, b), d in kernel.classical_mixed_expansion(w, self._kernel_genset, self.typ).items():
                result[(lam, b)] = result.get((lam, b), S.Zero) + c * d
        return {k: v for k, v in result.items() if v != S.Zero}

    def from_mixed(self, mixed):
        """The element ``sum f(t) F_lambda(x) S_b(z)`` for ``mixed = {(lambda, b): f}`` (inverse of `as_mixed`)."""
        return self.from_dict(kernel.mixed_to_classical({(tuple(lam), Permutation(b)): f for (lam, b), f in mixed.items()}, self._kernel_genset, self.typ))

    def localize(self, elem, v):
        """The torus-fixed-point restriction ``Phi_v(elem)``, a polynomial in ``coeff_genset`` (IMN §6)."""
        if self._kernel_genset is None:
            raise ValueError("localization needs equivariant parameters; use a ring with a coeff_genset")
        v = kernel._index(v, self.typ)
        return Add(*[c * kernel.classical_localization(w, v, self.coeff_genset, self.typ) for w, c in elem.items()])

    @property
    def schur_ring(self):
        """The `SchurQFunctionRing` of `as_polynomial`: ``Q``-functions in type C, ``P``-functions in types B/D."""
        return schur_q_function_ring("Q" if self.typ == "C" else "P")

    @cache
    def _type_a_schubpoly(self, b):
        return schubpoly(b, self.genset, poly_genset(0))

    def as_polynomial(self, elem):
        """``elem`` in `schur_ring`, with unexpanded polynomial coefficients (see `as_mixed`)."""
        terms = {}
        for (lam, b), f in self.as_mixed(elem).items():
            terms.setdefault(lam, []).append(f * self._type_a_schubpoly(b))
        return self.schur_ring.from_dict({lam: Add(*parts) for lam, parts in terms.items()})

    def to_sage(self, elem):
        """``elem`` as an element of Sage's Schur ``Q``-/``P``-functions over ``QQ[genset, coefficient alphabets]``,
        i.e. the Hall--Littlewood ``Q``/``P`` basis at ``t = -1``. Raises ``ImportError`` without SageMath.
        """
        if importlib.util.find_spec("sage") is None:
            raise ImportError("converting to Sage's symmetric functions needs SageMath; expand() does not")
        from schubmult.sage._classical import classical_to_sage

        return classical_to_sage(elem)

    @cache
    def cached_schubpoly(self, k):
        """``X_k`` expanded in `schur_ring`."""
        return self.as_polynomial(self.from_dict({k: S.One})).expand()


SCx = ClassicalSchubertRing(GeneratingSet("x"), None, "C")
SBx = ClassicalSchubertRing(GeneratingSet("x"), None, "B")
SDx = ClassicalSchubertRing(GeneratingSet("x"), None, "D")


@cache
def _double_ring(typ, genset):
    return ClassicalSchubertRing(GeneratingSet("x"), genset, typ)


def DSCx(w, genset=GeneratingSet("y")):
    """The type C double Schubert polynomial ``C_w(x, genset)``."""
    if not isinstance(genset, GeneratingSet_base):
        genset = GeneratingSet(str(genset))
    return _double_ring("C", genset)(w)


def DSBx(w, genset=GeneratingSet("y")):
    """The type B double Schubert polynomial ``B_w(x, genset) = 2^{-s(w)} C_w``."""
    if not isinstance(genset, GeneratingSet_base):
        genset = GeneratingSet(str(genset))
    return _double_ring("B", genset)(w)


def DSDx(w, genset=GeneratingSet("y")):
    """The type D double Schubert polynomial ``D_w(x, genset)`` for an even signed permutation."""
    if not isinstance(genset, GeneratingSet_base):
        genset = GeneratingSet(str(genset))
    return _double_ring("D", genset)(w)
