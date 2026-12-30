"""Ordinary (single) Schubert polynomial ring: the ``Sx`` interface.

`SingleSchubertRing` is a `DoubleSchubertRing` whose coefficient alphabet is
identically zero, so ``S_w(x; 0) = S_w(x)``. Products dispatch to the fast
integer kernel ``schubmult_py`` when both operands are single, and to
``schubmult_double`` when mixed with a genuinely double element.
"""

from functools import cache

import schubmult.mult.double as yz
import schubmult.mult.single as py
import schubmult.utils.schub_lib as schub_lib
from schubmult.combinatorics.permutation import Permutation, uncode
from schubmult.symbolic import S
from schubmult.symbolic.poly.variables import GeneratingSet, GeneratingSet_base, poly_genset
from schubmult.utils._lazy import LazyAttr

from .double_schubert_ring import DoubleSchubertElement, DoubleSchubertRing, DSx, ElemDoubleSchubertRing

ElemSym = LazyAttr("schubmult.symbolic.symmetric_polynomials", "ElemSym")

__all__ = [
    "DSx",
    "DoubleSchubertElement",
    "DoubleSchubertRing",
    "ElemDoubleSchubertRing",
    "SingleSchubertRing",
    "Sx",
]


class SingleSchubertRing(DoubleSchubertRing):
    """The ring of ordinary Schubert polynomials ``S_w(x)``; ``Sx`` is the standard instance."""

    def __init__(self, genset):
        super().__init__(genset, poly_genset(0))
        self.dtype = type("DoubleSchubertElement", (DoubleSchubertElement,), {"ring": self})

    def __str__(self):
        return f"Schubert polynomial ring in {self.genset.label}"

    def __hash__(self):
        return hash((self.genset, self.coeff_genset, "SBS"))

    def _coerce_mul(self, other):
        """Accept single or double Schubert elements over the same ``x`` alphabet; convert quantum
        double elements to classical first. Returns ``None`` if incompatible.
        """
        if type(other.ring) is type(self):
            if self.genset == other.ring.genset:
                return other
        if type(other.ring) is DoubleSchubertRing:
            if self.genset == other.ring.genset:
                return other
        # deferred: quantum_schubert_ring imports this module at load time
        from .quantum_double_schubert_ring import QuantumDoubleSchubertRing

        if isinstance(other.ring, QuantumDoubleSchubertRing):
            return self._coerce_mul(other.as_classical())
        return None

    @cache
    def cached_product(self, u, v, basis2):
        """Structure constants of ``S_u * S_v``: integer ``schubmult_py`` when ``basis2`` is this ring,
        else ``schubmult_double`` with ``y = 0``.
        """
        if self == basis2:
            return py.schubmult_py({u: S.One}, v)
        # directly in the target variables (y = 0 for this ring)
        return yz.schubmult_double({u: S.One}, v, poly_genset(0), basis2.coeff_genset if basis2.coeff_genset else poly_genset(0))

    @cache
    def cached_positive_product(self, u, v, basis2):
        """Same as ``cached_product`` (single coefficients are already nonnegative integers)."""
        return self.cached_product(u, v, basis2)

    def single_variable(self, elem, varnum):
        """Multiply by ``x_varnum`` (non-equivariant Monk rule)."""
        ret = self.zero
        for u, v in elem.items():
            new_perms = schub_lib.elem_sym_positional_perms(u, 1, varnum)
            for perm, udiff, sign in new_perms:
                if udiff == 1:
                    ret += self.domain_new(sign * v) * self.new(perm)
        return ret

    def new(self, x):
        """Build an element from a permutation/Lehmer list or a polynomial expression."""
        genset = self.genset
        if not genset:
            genset = self.genset
        if not isinstance(genset, GeneratingSet_base):
            raise TypeError
        if isinstance(x, list) or isinstance(x, tuple):
            elem = self.from_dict({Permutation(x): self.domain.one})
        elif isinstance(x, Permutation):
            elem = self.from_dict({x: S.One})
        else:
            elem = self.from_expr(x)
        return elem

    def monomial_schub(self, monom):
        """The monomial ``x^monom`` expressed in the Schubert basis (trailing zeros in ``monom`` ignored)."""
        monom = [*monom]
        while len(monom) > 0 and monom[-1] == 0:
            monom.pop()
        return self._monomial_schub_cache(tuple(monom))

    @cache
    def _monomial_schub_cache(self, monom):
        """``monomial_schub`` worker: the dominant Schubert polynomial for the sorted exponent, permuted back."""
        srt_perm = Permutation.sorting_perm([-i for i in monom])
        schub_perm = uncode(sorted(monom, reverse=True))
        return self.from_dict({schub_perm: S.One}).act(srt_perm)

    @property
    def elem_func(self):
        """`ElemSym` (non-factorial elementary symmetric function)."""
        return ElemSym

    def divdiff(self, v, elem):
        """Apply the divided difference ``partial_v``: ``S_u -> S_{u v^{-1}}`` when length-additive, else 0."""
        ret = self.zero
        for u, coeff in elem.items():
            if (u * (~v)).inv == u.inv - v.inv:
                ret += coeff * self.new(u * (~v))
        return ret


Sx = SingleSchubertRing(GeneratingSet("x"))
