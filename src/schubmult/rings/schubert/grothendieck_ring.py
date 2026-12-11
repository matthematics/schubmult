"""Grothendieck polynomial ring (non-equivariant): the ``Gx`` interface.

`GrothendieckRing` is the beta-deformation of `SingleSchubertRing`; basis
elements ``G_w`` are the K-theoretic Schubert classes, with ``beta = 0``
recovering ordinary Schubert polynomials. There is no coefficient alphabet yet
(see `double_grothendieck_ring` for the equivariant version).
"""

from functools import cache

import schubmult.rings.printing as spolymod
from schubmult.combinatorics.permutation import Permutation
from schubmult.symbolic import S, Symbol
from schubmult.symbolic.common_polys import grothendieck_poly_with_ring
from schubmult.symbolic.poly.variables import GeneratingSet

from .base_schubert_ring import BaseSchubertElement, BaseSchubertRing

__all__ = [
    "GrothendieckElement",
    "GrothendieckRing",
    "Gx",
]


class GrothendieckElement(BaseSchubertElement):
    """Element of a GrothendieckRing, stored as {Permutation: coeff}."""

    def as_polynomial(self):
        """Expand to an explicit polynomial: ``sum coeff * G_w(x)``."""
        from schubmult.symbolic import Add

        return Add(*[v * self.ring.cached_schubpoly(k) for k, v in self.items()])

    def mult_poly(self, poly):
        """Multiply by an arbitrary polynomial in ``x`` via the Grothendieck Chevalley rule (`mult_poly_groth`)."""
        # GrothendieckRing has no coeff_genset (y) yet, so always use the single-variable path.
        from schubmult.utils.perm_utils import add_perm_dict

        res_dict2 = {}
        for k, v in self.items():
            dict2 = self.ring.mult_poly_single({k: v}, poly, self.ring.genset)
            res_dict2 = add_perm_dict(res_dict2, dict2)
        return self.ring.from_dict(res_dict2)


class GrothendieckRing(BaseSchubertRing):
    """
    Ring of Grothendieck polynomials.

    A deformation of the Schubert polynomial ring with parameter beta.
    Basis elements G_w satisfy G_u * G_v = sum_w c^w_{u,v}(beta) G_w
    where c^w_{u,v}(beta) are polynomials in beta with integer coefficients.
    When beta=0, recovers ordinary Schubert polynomials.

    Parameters
    ----------
    genset : GeneratingSet
        The generating set (variable alphabet).
    beta : sympy/symengine symbol, optional
        The deformation parameter. Defaults to Symbol("β").
    """

    _sage_module = "_type_a"

    def __init__(self, genset, beta=None):
        super().__init__(genset, coeff_genset=None)
        if beta is None:
            beta = Symbol("\u03b2")
        self._beta = beta
        from .schubert_ring import SingleSchubertRing

        self._schubert_ring = SingleSchubertRing(genset)
        # Rebind dtype to GrothendieckElement subclass
        self.dtype = type("GrothendieckElement", (GrothendieckElement,), {"ring": self})

    def __str__(self):
        return f"Grothendieck polynomial ring in {self.genset.label}"

    def __repr__(self):
        return f"GrothendieckRing({self.genset!r}, beta={self._beta!r})"

    def __hash__(self):
        return hash((self.genset, self.coeff_genset, "GR", self._beta))

    def __eq__(self, other):
        return type(self) is type(other) and self.genset == other.genset and self._beta == other._beta

    @property
    def beta(self):
        """The deformation parameter."""
        return self._beta

    @property
    def mult_poly_single(self):
        """`mult_poly_groth` with this ring's ``beta`` bound."""
        from schubmult.mult.groth import mult_poly_groth

        beta = self._beta

        def _mult(coeff_dict, poly, genset):
            return mult_poly_groth(coeff_dict, poly, genset, beta)

        return _mult

    # def single_variable(self, i):

    def from_expr(self, expr):
        """Convert a polynomial to the Grothendieck basis: expand in Schubert polynomials first, then
        change basis Schubert -> Grothendieck.
        """
        from schubmult.symbolic.common_polys import schub_dict_to_groth_dict

        schub_dict = self._schubert_ring.from_expr(expr)
        return self.from_dict(schub_dict_to_groth_dict({Permutation([]): 1}, schub_dict, self._beta))

    def mul_expr(self, elem, expr):
        """Multiply by an expression by first converting it into the Grothendieck basis."""
        mul2 = self.from_expr(expr)
        return self.mul(elem, mul2)

    @cache
    def cached_product(self, u, v, basis2):
        """Structure constants ``c^w_{u,v}(beta)`` via `schubmult.mult.groth.grothmult_py`; only same-ring products supported."""
        if self == basis2:
            from schubmult.mult.groth import grothmult_py

            return grothmult_py({u: S.One}, v, self._beta)
        raise ValueError(f"Cannot multiply elements from different rings: {self} and {basis2}")

    @cache
    def cached_positive_product(self, u, v, basis2):
        """Same as ``cached_product``."""
        return self.cached_product(u, v, basis2)

    @cache
    def cached_schubpoly(self, k):
        """The explicit Grothendieck polynomial ``G_k(x)`` (cached)."""
        return grothendieck_poly_with_ring(k, self._schubert_ring, self._beta)

    def printing_term(self, k, prefix=""):
        """The ``GrothendieckPoly`` display symbol for basis element ``k``."""
        return spolymod.GrothendieckPoly(k, self.genset.label, prefix=prefix)

    def __call__(self, x):
        return self.new(x)

    def new(self, x):
        """Build an element from a permutation/Lehmer list, an element of this ring, or a polynomial expression."""
        genset = self.genset
        if isinstance(x, list) or isinstance(x, tuple):
            elem = self.from_dict({Permutation(x): self.domain.one})
        elif isinstance(x, Permutation):
            elem = self.from_dict({x: S.One})
        elif isinstance(x, GrothendieckElement):
            if x.ring.genset == genset:
                return x
            raise ValueError("Different generating set")
        else:
            elem = self.from_expr(x)
        return elem

    def from_dict(self, dct):
        """Build an element from ``{Permutation: coeff}``, dropping terms whose coefficient expands to zero."""
        from schubmult.symbolic import sympify

        dct = {k: v for k, v in dct.items() if sympify(v).expand() != 0}
        return self.dtype(dct)


Gx = GrothendieckRing(GeneratingSet("x"))
