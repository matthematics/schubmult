"""`GrovePolyBasis`: the grove polynomial basis (K-theoretic analogue of forest polynomials) of `PolynomialAlgebra`."""

from schubmult.combinatorics.indexed_forests import grove_polynomial
from schubmult.rings.polynomial_algebra.base_polynomial_basis import PolynomialBasis, _cached_product
from schubmult.rings.printing import GenericPrintingTerm
from schubmult.symbolic import S
from schubmult.utils.perm_utils import add_perm_dict_with_coeff

"""
Grove polynomial basis for Schubert calculus.

Grove polynomials are the set-valued (``beta``-deformed) analog of forest
polynomials. Keys are weak compositions encoding indexed forests; the grove
polynomial sums over set-valued labelings of the forest, weighting each extra
label by ``beta`` (see :func:`grove_polynomial`).
"""


class GrovePolyBasis(PolynomialBasis):
    """Grove polynomial basis.

    Keys are weak compositions encoding indexed forests. Grove polynomials are
    the ``beta``-deformed (set-valued) forest polynomials, computed by summing
    over set-valued labelings of the corresponding forest structure.
    """

    def is_key(self, x):
        return isinstance(x, tuple | list)

    def as_key(self, x):
        return tuple(x)

    def printing_term(self, k):
        return GenericPrintingTerm(f"GrovePoly{k}", "")

    def __init__(self, genset, beta=S.One):#Symbol("beta")):
        from schubmult.rings.polynomial_algebra.monomial_basis import MonomialBasis

        super().__init__(genset=genset)
        self._beta = beta
        self._monomial_basis = MonomialBasis(genset=self.genset)

    @property
    def beta(self):
        return self._beta

    def _grove_poly(self, key):
        return grove_polynomial(key, self.genset, beta=self.beta)

    def to_monoms(self, key):
        """Expand a grove key into a dict of monomial exponent tuples."""
        from schubmult import WCGraph

        dct = {}
        for wc in WCGraph.grove_wcs(key):
            coeff = self.beta ** wc.excess
            if coeff != 0:
                exponents = wc.length_vector
                dct[exponents] = dct.get(exponents, 0) + coeff
        return dct

    def expand(self, dct):
        """Expand a grove basis dict into a symbolic polynomial expression."""
        return sum([v * self._grove_poly(key) for key, v in dct.items()])

    def transition_monomial(self, dct):
        """Transition from grove basis to monomial basis."""
        res = {}
        for k, v in dct.items():
            res = add_perm_dict_with_coeff(res, self.to_monoms(k), coeff=v)
        return res

    def transition_glide(self, dct):
        from schubmult.combinatorics.wc_graph import WCGraph

        ret = {}
        for key, v in dct.items():
            for wc in WCGraph.grove_wcs(key):
                if wc.is_quasi_yamanouchi:
                    ret[wc.length_vector] = ret.get(wc.length_vector, 0) + v
        return ret

    @_cached_product
    def product(self, key1, key2, coeff=S.One):
        """Multiply two grove keys using the glide product rule."""
        if self.beta != S.One:
            # The glide rule counts at beta=1. Each extra node in the output contributes one beta.
            counts = GrovePolyBasis(self.genset).product(key1, key2)
            degree = sum(key1) + sum(key2)
            result = {}
            for key, count in counts.items():
                if count == 0:
                    continue
                value = coeff * count * self.beta ** (sum(key) - degree)
                if value != 0:
                    result[key] = value
            return result

        from ._core import PolynomialAlgebra
        from .glide_poly_basis import GlidePolyBasis

        GlidePoly = PolynomialAlgebra(GlidePolyBasis(self.genset))
        return dict((coeff * GlidePoly.from_dict(self.transition_glide({key1: 1})) * GlidePoly.from_dict(self.transition_glide({key2: 1}))).change_basis(self))

    def transition(self, other_basis):
        """Return a transition function from grove basis to *other_basis*."""
        from schubmult.rings.polynomial_algebra.monomial_basis import MonomialBasis

        from .glide_poly_basis import GlidePolyBasis

        if isinstance(other_basis, GrovePolyBasis):
            return lambda x: x
        if isinstance(other_basis, MonomialBasis):
            return self.transition_monomial
        if isinstance(other_basis, GlidePolyBasis):
            return self.transition_glide

        return lambda x: PolynomialBasis.compose_transition(self._monomial_basis.transition(other_basis), self.transition_monomial(x))

    @classmethod
    def dual_basis(cls):
        """Return the dual free algebra basis class (:class:`GroveBasis`)."""
        from ..free_algebra.grove_basis import GroveBasis

        return GroveBasis

    @property
    def zero_monom(self):
        return self.as_key([])


if __name__ == "__main__":
    from symengine import expand

    from schubmult.abc import x

    basis = GrovePolyBasis(x)
    print(expand(basis.expand({(0, 2, 3): 1})))
