"""`MonomialBasis`: the standard monomial basis ``x^a`` (keys are exponent tuples) of `PolynomialAlgebra`.

This is the hub basis: every other `PolynomialBasis` transitions through it by default.
"""

from collections import defaultdict

from schubmult.rings.printing import GenericPrintingTerm
from schubmult.symbolic import Add, Mul, S
from schubmult.utils.perm_utils import add_perm_dict, add_perm_dict_with_coeff

from .base_polynomial_basis import PolynomialBasis


class MonomialBasis(PolynomialBasis):
    """Standard monomial basis for the polynomial algebra.

    Keys are tuples of nonnegative integers representing exponent vectors.
    This is the fundamental basis through which other bases transition
    by default, and is dual to the :class:`WordBasis` of the free algebra.
    """

    def is_key(self, x):
        return isinstance(x, tuple | list)

    def as_key(self, x):
        return tuple(x)

    def printing_term(self, k):
        return GenericPrintingTerm(str(self.expand_monom(k)), "")

    def coproduct(self, key):
        """Compute the deconcatenation coproduct on a monomial key."""
        result_dict = {}
        key = self.as_key(key)
        for i in range(len(key) + 1):
            result_dict[(key[:i], key[i:])] = S.One
        return result_dict

    @property
    def monomial_basis(self):
        return self

    @property
    def genset(self):
        return self._genset

    def __init__(self, genset):
        self._genset = genset

    def product(self, key1, key2, coeff=S.One):
        """Multiply two monomial keys by component-wise addition of exponents."""
        if len(key1) == 0:
            return {key2: coeff}
        if len(key2) == 0:
            return {key1: coeff}
        if len(key1) != len(key2):
            return {}
        return {tuple(a + b for a, b in zip(key1, key2)): coeff}

    def expand_monom(self, monom):
        """Convert an exponent tuple to a monomial expression in the generating set."""
        return Mul(*[self.genset[i + 1] ** monom[i] for i in range(len(monom))])

    def expand(self, dct):
        """Expand a dict of monomial keys into a symbolic polynomial expression."""
        return Add(*[v * self.expand_monom(k) for k, v in dct.items()])



    def transition_slide(self, dct, other_basis):
        """Transition a monomial dict to a slide-type basis via triangular inversion."""
        ret = {}
        for k, v in dct.items():
            ret = add_perm_dict(ret, self.transition_slide_monom(other_basis, k, coeff=v))
        return ret

    def transition_slide_monom(self, other_basis, monom, coeff=S.One):
        """Express a single monomial in a slide-type basis by dominance-order inversion."""
        def domkey(comp):
            return tuple([sum(comp[:i]) for i in range(1, len(comp))])

        # if not isinstance(other_basis, MonomialSlidePolyBasis):
        #     return None

        res = {monom: coeff}
        ret = {}
        while len(res) > 0:
            key = next(iter(sorted(res.keys(), key=lambda x: domkey(x))))
            val = res[key]
            dct2 = {k: v * val for k, v in other_basis.to_monoms(key).items()}
            ret[key] = ret.get(key, 0) + val
            for k, v in dct2.items():
                res[k] = res.get(k, 0) - v
                if res[k] == 0:
                    del res[k]
        return ret

    def transition_anti_schubert(self, dct, other_basis):
        """Transition monomials to the anti-Schubert basis by reversing exponents."""
        dct_reversed = {tuple(reversed(k)): v for k, v in dct.items()}
        return self.transition_schubert(dct_reversed, other_basis)

    def transition_schubert_key(self, key):
        from schubmult import Sx
        from schubmult.abc import H
        val = Sx.one
        for i, p in enumerate(key, start=1):
            if p == 0:
                continue
            val *= H(p, 1, [self.genset[i]], [0 for _ in range(p)])
        return {(k, len(key)): v for k, v in val.items()}

    def transition_schubert(self, dct):
        """Transition monomials to the Schubert basis by grouping by length."""
        ret = {}
        # dct_by_length = {}
        # for k, v in dct.items():
        #     dct_by_length[len(k)] = dct_by_length.get(len(k), {})
        #     dct_by_length[len(k)][k] = v

        # for length, dctt in dct_by_length.items():
        #     schub_dict = other_basis.ring.from_expr(Add(*[v * self.expand_monom(k) for k, v in dctt.items()]))
        #     schub_dict_with_length = {(k, length): v for k, v in schub_dict.items()}
        #     ret = add_perm_dict(ret, schub_dict_with_length)
        # return ret
        for k, v in dct.items():
            schub_dict = self.transition_schubert_key(k)
            ret = add_perm_dict_with_coeff(ret, schub_dict, coeff=v)
        return ret

    def transition_double_forest(self, dct, other_basis):
        """Transition monomials to DoubleForestPolyBasis via ForestPolyBasis."""
        from ._core import PolynomialAlgebra
        from .forest_poly_basis import ForestPolyBasis

        if not dct:
            return {}

        # Forming a single polynomial would identify keys like (1,) and (1, 0).
        by_length = defaultdict(dict)
        for key, coeff in dct.items():
            by_length[len(key)][key] = coeff

        forest_ring = PolynomialAlgebra(ForestPolyBasis(other_basis.genset))
        result = {}
        for length, batch in by_length.items():
            forest_dct = forest_ring.from_expr(self.expand(batch), length=length)
            result.update(other_basis.from_forest_dict(forest_dct, length=length))
        return result

    @classmethod
    def dual_basis(cls):
        """Return the dual free algebra basis class (:class:`WordBasis`)."""
        from ..free_algebra.word_basis import WordBasis
        return WordBasis

    def transition(self, other_basis):
        """Return a transition function from monomial basis to *other_basis*."""
        from .anti_schubert_poly_basis import AntiSchubertPolyBasis
        from .double_forest_poly_basis import DoubleForestPolyBasis
        from .monomial_slide_poly_basis import MonomialSlidePolyBasis
        from .schubert_poly_basis import SchubertPolyBasis
        from .sepdesc_poly_basis import SepDescPolyBasis

        if isinstance(other_basis, MonomialBasis):
            return lambda x: other_basis.attach_key(x)
        if isinstance(other_basis, SchubertPolyBasis):
            return lambda x: other_basis.attach_key(self.transition_schubert(x))
        if isinstance(other_basis, MonomialSlidePolyBasis):
            return lambda x: self.transition_slide(x, other_basis)
        if isinstance(other_basis, DoubleForestPolyBasis):
            return lambda x: self.transition_double_forest(x, other_basis)
        if isinstance(other_basis, SepDescPolyBasis):
            bonky_basis = SchubertPolyBasis(genset=other_basis.genset)
            return lambda x: other_basis.attach_key(bonky_basis.transition(other_basis)(bonky_basis.attach_key(bonky_basis.ring.from_expr(Add(*[v * self.expand_monom(k) for k, v in x.items()])))))
        if isinstance(other_basis, AntiSchubertPolyBasis):
            return lambda x: self.transition_anti_schubert(x, other_basis)
        spb = SchubertPolyBasis(genset=other_basis.genset)
        return lambda x: spb.transition(other_basis)(self.transition(spb)(x))

    def from_expr(self, expr, length=None):
        """Parse a symbolic expression into monomial-basis coefficient dict."""
        from schubmult.symbolic.poly.variables import genset_dict_from_expr

        return genset_dict_from_expr(expr, self.genset, length=length)

    @property
    def zero_monom(self):
        return self.as_key([])
