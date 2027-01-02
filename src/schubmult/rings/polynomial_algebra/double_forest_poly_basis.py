"""`DoubleForestPolyBasis`: the double (two-alphabet) forest polynomial basis of `PolynomialAlgebra`;
see `schubmult.combinatorics.double_forest` for the underlying polynomials.
"""

from collections import defaultdict

from schubmult.rings.polynomial_algebra.base_polynomial_basis import PolynomialBasis
from schubmult.rings.printing import GenericPrintingTerm
from schubmult.symbolic import expand
from schubmult.utils.perm_utils import add_perm_dict_with_coeff
from schubmult.utils.tuple_utils import pad_tuple


class DoubleForestPolyBasis(PolynomialBasis):
    """Abstract double forest polynomial basis.

    Keys are weak compositions indexing double forest basis elements DF[key],
    with polynomial coefficients in a second generating set (equivariant vars).
    """

    def __init__(self, genset, coeff_genset, n=None):
        from schubmult.rings.polynomial_algebra.monomial_basis import MonomialBasis

        super().__init__(genset=genset)
        self.coeff_genset = coeff_genset
        self._n = n
        self._basis_poly_cache = {}
        self._basis_forest_cache = {}
        self._monomial_basis = MonomialBasis(genset=self.genset)

    def is_key(self, x):
        return isinstance(x, tuple | list)

    def as_key(self, x):
        return tuple(x)

    @property
    def zero_monom(self):
        return self.as_key([])

    def printing_term(self, k):
        return GenericPrintingTerm(f"DForest{k}", "")

    def _x_gen(self, i):
        return self.genset[i]

    def _t_gen(self, i):
        return self.coeff_genset[i]

    def basis_polynomial(self, key):
        """Expand one double-forest basis key as a polynomial in x,t."""
        from schubmult.combinatorics.double_forest import double_forest_polynomial

        k = self.as_key(key)
        if k not in self._basis_poly_cache:
            self._basis_poly_cache[k] = expand(double_forest_polynomial(k, self.genset, self.coeff_genset, n=self._n))
        return self._basis_poly_cache[k]

    def basis_forest_expansion(self, key, length):
        """Return a fresh dict expanding one double-forest key into ForestPolyBasis in x."""
        return self._basis_forest_expansion(key, length).copy()

    def _basis_forest_expansion(self, key, length):
        from schubmult.rings.polynomial_algebra import ForestPolyBasis, PolynomialAlgebra

        k = self.as_key(key)
        cache_key = (k, length)
        if cache_key not in self._basis_forest_cache:
            forest_ring = PolynomialAlgebra(ForestPolyBasis(self.genset))
            self._basis_forest_cache[cache_key] = {
                tuple(kk): expand(vv) for kk, vv in forest_ring.from_expr(self.basis_polynomial(k), length=length).items() if vv != 0
            }
        return self._basis_forest_cache[cache_key]

    def _straighten_from_forest_dict(self, forest_dct, length):
        """Peel top x-degree terms in Forest basis until the residual vanishes.

        Each double-forest row is unitriangular: ``DF[key] = F[key] + (terms of lower x-degree)``.
        Pivots are taken in decreasing ``(degree, key)`` order and only the residual entries a row
        touches are updated. A coefficient is normalized with ``expand`` only when it combines with
        an existing entry or becomes a pivot, and that single result serves as both zero test and value.
        """
        residual = {}
        for key, coeff in forest_dct.items():
            k = pad_tuple(tuple(key), length)
            residual[k] = residual[k] + coeff if k in residual else coeff
        # Keys whose coefficients have not yet been normalized.
        pending = set(residual)
        levels = defaultdict(set)
        for k in residual:
            levels[sum(k)].add(k)

        out = {}
        while levels:
            degree = max(levels)
            for key in sorted(levels.pop(degree), reverse=True):
                coeff = residual.pop(key)
                if key in pending:
                    pending.discard(key)
                    coeff = expand(coeff)
                    if coeff == 0:
                        continue
                out[key] = coeff

                row = self._basis_forest_expansion(key, length)
                if row.get(key) != 1:
                    raise RuntimeError(f"Double forest straightening stalled: DF{key} has leading coefficient {row.get(key, 0)}")
                for k, v in row.items():
                    if k == key:
                        continue
                    k_degree = sum(k)
                    if k_degree >= degree:
                        raise RuntimeError(f"Double forest straightening stalled: DF{key} contains F{k} of x-degree {k_degree} >= {degree}")
                    if k not in residual:
                        # New entries stay unnormalized until they combine with another term or become pivots.
                        residual[k] = -coeff * v
                        pending.add(k)
                        levels[k_degree].add(k)
                        continue
                    pending.discard(k)
                    value = expand(residual[k] - coeff * v)
                    if value == 0:
                        del residual[k]
                        levels[k_degree].discard(k)
                    else:
                        residual[k] = value

        return out

    def from_forest_dict(self, forest_dct, length):
        return self._straighten_from_forest_dict(forest_dct, length=length)

    def expand(self, dct):
        return sum([v * self.basis_polynomial(k) for k, v in dct.items()])

    def transition_monomial(self, dct):
        from schubmult.symbolic.poly.variables import genset_dict_from_expr

        res = {}
        for k, v in dct.items():
            poly = self.basis_polynomial(k)
            monoms = genset_dict_from_expr(poly, self.genset, length=len(k))
            res = add_perm_dict_with_coeff(res, monoms, coeff=v)
        return res

    def transition_forest(self, dct):
        res = {}
        for k, v in dct.items():
            len_k = len(k)
            as_forest = self._basis_forest_expansion(k, length=len_k)
            res = add_perm_dict_with_coeff(res, as_forest, coeff=v)
        return res

    def transition(self, other_basis):
        from schubmult.rings.polynomial_algebra.forest_poly_basis import ForestPolyBasis
        from schubmult.rings.polynomial_algebra.monomial_basis import MonomialBasis

        if isinstance(other_basis, MonomialBasis):
            return self.transition_monomial
        if isinstance(other_basis, ForestPolyBasis):
            return self.transition_forest

        return lambda x: PolynomialBasis.compose_transition(self.monomial_basis.transition(other_basis), self.transition_monomial(x))
