"""`QSym`: quasisymmetric functions in the monomial basis ``M_alpha``.

Keys are compositions; the product is the quasi-shuffle (stuffle) of compositions, and
``expand(n)`` gives the monomial quasisymmetric polynomial in ``n`` variables. `QSym.quasi_schur`
builds quasi-Schur functions by enumerating standard composition tableaux.
"""

from operator import index

from schubmult import abc
from schubmult.rings.printing import GenericPrintingTerm
from schubmult.rings.schubert.base_schubert_ring import BaseSchubertElement, BaseSchubertRing
from schubmult.symbolic import Integer, S, expand_seq


def _variable_count(n):
    if isinstance(n, bool):
        raise TypeError("The number of variables must be an integer")
    # SymEngine integers do not implement __index__.
    n = int(n) if isinstance(n, Integer) else index(n)
    if n < 0:
        raise ValueError("The number of variables must be nonnegative")
    return n


def monomial_quasisym(comp, length, genset):
    """The monomial quasisymmetric polynomial ``M_comp(x_1, ..., x_length)``: the sum of
    ``x_{i_1}^{c_1} ... x_{i_k}^{c_k}`` over ``i_1 < ... < i_k <= length``, built by recursion on
    whether ``x_length`` is used. Zero if ``comp`` contains a zero part or has more parts
    than there are variables.
    """
    return _monomial_quasisym(comp, _variable_count(length), genset)


def _monomial_quasisym(comp, length, genset):
    if len(comp) > length or any(c == 0 for c in comp):
        return S.Zero
    if len(comp) == 0:
        return S.One
    if len(comp) == length:
        return expand_seq(comp, genset)
    return _monomial_quasisym(comp, length - 1, genset) + _monomial_quasisym(comp[:-1], length - 1, genset) * genset[length] ** comp[-1]


def stuffle(alpha, beta):
    """The quasi-shuffle (stuffle) product of two compositions: at each step take the first part
    of ``alpha``, the first part of ``beta``, or their sum. Returns ``{composition: coeff}``;
    this is the product rule of the monomial basis ``M_alpha M_beta``.
    """
    from collections import Counter

    # Base cases: if one is empty, the result is the other
    if not alpha:
        return {beta: 1}
    if not beta:
        return {alpha: 1}

    a, rest_a = alpha[0], alpha[1:]
    b, rest_b = beta[0], beta[1:]

    res = Counter()

    # 1. Take first from alpha: a + (rest_alpha * beta)
    for comp, coeff in stuffle(rest_a, beta).items():
        res[(a, *comp)] += coeff

    # 2. Take first from beta: b + (alpha * rest_beta)
    for comp, coeff in stuffle(alpha, rest_b).items():
        res[(b, *comp)] += coeff

    # 3. Stuff (sum) both: (a+b) + (rest_alpha * rest_beta)
    for comp, coeff in stuffle(rest_a, rest_b).items():
        res[(a + b, *comp)] += coeff

    return dict(res)


def quasi_schur_to_monomial(comp):
    """Monomial-basis expansion of the quasi-Schur function of shape ``comp``: counts standard
    composition tableaux (rows strictly increasing, columns weakly increasing) of that shape by
    the descent composition of their row reading word. Enumerates all ``n!`` fillings, so only
    small shapes are practical.
    """
    from itertools import permutations

    if not comp or all(c == 0 for c in comp):
        return {(): 1}

    # Total number of cells
    n = sum(comp)
    if n == 0:
        return {(): 1}

    # Build all standard composition tableaux of shape comp
    # A tableau is valid if entries increase along rows and down columns
    def descent_composition(tableau):
        """Extract the descent composition from a tableau (read row by row)."""
        flat = []
        for row in tableau:
            flat.extend(row)

        # Find descents in the reading word
        result = []
        current_run = 1
        for i in range(len(flat) - 1):
            if flat[i] > flat[i + 1]:
                result.append(current_run)
                current_run = 1
            else:
                current_run += 1
        result.append(current_run)
        return tuple(result)

    def is_valid_tableau(tableau):
        """Check if tableau has strictly increasing rows and weakly increasing columns."""
        # Check rows are strictly increasing
        for row in tableau:
            if any(row[i] >= row[i + 1] for i in range(len(row) - 1)):
                return False

        # Check columns are weakly increasing
        for col_idx in range(len(tableau[0]) if tableau else 0):
            for row_idx in range(len(tableau) - 1):
                if col_idx < len(tableau[row_idx]) and col_idx < len(tableau[row_idx + 1]):
                    if tableau[row_idx][col_idx] > tableau[row_idx + 1][col_idx]:
                        return False
        return True

    # Generate all tableaux by trying all ways to fill with 1..n
    from collections import Counter

    descent_comps = Counter()

    # Try all permutations and see which ones give valid tableaux
    for perm in permutations(range(1, n + 1)):
        # Build tableau from permutation
        tableau = []
        idx = 0
        for row_len in comp:
            tableau.append(list(perm[idx : idx + row_len]))
            idx += row_len

        if is_valid_tableau(tableau):
            desc_comp = descent_composition(tableau)
            descent_comps[desc_comp] += 1

    return dict(descent_comps)


class QSymElement(BaseSchubertElement):
    """Element of `QSym`: a dict from compositions to coefficients in the monomial basis."""

    def expand(self, num_vars):
        """Expand in a nonnegative integer number of variables from the ring's generating set."""
        num_vars = _variable_count(num_vars)
        return sum(coeff * _monomial_quasisym(comp, num_vars, self.ring.genset) for comp, coeff in self.items())


class QSym(BaseSchubertRing):
    """Quasisymmetric functions in the monomial basis; ``QSym()(2, 1)`` is ``M_(2,1)``. See the module docstring."""

    _sage_module = "_qsym"
    _ring_key = BaseSchubertRing._ring_key

    def __init__(self, genset=abc.x, domain=None):
        super().__init__(genset, None, domain)
        self.zero_monom = ()
        self.dtype = type("QSymElement", (QSymElement,), {"ring": self})

    def mul_pair(self, a, b):
        """Product of two basis compositions: the `stuffle`."""
        return stuffle(a, b)

    def mul(self, a, b):
        """Bilinear extension of `mul_pair`."""
        result_monomials = self.zero
        for comp_a, coeff_a in a.items():
            for comp_b, coeff_b in b.items():
                for comp_c, coeff_c in self.mul_pair(comp_a, comp_b).items():
                    result_monomials += coeff_a * coeff_b * coeff_c * self(*comp_c)
        return result_monomials

    def expand(self, num_vars, *_, **__):
        return sum([coeff * monomial_quasisym(comp, num_vars, self.genset) for comp, coeff in self.items()])

    def rmul(self, a, b):
        return self.from_dict({comp: coeff * b for comp, coeff in a.items()})

    def printing_term(self, comp):
        """Display as ``Mx(alpha)`` (label from the generating set)."""
        return GenericPrintingTerm(tuple(comp), f"M{self.genset.label}")

    def new(self, *x):
        """The basis element ``M_x`` for the composition given as positional parts."""
        return self.from_dict({x: 1})

    def quasi_schur(self, *comp):
        """The quasi-Schur function of shape ``comp`` in the monomial basis (see `quasi_schur_to_monomial`).

        >>> QS = QSym()
        >>> QS.quasi_schur(2, 1)
        """
        if len(comp) == 1 and isinstance(comp[0], tuple | list):
            comp = comp[0]

        monomial_expansion = quasi_schur_to_monomial(tuple(comp))
        return self.from_dict(monomial_expansion)

    # def from_expr(self, expr):
    #     dct = genset_dict_from_expr(expr, self.genset)
