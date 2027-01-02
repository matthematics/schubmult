"""Shared machinery for Sage parents backed by schubmult rings.

A backed ring is a :class:`~sage.combinat.free_module.CombinatorialFreeModule` indexed by
permutations whose base ring is an infinite polynomial ring over the scalars in the coefficient
alphabets (``y``, ``z``, ``q``, ...) -- or, with ``raw_coefficients=True``, the ring of unexpanded
SymEngine expressions (:class:`~schubmult.sage.symengine_ring.SymEngineRing`), in which case the
kernel output is used as is. Arithmetic is delegated to a schubmult ring object
(:meth:`SchubmultBackedRing._schub_ring`) and coefficients are converted at the boundary.

Index conventions: Sage variables are 0-indexed (``x0``, ``y_0``, ``q_0``), schubmult's are 1-indexed
(``x_1``, ``y_1``, ``q_1``); see :mod:`schubmult.sage._convert`. Raw coefficients keep schubmult's names.
"""

import operator
from typing import ClassVar

from sage.categories.action import Action
from sage.categories.filtered_algebras_with_basis import FilteredAlgebrasWithBasis
from sage.combinat.free_module import CombinatorialFreeModule
from sage.combinat.key_polynomial import OperatorPolynomial, OperatorPolynomialBasis
from sage.combinat.permutation import Permutation, Permutations
from sage.combinat.schubert_polynomial import SchubertPolynomialRing_xbasis
from sage.combinat.sf.sf import SymmetricFunctions
from sage.combinat.sf.sfa import SymmetricFunctionAlgebra_generic
from sage.misc.cachefunc import cached_method
from sage.misc.repr import repr_lincomb
from sage.rings.fraction_field_element import FractionFieldElement
from sage.rings.integer_ring import ZZ
from sage.rings.polynomial.infinite_polynomial_element import InfinitePolynomial
from sage.rings.polynomial.infinite_polynomial_ring import InfinitePolynomialRing, InfinitePolynomialRing_sparse
from sage.rings.polynomial.multi_polynomial import MPolynomial
from sage.rings.polynomial.multi_polynomial_ring_base import MPolynomialRing_base
from sage.rings.polynomial.polynomial_element import Polynomial
from sage.rings.polynomial.polynomial_ring import PolynomialRing_general
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.rational_field import QQ
from sage.structure.dynamic_class import DynamicMetaclass

from ._convert import coefficient_from_sage, parse_sage_name, sage_polynomial_to_symengine, symengine_to_base_ring, symengine_to_sage
from .symengine_ring import REPR_TREE_LIMIT, SymEngineExpression, SymEngineRing, nonzero_mask, normal_forms, tree_size

X_LETTER = "x"


class _PolynomialMultiplicationAction(Action):
    """Use polynomial-to-basis conversion instead of a raw base-ring scalar action."""

    def codomain(self):
        return self.G

    def _act_(self, g, x):
        return g * self.G(x) if self._is_left else self.G(x) * g


def to_schubmult_perm(w):
    from schubmult.combinatorics.permutation import Permutation as SPermutation

    return SPermutation(list(w))


def to_sage_perm(w):
    return Permutation(list(w) or [1]).remove_extra_fixed_points()


def genset(letter):
    from schubmult.symbolic.poly.variables import GeneratingSet

    return GeneratingSet(letter)


def _is_polynomial_algebra_basis(parent):
    from .polynomial_algebra import PolynomialAlgebraBasis  # circular at module level

    return isinstance(parent, PolynomialAlgebraBasis)


def coefficient_into(c, T, aliases=None):
    """Move a base-ring coefficient into the finite ring ``T`` (variables ``a<i>`` for ``a_<i>``, plus
    named scalars like ``beta``); fractions land in ``T.fraction_field()``. ``aliases`` renames
    base-ring variables (``{'beta_0': 'beta'}``)."""
    aliases = aliases or {}
    if isinstance(c, FractionFieldElement):
        return T.fraction_field()(coefficient_into(c.numerator(), T, aliases)) / T.fraction_field()(coefficient_into(c.denominator(), T, aliases))
    if not isinstance(c, InfinitePolynomial):
        return T(c)  # scalar, possibly in R[beta]: matched by variable name
    p = c.polynomial()
    names = [aliases[v] if v in aliases else "{}{}".format(*parse_sage_name(v)) for v in p.parent().variable_names()]
    result = T.zero()
    for exps, coeff in p.dict().items():
        term = coefficient_into(coeff, T, aliases)
        for name, e in zip(names, exps):
            if e:
                term *= T(name) ** e
        result += term
    return result


def _coefficient_variables(c):
    """Indexed variable names (``y_3``, 0-based) occurring in a base-ring coefficient."""
    if isinstance(c, FractionFieldElement):
        return _coefficient_variables(c.numerator()) | _coefficient_variables(c.denominator())
    if isinstance(c, InfinitePolynomial):
        return {str(v) for v in c.polynomial().variables()}
    if isinstance(c, SymEngineExpression):  # schubmult's 1-based ``y_3`` -> ``y_2``; unindexed symbols (beta) are skipped
        parsed = [parse_sage_name(str(s)) for s in c.expr().free_symbols]
        return {f"{letter}_{i - 1}" for letter, i in filter(None, parsed)}
    return set()


class SchubmultBackedElement(CombinatorialFreeModule.Element):
    def __truediv__(self, other):
        r"""Divide by a coefficient, preserving the parent and its coefficient-division rules.

        EXAMPLES::

            sage: from schubmult.sage import DoubleSchubertPolynomialRing
            sage: X = DoubleSchubertPolynomialRing(QQ)
            sage: X([2, 1]) / 2
            1/2*X_y[2, 1]
        """
        divisor = self.base_ring()(other)
        if not divisor:
            raise ZeroDivisionError("division by zero")
        if self.parent()._raw:
            # Raw coefficients support division, but not Sage's quo_rem-based hook.
            return self * ~divisor
        return super().__truediv__(divisor)

    def _repr_(self):
        P = self.parent()
        if not P._raw:
            return super()._repr_()
        # large raw coefficients print in normal form; normalize them all at once (shared subtrees)
        items = self._sorted_items_for_printing()
        big = [i for i, (_, c) in enumerate(items) if tree_size(c.expr(), REPR_TREE_LIMIT) > REPR_TREE_LIMIT]
        if big:
            forms = normal_forms([items[i][1].expr() for i in big], P._scalars)
            items = list(items)
            for i, form in zip(big, forms):
                items[i] = (items[i][0], form)
        return repr_lincomb(items, scalar_mult=P._print_options["scalar_mult"], repr_monomial=P._repr_term, strip_one=True)

    def project(self, n):
        r"""
        The image in the cohomology of the flag variety of `\CC^n` (equivariant, quantum, or partial as
        the ring dictates): drop the terms indexed by permutations outside `S_n`, whose classes vanish there.

        The rings are stable -- `\mathfrak S_w` is `\mathfrak S_w` for every `n` -- so a product
        contains every class of the infinite flag variety; restricting to one `n` is a projection.

        EXAMPLES::

            sage: from schubmult.sage import DoubleSchubertPolynomialRing
            sage: X = DoubleSchubertPolynomialRing(QQ)
            sage: f = X([2, 3, 1]) * X([3, 1, 2]); f
            (y_2-y_0)*X_y[3, 2, 1] + X_y[4, 2, 1, 3]
            sage: f.project(3)                # in H_T^*(Fl(3)) only S_{321} survives
            (y_2-y_0)*X_y[3, 2, 1]
        """
        return self.parent().sum_of_terms((w, c) for w, c in self if len(w) <= n)

    def divided_difference(self, i):
        r"""
        Apply the divided difference `\partial_i` in the ``x`` variables.

        ``i`` is either a positive reflection index or a permutation. As for Sage's ordinary
        Schubert polynomials, a permutation is applied using its reduced word from left to right.
        Quantum correction terms are differentiated as polynomials; they are not treated as
        classical Schubert basis elements.

        EXAMPLES::

            sage: from schubmult.sage import QuantumSchubertPolynomialRing
            sage: Q = QuantumSchubertPolynomialRing(QQ)
            sage: Q([3, 2, 1]).divided_difference(1)
            Xq[2, 3, 1]
            sage: Q([3, 2, 1]).divided_difference([2, 3, 1])
            Xq[2, 1]
            sage: Q([3, 2, 1]).divided_difference(0)
            Traceback (most recent call last):
            ...
            ValueError: divided differences require a positive index
        """
        if not self:
            return self
        if i in ZZ:
            if i <= 0:
                raise ValueError("divided differences require a positive index")
            word = [int(i)]
        elif i in Permutations():
            word = Permutation(i).reduced_word()
        else:
            raise TypeError("i must either be an integer or permutation")
        P = self.parent()
        classical = P._classical_schubmult(P._to_schubmult(self))
        for j in word:
            classical = classical.divdiff(j)
        return P._from_classical_schubmult(classical)

    def multiply_variable(self, i):
        r"""
        Multiply by the 0-indexed Sage variable ``x_i`` using the native Monk/Chevalley kernel,
        or basis conversion for a parabolic ring.

        For a parabolic ring the product is representable only when it retains the required block
        symmetry; otherwise ``ValueError`` is raised.

        EXAMPLES::

            sage: from schubmult.sage import QuantumSchubertPolynomialRing
            sage: Q = QuantumSchubertPolynomialRing(QQ)
            sage: Q([2, 1]).multiply_variable(0)
            q_0*Xq[1] + Xq[3, 1, 2]
            sage: (Q([2, 1]).multiply_variable(0)).expand() == Q([2, 1]).expand() * Q([2, 1]).expand().parent()('x0')
            True
        """
        if not self:
            return self
        if i not in ZZ:
            raise TypeError("i must be an integer")
        if i < 0:
            raise ValueError("variable indices must be nonnegative")
        P = self.parent()
        ring = P._schub_ring()
        native = P._to_schubmult(self)
        if getattr(P, "_parabolic", None) is None:
            result = native.mult_poly(ring.genset[int(i) + 1])
        else:
            poly = native.as_polynomial() * ring.genset[int(i) + 1]
            P._check_operator_polynomial(poly)
            result = ring.from_expr(poly)
        return P._convert_dict(result)

    def expand(self):
        r"""
        Expand into a polynomial in ``x0, x1, ...`` and the coefficient variables ``y0, q0, ...``.

        There are `n` variables ``x``, `n` the size of the largest permutation involved (as for
        :meth:`sage.combinat.schubert_polynomial.SchubertPolynomial_class.expand`); coefficient
        letters get exactly the indices that occur.
        """
        import symengine

        P = self.parent()
        R = P._scalars
        n = max([len(w) for w in self.support()] + [1])
        exprs = {w: symengine.sympify(P._basis_polynomial(w)) for w in self.support()}
        counts = dict.fromkeys(P._alphabets, 0)
        counts[X_LETTER] = n
        for expr in exprs.values():
            for s in expr.free_symbols:
                if str(s) in P._named_symbols:
                    continue
                letter, idx = parse_sage_name(str(s))
                counts[letter] = max(counts.get(letter, 0), idx)  # schubmult index i is Sage index i-1
        for c in self.coefficients():
            for v in _coefficient_variables(c):
                if v in P._base_aliases:
                    continue
                letter, idx = parse_sage_name(v)
                counts[letter] = max(counts[letter], idx + 1)
        names = [f"{X_LETTER}{i}" for i in range(counts[X_LETTER])] + [f"{a}{i}" for a in P._alphabets for i in range(counts[a])] + list(P._named_symbols.values())
        T = PolynomialRing(R, len(names), names)  # explicit count: one name alone would give a univariate ring
        gens = dict(zip(names, T.gens()))
        named = {sym: gens[name] for sym, name in P._named_symbols.items()}

        def variable(letter, i):
            return gens[f"{letter}{i - 1}"]

        def scalar(q):
            return T(q) if isinstance(q, int) else T(QQ(q.numerator) / QQ(q.denominator))

        result = T.zero()
        for w, c in self:
            cf = symengine_to_sage(c.expr(), variable, scalar, named) if isinstance(c, SymEngineExpression) else coefficient_into(c, T, P._base_aliases)
            result += cf * symengine_to_sage(exprs[w], variable, scalar, named)
        if isinstance(result, FractionFieldElement) and result.denominator().is_one():
            return result.numerator()
        return result

    def to_symmetric_function(self, n=None):
        r"""
        The symmetric function whose expansion in `x_0, \ldots, x_{n-1}` is this element.

        ``n`` defaults to the number of ``x`` variables that actually occur. Returns an element of
        ``SymmetricFunctions(C)`` in the Schur basis supported on partitions with at most ``n`` parts
        (the unique such preimage), ``C`` the ring of the coefficient variables (``y``, ``q``, ``beta``,
        ...) that occur; raises ``ValueError`` if the expansion is not symmetric in those variables.
        Grassmannian Schubert polynomials with descent at `n` are the Schur functions
        `s_\lambda(x_0, \ldots, x_{n-1})`; double ones are factorial Schur functions.

        EXAMPLES::

            sage: from schubmult.sage import DoubleSchubertPolynomialRing, GrothendieckPolynomialRing
            sage: X = DoubleSchubertPolynomialRing(QQ)
            sage: X([2, 4, 1, 3]).to_symmetric_function()
            -(y0^2*y1+y0^2*y2)*s[] + (y0^2+y0*y1+y0*y2)*s[1] - (y0+y1+y2)*s[1, 1] - y0*s[2] + s[2, 1]
            sage: X([3, 2, 1]).to_symmetric_function()
            Traceback (most recent call last):
            ...
            ValueError: X_y[3, 2, 1] is not symmetric in x0, x1
            sage: X([3, 1, 2]).to_symmetric_function()  # a polynomial in x0 alone
            y0*y1*s[] - (y0+y1)*s[1] + s[2]
            sage: X([3, 1, 2]).to_symmetric_function(2)
            Traceback (most recent call last):
            ...
            ValueError: X_y[3, 1, 2] is not symmetric in x0, x1
            sage: G = GrothendieckPolynomialRing(ZZ)
            sage: G([1, 3, 2]).to_symmetric_function()
            s[1] + beta*s[1, 1]
        """
        p = self.expand()
        if isinstance(p, FractionFieldElement):
            raise ValueError(f"{self} does not expand to a polynomial")
        gens = p.parent().gens()
        if n is None:
            n = 1 + max([parse_sage_name(g)[1] for g in p.variables() if str(g).startswith(X_LETTER)] + [-1])
        is_x = [str(g).startswith(X_LETTER) and parse_sage_name(g)[1] < n for g in gens]
        is_other = [not str(g).startswith(X_LETTER) for g in gens]
        xs = [g for g, b in zip(gens, is_x) if b]
        others = [g for g, b in zip(gens, is_other) if b]
        R = self.parent()._scalars
        C = PolynomialRing(R, len(others), [str(g) for g in others]) if others else R
        Tx = PolynomialRing(C, len(xs), [str(g) for g in xs])
        terms = {}  # x-exponents -> coefficient in C, assembled by hand: T -> C[x] has no conversion
        for exps, c in p.dict().items():
            if any(e and not bx and not bo for e, bx, bo in zip(exps, is_x, is_other)):  # an x beyond n
                raise ValueError(f"{self} is not symmetric in {', '.join(map(str, xs))}")
            key = tuple(e for e, b in zip(exps, is_x) if b)
            cf = C({tuple(e for e, b in zip(exps, is_other) if b): c}) if others else c
            terms[key] = terms[key] + cf if key in terms else cf
        Sym = SymmetricFunctions(C)
        try:
            f = Sym.monomial().from_polynomial(Tx(terms))
        except ValueError:
            raise ValueError(f"{self} is not symmetric in {', '.join(map(str, xs))}") from None
        # the unique preimage supported on partitions with at most n parts (the others vanish in n variables)
        return Sym.schur()(f).restrict_partition_lengths(n, exact=False)


class SchubmultBackedRing(CombinatorialFreeModule):
    """Base class: subclasses set ``_alphabet`` (basis alphabet letter or ``None``), ``_alphabets`` (all
    coefficient letters, sorted), and implement ``_schub_ring(alphabet)`` and ``_check_basis_perm``.
    """

    Element = SchubmultBackedElement

    # unindexed schubmult symbols that live in the coefficient ring -> Sage variable name
    _named_symbols: ClassVar[dict[str, str]] = {}
    # base-ring variable name -> Sage variable name in expansions (``{'beta_0': 'beta'}``)
    _base_aliases: ClassVar[dict[str, str]] = {}

    def __init__(self, R, alphabets, prefix, name, raw=False, latex_prefix=None):
        self._alphabets = tuple(alphabets)
        self._scalars = R
        self._name = name
        self._raw = raw
        self._repr_option_bracket = False
        base = SymEngineRing(R) if raw else self._make_base_ring(R, self._alphabets)
        # filtered, not graded: S_u S_v = sum c^w_{uv} S_w with l(w) <= l(u) + l(v), the coefficients
        # carrying the missing degree (and q terms lower the length further)
        latex_kwargs = {} if latex_prefix is None else {"latex_prefix": latex_prefix}
        CombinatorialFreeModule.__init__(self, base, Permutations(), category=FilteredAlgebrasWithBasis(base), prefix=prefix, **latex_kwargs)

    @staticmethod
    def _make_base_ring(R, alphabets):
        return InfinitePolynomialRing(R, list(alphabets))

    def _repr_(self):
        return f"{self._name} over {self._scalars}" + (" with unexpanded coefficients" if self._raw else "")

    # ---- hooks -----------------------------------------------------------------------------

    def _schub_ring(self, alphabet=None):
        """The schubmult ring object computing this basis (with the given second alphabet, if any)."""
        raise NotImplementedError

    def _check_basis_perm(self, w):
        """Raise ``ValueError`` if ``w`` may not index a basis element (e.g. non-parabolic)."""

    def _basis_polynomial(self, w):
        """SymEngine polynomial of the basis element indexed by ``w`` (in schubmult's 1-indexed variables)."""
        return self._schub_ring()(to_schubmult_perm(w)).as_polynomial()

    # ---- conversions -----------------------------------------------------------------------

    def _scalar(self, q):
        B = self.base_ring()
        return B(q) if isinstance(q, int) else B(QQ(q.numerator) / QQ(q.denominator))

    def _variable(self, letter, i):
        if self._raw:
            return self.base_ring().variable(letter, i)
        return self.base_ring().gen(self._alphabets.index(letter))[i - 1]

    def _base_coefficient(self, c, source):
        """A coefficient of the backed ring ``source`` (raw or polynomial) as an element of this base ring."""
        B = self.base_ring()
        if isinstance(c, SymEngineExpression):
            return B(c) if self._raw else c.to_polynomial(B, self._named_base_elements())
        if self._raw and isinstance(c, Polynomial | MPolynomial | InfinitePolynomial | FractionFieldElement):
            from schubmult.symbolic import Symbol

            # base-ring variables standing for unindexed schubmult symbols (``beta``, ``beta_0`` -> β)
            named = {}
            for sym, name in source._named_symbols.items():
                named[name] = Symbol(sym)
                named.update({var: Symbol(sym) for var, alias in source._base_aliases.items() if alias == name})

            def convert(p):
                if isinstance(p, Polynomial):
                    p = PolynomialRing(p.base_ring(), 1, p.parent().variable_name())(p)
                return B(sage_polynomial_to_symengine(p, {}, named))

            if isinstance(c, FractionFieldElement):
                return convert(c.numerator()) / convert(c.denominator())
            return convert(c)
        return B(c)

    def _convert_dict(self, dct):
        """schubmult ``{Permutation: symengine coeff}`` -> element of ``self``."""
        perms = [to_sage_perm(w) for w in dct]
        B = self.base_ring()
        if self._raw:
            # the kernels cancel: most of the terms of a large product have coefficients that are zero
            # but not literally so (4187 terms vs 246 in a product of two S_8 classes), and nothing
            # downstream could tell -- the Schwartz-Zippel test is one shared pass over the trees
            exprs = list(dct.values())
            return self._from_dict({w: B(c) for w, c, keep in zip(perms, exprs, nonzero_mask(exprs)) if keep}, remove_zeros=False)
        coeffs = symengine_to_base_ring(dct.values(), B, self._named_base_elements())
        return self._from_dict(dict(zip(perms, coeffs)), remove_zeros=True)

    def _named_base_elements(self):
        """``{schubmult symbol name: element of the base ring}`` for the unindexed scalars (e.g. beta)."""
        return getattr(self, "_extra_sage_coeffs", {})

    def _to_schubmult(self, elem):
        """Convert an element to this parent's native ring without expanding its basis polynomials."""
        aliases = {}
        for sym, name in self._named_symbols.items():
            aliases[name] = sym
            aliases.update({var: sym for var, alias in self._base_aliases.items() if alias == name})
        shift = 0 if self._raw else 1
        ring = self._schub_ring()
        return ring.from_dict({to_schubmult_perm(w): coefficient_from_sage(c, shift=shift, aliases=aliases) for w, c in elem})

    def _classical_schubmult(self, elem):
        """Expand a native element in the classical Schubert basis."""
        return elem.as_classical()

    def _from_classical_schubmult(self, elem):
        """Convert a classical Schubert element back to this parent's basis."""
        poly = elem.as_polynomial()
        self._check_operator_polynomial(poly)
        return self._convert_dict(self._schub_ring().from_expr(poly))

    def _check_operator_polynomial(self, poly):
        """Check that an operator result belongs to this basis (overridden by parabolic rings)."""

    def _from_polynomial(self, p, all_x=False):
        from schubmult.symbolic import Symbol

        gensets = {X_LETTER: genset(X_LETTER), **{a: genset(a) for a in self._alphabets}}
        if all_x:  # key/atom polynomials: every variable is an x, whatever Sage calls it
            q = p.polynomial() if isinstance(p, InfinitePolynomial) else p
            gensets = {parse_sage_name(n)[0]: gensets[X_LETTER] for n in q.parent().variable_names()}
        named = {name: Symbol(sym) for sym, name in self._named_symbols.items()}
        return self._convert_dict(self._schub_ring().from_expr(sage_polynomial_to_symengine(p, gensets, named)))

    def from_symmetric_function(self, f, n):
        r"""
        Expand the symmetric function ``f`` in ``n`` variables `x_0, \ldots, x_{n-1}` in this basis.

        A Schur function `s_\lambda(x_0, \ldots, x_{n-1})` is the Schubert polynomial of the Grassmannian
        permutation with descent at `n` and shape `\lambda`; in the double ring the same polynomial
        expands with coefficients in the second alphabet.

        EXAMPLES::

            sage: from schubmult.sage import DoubleSchubertPolynomialRing
            sage: X = DoubleSchubertPolynomialRing(QQ); s = SymmetricFunctions(QQ).s()
            sage: X.from_symmetric_function(s[2, 1], 2)
            (y_1^2*y_0+y_1*y_0^2)*X_y[1] + (y_2*y_0+y_1*y_0+y_0^2)*X_y[1, 3, 2] + y_0*X_y[1, 4, 2, 3] + (y_2+y_1+y_0)*X_y[2, 3, 1] + X_y[2, 4, 1, 3]
            sage: SchubertPolynomialRing(QQ)(s[2, 1].expand(2, alphabet=['x0', 'x1']))
            X[2, 4, 1, 3]
            sage: X.from_symmetric_function(s[2, 1], 2).to_symmetric_function()
            s[2, 1]
        """
        return self._from_polynomial(f.expand(n, alphabet=[f"{X_LETTER}{i}" for i in range(n)]), all_x=True)

    def _from_other_alphabet(self, elem):
        """Expand an element of the same kind of ring with another second alphabet in this basis."""
        ring, other = self._schub_ring(), self._schub_ring(elem.parent()._alphabet)
        one = ring(to_schubmult_perm([]))
        result = self.zero()
        for w, c in elem:
            result += self._base_coefficient(c, elem.parent()) * self._convert_dict(one * other(to_schubmult_perm(w)))
        return result

    # ---- algebra structure -----------------------------------------------------------------

    @cached_method
    def one_basis(self):
        return self._indices([1])

    def degree_on_basis(self, w):
        return w.length()

    def product_on_basis(self, left, right):
        ring = self._schub_ring()
        return self._convert_dict(ring(to_schubmult_perm(left)) * ring(to_schubmult_perm(right)))

    def _element_constructor_(self, x):
        if isinstance(x, list | tuple):
            x = list(x)
            if x not in Permutations():
                raise ValueError(f"the input {x} is not a valid permutation")
            x = Permutation(x)
        if isinstance(x, Permutation):
            w = x.remove_extra_fixed_points()
            self._check_basis_perm(w)
            return self._from_dict({w: self.base_ring().one()})
        if isinstance(x, Polynomial):  # univariate: re-wrap as a one-variable multivariate polynomial
            x = PolynomialRing(x.base_ring(), 1, x.parent().variable_name())(x)
        if isinstance(x, FractionFieldElement):
            if not x.denominator().is_one():
                raise TypeError(f"{x} is not a polynomial")
            x = x.numerator()
        if isinstance(x, MPolynomial | InfinitePolynomial):
            return self._from_polynomial(x)
        if isinstance(x, OperatorPolynomial):  # key and atom polynomials
            return self._from_polynomial(x.expand(), all_x=True)
        parent = getattr(x, "parent", None)
        if parent is not None:
            parent = parent()
            if isinstance(parent, SymmetricFunctionAlgebra_generic):
                raise TypeError(f"a symmetric function needs a number of variables: use {self}.from_symmetric_function(f, n)")
            if isinstance(parent, SchubertPolynomialRing_xbasis) or _is_polynomial_algebra_basis(parent):
                return self._from_polynomial(x.expand())
            if isinstance(parent, SchubmultBackedRing):
                if self._same_kind(parent):
                    if parent._alphabet == self._alphabet:
                        return self._from_dict({w: self._base_coefficient(c, parent) for w, c in x}, remove_zeros=True)
                    return self._from_other_alphabet(x)
                return self._from_polynomial(x.expand())
        raise TypeError(f"do not know how to make an element of {self} from {x!r}")

    def _same_kind(self, other):
        """Same family of rings (so only the second alphabet and the coefficient representation may differ)."""
        return self._kind(other) is self._kind(self) and getattr(other, "_parabolic", None) == getattr(self, "_parabolic", None)

    @staticmethod
    def _kind(ring):
        """The class of ``ring`` without Sage's category refinement (which depends on the base ring)."""
        cls = type(ring)
        return cls.__bases__[0] if isinstance(cls, DynamicMetaclass) else cls

    def _coerces_polynomial_ring(self, S):
        """Whether conversion from a polynomial parent is total with the supported variable names."""
        if getattr(self, "_parabolic", None) is not None or not self._scalars.has_coerce_map_from(S.base_ring()):
            return False
        if isinstance(S, InfinitePolynomialRing_sparse):
            return self._raw or all(letter == X_LETTER or letter in self._alphabets for letter in S.variable_names())
        for name in S.variable_names():
            if name in self._named_symbols.values():
                continue
            parsed = parse_sage_name(name)
            if parsed is None:
                return False
            letter, _ = parsed
            if not self._raw and letter != X_LETTER and letter not in self._alphabets:
                return False
        return True

    def _get_action_(self, S, op, self_on_left):
        if op is operator.mul and isinstance(S, MPolynomialRing_base | PolynomialRing_general | InfinitePolynomialRing_sparse) and self._coerces_polynomial_ring(S):
            return _PolynomialMultiplicationAction(self, S, self_on_left, op)
        return super()._get_action_(S, op, self_on_left)

    def _coerce_map_from_(self, S):
        if isinstance(S, SchubertPolynomialRing_xbasis | OperatorPolynomialBasis) or _is_polynomial_algebra_basis(S):
            return self.base_ring().has_coerce_map_from(S.base_ring())
        if isinstance(S, MPolynomialRing_base | PolynomialRing_general | InfinitePolynomialRing_sparse):
            return self._coerces_polynomial_ring(S)
        if isinstance(S, SchubmultBackedRing):
            if getattr(S, "_parabolic", None) not in (None, getattr(self, "_parabolic", None)):
                return False
            return self.base_ring().has_coerce_map_from(S.base_ring())
        return super()._coerce_map_from_(S)

    def some_elements(self):
        perms = [w for w in ([2, 1], [3, 2, 1], [4, 2, 1, 3], [1, 3, 2], [2, 3, 1], [1, 2, 4, 3]) if self._is_basis_perm(Permutation(w))]
        out = [self.one()]
        if perms:
            out.append(self.one() + 2 * self(perms[0]))
        if len(perms) > 2:
            out.append(self(perms[2]) - self(perms[1]))
        return out

    def _is_basis_perm(self, w):
        try:
            self._check_basis_perm(w)
        except ValueError:
            return False
        return True
