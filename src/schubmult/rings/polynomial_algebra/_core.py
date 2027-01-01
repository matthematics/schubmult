"""`PolynomialAlgebra`: the polynomial ring ``Z[x_1, x_2, ...]`` with a pluggable basis.

The ring itself is basis-agnostic; a `PolynomialBasis` instance supplies the key
type, the product rule, the coproduct, and the transitions to/from the monomial
basis. Elements of rings with different bases are interconverted via
``change_basis``. ``PA`` is the standard monomial-basis instance in ``x``; the
pre-built instances for other bases (``Schub``, ``Key``, ``FSlide``, ...) live in
the package ``__init__``.
"""

from functools import cached_property

import schubmult.abc as abc
from schubmult.symbolic import (
    EXRAW,
    CoercionFailed,
    S,
    sstr,
    sympify,
)
from schubmult.utils.logging import get_logger

from ..base_ring import BaseRing, BaseRingElement
from ..schubert.base_schubert_ring import BaseSchubertElement
from .polynomial_basis import MonomialBasis, PolynomialBasis

# from .polynomial_basis import EXBasis

logger = get_logger(__name__)


# keys are tuples of nonnegative integers
class PolynomialAlgebraElement(BaseRingElement):
    """Element of a polynomial algebra, stored as a dict mapping basis keys to coefficients.

    Keys are exponent tuples (in the monomial basis) or basis-specific keys
    depending on the parent ring's basis. Supports arithmetic, basis changes,
    and duality pairing with free algebra elements.
    """

    def as_coefficients_dict(self):
        """Return a dict mapping printing terms to sympified coefficients."""
        return {self.ring.printing_term(k, self.ring): sympify(v) for k, v in self.items()}

    # def expand(self, deep=True, *args, **kwargs):
    #     return self.change_basis(EXBasis())

    def branch(self, index):
        """Split the variables at ``index``: ``x_1..x_index`` on the left tensor factor, the rest on the
        right, returned in the tensor square of this ring's basis.
        """
        monom = self.change_basis(MonomialBasis)
        monom_result = (monom.ring@monom.ring).zero
        for k, v in monom.items():
            if len(k) >= index:
                key_left = k[:index]
                key_right = k[index:]
                monom_result += v * monom.ring(key_left) @ monom.ring(key_right)
            # else:
            #     monom_result += v * monom.ring(k) @ monom.ring.one
        return PolynomialBasis.change_tensor_basis(monom_result, self.ring._basis, self.ring._basis)

    @property
    def free_symbols(self):
        return set()

    def change_basis(self, other_basis: type):
        """Convert this element to another polynomial basis.

        Args:
            other_basis: A basis class, basis instance, or callable returning a basis.

        Returns:
            A new PolynomialAlgebraElement in the target basis's ring.
        """
        if isinstance(other_basis, type):
            basis_obj = other_basis(self.ring.genset)
        elif hasattr(other_basis, "transition") and hasattr(other_basis, "is_key"):
            basis_obj = other_basis
        else:
            basis_obj = other_basis(self.ring.genset)
        new_ring = PolynomialAlgebra(basis=basis_obj)
        source = self.ring._basis
        tfunc = source.transition(basis_obj)
        if tfunc is None:
            raise TypeError(f"No transition from {type(source).__name__} to {type(basis_obj).__name__}")
        return new_ring.from_dict(tfunc(self))

    def __eq__(self, other):
        if isinstance(other, PolynomialAlgebraElement):
            if other.ring == self.ring:
                diff = self - other
                return all(v == S.Zero for v in diff.values())
        return False

    def expand(self):
        """Expand this element into an explicit polynomial expression."""
        return self.ring._basis.expand(self)

    def apply_dual_element(self, dual_elem):
        """Pair this polynomial element with a dual free algebra element.

        Converts *self* to the monomial basis and *dual_elem* to the word
        basis, then sums products of matching coefficients.

        Args:
            dual_elem: A FreeAlgebraElement to pair with.

        Returns:
            The scalar pairing value.
        """
        from ..free_algebra.word_basis import WordBasis
        from .monomial_basis import MonomialBasis

        word_elem = dual_elem.change_basis(WordBasis)
        monom_elem = self.change_basis(MonomialBasis(self.ring.genset))

        result = S.Zero

        for k, v in monom_elem.items():
            for k2, v2 in word_elem.items():
                if k == k2:
                    result += v * v2
        return result

    def __str__(self):
        return sstr(self)


class PolynomialAlgebra(BaseRing):
    """Polynomial algebra ring with a configurable basis.

    The algebra operates on :class:`PolynomialAlgebraElement` instances whose
    keys are determined by the chosen basis. Supports multiplication, basis
    changes, coproducts, and conversion from symbolic expressions.

    Args:
        basis: A basis instance (e.g. ``MonomialBasis(x)``).
        domain: Coefficient domain (default ``EXRAW``).
    """
    _sage_module = "polynomial_algebra"

    def __str__(self):
        return self.__class__.__name__

    def __hash__(self):
        return hash((self.domain, "whatabong"))

    def __eq__(self, other):
        return type(self) is type(other) and self.domain == other.domain and self._basis == other._basis

    def __init__(self, basis, domain=None):
        """Initialize a PolynomialAlgebra with the given basis and coefficient domain."""
        super().__init__(domain=domain)
        if domain is None:
            self.domain = EXRAW
            self.dom = self.domain

        self._basis = basis
        self.zero_monom = self._basis.zero_monom
        self.dtype = type("PolynomialAlgebraElement", (PolynomialAlgebraElement,), {"ring": self})

    @property
    def genset(self):
        """The basis's generating set."""
        return self._basis.genset

    @cached_property
    def _tensor_square(self):
        return self @ self

    @cached_property
    def _coproduct_cache(self):
        # A third-party basis need only implement coproduct(), not the shared cache.
        return self._basis._coproduct_cache if isinstance(self._basis, PolynomialBasis) else {}

    def coproduct_on_basis(self, key):
        """Return a fresh coproduct element in this parent's tensor square."""
        row = self._coproduct_cache.get(key)
        if row is None:
            result = self._tensor_square.from_dict(self._basis.coproduct(key))
            self._coproduct_cache[key] = dict(result)
            return result
        result = self._tensor_square.zero
        result.update(row)
        return result

    def _coerce_add(self, other):
        if not isinstance(other.ring, PolynomialAlgebra):
            raise TypeError("Polynomial sums and differences require polynomial algebra elements")
        if other.ring._basis is self._basis:
            return other
        if other.ring.genset != self.genset:
            raise TypeError("Polynomial sums and differences require the same primary alphabet")
        return other.change_basis(self._basis)

    def add(self, elem, other):
        return super().add(elem, self._coerce_add(other))

    def sub(self, elem, other):
        return super().sub(elem, self._coerce_add(other))

    def mul(self, elem, other):
        """Multiply two elements via the basis product rule."""
        if not isinstance(other, PolynomialAlgebraElement):
            return super().mul(elem, other)
        # The same key can represent different polynomials in the two bases.
        if other.ring._basis is not self._basis and other.ring.genset == self.genset:
            other = other.change_basis(self._basis)
        ret = self.zero
        for k0, v0 in elem.items():
            for k, v in other.items():
                for key, coeff in self._basis.product(k0, k, v * v0).items():
                    total = ret.get(key, 0) + coeff
                    if total == S.Zero:
                        ret.pop(key, None)
                    else:
                        ret[key] = total
        return ret

    def to_domain(self):
        return self

    def new(self, *x):
        """Create a new element from the given key or expression."""
        if len(x) == 1:
            if isinstance(x[0], int):
                return self.from_dict({x: S.One})
            if self._basis.is_key(x[0]):
                return self.from_dict({self._basis.as_key(x[0]): S.One})
            return self.from_expr(x[0])
        if self._basis.is_key(x):
            return self.from_dict({self._basis.as_key(x): S.One})
        return self.from_expr(x)

    def from_expr(self, x, length=None):
        """Create an element from a symbolic expression.

        Parses *x* into monomials, then transitions to this ring's basis.

        Args:
            x: A symbolic polynomial expression.
            length: Optional fixed number of variables.

        Returns:
            A PolynomialAlgebraElement in this ring.
        """
        from .monomial_basis import MonomialBasis

        monomial_basis = MonomialBasis(genset=self.genset)
        monomial_dict = monomial_basis.from_expr(x, length=length)

        if isinstance(self._basis, MonomialBasis):
            return self.from_dict(monomial_dict)

        return self.from_dict(monomial_basis.transition(self._basis)(monomial_dict))

    def printing_term(self, k):
        """Return the display symbol for basis key *k*."""
        return self._basis.printing_term(k)

    def _coerce_mul(self, other):
        if isinstance(other, PolynomialAlgebraElement) and other.ring == self:
            return other
        return False

    def from_dict(self, element):
        """Construct an element from a dict of ``{key: coefficient}`` pairs."""
        elem = self.dtype()
        elem.update(element)
        return elem

    def domain_new(self, element, orig_domain=None):  # noqa: ARG002
        """Coerce a raw value into the coefficient domain."""
        if isinstance(element, PolynomialAlgebraElement) or isinstance(element, BaseSchubertElement):
            raise CoercionFailed("Not a domain element")
        return sympify(element)


PA = PolynomialAlgebra(MonomialBasis(abc.x))
