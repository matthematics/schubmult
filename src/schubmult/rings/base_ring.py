"""Shared machinery for every ring in `schubmult.rings`.

`BaseRingElement` is a ``dict`` mapping basis keys (permutations, RC graphs, tuples,
...) to coefficients, wired into sympy's printing and arithmetic protocols so that
elements can be added, multiplied, and displayed. `BaseRing` provides the
corresponding ring-level operations (``add``/``sub``/``mul``, coercion via
``domain_new``, construction via ``from_dict``/``from_expr``) and declares the hooks
concrete rings must implement (``new``, ``printing_term``, ``mul_expr``, ...).
A ring's element type is created dynamically as ``self.dtype`` with ``ring`` bound.
"""

from importlib import import_module
from importlib.util import find_spec

from schubmult.symbolic import EXRAW, CoercionFailed, CompositeDomain, DefaultPrinting, DomainElement, Ring, S, expand, sympify, sympify_sympy, sympy_Add, sympy_Mul
from schubmult.utils.perm_utils import add_perm_dict


class BaseRingElement(DomainElement, DefaultPrinting, dict):
    """A ring element: ``{basis_key: coefficient}`` with sympy-compatible arithmetic and printing."""

    ring: "BaseRing"
    _op_priority = 1e200
    precedence = 40

    __sympy__ = True

    def __reduce__(self):
        return (self.__class__, self.items())

    @property
    def is_zero(self):
        """Whether every coefficient is exactly zero."""
        return all(v == S.Zero for v in self.values())

    def parent(self):
        """The ring this element belongs to (sympy domain protocol)."""
        return self.ring

    def to_sage(self, **options):
        """Convert to the corresponding Sage element, if this ring implements the conversion."""
        if not hasattr(self, "ring"):
            raise NotImplementedError("No Sage conversion is defined for an element without a parent")
        return self.ring.to_sage(self, **options)

    def has_free(self, *args):
        """Whether any of the given symbols appears in ``free_symbols``."""
        return any(s in args for s in self.free_symbols)

    def apply_to_keys(self, func):
        """Map each basis key through ``func`` (dropping keys where it returns ``None``), keeping coefficients."""
        new_elem = self.ring.zero
        for k, v in self.items():
            new_k = func(k)
            if new_k is None:
                continue
            new_elem += v * self.ring(new_k)
        return new_elem

    def eval(self, *args):
        pass

    def simplify(self):
        """Return a copy in the same ring, simplifying coefficients that support ``simplify()``."""
        return self.ring.from_dict({key: value.simplify() if hasattr(value, "simplify") else value for key, value in self.items()})


    def _sympystr(self, printer):
        if len(self.keys()) == 0:
            return printer._print(S.Zero)
        if printer.order in ("old", "none"):
            return printer._print_Add(sympy_Add(*self.as_ordered_terms()), order="lex")
        return printer._print_Add(sympy_Add(*self.as_ordered_terms()))

    def _pretty(self, printer):
        if len(self.keys()) == 0:
            return printer._print(S.Zero)
        if printer.order in ("old", "none"):
            return printer._print_Add(self, order="lex")
        return printer._print_Add(sympy_Add(*self.as_ordered_terms()))

    def _latex(self, printer):
        if len(self.keys()) == 0:
            return printer._print(S.Zero)
        if printer.order in ("old", "none"):
            return printer._print_Add(self, order="lex")
        return printer._print_Add(sympy_Add(*self.as_ordered_terms()))

    def as_terms(self):
        """Terms ``coeff * basis_symbol`` in dict order (sympy printing hook)."""
        if len(self.keys()) == 0:
            return [sympify_sympy(S.Zero)]
        return [((self[k]) if k == self.ring.zero_monom else sympy_Mul(sympify_sympy(self[k]), self.ring.printing_term(k))) for k in self.keys()]

    def as_ordered_terms(self, *_, **__):
        """Terms sorted by basis key (sympy printing hook)."""
        if len(self.keys()) == 0:
            return [sympify(S.Zero)]
        try:
            return [((self[k]) if k == self.ring.zero_monom else sympy_Mul(sympify_sympy(self[k]), self.ring.printing_term(k))) for k in sorted(self.keys())]
        except Exception as e:
            print([self[k] for k in sorted(self.keys())])
            raise e

    def __add__(self, other):
        if isinstance(other, BaseRingElement):
            _check_strict_parent(self.ring, other.ring, "Addition and subtraction", ValueError)
            return self.ring.add(self, other)
        try:
            other = self.ring.domain_new(other)
            other = self.ring.from_dict({self.ring.zero_monom: other})
            return self.ring.add(self, other)
        except CoercionFailed:
            pass
        try:
            new_other = self.ring(other)
            return self.__add__(new_other)
        except CoercionFailed:
            return other.__radd__(self)

    def __radd__(self, other):
        try:
            other = self.ring.domain_new(other)
            other = self.ring.from_dict({self.ring.zero_monom: other})
            return self.ring.add(other, self)
        except CoercionFailed:
            pass
        try:
            new_other = self.ring(other)
            return new_other.__add__(self)
        except CoercionFailed:
            return NotImplemented

    def __sub__(self, other):
        if isinstance(other, BaseRingElement):
            _check_strict_parent(self.ring, other.ring, "Addition and subtraction", ValueError)
            return self.ring.sub(self, other)
        try:
            other = self.ring.domain_new(other)
            other = self.ring.from_dict({self.ring.zero_monom: other})
            return self.ring.sub(self, other)
        except CoercionFailed:
            pass
        try:
            new_other = self.ring(other)
            return self.__sub__(new_other)
        except CoercionFailed:
            return other.__rsub__(self)

    def __rsub__(self, other):
        try:
            other = self.ring.domain_new(other)
            other = self.ring.from_dict({self.ring.zero_monom: other})
            return self.ring.sub(other, self)
        except CoercionFailed:
            return NotImplemented

    def __neg__(self):
        return self.ring.neg(self)

    def __pow__(self, val):
        try:
            exponent = int(val)
        except (TypeError, ValueError, OverflowError):
            return NotImplemented
        if val != exponent:
            return NotImplemented
        if exponent == 0:
            return self.ring.one
        if exponent < 0:
            return NotImplemented
        if exponent == 1:
            return self
        result = None
        base = self
        while exponent:
            if exponent & 1:
                result = base if result is None else result * base
            exponent >>= 1
            if exponent:
                base = base * base
        return result

    def __mul__(self, other):
        if isinstance(other, BaseRingElement):
            _check_strict_parent(self.ring, other.ring, "Multiplication", TypeError)
        return self.ring.mul(self, other)

    def __rmul__(self, other):
        try:
            return self.ring.rmul(self, other)
        except CoercionFailed:
            return NotImplemented

    def __truediv__(self, other):
        """Divide by a nonzero coefficient scalar, retaining this ring and basis.

        Integer and rational divisors preserve exact arithmetic. Ring elements and
        expressions outside the coefficient domain are not supported as divisors.
        """
        try:
            scalar = self.ring.domain_new(other)
        except CoercionFailed:
            raise TypeError("Division requires a scalar coefficient") from None
        # SymEngine's is_zero is only defined for numbers, including floating zero.
        if scalar == 0 or (getattr(scalar, "is_Number", False) and scalar.is_zero):
            raise ZeroDivisionError("division by zero")
        reciprocal = S.One / scalar
        return self.ring.from_dict({key: value * reciprocal for key, value in self.items()})

    def coproduct(self):
        """Coproduct into the tensor square ring, via ``ring.coproduct_on_basis``."""
        result = (self.ring@self.ring).zero
        for k, v in self.items():
            result += v * self.ring.coproduct_on_basis(k)
        return result

    def as_coefficients_dict(self):
        """``{basis_symbol: coeff}`` mapping display symbols to coefficients."""
        return {self.ring.printing_term(k, self.ring): sympify(v) for k, v in self.items()}

    def _eval_expand_basic(self, *args, **kwargs):  # noqa: ARG002
        return self.as_polynomial()

    def expand(self, deep=True, *args, **kwargs):  # noqa: ARG002
        """With ``deep=True`` expand to an explicit polynomial (``as_polynomial``); with ``deep=False`` only
        expand each coefficient, keeping the basis.
        """
        if not deep:
            return self.ring.from_dict({k: expand(v, **kwargs) for k, v in self.items()})
        return sympify(expand(self.as_polynomial()))

    def as_expr(self):
        """Sum of the ``as_terms()`` as a sympy ``Add``."""
        return sympy_Add(*self.as_terms())

    def as_polynomial(self):
        """Hook: expand this element to an explicit polynomial expression."""

    def strip_zeros(self, exact=False, trials=2, seed=1):
        """Drop basis elements whose coefficient is zero.

        With ``exact=False`` only coefficients that are literally ``0`` are dropped (free). With
        ``exact=True`` coefficients that are zero *as polynomials* are dropped too, detected by evaluating
        them at ``trials`` random integer points in exact arithmetic (never by expanding them): the kernels
        leave coefficients as products of factors, and in large products a sizeable fraction of those
        cancel to zero without looking like it. The test is probabilistic in the sense that a nonzero
        polynomial could vanish at every sample point; with the default parameters that probability is
        negligible. Costs well under one product's worth of time even for thousands of terms.
        """
        if not exact:
            return self.ring.from_dict({k: v for k, v in self.items() if v != S.Zero})
        from schubmult.symbolic.functions import vanish_at_random_points

        keys = list(self.keys())
        zero = vanish_at_random_points([self[k] for k in keys], trials=trials, seed=seed)
        return self.ring.from_dict({k: self[k] for k, z in zip(keys, zero) if not z})

    __hash__ = None

    def __eq__(self, other):
        return type(self) is type(other) and self.ring == other.ring and dict.__eq__(self, other)

    def __ne__(self, other):
        return not self == other

    def almosteq(self, other):
        """Equality up to coefficient expansion."""
        if isinstance(other, BaseRingElement):
            elem1 = self
            elem2 = other
            test_elem = elem1 - elem2
            if all(expand(v) == 0 for v in test_elem.values()):
                return True
            return False
        return False

    def __matmul__(self, other):
        """Tensor product ``self (x) other`` in the `TensorRing` of the two rings."""
        return (self.ring @ other.ring).ext_multiply(self, other)


def _check_strict_parent(left, right, operation, error_type):
    if (getattr(left, "strict_parent_arithmetic", False) or getattr(right, "strict_parent_arithmetic", False)) and left != right:
        raise error_type(f"{operation} requires identical rings")


_RING_REGISTRY = {}


class _RingMeta(type):
    """Metaclass that returns the canonical instance of rings with ``_interned`` set."""

    def __call__(cls, *args, **kwargs):
        ring = super().__call__(*args, **kwargs)
        if not ring._interned:
            return ring
        return _RING_REGISTRY.setdefault((cls, ring._ring_key()), ring)


class BaseRing(Ring, CompositeDomain, metaclass=_RingMeta):
    """Abstract base ring over a sympy coefficient domain (default ``EXRAW``); see the module docstring.

    Equality and hashing compare the ring type and ``_ring_key()``, a hashable tuple of the
    parameters that determine the ring (``()`` by default). A ring with ``_interned`` true
    is canonical: constructing an equal ring returns the existing object. Only set it when
    equal keys mean interchangeable rings; rings built from other rings should require the
    factors to be interned too. A subclass that overrides ``__init__`` must define or
    restate an inherited non-default ``_ring_key``, and a keyed ring must not define
    ``__eq__`` or ``__hash__``.
    """

    _sage_module: str | None = None
    _interned = False

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if cls._ring_key is BaseRing._ring_key:
            return
        if "__eq__" in vars(cls) or "__hash__" in vars(cls):
            raise TypeError(f"{cls.__name__} defines _ring_key and must not override __eq__ or __hash__")
        if "__init__" in vars(cls) and "_ring_key" not in vars(cls):
            raise TypeError(f"{cls.__name__} overrides __init__ and must define or restate _ring_key")

    def _ring_key(self):
        """Hashable tuple of the parameters that determine this ring, beyond its type."""
        return ()

    def _sage_bridge(self):
        if self._sage_module is None:
            raise NotImplementedError(f"No Sage conversion is implemented for {type(self).__name__}")
        if find_spec("sage") is None:
            raise ImportError("Sage conversion requires SageMath")
        return import_module(f"schubmult.sage.{self._sage_module}")

    def to_sage(self, elem=None, **options):
        """Return the corresponding Sage parent, or convert ``elem`` of this ring to Sage.

        Rings without a Sage counterpart raise ``NotImplementedError``. Supported rings load
        Sage only on request; the Sage parent may extend its scalars to represent coefficients.
        """
        bridge = self._sage_bridge()
        if elem is not None and (not isinstance(elem, BaseRingElement) or elem.ring != self):
            raise TypeError(f"Expected an element of {self}")
        return bridge.to_sage(self, elem, **options)

    def from_sage(self, elem, **options):
        """Read a Sage element in a compatible basis into this ring, if implemented."""
        return self._sage_bridge().from_sage(self, elem, **options)

    def __str__(self):
        return self.__class__.__name__

    def __matmul__(self, other):
        """The `TensorRing` ``self (x) other``."""
        from .tensor_ring import TensorRing

        return TensorRing(self, other)

    def __eq__(self, other):
        return self is other or (type(self) is type(other) and self._ring_key() == other._ring_key())

    def __hash__(self):
        return hash((type(self), self._ring_key()))

    def to_sympy(self, elem):
        """Convert an element to a sympy expression (``as_expr``)."""
        return elem.as_expr()

    def __init__(self, domain=None):
        """Args:
            domain: Coefficient domain; defaults to sympy's ``EXRAW`` (arbitrary expressions).
        """
        if domain:
            self.domain = domain
        else:
            self.domain = EXRAW
        self.dom = self.domain
        self.zero_monom = ()

    def add(self, elem, other):
        """Coefficient-wise sum, dropping zeros."""
        res = self.from_dict(add_perm_dict(elem, other))
        return self.from_dict({k: v for k, v in res.items() if v != S.Zero})

    def sub(self, elem, other):
        """Coefficient-wise difference, dropping zeros."""
        res = self.from_dict(add_perm_dict(elem, {k: -v for k, v in other.items()}))
        return self.from_dict({k: v for k, v in res.items() if v != S.Zero})

    def neg(self, elem):
        """Negate every coefficient."""
        return self.from_dict({k: -v for k, v in elem.items()})

    def rmul(self, elem, other):
        """Right-multiply by a scalar (via ``domain_new``), falling back to ``mul_expr``."""
        try:
            other = self.domain_new(other)
            return self.from_dict({k: v * other for k, v in elem.items()})
        except CoercionFailed:
            return self.mul_expr(elem, other)

    def mul(self, elem, other):
        """Multiply by a scalar (via ``domain_new``), falling back to ``mul_expr``."""
        try:
            other = self.domain_new(other)
            return self.from_dict({k: other * v for k, v in elem.items()})
        except CoercionFailed:
            return self.mul_expr(elem, other)

    def to_domain(self):
        return self

    def from_sympy(self, expr):
        """Alias for ``from_expr`` (sympy domain protocol)."""
        return self.from_expr(expr)

    def new(self, x):
        """Hook: build an element from ``x``."""

    def printing_term(self, k):
        """Hook: the sympy symbol displayed for basis key ``k``."""

    def coproduct_on_basis(self, k):
        """Hook: coproduct of basis key ``k`` in the tensor square ring."""

    def _coerce_mul(self, other):  # noqa: ARG002
        """Hook: coerce ``other`` for multiplication, or ``None``."""
        return

    @property
    def one(self):
        """The multiplicative identity: coefficient 1 on ``zero_monom``."""
        return self.from_dict({self.zero_monom: S.One})

    def is_elem_mul_type(self, elem):
        """Hook: whether ``elem`` should use the ``elem_mul`` fast path."""

    def elem_mul(self, ring_elem, elem):
        """Hook: elementary-symmetric fast-path multiplication."""

    def _coerce_add(self, other):  # noqa: ARG002
        """Hook: coerce ``other`` for addition, or ``None``."""
        return

    def from_dict(self, element):
        """Build an element from ``{key: coeff}``, coercing each coefficient via ``domain_new`` and dropping zeros."""
        zero = self.domain.zero
        poly = self.zero.__class__({k: sympify(v) for k, v in element.items() if v != zero})
        poly.ring = self
        return poly

    def from_dict_unchecked(self, element):
        """from_dict for coefficients already known to lie in the domain (drops structural zeros only)."""
        zero = self.domain.zero
        poly = self.zero.__class__({k: v for k, v in element.items() if v != zero})
        poly.ring = self
        return poly

    @property
    def zero(self):
        """The empty element."""
        return self.dtype()

    def domain_new(self, element, orig_domain=None):  # noqa: ARG002
        """Coerce ``element`` into the coefficient domain (``sympify``), refusing ring/domain elements."""
        try:
            if isinstance(element, BaseRingElement) or isinstance(element, DomainElement):
                raise CoercionFailed("Not a domain element")
            return sympify(element)
        except Exception:
            raise CoercionFailed(f"Could not coerce type {type(element)} to {self.__class__.__name__}")

    def from_expr(self, x):
        """Build an element from an expression by multiplying the identity by it."""
        return self.mul_expr(self.one, x)

    def mul_expr(self, elem, x):
        """Hook: multiply ``elem`` by a symbolic expression ``x``."""


