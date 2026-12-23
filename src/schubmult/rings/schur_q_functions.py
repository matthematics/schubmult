"""`SchurQFunctionRing`: Schur ``Q``- or ``P``-functions with symbolic coefficients, without Sage.

``Gamma`` has bases ``Q_lambda`` and ``P_lambda = 2^{-len(lambda)} Q_lambda`` indexed by strict
partitions ``lambda``. These functions are not algebraically independent (``Q_1^2 = 2 Q_2``), so they
are basis keys rather than polynomial variables. Products use the shifted Littlewood--Richardson
coefficients of `schubmult.mult.schur_q`. Coefficients may be any symbolic expressions, for example
polynomials in the alphabets of the type B/C/D Schubert rings, whose ``expand()`` returns elements
of this ring. ``specialize`` evaluates the Schur functions at finitely many values.
"""

from functools import cache
from itertools import pairwise

from schubmult.mult.schur_q import p_evaluate, p_product, q_evaluate, q_product
from schubmult.symbolic import Add, S, expand

from .base_ring import BaseRing, BaseRingElement
from .printing import SchurQFunctionTerm

__all__ = ["SchurQFunctionElement", "SchurQFunctionRing", "schur_q_function_ring"]


def _strict_partition(parts):
    parts = tuple(int(part) for part in parts)
    if any(part <= 0 for part in parts) or any(a <= b for a, b in pairwise(parts)):
        raise ValueError(f"{parts} is not a strict partition")
    return parts


class SchurQFunctionElement(BaseRingElement):
    """A dict ``{strict partition: coefficient}`` in the ``Q`` or ``P`` basis."""

    def expand(self, deep=True, *args, **kwargs):  # noqa: ARG002
        """Expand each coefficient and drop vanishing terms; the Schur functions remain basis elements."""
        return self.ring.from_dict({k: c for k, c in ((k, expand(v, **kwargs)) for k, v in self.items()) if c != S.Zero})

    def as_polynomial(self):
        return self

    def specialize(self, values):
        """``sum c_lambda F_lambda(values)``, substituting the finite sequence ``values`` for the variables of ``F``."""
        evaluate = q_evaluate if self.ring.basis == "Q" else p_evaluate
        values = tuple(values)
        return Add(*[c * evaluate(lam, values) for lam, c in self.items()])


class SchurQFunctionRing(BaseRing):
    """Schur ``Q``-functions (``basis="Q"``) or ``P``-functions (``basis="P"``) over symbolic coefficients.

    ``ring[2, 1]`` or ``ring((2, 1))`` is ``F_(2,1)``; other arguments are coefficients. The ``Q`` and
    ``P`` rings are separate parents, so their elements cannot be added or multiplied together.
    """

    strict_parent_arithmetic = True
    _sage_module = "_classical"

    def __init__(self, basis="Q", domain=None):
        if basis not in ("Q", "P"):
            raise ValueError(f"basis must be 'Q' or 'P', not {basis!r}")
        super().__init__(domain)
        self.basis = basis
        self.zero_monom = ()
        self.dtype = type("SchurQFunctionElement", (SchurQFunctionElement,), {"ring": self})

    def __eq__(self, other):
        return type(self) is type(other) and self.basis == other.basis

    def __hash__(self):
        return hash((type(self), self.basis))

    def __str__(self):
        return f"Schur {self.basis}-functions"

    def __repr__(self):
        return f"SchurQFunctionRing({self.basis!r})"

    def __call__(self, value):
        return self.new(value)

    def __getitem__(self, parts):
        return self.new(parts if isinstance(parts, tuple | list) else (parts,))

    def new(self, value):
        """A strict partition (tuple or list) gives its basis element; anything else is a coefficient."""
        if isinstance(value, tuple | list):
            return self.from_dict({_strict_partition(value): S.One})
        if isinstance(value, BaseRingElement):
            if value.ring == self:
                return value
            raise ValueError(f"Cannot convert an element of {value.ring} to {self}")
        return self.from_dict({(): self.domain_new(value)})

    def from_expr(self, x):
        return self.new(x)

    def mul(self, elem, other):
        if not isinstance(other, BaseRingElement):
            return BaseRing.mul(self, elem, other)
        if other.ring != self:
            raise TypeError(f"Cannot multiply elements of {self} and {other.ring}")
        product = q_product if self.basis == "Q" else p_product
        result = {}
        for lam, c in elem.items():
            for mu, d in other.items():
                cd = c * d
                for nu, k in product(lam, mu).items():
                    result[nu] = result.get(nu, S.Zero) + k * cd
        return self.from_dict(result)

    def mul_expr(self, elem, x):  # noqa: ARG002
        raise TypeError(f"Cannot multiply an element of {self} by {x!r}")

    def printing_term(self, k, _ring=None):
        return SchurQFunctionTerm(k, self.basis)


@cache
def schur_q_function_ring(basis="Q"):
    """The shared `SchurQFunctionRing` for ``basis``."""
    return SchurQFunctionRing(basis)
