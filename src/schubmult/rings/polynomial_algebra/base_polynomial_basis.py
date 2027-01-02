"""`PolynomialBasis`: the abstract interface a basis must implement to plug into `PolynomialAlgebra`.

A basis defines its key type (``is_key``/``as_key``/``zero_monom``), how to print a
key, and ``transition(other_basis)`` -- a function converting coefficient dicts
into another basis. Products, coproducts, expansion, and parsing from expressions
all have default implementations that route through the `MonomialBasis`.
"""

from abc import ABC, ABCMeta, abstractmethod
from collections import defaultdict
from functools import cached_property, lru_cache, wraps
from inspect import signature
from threading import RLock
from weakref import WeakValueDictionary

from schubmult.symbolic import S
from schubmult.utils.perm_utils import add_perm_dict

_BASIS_REGISTRY = WeakValueDictionary()
_BASIS_LOCK = RLock()


@lru_cache
def _intern_basis(cls, args, keywords):
    """Cache common call spellings without evicting the identity of a live basis."""
    bound = cls.__signature__.bind(*args, **dict(keywords))
    bound.apply_defaults()
    cls._normalize_parameters(bound.arguments)
    args, kwargs = bound.args, bound.kwargs
    key = cls, args, tuple(kwargs.items())

    # Concurrent misses can use different spellings. Most bases construct a monomial basis in turn.
    with _BASIS_LOCK:
        basis = _BASIS_REGISTRY.get(key)
        if basis is None:
            basis = type.__call__(cls, *args, **kwargs)
            _BASIS_REGISTRY[key] = basis
        return basis


class _BasisMeta(ABCMeta):
    def __init__(cls, name, bases, namespace, **kwargs):
        super().__init__(name, bases, namespace, **kwargs)
        init = signature(cls.__init__)
        cls.__signature__ = init.replace(parameters=list(init.parameters.values())[1:])

    def __call__(cls, *args, **kwargs):
        keywords = tuple(kwargs.items()) if kwargs else ()
        try:
            hash(args)
            if keywords:
                hash(keywords)
        except TypeError:
            # Mutable alphabets such as lists are usable but cannot be shared by value.
            return super().__call__(*args, **kwargs)
        return _intern_basis(cls, args, keywords)


def _cached_product(product):
    """Keep the cached coefficients private, including on the first call."""

    @wraps(product)
    def get_product(self, key1, key2, coeff=S.One):
        key = key1, key2, coeff
        cache = self._product_cache
        row = cache.get(key)
        if row is None:
            row = cache[key] = product(self, key1, key2, coeff)
        return row.copy()

    return get_product


class PolynomialBasis(ABC, metaclass=_BasisMeta):
    """Abstract base class for polynomial algebra bases.

    Subclasses define how keys are represented, how to transition between
    bases, and how to expand elements into explicit polynomials. Default
    implementations delegate through the :class:`MonomialBasis`.

    Equivalent constructions with hashable parameters share a basis and its
    caches, even across distinct polynomial algebras. Treat basis parameters
    as immutable. Returned coefficient dictionaries are safe to edit.
    """

    @classmethod
    def _normalize_parameters(cls, parameters):
        """Resolve aliases in the bound constructor arguments before lookup and initialization."""

    @cached_property
    def _product_cache(self):
        return {}

    @cached_property
    def _coproduct_cache(self):
        return {}

    @property
    def genset(self):
        """The generating set (variable alphabet)."""
        return self._genset

    @abstractmethod
    def is_key(self, x):
        """Return True if *x* is a valid key for this basis."""
        raise NotImplementedError

    @abstractmethod
    def as_key(self, x):
        """Normalize *x* into a canonical key for this basis."""
        raise NotImplementedError

    def attach_key(self, dct):
        """Normalize all keys in *dct* via :meth:`as_key`."""
        return {self.as_key(k): v for k, v in dct.items()}

    @property
    @abstractmethod
    def zero_monom(self):
        """The key of the multiplicative identity."""
        raise NotImplementedError

    @property
    def monomial_basis(self):
        """The `MonomialBasis` over the same generating set (the hub for default transitions)."""
        return self._monomial_basis

    @abstractmethod
    def transition(self, other_basis):
        """Return a function mapping dicts of this basis to dicts in *other_basis*."""
        raise NotImplementedError

    def from_expr(self, expr, length=None):
        """Parse a symbolic expression into this basis."""
        from .monomial_basis import MonomialBasis

        monomial_basis = MonomialBasis(genset=self.genset)
        monomial_dict = monomial_basis.from_expr(expr, length=length)
        if isinstance(self, MonomialBasis):
            return monomial_dict
        return monomial_basis.transition(self)(monomial_dict)

    @abstractmethod
    def printing_term(self, k):
        """Return the display symbol for key *k*."""
        raise NotImplementedError

    @staticmethod
    def compose_transition(tkeyfunc, output):
        """Apply a transition function to a dict of basis elements."""
        return tkeyfunc(output)

    @classmethod
    def change_tensor_basis(cls, tensor_elem, basis1, basis2):
        """Change the bases of both factors of a tensor element.

        Args:
            tensor_elem: An element of a tensor product ring.
            basis1: Target basis for the left factor.
            basis2: Target basis for the right factor.

        Returns:
            The tensor element re-expressed in the new bases.
        """
        from ..tensor_ring import TensorRing

        ring1 = tensor_elem.ring.rings[0]
        ring2 = tensor_elem.ring.rings[1]
        Tring2 = TensorRing(ring1.__class__(basis=basis1), ring2.__class__(basis=basis2))
        res = Tring2.zero
        for (key1, key2), v in tensor_elem.items():
            new_elem1 = ring1.from_dict({key1: S.One}).change_basis(basis1)
            new_elem2 = ring2.from_dict({key2: S.One}).change_basis(basis2)
            res += v * Tring2.ext_multiply(new_elem1, new_elem2)
        return res

    def expand(self, dct):
        """Expand a basis dict into an explicit polynomial expression."""
        return self.monomial_basis.expand(self.transition(self.monomial_basis)(dct))

    def coproduct(self, key):
        """Compute the coproduct of *key* by delegating through the monomial basis."""
        from ...utils._mul_utils import _tensor_product_of_dicts_first

        monom_version = self.transition(self.monomial_basis)({key: S.One})
        ret_dict = {}
        for k, v in monom_version.items():
            this_coproduct = {k0: v0 * v for k0, v0 in self.monomial_basis.coproduct(k).items()}
            for (mk1, mk2), v2 in this_coproduct.items():
                ret_dict = add_perm_dict(
                    ret_dict,
                    _tensor_product_of_dicts_first(self.monomial_basis.transition(self)({mk1: v2}), self.monomial_basis.transition(self)({mk2: S.One})),
                )
        return ret_dict

    def product(self, key1, key2, coeff=S.One):
        """Multiply two keys by transitioning to the monomial basis and back."""
        monomial = self.monomial_basis
        to_monomial = self.transition(monomial)
        left = to_monomial({key1: coeff})
        right = to_monomial({key2: S.One})

        # Some inverse transitions pad every key to the longest key in the batch.
        by_length = defaultdict(dict)
        for j, v in right.items():
            for i, u in left.items():
                for key, value in monomial.product(i, j, v * u).items():
                    batch = by_length[len(key)]
                    batch[key] = batch.get(key, 0) + value
                    if batch[key] == 0:
                        del batch[key]

        from_monomial = monomial.transition(self)
        ret = {}
        for batch in by_length.values():
            if batch:
                ret = add_perm_dict(ret, from_monomial(batch))
        return ret

    def __init__(self, genset, *args, **kwargs):  # noqa: ARG002
        self._genset = genset

    @classmethod
    def dual_basis(cls):
        """Return the dual free algebra basis class."""


class _SchubertRingBasis(PolynomialBasis):
    """A basis defined by a Schubert-family ring, supplied directly or via its alphabet."""

    @staticmethod
    def _default_ring(genset):
        from ..schubert.schubert_ring import SingleSchubertRing, Sx

        return Sx if genset is None or genset is Sx.genset else SingleSchubertRing(genset)

    @classmethod
    def _resolve_ring(cls, genset, ring):
        if ring is not None:
            return ring
        if hasattr(genset, "from_dict") and hasattr(genset, "genset"):
            return genset
        return cls._default_ring(genset)

    @classmethod
    def _normalize_parameters(cls, parameters):
        if "genset" in parameters and "ring" in parameters:
            ring = cls._resolve_ring(parameters["genset"], parameters["ring"])
            parameters.update(genset=ring.genset, ring=ring)

    def __init__(self, genset=None, ring=None):
        from .monomial_basis import MonomialBasis

        self.ring = self._resolve_ring(genset, ring)
        super().__init__(self.ring.genset)
        self._monomial_basis = MonomialBasis(self.genset)
