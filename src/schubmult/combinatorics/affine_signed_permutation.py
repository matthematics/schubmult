"""Untwisted affine Weyl groups B/C/D, as ``t_translation * finite``.

Finite nodes are ``0, ..., rank-1`` in the package's signed-permutation convention:
node 0 negates the first entry in B/C, and exchanges and negates the first two in D.
The affine node is ``rank``. Translations are epsilon-coordinate vectors in the
coroot lattice (integer vectors in C, even-sum integer vectors in B/D).
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cached_property, lru_cache
from operator import index

from schubmult.combinatorics.signed_permutation import SignedPermutation

Vector = tuple[int, ...]
AffineRoot = tuple[Vector, int]


def _type_rank(typ: str, rank: int) -> tuple[str, int]:
    typ, rank = typ.upper(), index(rank)
    if typ not in ("B", "C", "D"):
        raise ValueError(f"expected type B, C or D, got {typ!r}")
    if rank < (3 if typ == "D" else 1):
        raise ValueError(f"invalid rank {rank} for type {typ}")
    return typ, rank


def _act(w: SignedPermutation, vector: Vector) -> Vector:
    result = [0] * len(vector)
    for j, c in zip((*w, *range(w.rank + 1, len(vector) + 1)), vector):
        result[abs(j) - 1] = c if j > 0 else -c
    return tuple(result)


def _dot(a: Vector, b: Vector) -> int:
    return sum(x * y for x, y in zip(a, b))


def _positive(root: Vector) -> bool:
    return next(c > 0 for c in reversed(root) if c)


@dataclass(frozen=True)
class _RootData:
    positive: tuple[Vector, ...]
    simple: tuple[AffineRoot, ...]
    reflections: tuple[SignedPermutation, ...]
    translations: tuple[Vector, ...]


@lru_cache(maxsize=32)
def _root_data(typ: str, rank: int) -> _RootData:
    zero = (0,) * rank

    def root(*terms: tuple[int, int]) -> Vector:
        result = [0] * rank
        for i, c in terms:
            result[i] += c
        return tuple(result)

    positive = []
    for j in range(rank):
        for i in range(j):
            positive.extend((root((j, 1), (i, -1)), root((j, 1), (i, 1))))
        if typ != "D":
            positive.append(root((j, 2 if typ == "C" else 1)))
    first = root((0, 1), (1, 1)) if typ == "D" else root((0, 2 if typ == "C" else 1))
    simple = [(first, 0)] + [(root((i, 1), (i - 1, -1)), 0) for i in range(1, rank)]
    reflections = [SignedPermutation([-2, -1]) if typ == "D" else SignedPermutation.simple(0)]
    reflections.extend(SignedPermutation.simple(i) for i in range(1, rank))
    if typ == "C" or rank == 1:
        theta = root((rank - 1, 2 if typ == "C" else 1))
        coroot = root((rank - 1, 1 if typ == "C" else 2))
        values = list(range(1, rank + 1))
        values[-1] *= -1
    else:
        theta = coroot = root((rank - 2, 1), (rank - 1, 1))
        values = [*range(1, rank - 1), -rank, -(rank - 1)]
    simple.append((tuple(-c for c in theta), 1))
    reflections.append(SignedPermutation(values))
    return _RootData(tuple(positive), tuple(simple), tuple(reflections), (*([zero] * rank), coroot))


@dataclass(frozen=True, init=False)
class AffineSignedPermutation:
    """An element ``t_lambda w`` of the affine Weyl group of a fixed type and rank.

    ``finite`` is a signed permutation, ``translation`` is ``lambda`` in epsilon
    coordinates. Unlike a stable signed permutation, type and rank are part of
    the element's identity. No SageMath dependency is needed.
    """

    typ: str
    rank: int
    finite: SignedPermutation
    translation: Vector

    def __init__(self, typ: str, rank: int, finite: SignedPermutation | Sequence[int] = (), translation: Sequence[int] = ()):
        typ, rank = _type_rank(typ, rank)
        finite = finite if isinstance(finite, SignedPermutation) else SignedPermutation(finite)
        translation = tuple(index(c) for c in translation) if len(translation) else (0,) * rank
        if finite.rank > rank:
            raise ValueError(f"{finite} is outside rank {rank}")
        if typ == "D" and finite.sign_changes % 2:
            raise ValueError("type D requires an even number of negative entries")
        if len(translation) != rank or (typ != "C" and sum(translation) % 2):
            raise ValueError(f"{translation} is not in the type {typ}{rank} coroot lattice")
        object.__setattr__(self, "typ", typ)
        object.__setattr__(self, "rank", rank)
        object.__setattr__(self, "finite", finite)
        object.__setattr__(self, "translation", translation)

    @cached_property
    def _roots(self) -> _RootData:
        return _root_data(self.typ, self.rank)

    @classmethod
    def simple(cls, typ: str, rank: int, i: int) -> AffineSignedPermutation:
        """Simple reflection at node ``i``; node ``rank`` is the affine node."""
        typ, rank = _type_rank(typ, rank)
        i = index(i)
        if not 0 <= i <= rank:
            raise ValueError(f"node {i} is outside 0..{rank}")
        roots = _root_data(typ, rank)
        return cls(typ, rank, roots.reflections[i], roots.translations[i])

    @classmethod
    def from_word(cls, typ: str, rank: int, word: Iterable[int]) -> AffineSignedPermutation:
        """Multiply the indicated simple reflections in order."""
        result = cls(typ, rank)
        for i in word:
            result = result.mul_simple(i)
        return result

    def __mul__(self, other: AffineSignedPermutation) -> AffineSignedPermutation:
        if not isinstance(other, AffineSignedPermutation):
            return NotImplemented
        if (self.typ, self.rank) != (other.typ, other.rank):
            raise ValueError("affine multiplication requires the same type and rank")
        shifted = _act(self.finite, other.translation)
        return type(self)(self.typ, self.rank, self.finite * other.finite, tuple(a + b for a, b in zip(self.translation, shifted)))

    def __invert__(self) -> AffineSignedPermutation:
        inverse = ~self.finite
        return type(self)(self.typ, self.rank, inverse, tuple(-c for c in _act(inverse, self.translation)))

    def mul_simple(self, i: int) -> AffineSignedPermutation:
        """Right multiply by the simple reflection at node ``i``."""
        return self * self.simple(self.typ, self.rank, i)

    def action(self, root: AffineRoot) -> AffineRoot:
        """Act on ``(beta, k)``, representing the real affine root ``beta + k*delta``."""
        beta, k = root
        if len(beta) != self.rank:
            raise ValueError("root vector must have the ambient rank")
        acted = _act(self.finite, beta)
        return acted, k - _dot(acted, self.translation)

    def has_descent(self, i: int) -> bool:
        """Whether right multiplication by node ``i`` decreases length."""
        i = index(i)
        if not 0 <= i <= self.rank:
            raise ValueError(f"node {i} is outside 0..{self.rank}")
        beta, k = self.action(self._roots.simple[i])
        return k < 0 or (k == 0 and not _positive(beta))

    @cached_property
    def length(self) -> int:
        if not any(self.translation):
            return self.finite.inv - (self.finite.sign_changes if self.typ == "D" else 0)
        inverse = ~self.finite
        return sum(abs(_dot(beta, self.translation) - (not _positive(_act(inverse, beta)))) for beta in self._roots.positive)

    def reduced_word(self) -> tuple[int, ...]:
        """A reduced word in the finite nodes and affine node ``rank``."""
        word = []
        current = self
        for _ in range(self.length):
            i = next(i for i in range(self.rank + 1) if current.has_descent(i))
            word.append(i)
            current = current.mul_simple(i)
        return tuple(reversed(word))

    @cached_property
    def is_grassmannian(self) -> bool:
        """Whether this is the minimal representative modulo the finite Weyl group on the right."""
        return self.is_minimal(range(self.rank))

    def is_minimal(self, nodes: Iterable[int]) -> bool:
        """Whether this is the minimal right-coset representative modulo the nodes."""
        return not any(self.has_descent(i) for i in nodes)

    def parabolic_reduce(self, nodes: Iterable[int]) -> AffineSignedPermutation:
        """Return the minimal right-coset representative modulo the nodes."""
        nodes = tuple(nodes)
        current = self
        while (i := next((i for i in nodes if current.has_descent(i)), None)) is not None:
            current = current.mul_simple(i)
        return current

    def to_grassmannian(self) -> AffineSignedPermutation:
        return self.parabolic_reduce(range(self.rank))

    @cached_property
    def right_translation(self) -> Vector:
        """``nu`` in the alternative factorization ``self = w t_nu``."""
        return _act(~self.finite, self.translation)

    def coroot_coordinates(self, translation: Sequence[int]) -> Vector:
        """Convert an epsilon-coordinate coroot to finite simple-coroot coordinates, nodes 0..rank-1."""
        vector = tuple(index(c) for c in translation)
        if len(vector) != self.rank or (self.typ != "C" and sum(vector) % 2):
            raise ValueError("translation is not in this coroot lattice")
        tails = [sum(vector[i:]) for i in range(self.rank)]
        if self.typ != "C":
            tails[0] //= 2
        if self.typ == "D":
            tails[1] = tails[0] - vector[0]
        return tuple(tails)

    def peterson_lift(self) -> tuple[AffineSignedPermutation, Vector]:
        """For a finite element, return ``(w t_lambda, lambda)`` with an antidominant coroot lift.

        Strict negativity is only needed at right descents of ``w``. Small lifts
        keep localization intervals substantially smaller than a regular shift.
        """
        if any(self.translation):
            raise ValueError("Peterson lifting requires a finite Weyl element")
        descents = frozenset(i for i in range(self.rank) if self.has_descent(i))
        shift = _peterson_shift(self.typ, self.rank, descents)
        lifted = self * shift
        if not lifted.is_grassmannian:
            raise ArithmeticError(f"invalid Peterson lift of {self}")
        return lifted, shift.translation


@lru_cache(maxsize=256)
def _peterson_shift(typ: str, rank: int, descents: frozenset[int]) -> AffineSignedPermutation:
    """The shift depends only on the descent set, not on the finite element."""
    candidates = []
    starts = (-1, 0, 1) if typ == "D" else (-int(0 in descents),)
    for first in starts:
        vector = [first]
        if typ == "D":
            vector.append(min(-first - int(0 in descents), first - int(1 in descents)))
        for i in range(len(vector), rank):
            vector.append(vector[-1] - int(i in descents))
        if typ != "C" and sum(vector) % 2:
            vector[-1] -= 1
        candidates.append(AffineSignedPermutation(typ, rank, translation=vector))
    return min(candidates, key=lambda t: t.length)
