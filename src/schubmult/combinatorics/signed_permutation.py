"""Signed permutations: the hyperoctahedral group ``W_infinity`` of types B and C.

A `SignedPermutation` ``w`` is a bijection of ``{..., -2, -1, 1, 2, ...}`` with
``w(-i) = -w(i)`` that fixes all but finitely many ``i``. It is written in one-line
notation ``(w(1), ..., w(n))``, e.g. ``SignedPermutation([-2, 1])``. The simple
reflections are ``s_0``, which negates the first entry, and ``s_i = (i, i+1)(-i, -(i+1))``
for ``i >= 1``; ``w * s_i`` acts on positions and ``s_i * w`` on values.

The class subclasses `Permutation`. It stores the ordinary permutation ``pi`` obtained by
relabelling ``i -> 2i - 1`` and ``-i -> 2i``, so ``s_0 = (1 2)`` and
``s_i = (2i-1, 2i+1)(2i, 2i+2)``. This relabelling is the identity on fixed points past the
window, so ``W_n`` sits inside ``W_{n+1}`` without re-encoding: ``[-1]`` and ``[-1, 2]`` are
the same object, as for `Permutation`. Composition and inversion are those of ``pi``.

The group-theoretic methods (length, descents, Bruhat order, printing, iteration) are
overridden with their type B meanings. Type A combinatorics that is not overridden here
(Lehmer codes, theta, patterns) acts on the encoded permutation `encoded`.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterable, Iterator, Sequence
from functools import cached_property

from .permutation import Permutation

__all__ = ["SignedPermutation"]


def _enc(i: int) -> int:
    return 2 * i - 1 if i > 0 else -2 * i


def _dec(k: int) -> int:
    return (k + 1) // 2 if k % 2 else -(k // 2)


def _encode(oneline: Sequence[int]) -> tuple[int, ...]:
    pi = [0] * (2 * len(oneline))
    for j, v in enumerate(oneline, 1):
        pi[2 * j - 2] = _enc(v)
        pi[2 * j - 1] = _enc(-v)
    return tuple(pi)


class SignedPermutation(Permutation):
    """A signed permutation, i.e. an element of the type B/C Weyl group ``W_infinity``.

    ``w[i]`` is the 0-indexed one-line entry ``w(i + 1)`` and ``w(i)`` is 1-indexed, accepting
    negative ``i`` (``w(-i) = -w(i)``); both extend by fixed points past the window. ``len(w)``
    is the rank, the largest ``i`` with ``w(i) != i``. A signed permutation never equals a plain
    `Permutation`; use `from_permutation` to embed ``S_infinity``.
    """

    def __new__(cls, oneline: Iterable[int] = ()) -> SignedPermutation:
        values = tuple(int(v) for v in oneline)
        if sorted(abs(v) for v in values) != list(range(1, len(values) + 1)):
            raise ValueError(f"{values} is not the one-line notation of a signed permutation")
        return cls._from_encoded(_encode(values))

    @classmethod
    def _from_encoded(cls, pi: Iterable[int]) -> SignedPermutation:
        return Permutation.__xnew_cached__(cls, tuple(pi))  # type: ignore[return-value]

    def __reduce__(self):
        return (self.__class__, (tuple(self),))

    @cached_property
    def _signed(self) -> tuple[int, ...]:
        pi = self._perm
        return tuple(_dec(pi[2 * j]) for j in range(len(pi) // 2))

    @property
    def encoded(self) -> Permutation:
        """The ordinary permutation ``pi`` with ``pi(enc(i)) = enc(w(i))``, ``enc(i) = 2i - 1``, ``enc(-i) = 2i``."""
        return Permutation(self._perm)

    @property
    def rank(self) -> int:
        """The smallest ``n`` with ``self`` in ``W_n``."""
        return len(self._perm) // 2

    @classmethod
    def from_permutation(cls, perm: Permutation | Sequence[int]) -> SignedPermutation:
        """The image of an ordinary permutation under ``S_infinity`` inside ``W_infinity``."""
        return cls(list(perm))

    def to_permutation(self) -> Permutation:
        """The ordinary permutation equal to ``self``; raises if ``self`` has a negative entry."""
        if not self.is_unsigned:
            raise ValueError(f"{self} has negative entries")
        return Permutation(self._signed)

    @property
    def is_unsigned(self) -> bool:
        """Whether ``self`` lies in ``S_infinity`` (no negative entries)."""
        return all(v > 0 for v in self._signed)

    @cached_property
    def sign_changes(self) -> int:
        """The number of negative entries, which is the number of ``s_0`` in any reduced word."""
        return sum(1 for v in self._signed if v < 0)

    def __iter__(self) -> Iterator[int]:
        yield from self._signed

    def __len__(self) -> int:
        return self.rank

    def __getitem__(self, i):
        if isinstance(i, slice):
            start = 0 if i.start is None else i.start
            stop = self.rank if i.stop is None else i.stop
            return [self[ii] for ii in range(start, stop, 1 if i.step is None else i.step)]
        if i < 0:
            return self._signed[i]
        if i < len(self._signed):
            return self._signed[i]
        return i + 1

    def __call__(self, *tup):
        """``w(i)`` for a nonzero integer ``i`` (``w(-i) = -w(i)``); several arguments or a sequence give a tuple."""
        if len(tup) == 1 and isinstance(tup[0], list | tuple):
            return tuple(self(i) for i in tup[0])
        if len(tup) != 1:
            return tuple(self(i) for i in tup)
        i = tup[0]
        if i == 0:
            raise ValueError("signed permutations are defined on nonzero integers")
        return self[i - 1] if i > 0 else -self[-i - 1]

    def __mul__(self, other):
        if not isinstance(other, SignedPermutation):
            if isinstance(other, Permutation):
                other = SignedPermutation.from_permutation(other)
            else:
                return NotImplemented
        a, b = self._perm, other._perm
        la = len(a)
        if len(b) < la:
            b = b + tuple(range(len(b) + 1, la + 1))
        return self._from_encoded([a[j - 1] if j <= la else j for j in b])

    def __rmul__(self, other):
        if isinstance(other, Permutation) and not isinstance(other, SignedPermutation):
            return SignedPermutation.from_permutation(other) * self
        return NotImplemented

    def __invert__(self) -> SignedPermutation:
        new_arr = [0] * len(self._perm)
        for i, v in enumerate(self._perm, 1):
            new_arr[v - 1] = i
        return self._from_encoded(new_arr)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, SignedPermutation):
            return self._perm == other._perm
        if isinstance(other, list | tuple):
            return self._signed == tuple(other)
        return False

    def __hash__(self) -> int:
        return self._hash_code

    def swap(self, i: int, j: int) -> SignedPermutation:
        """``self`` times the reflection exchanging 0-indexed positions ``i`` and ``j`` (and their negatives)."""
        values = list(self._signed) + list(range(self.rank + 1, max(i, j) + 2))
        values[i], values[j] = values[j], values[i]
        return SignedPermutation(values)

    def mul_simple(self, i: int, left: bool = False) -> SignedPermutation:
        """``self * s_i``, or ``s_i * self`` if ``left``; ``s_0`` is the sign change of 1."""
        if left:
            return SignedPermutation.simple(i) * self
        values = list(self._signed) + list(range(self.rank + 1, i + 2))
        if i == 0:
            values[0] = -values[0]
        else:
            values[i - 1], values[i] = values[i], values[i - 1]
        return SignedPermutation(values)

    @classmethod
    def simple(cls, i: int) -> SignedPermutation:
        """The simple reflection ``s_i`` (``i >= 0``)."""
        if i == 0:
            return cls([-1])
        return cls([*range(1, i), i + 1, i])

    @classmethod
    def ref_product(cls, *args: int) -> SignedPermutation:
        """The product ``s_{a_1} s_{a_2} ...`` of the simple reflections in ``args``, applied left to right."""
        p = cls([])
        for a in args:
            p = p.mul_simple(a)
        return p

    @classmethod
    def w0(cls, n: int) -> SignedPermutation:
        """The longest element ``(-1, -2, ..., -n)`` of ``W_n``."""
        return cls([-i for i in range(1, n + 1)])

    @classmethod
    def all_permutations(cls, n: int) -> list[SignedPermutation]:
        """All ``2^n n!`` elements of ``W_n``."""
        return [
            cls([s * v for s, v in zip(signs, perm)])
            for perm in itertools.permutations(range(1, n + 1))
            for signs in itertools.product((1, -1), repeat=n)
        ]

    @classmethod
    def grassmannian(cls, strict_partition: Sequence[int]) -> SignedPermutation:
        """The Grassmannian element ``w_lambda``: increasing one-line notation with negative entries ``-lambda_i``."""
        lam = sorted((int(p) for p in strict_partition if p), reverse=True)
        if len(set(lam)) != len(lam):
            raise ValueError(f"{strict_partition} is not a strict partition")
        n = lam[0] if lam else 0
        return cls([-p for p in lam] + [i for i in range(1, n + 1) if i not in lam])

    @classmethod
    def type_d_grassmannian(cls, strict_partition: Sequence[int]) -> SignedPermutation:
        """Type D Grassmannian permutation for a strict partition in Billey--Haiman coordinates."""
        parts = [int(p) + 1 for p in strict_partition if p]
        parts.extend([1] * (len(parts) % 2))
        return cls.grassmannian(parts)

    def grassmannian_decomposition(self) -> tuple[tuple[int, ...], Permutation]:
        """``(lambda, b)`` with ``self = w_lambda * b`` length-additively and ``b`` in ``S_infinity``."""
        ordered = sorted(self._signed)
        lam = tuple(-v for v in ordered if v < 0)
        position = {v: i for i, v in enumerate(ordered, 1)}
        return lam, Permutation([position[v] for v in self._signed])

    @cached_property
    def inv(self) -> int:
        """Type B length: ``inv(w(1), ..., w(n)) - sum of the negative entries``."""
        w = self._signed
        n = len(w)
        return sum(1 for i in range(n) for j in range(i + 1, n) if w[i] > w[j]) - sum(v for v in w if v < 0)

    def has_descent(self, i: int, left: bool = False) -> bool:
        """Whether ``l(w s_i) < l(w)`` (or ``l(s_i w) < l(w)`` if ``left``)."""
        w = self if not left else ~self
        if i == 0:
            return w[0] < 0
        return w[i - 1] > w[i]

    def descents(self, zero_indexed: bool = True) -> set[int]:  # noqa: ARG002
        """Right descents as Coxeter indices ``{i >= 0 : l(w s_i) < l(w)}``, where ``0`` labels ``s_0``.

        The ``zero_indexed`` flag of `Permutation.descents` does not apply, since ``s_0`` is a generator here.
        """
        return {i for i in range(self.rank) if self.has_descent(i)}

    def left_descents(self) -> set[int]:
        """Coxeter indices ``i`` with ``l(s_i w) < l(w)``."""
        return (~self).descents()

    def reduced_word(self) -> tuple[int, ...]:
        """A reduced word ``(a_1, ..., a_l)`` with ``self = s_{a_1} ... s_{a_l}``."""
        word: list[int] = []
        w = self
        while w.inv:
            i = min(w.descents())
            word.append(i)
            w = w.mul_simple(i)
        return tuple(reversed(word))

    def _mirrored(self, n: int) -> Permutation:
        # the classical embedding into permutations of -n..-1, 1..n, relabelled 1..2n
        def m(i):
            return n + i + 1 if i < 0 else n + i

        return Permutation([m(self(i)) for i in [*range(-n, 0), *range(1, n + 1)]])

    def bruhat_leq(perm, perm2: Permutation) -> bool:
        """Bruhat order of type B, which is induced from type A on ``-n..n`` (Björner–Brenti, Cor. 8.1.9)."""
        if not isinstance(perm2, SignedPermutation):
            perm2 = SignedPermutation.from_permutation(perm2)
        if perm.inv >= perm2.inv:
            return perm == perm2
        n = max(perm.rank, perm2.rank)
        return Permutation.bruhat_leq(perm._mirrored(n), perm2._mirrored(n))

    def __str__(self):
        if len(self._signed) == 1:
            return f"({self._signed[0]},)"
        return f"({', '.join(map(str, self._signed))})"

    def __repr__(self):
        return self.__str__()

    def _sympystr(self, printer=None):  # noqa: ARG002
        return self.__str__()

    def _pretty(self, printer=None):
        return printer._print_Tuple(tuple(self))

    def _latex(self, printer):  # noqa: ARG002
        return "".join(f"\\bar{{{-v}}}" if v < 0 else str(v) for v in self._signed) if self._signed else "e"
