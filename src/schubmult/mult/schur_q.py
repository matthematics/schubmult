"""Schur P- and Q-functions, the symmetric-function part of type B/C/D Schubert calculus.

``Gamma = Z[Q_1, Q_2, ...]`` has Z-basis ``Q_lambda`` over strict partitions ``lambda``, and
``Q_lambda = 2^{len(lambda)} P_lambda``. Both are generating functions of marked shifted tableaux
(Macdonald, *Symmetric Functions and Hall Polynomials*, III.8); for ``P_lambda`` the diagonal is
unmarked. Monomial coefficients are computed one variable at a time from the shapes a single
letter can fill. An element of ``Gamma`` is recovered from its coefficients on ``x^mu`` for strict
``mu`` by peeling leading terms in lexicographic order, since the leading monomial of
``P_lambda`` is ``x^lambda`` with coefficient 1.

Strict partitions are tuples of strictly decreasing positive integers, and elements of
``Gamma`` are dicts ``{lambda: coefficient}`` in the ``Q`` (or ``P``) basis.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from functools import cache
from itertools import product

from schubmult.symbolic import S

__all__ = [
    "p_evaluate",
    "p_monomial_coefficient",
    "p_product",
    "q_evaluate",
    "q_monomial_coefficient",
    "q_product",
    "strict_partitions",
    "to_q_basis",
]


@cache
def _strict_partitions(n: int, max_part: int) -> tuple[tuple[int, ...], ...]:
    if n == 0:
        return ((),)
    out = []
    for first in range(min(n, max_part), 0, -1):
        out.extend((first, *rest) for rest in _strict_partitions(n - first, first - 1))
    return tuple(out)


def strict_partitions(n: int) -> Iterator[tuple[int, ...]]:
    """Strict partitions of ``n`` in decreasing lexicographic order."""
    yield from _strict_partitions(n, n)


@cache
def _one_letter_fillings(lam: tuple[int, ...], nu: tuple[int, ...], unmarked_diagonal: bool) -> int:
    # Fillings of the shifted skew shape lam/nu by k' < k: rows read [k'] k k ... and columns
    # k' ... k' [k]. A box must be k unless it starts its row and k' unless it ends its column,
    # so a box doing neither kills the filling and a box doing both is free.
    boxes = {(i, j) for i, part in enumerate(lam) for j in range(i + (nu[i] if i < len(nu) else 0), i + part)}
    free = 0
    for i, j in boxes:
        starts_row = (i, j - 1) not in boxes
        ends_column = (i + 1, j) not in boxes
        if not starts_row and not ends_column:
            return 0
        if starts_row and ends_column and not (unmarked_diagonal and i == j):
            free += 1
    return 1 << free


@cache
def _strict_subpartitions(lam: tuple[int, ...], size: int) -> tuple[tuple[int, ...], ...]:
    if size == 0:
        return ((),)
    if not lam or size > sum(lam):
        return ()
    out = []
    for first in range(min(lam[0], size), 0, -1):
        for rest in _strict_subpartitions(lam[1:], size - first):
            if not rest or rest[0] < first:
                out.append((first, *rest))
    return tuple(out)


@cache
def p_monomial_coefficient(lam: tuple[int, ...], mu: tuple[int, ...]) -> int:
    """Coefficient of ``x_1^{mu_1} x_2^{mu_2} ...`` in ``P_lambda`` (``mu`` a weakly decreasing tuple)."""
    if sum(lam) != sum(mu) or len(lam) > len(mu):
        return 0
    if not mu:
        return 1
    last = mu[-1]
    return sum(
        _one_letter_fillings(lam, nu, True) * p_monomial_coefficient(nu, mu[:-1])
        for nu in _strict_subpartitions(lam, sum(lam) - last)
    )


def q_monomial_coefficient(lam: tuple[int, ...], mu: tuple[int, ...]) -> int:
    """Coefficient of ``x^mu`` in ``Q_lambda = 2^{len(lambda)} P_lambda``."""
    return p_monomial_coefficient(lam, mu) << len(lam)


def _monomial(alpha: Sequence[int]) -> tuple[int, ...]:
    return tuple(sorted((a for a in alpha if a), reverse=True))


def to_q_basis(monomial_coefficient: Callable[[tuple[int, ...]], int], degree: int, basis: str = "Q") -> dict[tuple[int, ...], int]:
    """Expand a homogeneous element of ``Gamma`` in the ``Q`` (or ``P``) basis.

    ``monomial_coefficient(mu)`` must return the coefficient of ``x^mu`` for strict partitions ``mu``
    of ``degree``. Raises ``ValueError`` if the coefficients are not those of an integral element.
    """
    lead_shift = basis == "Q"
    result: dict[tuple[int, ...], int] = {}
    for mu in strict_partitions(degree):
        c = monomial_coefficient(mu) - sum(coeff * p_monomial_coefficient(lam, mu) << (len(lam) if lead_shift else 0) for lam, coeff in result.items())
        if c:
            quotient, remainder = divmod(c, 1 << (len(mu) if lead_shift else 0))
            if remainder:
                raise ValueError(f"not an integral element of Gamma: coefficient {c} at {mu}")
            result[mu] = quotient
    return result


@cache
def q_product(lam: tuple[int, ...], mu: tuple[int, ...]) -> dict[tuple[int, ...], int]:
    """``Q_lambda Q_mu`` in the ``Q`` basis (shifted Littlewood–Richardson coefficients)."""
    if not lam:
        return {mu: 1}
    if not mu:
        return {lam: 1}
    if lam < mu:
        return q_product(mu, lam)
    size = sum(lam)

    def coefficient(nu):
        total = 0
        for alpha in product(*(range(min(part, size) + 1) for part in nu)):
            if sum(alpha) != size:
                continue
            a = q_monomial_coefficient(lam, _monomial(alpha))
            if a:
                total += a * q_monomial_coefficient(mu, _monomial([part - x for part, x in zip(nu, alpha)]))
        return total

    return to_q_basis(coefficient, size + sum(mu))


@cache
def p_product(lam: tuple[int, ...], mu: tuple[int, ...]) -> dict[tuple[int, ...], int]:
    """Shifted LR coefficients for ``P_lam P_mu``, using ``Q_lam = 2^len(lam) P_lam``."""
    denominator = 1 << (len(lam) + len(mu))
    return {nu: (c << len(nu)) // denominator for nu, c in q_product(lam, mu).items()}


def _evaluate(lam: tuple[int, ...], values: Sequence, unmarked_diagonal: bool) -> object:
    @cache
    def evaluate(shape, k):
        if not shape:
            return S.One
        if k == 0:
            return S.Zero
        total = S.Zero
        for size in range(sum(shape) + 1):
            for nu in _strict_subpartitions(shape, size):
                fillings = _one_letter_fillings(shape, nu, unmarked_diagonal)
                if fillings:
                    total += fillings * values[k - 1] ** (sum(shape) - size) * evaluate(nu, k - 1)
        return total

    return evaluate(tuple(lam), len(values))


def q_evaluate(lam: tuple[int, ...], values: Sequence) -> object:
    """``Q_lambda(values[0], ..., values[k-1])``, the specialization to finitely many variables."""
    return _evaluate(lam, values, False)


def p_evaluate(lam: tuple[int, ...], values: Sequence) -> object:
    """Finite-alphabet specialization of ``P_lambda`` (unmarked diagonal)."""
    return _evaluate(lam, values, True)
