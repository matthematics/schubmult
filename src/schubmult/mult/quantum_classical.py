"""Sage-free, non-equivariant quantum products for flags of types B/C/D.

Peterson's isomorphism (Lam--Shimozono, arXiv:0705.1386) turns a product into
affine Grassmannian homology. Billey's subword localization formula and a
triangular solve express homology classes in the fixed-point basis, where
Pontryagin multiplication adds translations. For a divisor factor, the quantum
Chevalley formula gives the product directly from finite positive roots.

Only coefficients of homological degree zero are retained. They are constants,
so evaluating the torus at the regular point epsilon_i = i is exact, not random
interpolation. Intermediate coefficients use rational arithmetic. This reference
algorithm is intended for small ranks; its Bruhat intervals can grow rapidly.
"""

from __future__ import annotations

from collections.abc import Mapping
from fractions import Fraction
from functools import lru_cache

from schubmult.combinatorics.affine_signed_permutation import AffineSignedPermutation, Vector, _dot
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.mult._classical_parabolic import maximal_isotropic_product, parabolic_nodes, peterson_woodward
from schubmult.symbolic import S
from schubmult.symbolic.poly.variables import GeneratingSet, GeneratingSet_base

__all__ = ["quantum_classical_structure_constants", "schubmult_classical_q"]


def _normalize_q_var(q_var):
    if q_var is None:
        return GeneratingSet("q")
    if isinstance(q_var, str):
        return GeneratingSet(q_var)
    if not isinstance(q_var, GeneratingSet_base):
        raise TypeError("q_var must be a generating set or its label")
    return q_var


class _PetersonLocalization:
    def __init__(self, typ: str, rank: int):
        self.identity = AffineSignedPermutation(typ, rank)
        self.simple = tuple(AffineSignedPermutation.simple(typ, rank, i) for i in range(rank + 1))

    @lru_cache(maxsize=4096)
    def _grassmannian_ascent(self, i: int, v: AffineSignedPermutation) -> AffineSignedPermutation | None:
        """Return s_i v only if it is a longer minimal representative, assuming v is minimal."""
        beta, k = self.identity._roots.simple[i]
        # The delta coefficient of v^{-1}(alpha_i) is k + <beta, translation>.
        # Negative means a descent; zero means s_i v stays in the same finite
        # right coset. Only a strictly positive level gives a Grassmannian ascent.
        if k + _dot(beta, v.translation) <= 0:
            return None
        return self.simple[i] * v

    @lru_cache(maxsize=256)
    def row(self, y: AffineSignedPermutation) -> dict[AffineSignedPermutation, int]:
        """Billey localizations for Grassmannian indices only (including vanishing evaluations)."""
        prefix = self.identity
        letters = []
        for i in y.reduced_word():
            beta, _ = prefix.action(y._roots.simple[i])
            letters.append((i, sum((j + 1) * c for j, c in enumerate(beta))))
            prefix = prefix * self.simple[i]
        row = {self.identity: 1}
        # Every reduced suffix of a minimal right coset representative is minimal.
        # Reading the weighted subwords backwards avoids building the full interval.
        for i, weight in reversed(letters):
            for v, c in tuple(row.items()):
                sv = self._grassmannian_ascent(i, v)
                if sv is not None:
                    row[sv] = row.get(sv, 0) + weight * c
        return row

    @lru_cache(maxsize=128)
    def fixed_points(self, u: AffineSignedPermutation) -> dict[Vector, Fraction]:
        grassmannians = sorted(self.row(u), key=lambda v: v.length, reverse=True)
        residual = {u: Fraction(1)}
        result = {}
        for y in grassmannians:
            row = self.row(y)
            coefficient = residual.get(y, Fraction(0)) / row[y]
            if coefficient == 0:
                continue
            result[y.translation] = coefficient
            for v, c in row.items():
                if v != y:
                    residual[v] = residual.get(v, Fraction(0)) - c * coefficient
        return result

    def product(self, u: AffineSignedPermutation, v: AffineSignedPermutation) -> dict[AffineSignedPermutation, Fraction]:
        fixed = {}
        for left, a in self.fixed_points(u).items():
            for right, b in self.fixed_points(v).items():
                translation = tuple(x + y for x, y in zip(left, right))
                fixed[translation] = fixed.get(translation, Fraction(0)) + a * b
        degree = u.length + v.length
        result = {}
        for translation, coefficient in fixed.items():
            if coefficient == 0:
                continue
            z = AffineSignedPermutation(u.typ, u.rank, translation=translation).to_grassmannian()
            if z.length < degree:
                continue
            for x, value in self.row(z).items():
                if x.length == degree:
                    result[x] = result.get(x, Fraction(0)) + coefficient * value
        return {x: c for x, c in result.items() if c != 0}


@lru_cache(maxsize=8)
def _localization(typ: str, rank: int) -> _PetersonLocalization:
    """Reuse affine localization rows and homology expansions across products."""
    return _PetersonLocalization(typ, rank)


@lru_cache(maxsize=32)
def _chevalley_roots(typ: str, rank: int) -> tuple[tuple[SignedPermutation, Vector], ...]:
    """Finite positive-root reflections paired with their degrees in simple coroots."""
    identity = AffineSignedPermutation(typ, rank)
    roots = []
    for beta in identity._roots.positive:
        norm = _dot(beta, beta)
        degree = identity.coroot_coordinates(tuple(2 * c // norm for c in beta))
        window = list(range(1, rank + 1))
        i, *other = (k for k, c in enumerate(beta) if c)
        if other:  # e_j - e_i swaps the positions; e_j + e_i also negates both.
            (j,) = other
            sign = -beta[i] * beta[j]
            window[i], window[j] = sign * (j + 1), sign * (i + 1)
        else:
            window[i] = -(i + 1)
        roots.append((SignedPermutation(window), degree))
    return tuple(roots)


def _quantum_chevalley(node: int, w: AffineSignedPermutation) -> tuple[tuple[SignedPermutation, Vector, int], ...]:
    """Quantum Chevalley in G/B: the weight pairing is the node's simple-coroot coefficient."""
    zero = (0,) * w.rank
    result = []
    for reflection, degree in _chevalley_roots(w.typ, w.rank):
        coeff = degree[node]
        if not coeff:
            continue
        ws = w.finite * reflection
        delta = AffineSignedPermutation(w.typ, w.rank, ws).length - w.length
        if delta == 1:
            result.append((ws, zero, coeff))
        elif delta == 1 - 2 * sum(degree):
            result.append((ws, degree, coeff))
    return tuple(result)


def _peterson_structure_constants(u: AffineSignedPermutation, v: AffineSignedPermutation) -> tuple[tuple[SignedPermutation, Vector, int], ...]:
    """Full-flag product by affine localization, also valid for divisor factors."""
    left, lam = u.peterson_lift()
    right, mu = v.peterson_lift()
    result = []
    for x, c in _localization(u.typ, u.rank).product(left, right).items():
        difference = tuple(n - a - b for n, a, b in zip(x.right_translation, lam, mu))
        degrees = x.coroot_coordinates(difference)
        finite = AffineSignedPermutation(u.typ, u.rank, x.finite)
        if c.denominator != 1 or c < 0 or any(d < 0 for d in degrees) or u.length + v.length != finite.length + 2 * sum(degrees):
            raise ArithmeticError(f"invalid quantum structure constant for {u.finite} * {v.finite}: {(x.finite, degrees, c)}")
        result.append((x.finite, degrees, int(c)))
    return tuple(result)


@lru_cache(maxsize=256)
def _structure_constants(u: AffineSignedPermutation, v: AffineSignedPermutation) -> tuple[tuple[SignedPermutation, Vector, int], ...]:
    if not u.length:
        return ((v.finite, (0,) * u.rank, 1),)
    if not v.length:
        return ((u.finite, (0,) * u.rank, 1),)
    if u.length == 1:
        return _quantum_chevalley(u._roots.reflections.index(u.finite), v)
    if v.length == 1:
        return _quantum_chevalley(v._roots.reflections.index(v.finite), u)
    return _peterson_structure_constants(u, v)


def quantum_classical_structure_constants(u, v, rank: int, typ: str = "C", *, parabolic=()) -> dict[tuple[SignedPermutation, Vector], int]:
    """Return ``{(w, d): c}`` for ``sigma_u * sigma_v = sum c q^d sigma_w`` in ``QH*(G/P)``.

    Inputs use signed one-line notation in finite rank ``rank``. The exponent
    tuple ``d`` is ordered by the package's finite nodes ``0, ..., rank-1`` outside ``parabolic``;
    entry ``i`` is the exponent of ``q[i+1]`` in :func:`schubmult_classical_q`.
    In D the fork nodes 0 and 1 are ``[-2, -1]`` and ``[2, 1]``.
    """
    u, v = AffineSignedPermutation(typ, rank, u), AffineSignedPermutation(typ, rank, v)
    if tuple(u.finite) > tuple(v.finite):
        u, v = v, u
    nodes = parabolic_nodes(rank, parabolic)
    if nodes:
        if not u.is_minimal(nodes) or not v.is_minimal(nodes):
            raise ValueError(f"indices must be minimal modulo the parabolic nodes {nodes}")
        if not u.length or not v.length:
            return {(v.finite if not u.length else u.finite, (0,) * (rank - len(nodes))): 1}
        if len(nodes) == rank - 1 and (0 not in nodes or (u.typ == "D" and 1 not in nodes)):
            return maximal_isotropic_product(u, v, nodes)
        return peterson_woodward(_structure_constants(u, v), u.typ, rank, nodes)
    return {(w, d): c for w, d, c in _structure_constants(u, v)}


def schubmult_classical_q(perm_dict: Mapping, v, rank: int, typ: str = "C", q_var=None, *, parabolic=()) -> dict[SignedPermutation, object]:
    """Multiply a coefficient dict by one Schubert class in finite-rank B/C/D quantum cohomology."""
    right = AffineSignedPermutation(typ, rank, v)
    nodes = parabolic_nodes(rank, parabolic)
    if not right.is_minimal(nodes):
        raise ValueError(f"index must be minimal modulo the parabolic nodes {nodes}")
    q_var = _normalize_q_var(q_var)
    result = {}
    for u, cu in perm_dict.items():
        for (w, degrees), c in quantum_classical_structure_constants(u, right.finite, rank, typ, parabolic=nodes).items():
            term = cu * c
            for i, d in enumerate(degrees, 1):
                if d:
                    term *= q_var[i] ** d
            result[w] = result.get(w, S.Zero) + term
    return {w: c for w, c in result.items() if c != 0}
