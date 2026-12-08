"""Sage-free, non-equivariant quantum products for flags of types B/C/D.

Peterson's isomorphism (Lam--Shimozono, arXiv:0705.1386) turns a product into
affine Grassmannian homology. Billey's subword localization formula and a
triangular solve express homology classes in the fixed-point basis, where
Pontryagin multiplication adds translations. No Chevalley formula is used.

Only coefficients of homological degree zero are retained. They are constants,
so evaluating the torus at the regular point epsilon_i = i is exact, not random
interpolation. Intermediate coefficients use rational arithmetic. This reference
algorithm is intended for small ranks; its Bruhat intervals can grow rapidly.
"""

from __future__ import annotations

from collections.abc import Mapping
from fractions import Fraction
from functools import lru_cache

from schubmult.combinatorics.affine_signed_permutation import AffineSignedPermutation, Vector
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

    @lru_cache(maxsize=256)
    def row(self, y: AffineSignedPermutation) -> dict[AffineSignedPermutation, int]:
        """Billey localizations for Grassmannian indices only (including vanishing evaluations)."""
        prefix = self.identity
        letters = []
        for i in y.reduced_word():
            beta, _ = prefix.action(y._roots.simple[i])
            letters.append((AffineSignedPermutation.simple(y.typ, y.rank, i), sum((j + 1) * c for j, c in enumerate(beta))))
            prefix = prefix.mul_simple(i)
        row = {self.identity: 1}
        # Every reduced suffix of a minimal right coset representative is minimal.
        # Reading the weighted subwords backwards avoids building the full interval.
        for s, weight in reversed(letters):
            for v, c in tuple(row.items()):
                sv = s * v
                if sv.is_grassmannian and sv.length > v.length:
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


@lru_cache(maxsize=256)
def _structure_constants(u: AffineSignedPermutation, v: AffineSignedPermutation) -> tuple[tuple[SignedPermutation, Vector, int], ...]:
    if not u.length:
        return ((v.finite, (0,) * u.rank, 1),)
    if not v.length:
        return ((u.finite, (0,) * u.rank, 1),)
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
