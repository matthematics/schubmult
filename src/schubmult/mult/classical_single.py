"""Single type B/C/D Schubert multiplication from Pieri vehicles.

The mixed expansion ``C_v = sum_{lambda, b} c_{lambda b} Q_lambda S_b(x)`` of `classical_double` (``Q_lambda`` in
the auxiliary alphabet, ``S_b`` the type A Schubert polynomial in the ring variables) gives

    C_u C_v = sum_lambda Q_lambda * sum_b c_{lambda b} (C_u S_b(x)).

``C_u S_b(x)`` is computed with the v-path recursion of `schubmult_py`, which writes ``S_b`` through the
elementary symmetric polynomials ``e_p(x_1, ..., x_k)``, and ``Q_lambda`` is applied as the Pfaffian in the
rows ``Q_p``. Both reduce to the vehicles ``theta^{(k)}_p = [t^p] Q(t) prod_{i <= k} (1 + x_i t)``, where
``Q(t) = sum_p Q_p t^p``. With ``A_k(v) = {-v(i) : i > k}``, ``theta^{(k)}_p C_v`` is the sum of ``C_w`` over
chains of Bruhat covers ``v = v_0 < v_1 < ... < v_p = w`` with incoming letters
``b_j in A_k(v_j) - A_k(v_{j-1})`` and ``b_1 < ... < b_p``. ``Q_p = theta^{(0)}_p``, and ``Q(t) Q(-t) = 1`` gives
``e_p(x_1, ..., x_k) = sum_j (-1)^j Q_j theta^{(k)}_{p-j}``.

The decomposition is signed, so the products are not manifestly positive, but all arithmetic is integer
Pieri arithmetic in the stable group: a cover changing ``A_k(v)`` moves no position past
``max(rank(v), k) + 1``, so no truncation rank is needed. Type B uses ``B_w = 2^{-s(w)} C_w``.

Type D expands ``D_v = sum c_{lambda b} P_lambda S_b(x)`` in Schur ``P``-functions and applies
``P_lambda = 2^{-l(lambda)} Q_lambda`` by the same Pfaffian, dividing exactly. There is no incoming-letter rule
in type D, so the vehicles come from the Chevalley formula over type D covers,

    x_a D_w = sum_{w < w t_ij} ([a = i] - [a = j]) D_{w t_ij} - sum_{w < w r_ij} [a in {i, j}] D_{w r_ij},

where ``t_ij`` exchanges the entries in positions ``i < j`` and ``r_ij`` replaces them by ``(-w(j), -w(i))``.
A cover involving position ``a`` moves no position past ``max(rank(w), a) + 1``, and iterating gives
``e_p(x_1, ..., x_k)``. The rows are truncated columns: ``Q_p D_w`` is the part of ``(-1)^p e_p(x_1, ..., x_m) D_w``
of rank at most ``m = max(rank(w), 1) + p``. Indeed, the projection to ``D_m/B`` is a ring map sending
``Q(t)`` to ``prod_{i <= m} (1 - x_i t)`` and ``D_y`` to zero exactly when ``rank(y) > m``, so the two sides
agree in rank at most ``m``, and ``Q_p D_w`` has no terms of larger rank: they would occur in ``P_1^p D_w``,
whose Chevalley moves are the signed exchanges ``r_ij``, and each of these raises the rank by at most one
(two from the identity). Since ``W_{D_m}`` is a Bruhat order ideal, terms of larger rank are dropped at every
step of the column.

The integer coefficients are pruned at every step, but nonzero intermediate terms that cancel later are the
real cost, so cancellation is brought forward. The rows commute, so ``sum_lambda Q_lambda acc_lambda`` is
regrouped as ``sum_R Q_R (sum_lambda d_{lambda R} acc_lambda)`` over row products ``Q_R = Q_{r_1} ... Q_{r_l}``
(``r_1 >= ... >= r_l``), where ``d_{lambda R}`` are the Pfaffian coefficients. The products are evaluated in
Horner form, innermost row first, merging the states that share an outer row before it is applied. Each row
acts on a whole state: type C merges chains from all terms by ``(permutation, last letter)``, and type D merges
the columns of terms sharing ``m``. In type D every term is scaled to a common power of two and divided once.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from functools import cache
from typing import TYPE_CHECKING

from schubmult.combinatorics.permutation import Permutation, uncode
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.mult import _accel

from .classical_double import _check_type, _index, _single_mixed, _trim

if TYPE_CHECKING:
    from schubmult._typing import Coeff

__all__ = ["classical_elem_sym_pieri", "classical_theta_pieri", "schubmult_classical_py"]

_NO_LABEL = float("-inf")


def _add(acc: dict, state: Mapping, c: Coeff = 1) -> None:
    for w, m in state.items():
        acc[w] = acc.get(w, 0) + c * m


def _nonzero(state: Mapping) -> dict:
    return {w: c for w, c in state.items() if c != 0}


@cache
def _length(w: tuple[int, ...]) -> int:
    # Type B length: inversions plus the absolute values of the negative entries.
    n = len(w)
    total = 0
    for i in range(n):
        a = w[i]
        if a < 0:
            total -= a
        for j in range(i + 1, n):
            if a > w[j]:
                total += 1
    return total


@cache
def _suffix_covers(v: tuple[int, ...], k: int) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
    # Pairs (w, A_k(w) - A_k(v)) over the Bruhat covers v < w that change A_k. v and w are trimmed.
    n = max(len(v), k) + 1
    v = v + tuple(range(len(v) + 1, n + 1))
    target = _length(v) + 1
    out = []
    for i in range(n):
        vi = v[i]
        if i >= k:
            w = (*v[:i], -vi, *v[i + 1 :])
            if _length(w) == target:
                out.append((_trim(w), (vi,)))
        for j in range(i + 1, n):
            if j < k:
                continue
            vj = v[j]
            if i < k:
                w = (*v[:i], vj, *v[i + 1 : j], vi, *v[j + 1 :])
                if _length(w) == target:
                    out.append((_trim(w), (-vi,)))
            w = (*v[:i], -vj, *v[i + 1 : j], -vi, *v[j + 1 :])
            if _length(w) == target:
                out.append((_trim(w), (vi, vj) if i >= k else (vi,)))
    return tuple(out)


_chain_levels: dict[tuple[tuple[int, ...], int], list[dict]] = {}


def _chains(v: tuple[int, ...], k: int, p: int) -> list[dict]:
    # levels[d] = {(w, last letter): number of increasing incoming-letter chains of length d from v to w}
    levels = _chain_levels.setdefault((v, k), [{(v, _NO_LABEL): 1}])
    while len(levels) <= p and levels[-1]:
        nxt: dict = {}
        for (x, last), c in levels[-1].items():
            for y, letters in _suffix_covers(x, k):
                for b in letters:
                    if b > last:
                        nxt[(y, b)] = nxt.get((y, b), 0) + c
        levels.append(nxt)
    return levels


@cache
def _theta_python(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    levels = _chains(v, k, p)
    out: dict = {}
    if p < len(levels):
        for (w, _), c in levels[p].items():
            out[w] = out.get(w, 0) + c
    return tuple(out.items())


@cache
def _theta(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    if _accel.available:
        result = _accel.classical_theta_pieri(v, k, p)
        if result is not None:
            return result
    return _theta_python(v, k, p)


@cache
def _elem_python(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    # e_p(x_1, ..., x_k) C_v = sum_j (-1)^j theta^{(k)}_{p-j} Q_j C_v
    if p > k:
        return ()
    out: dict = {}
    for j in range(p + 1):
        sign = -1 if j % 2 else 1
        for y, c in _theta(v, 0, j):
            for w, m in _theta(y, k, p - j):
                out[w] = out.get(w, 0) + sign * c * m
    return tuple(_nonzero(out).items())


@cache
def _elem(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    if _accel.available:
        result = _accel.classical_elem_pieri(v, k, p, "C")
        if result is not None:
            return result
    return _elem_python(v, k, p)


@cache
def _d_chevalley_python(v: tuple[int, ...], a: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    # x_{a+1} D_v from the type D covers v < v t_ij and v < v r_ij with a in {i, j}; v and the results are trimmed.
    n = max(len(v), a + 1) + 1
    v = v + tuple(range(len(v) + 1, n + 1))
    out: dict = {}
    for other in range(n):
        if other == a:
            continue
        i, j = min(a, other), max(a, other)
        p, q = v[i], v[j]
        between = v[i + 1 : j]
        if p < q and not any(p < c < q for c in between):
            w = _trim((*v[:i], q, *between, p, *v[j + 1 :]))
            out[w] = out.get(w, 0) + (1 if a == i else -1)
        # (p, q) -> (-q, -p) is an ascent iff p + q > 0, and a cover iff no earlier entry has absolute value
        # strictly between max(0, -min(p, q)) and max(p, q) and no entry in between lies strictly between -p and q.
        if p + q > 0:
            low, high = max(0, -p, -q), max(p, q)
            if not any(-p < c < q for c in between) and not any(low < abs(c) < high for c in v[:i]):
                w = _trim((*v[:i], -q, *between, -p, *v[j + 1 :]))
                out[w] = out.get(w, 0) - 1
    return tuple(out.items())


@cache
def _d_chevalley(v: tuple[int, ...], a: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    if _accel.available:
        result = _accel.classical_d_chevalley(v, a)
        if result is not None:
            return result
    return _d_chevalley_python(v, a)


@cache
def _d_elem_python(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    # e_p(x_1, ..., x_k) D_v = e_p(x_1, ..., x_{k-1}) D_v + x_k e_{p-1}(x_1, ..., x_{k-1}) D_v
    if p == 0:
        return ((v, 1),)
    if p > k:
        return ()
    out = dict(_d_elem(v, k - 1, p))
    for y, c in _d_elem(v, k - 1, p - 1):
        for w, m in _d_chevalley(y, k - 1):
            out[w] = out.get(w, 0) + c * m
    return tuple(_nonzero(out).items())


@cache
def _d_elem(v: tuple[int, ...], k: int, p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    if _accel.available:
        result = _accel.classical_elem_pieri(v, k, p, "D")
        if result is not None:
            return result
    return _d_elem_python(v, k, p)


def _d_row_python(state: Mapping, p: int) -> dict:
    # Q_p D_v is (-1)^p e_p(x_1, ..., x_m) D_v restricted to rank at most m = max(rank(v), 1) + p. Since W_{D_m}
    # is a Bruhat order ideal, larger ranks are dropped at every step; levels[d] = e_d(x_1, ..., x_a) D_v.
    # Terms sharing m are merged before each Chevalley step.
    groups: dict = {}
    for v, c in state.items():
        groups.setdefault(max(len(v), 1) + p, {})[v] = c
    out: dict = {}
    for m, start in groups.items():
        levels = [start] + [{} for _ in range(p)]
        for a in range(m):
            for d in range(min(a + 1, p), max(0, p - m + a), -1):
                level = levels[d]
                for y, c in levels[d - 1].items():
                    for w, s in _d_chevalley(y, a):
                        if len(w) <= m:
                            level[w] = level.get(w, 0) + s * c
                levels[d] = _nonzero(level)
        _add(out, levels[p], -1 if p % 2 else 1)
    return _nonzero(out)


@cache
def _d_qrow_python(v: tuple[int, ...], p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    return tuple(_d_row_python({v: 1}, p).items())


@cache
def _d_qrow(v: tuple[int, ...], p: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    if _accel.available:
        result = _accel.classical_d_qrow(v, p)
        if result is not None:
            return result
    return _d_qrow_python(v, p)


def _theta_row_python(state: Mapping, p: int) -> dict:
    # Q_p on a whole type C state: chains from different terms merge, and cancellations are dropped level by level.
    level = {(x, _NO_LABEL): c for x, c in state.items()}
    for _ in range(p):
        nxt: dict = {}
        for (x, last), c in level.items():
            for y, letters in _suffix_covers(x, 0):
                for b in letters:
                    if b > last:
                        nxt[(y, b)] = nxt.get((y, b), 0) + c
        level = _nonzero(nxt)
    out: dict = {}
    for (w, _), c in level.items():
        out[w] = out.get(w, 0) + c
    return _nonzero(out)


def _row(state: Mapping, r: int, type_d: bool) -> dict:
    if r == 0:
        return dict(state)
    if _accel.available:
        result = _accel.classical_row_pieri(state, r, "D" if type_d else "C")
        if result is not None:
            return dict(result)
    return _d_row_python(state, r) if type_d else _theta_row_python(state, r)


@cache
def _row_products(lam: tuple[int, ...]) -> tuple[tuple[tuple[int, ...], int], ...]:
    """``Q_lambda`` as a polynomial in the rows ``Q_p``, keyed by row tuples in decreasing order."""

    def row(terms: Mapping, p: int) -> dict:
        if not p:
            return dict(terms)
        out: dict = {}
        for rows, c in terms.items():
            key = tuple(sorted((*rows, p), reverse=True))
            out[key] = out.get(key, 0) + c
        return out

    return tuple(_pfaffian_apply({(): 1}, lam, row).items())


def _apply_row_products(pending: dict, type_d: bool) -> dict:
    # pending maps row tuples (outermost row first) to states. Rows commute, so the innermost row of the longest
    # products is applied once to the merged state of each product and folded into the shorter product; merged
    # terms cancel before the larger outer rows are applied.
    for depth in range(max(map(len, pending), default=0), 0, -1):
        for rows in [r for r in pending if len(r) == depth]:
            state = _nonzero(pending.pop(rows))
            if state:
                _add(pending.setdefault(rows[:-1], {}), _row(state, rows[-1], type_d))
    return _nonzero(pending.get((), {}))


def _pair(state: Mapping, a: int, b: int, row: Callable[[Mapping, int], dict], p_basis: bool) -> dict:
    # Q_{(a, b)} = Q_a Q_b + 2 sum_{i=1}^b (-1)^i Q_{a+i} Q_{b-i}
    out = row(row(state, b), a)
    for i in range(1, b + 1):
        # With P rows the one-row term at i=b has multiplicity one.
        m = 1 if p_basis and i == b else 2
        _add(out, row(row(state, b - i), a + i), -m if i % 2 else m)
    return _nonzero(out)


def _pfaffian_apply(state: Mapping, lam: tuple[int, ...], row: Callable[[Mapping, int], dict], p_basis: bool = False) -> dict:
    """Apply a Schur Q (or P) Pfaffian using the supplied ordinary one-row action."""
    if len(lam) % 2:
        lam = (*lam, 0)
    if not lam:
        return dict(state)
    if len(lam) == 2:
        return _pair(state, *lam, row, p_basis)
    out: dict = {}
    for j in range(1, len(lam)):
        inner = _pfaffian_apply(state, lam[1:j] + lam[j + 1 :], row, p_basis)
        _add(out, _pair(inner, lam[0], lam[j], row, p_basis), 1 if j % 2 else -1)
    return _nonzero(out)


def _divide(state: Mapping, e: int) -> dict:
    out = {}
    for w, c in state.items():
        out[w], remainder = divmod(c, 1 << e)
        if remainder:
            raise ArithmeticError(f"coefficient {c} of {w} is not divisible by 2^{e}")
    return out


@cache
def _vpath_data(b: Permutation):
    from schubmult.utils.schub_lib import compute_vpathdicts

    th = (~b).theta()
    if len(th) == 0 or th[0] == 0:
        return None
    vmu = b * uncode(th)
    while th[-1] == 0:
        th.pop()
    levels = tuple({vp: tuple((v2, vdiff, int(s)) for v2, vdiff, s in moves) for vp, moves in level.items()} for level in compute_vpathdicts(th, vmu))
    return tuple(th), vmu, levels


def _times_schubert(state: Mapping, b: Permutation, type_d: bool) -> dict:
    # state * S_b(x) by the v-path recursion of schubmult_py with signed e_p(x_1, ..., x_k) moves
    data = _vpath_data(b)
    if data is None:
        return dict(state)
    th, vmu, levels = data
    elem = _d_elem if type_d else _elem
    start = Permutation([])
    paths = {w: {start: c} for w, c in state.items()}
    for k, level in zip(th, levels):
        nxt: dict = {}
        for up, by_vp in paths.items():
            for vp, c in by_vp.items():
                for v2, vdiff, s in level[vp]:
                    for up2, m in elem(up, k, k - vdiff):
                        d = nxt.setdefault(up2, {})
                        d[v2] = d.get(v2, 0) + s * c * m
        paths = {up: nz for up, by_vp in nxt.items() if (nz := _nonzero(by_vp))}
    return _nonzero({w: by_vp.get(vmu, 0) for w, by_vp in paths.items()})


@cache
def _product(u: tuple[int, ...], v: SignedPermutation, type_d: bool) -> tuple[tuple[tuple[int, ...], int], ...]:
    # C_u C_v = sum_lambda Q_lambda sum_b c_{lambda b} C_u S_b(x); in type D, P_lambda = 2^{-l(lambda)} Q_lambda.
    by_lam: dict = {}
    for (lam, b), c in _single_mixed(v, type_d).items():
        by_lam.setdefault(lam, {})[b] = c
    # In type D every term is scaled to the common denominator 2^scale, divided once at the end.
    scale = max(map(len, by_lam), default=0) if type_d else 0
    start = {u: 1}
    times_b: dict = {}
    pending: dict = {}
    for lam, coeffs in by_lam.items():
        acc: dict = {}
        for b, c in coeffs.items():
            if b not in times_b:
                times_b[b] = _times_schubert(start, b, type_d)
            _add(acc, times_b[b], c)
        acc = _nonzero(acc)
        if not acc:
            continue
        shift = scale - len(lam) if type_d else 0
        for rows, d in _row_products(lam):
            _add(pending.setdefault(rows, {}), acc, d << shift)
    total = _apply_row_products(pending, type_d)
    return tuple((_divide(total, scale) if scale else total).items())


def _to_type_b(product: Mapping, input_signs: int) -> dict:
    # Type C coefficients to type B ones, where C_w = 2^{s(w)} B_w and the inputs carry 2^{input_signs}.
    result = {}
    for w, c in product.items():
        shift = w.sign_changes - input_signs
        if shift >= 0:
            result[w] = c << shift
        else:
            result[w], remainder = divmod(c, 1 << -shift)
            if remainder:
                raise ArithmeticError(f"nonintegral type B coefficient at {w}")
    return result


def _structure_constants(u: SignedPermutation, v: SignedPermutation, typ: str) -> dict[SignedPermutation, int]:
    # Decompose the shorter factor into Pieri vehicles.
    type_d = typ == "D"
    if type_d:
        if u.inv - u.sign_changes < v.inv - v.sign_changes:
            u, v = v, u
    elif u.inv < v.inv:
        u, v = v, u
    product = {SignedPermutation(w): c for w, c in _product(_trim(tuple(u)), v, type_d)}
    if typ == "B":
        return _to_type_b(product, u.sign_changes + v.sign_changes)
    return product


def classical_theta_pieri(v: SignedPermutation, k: int, p: int) -> dict[SignedPermutation, int]:
    """``theta^{(k)}_p C_v`` in the single type C basis, ``theta^{(k)}_p = [t^p] Q(t) prod_{i <= k} (1 + x_i t)``.

    The coefficient of ``C_w`` counts chains of Bruhat covers from ``v`` to ``w`` with strictly increasing
    incoming letters in ``A_k = {-w(i) : i > k}``. ``k`` must be nonnegative; ``k = 0`` gives ``Q_p C_v``.
    """
    if k < 0:
        raise ValueError("k must be nonnegative")
    v = _index(v, "C")
    return {SignedPermutation(w): c for w, c in _theta(_trim(tuple(v)), k, p)}


def classical_elem_sym_pieri(v: SignedPermutation, k: int, p: int, typ: str = "C") -> dict[SignedPermutation, int]:
    """``e_p(x_1, ..., x_k) X_v`` in the single type ``typ`` basis.

    In types B and C this is a signed sum of `classical_theta_pieri` moves; in type D it iterates the
    Chevalley formula. ``k`` must be nonnegative.
    """
    if k < 0:
        raise ValueError("k must be nonnegative")
    typ = _check_type(typ)
    v = _index(v, typ)
    oneline = _trim(tuple(v))
    if typ == "D":
        return {SignedPermutation(w): c for w, c in _d_elem(oneline, k, p)}
    product = {SignedPermutation(w): c for w, c in _elem(oneline, k, p)}
    return _to_type_b(product, v.sign_changes) if typ == "B" else product


def schubmult_classical_py(perm_dict: Mapping, v: SignedPermutation, typ: str = "C") -> dict[SignedPermutation, object]:
    """Multiply ``sum_u perm_dict[u] X_u`` by ``X_v`` for single (Billey–Haiman) ``X = B``, ``C`` or ``D``.

    Uses the same Pieri structure constants as the single specialization of ``schubmult_classical_double``.
    """
    typ = _check_type(typ)
    v = _index(v, typ)
    out: dict[SignedPermutation, object] = {}
    for u, cu in perm_dict.items():
        for w, c in _structure_constants(_index(u, typ), v, typ).items():
            out[w] = out.get(w, 0) + cu * c
    return {w: c for w, c in out.items() if c != 0}
