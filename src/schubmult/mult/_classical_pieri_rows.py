"""Factorial one-row actions on the B/C/D double Schubert basis.

The ordinary row of degree d supplies the endpoints of length difference d.
The triple Pieri weights use moved and fixed-negative values in B/C and
marked deletions for the spinor column in D (``triple_classical.tex``).
All variable lists below are in values, not positions. A path weight is
the factorial complete function in its nodes and shifts.
"""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache

from schubmult.combinatorics.signed_permutation import SignedPermutation as SP
from schubmult.mult.classical_single import _d_qrow, _theta
from schubmult.symbolic import S
from schubmult.symbolic.poly.schub_poly import complete_sym_poly

_FORK = SP([-2, -1])


@lru_cache(maxsize=16384)
def _signed_permutation(values: tuple[int, ...]) -> SP:
    return SP(values)


def _weight(k, nodes, shifts):
    return complete_sym_poly(k, len(nodes), nodes, shifts)


def _diagonal(u, p, y, zs, typ):
    neg = tuple(y[i] for i in sorted(-v for v in u if v < 0))
    if typ == "D":
        # Telescope R_neg - 1 a pair at a time; the distinguished factor
        # is y_a + y_b, not 2 y_a, and absorbs the spinor normalization.
        return sum((neg[i] + neg[i + 1]) * _weight(p - 1, neg[i : i + 2] + neg[:i], tuple(-a for a in neg[:i]) + zs) for i in range(0, len(neg), 2))
    return (2 if typ == "C" else 1) * sum(a * _weight(p - 1, neg[: i + 1], tuple(-b for b in neg[:i]) + zs) for i, a in enumerate(neg))


def _bc_weight(u, w, d, p, y, zs):
    fixed = []
    moved = []
    for i in range(max(len(u), len(w))):
        a = u[i]
        if a != w[i]:
            moved.append(abs(a))
        elif a < 0:
            fixed.append(-a)
    nodes = tuple(y[i] for i in sorted(moved + fixed))
    shifts = (0,) * (len(moved) - d) + tuple(-y[i] for i in sorted(fixed)) + zs
    return _weight(p - d, nodes, shifts)


def _d_length(w):
    return w.inv - w.sign_changes


def _d_descends(w, i):
    return w[0] + w[1] < 0 if i == 0 else w[i - 1] > w[i]


@lru_cache(maxsize=1024)
def _spinor_word(w):
    # w = g b with g increasing and b unsigned. Only g admits deletions.
    # At each step g = w (full suffix)^-1 already transports the root
    # support into output coordinates, independently of any deletions.
    g = _signed_permutation(tuple(sorted(w)))
    binv = ~w * g
    steps = []
    while g.rank:
        i = 0 if _d_descends(g, 0) else next(i for i in range(1, g.rank) if _d_descends(g, i))
        s = SP.simple(i) if i else _FORK
        a, b = (i, i + 1) if i else (1, 2)
        roots = frozenset((abs(g(a)), abs(g(b))))
        steps.append((i, s, roots))
        g = g * s
    return binv, tuple(steps)


@lru_cache(maxsize=2048)
def _spinor_deletions(u, w, d):
    """Group unmarked deletion sets by their removed output values."""
    binv, steps = _spinor_word(w)
    rest = u * binv
    if _d_length(rest) + binv.inv != _d_length(u):
        return ()
    states = {(rest, frozenset(), d): 1}
    for i, s, roots in steps:
        nxt = defaultdict(int)
        for (v, removed, left), count in states.items():
            if _d_descends(v, i):
                nxt[v * s, removed, left] += count
            if left and not roots <= removed:
                nxt[v, removed | roots, left - 1] += count
        states = nxt
    return tuple((removed, count) for (v, removed, left), count in states.items() if not v.rank and not left)


@lru_cache(maxsize=1024)
def _d_weight(k, missing, fixed, branches, zs):
    # Each double deletion has two markings; the first pays the factor 1/2.
    # Split each remaining 2 as (1-at) + (1-bt) + (a+b)t.
    if k == 0:
        return 1 << branches
    if not branches:
        return _weight(k, missing + fixed, tuple(-a for a in fixed) + zs)
    drop_first = _d_weight(k, missing[1:], fixed, branches - 1, zs)
    drop_last = _d_weight(k, missing[:-1], fixed, branches - 1, zs)
    return drop_first + drop_last + (missing[0] + missing[-1]) * _d_weight(k - 1, missing, fixed, branches - 1, zs)


@lru_cache(maxsize=2048)
def factorial_row(u: SP, p: int, y, zs: tuple, typ: str) -> dict:
    """Action of the factorial Q row (C) or P row (B/D), p > 0.

    ``zs`` has p-1 entries in B/C and p in D. ``y`` is the output alphabet,
    including an explicit zero generating set for a single output basis.
    """
    diag = _diagonal(u, p, y, zs, typ)
    out = {u: diag} if diag != 0 else {}
    window = tuple(u)
    for d in range(1, p + 1):
        support = _d_qrow(window, d) if typ == "D" else _theta(window, 0, d)
        for values, n in support:
            w = _signed_permutation(values)
            if typ == "D":
                n //= 2  # _d_qrow is the ordinary Q_d, not P_d.
            elif typ == "B":
                n = (n << w.sign_changes) // (1 << (u.sign_changes + 1))
            if d == p:
                out[w] = n
            elif typ != "D":
                out[w] = n * _bc_weight(u, w, d, p, y, zs)
            else:
                neg = {-a for a in w if a < 0}
                weight = S.Zero
                for removed, count in _spinor_deletions(u, w, d):
                    missing = tuple(y[i] for i in sorted(removed))
                    fixed = tuple(y[i] for i in sorted(neg - removed))
                    weight += count * _d_weight(p - d, missing, fixed, len(removed) - d - 1, zs)
                out[w] = weight
    return {w: c for w, c in out.items() if c != 0}
