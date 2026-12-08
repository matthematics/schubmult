"""Tests for the freeze prune in ``schubmult.utils.schub_lib.kdown_perms``."""

import random
from collections import Counter

from schubmult import Permutation
from schubmult.combinatorics.permutation import uncode
from schubmult.utils import schub_lib
from schubmult.utils.perm_utils import has_bruhat_descent


def _kdown_unpruned(perm, monoperm, p, k):
    """Every chain of up to ``p`` Bruhat descents swapping the pivot ``k - 1`` with an untouched position."""
    inv_m, inv_p = monoperm.inv, perm.inv
    found = [(perm, 0, 1)] if (perm * monoperm).inv == inv_m - inv_p else []
    frontier = [(perm, 1)]
    for pp in range(1, p + 1):
        nxt = []
        for x, s in frontier:
            for b in range(len(perm)):
                if b == k - 1 or x[b] != perm[b]:
                    continue
                i, j = sorted((b, k - 1))
                if has_bruhat_descent(x, i, j):
                    y, sign = x.swap(i, j), (-s if b < k - 1 else s)
                    nxt.append((y, sign))
                    if (y * monoperm).inv == inv_m - inv_p + pp:
                        found.append((y, pp, sign))
        frontier = nxt
    return found


def test_kdown_perms_matches_unpruned_search():
    rng = random.Random(0)
    for _ in range(300):
        n, m = rng.randint(3, 7), rng.randint(2, 7)
        perm = Permutation(rng.sample(range(1, n + 1), n))
        monoperm = ~uncode([rng.randint(0, 3) for _ in range(rng.randint(0, 5))]) if rng.random() < 0.5 else Permutation(rng.sample(range(1, m + 1), m))
        k, p = rng.randint(1, n), rng.randint(0, n)
        got = Counter((a, pp, int(s)) for a, pp, s in schub_lib.kdown_perms(perm, monoperm, p, k))
        assert got == Counter(_kdown_unpruned(perm, monoperm, p, k)), (perm, monoperm, p, k)


def test_kdown_perms_skips_dead_prefixes(monkeypatch):
    # For v = s_k the only label edge uses every position in decreasing order; the unpruned search
    # makes (k - 1) * 2^(k - 2) Bruhat checks on dead prefixes to find it.
    k = 12
    calls = []

    def counting(perm, i, j):
        calls.append((i, j))
        return has_bruhat_descent(perm, i, j)

    monkeypatch.setattr(schub_lib, "has_bruhat_descent", counting)
    vmu = Permutation([*range(1, k), k + 1, k]) * uncode([k])
    assert [(a, pp, int(s)) for a, pp, s in schub_lib.kdown_perms(vmu, Permutation([]), k, 1)] == [(Permutation([]), k - 1, 1)]
    assert len(calls) < k * k
