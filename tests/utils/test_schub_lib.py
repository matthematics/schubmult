"""Tests for Pieri move enumeration in ``schubmult.utils.schub_lib``."""

import random
from collections import Counter
from itertools import combinations, permutations

from schubmult import Permutation
from schubmult.combinatorics.permutation import uncode
from schubmult.utils import schub_lib
from schubmult.utils.perm_utils import count_bruhat, has_bruhat_descent


def test_quantum_bruhat_step_matches_length_change():
    for entries in permutations(range(1, 6)):
        w = Permutation(entries)
        for i, j in combinations(range(6), 2):  # include the first implicit fixed point
            delta = count_bruhat(w, i, j)
            for reverse in (False, True):
                length_change = -delta if reverse else delta
                expected = {1: 1, 1 - 2 * (j - i): -1}.get(length_change, 0)
                assert schub_lib._quantum_bruhat_step(w, i, j, reverse=reverse) == expected


def test_quantum_bruhat_step_stops_at_first_blocker():
    class FirstBlocker(list):
        def __getitem__(self, k):
            assert k != 2, "position 1 already rules out the edge"
            return super().__getitem__(k)

    for entries in ([1, 2, 4, 3], [3, 4, 2, 1]):
        assert schub_lib._quantum_bruhat_step(FirstBlocker(entries), 0, 3) == 0
        swapped = [entries[3], *entries[1:3], entries[0]]
        assert schub_lib._quantum_bruhat_step(FirstBlocker(swapped), 0, 3, reverse=True) == 0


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
