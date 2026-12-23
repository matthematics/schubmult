"""Exact two-color parity ranks for single quantum products (quantum_placements.tex).

One-line permutations are tuples/lists padded to the same finite rank.
No Sage or Schubert package is used in computing the parity matrix.
Run this file directly for examples or with --verify 3 4 for a comparison
with schubmult. The enumeration can be exponential.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod


def layer_board(u, v, w, d):
    """Each row lists (column, X letter, Y letter); () is blank and None means impossible."""
    n = len(w)
    indices = range(1, n + 1)
    if n < 2 or any(sorted(p) != list(indices) for p in (u, v, w)):
        raise ValueError("Use three permutations of [n], n >= 2")
    if len(d) != n - 1 or any(not isinstance(t, int) or t < 0 for t in d):
        raise ValueError("Use n-1 nonnegative integer degrees")
    degree = [0, *d, 0]
    a = {i: degree[i-1] - degree[i] for i in indices}
    width = max(a.values()) - min(a.values())
    marks = u, v, tuple(n+1-x for x in w)
    pairs = list(combinations(indices, 2))
    boxes = [(e, p, q) for e, perm in enumerate(marks) for p, q in pairs if perm[p-1] > perm[q-1]]
    if len(boxes) != len(pairs) + 2 * sum(d):
        return None
    # Adjacent columns can never shorten, so this is Hall's test on one pair.
    for i in range(1, n):
        if 1 + a[i+1] - a[i] > sum(perm[i-1] > perm[i] for perm in marks):
            return None
    rows = {(i, j, t): [] for i, j in pairs for t in range(a[j]-width, a[i]+width+1)}
    for i, j in pairs:
        for b in range(width+1):
            plus, minus = (0, i, j, b), (1, i, j, b)
            rows[i, j, a[i]+b].append((plus, (), ()))
            rows[i, j, a[j]-b].append((minus, (), ()))
            for l in range(i+1, j):
                for t in range(a[i]+1, a[l]):
                    rows[l, j, t+b].append((plus, (), (3, i, l, t)))
                for t in range(a[l]+1, a[j]):
                    rows[i, l, t-b].append((minus, (3, l, j, t), ()))
    result = list(rows.values())
    for e, p, q in boxes:
        edges = []
        for i, j in pairs:
            if i <= p and q <= j:
                x = () if q == j else (e, q, j)
                y = () if i == p else (e, i, p)
                for b in range(width+1 if e == 1 else 1):
                    edges.append(((int(e == 2), i, j, b), x, y))
        result.append(edges)
    assert len(result) == 2 * len(pairs) * (width+1)
    return result


def parity_matrix(u, v, w, d):
    """Return the nonzero rows as Y multiset -> set of X multisets."""
    board = layer_board(u, v, w, d)
    if board is None:
        return {}
    # Encode exponents in disjoint fixed-width fields. Matching weights multiply by addition.
    bits = len(board).bit_length()
    letters = sorted({c for row in board for _, x, y in row for c in (x, y) if c})
    code = {c: 1 << (bits*i) for i, c in enumerate(letters)}
    code[()] = 0
    shift = len(letters)*bits
    columns = {c: 1 << i for i, c in enumerate(sorted({e[0] for row in board for e in row}))}
    if len(columns) != len(board):
        return {}
    rows = [[(columns[c], code[x] + (code[y] << shift)) for c, x, y in row] for row in board]
    supports = [sum(c for c, _ in row) for row in rows]
    assert all(len({c for c, _ in row}) == len(row) for row in rows)

    @lru_cache(maxsize=20000)
    def odd(left, unused):
        if not left:
            return frozenset((0,))
        row = min(left, key=lambda i: (supports[i] & unused).bit_count())
        rest = tuple(i for i in left if i != row)
        answer = set()
        for column, weight in rows[row]:
            if unused & column:
                answer.symmetric_difference_update(t + weight for t in odd(rest, unused ^ column))
        return frozenset(answer)

    def decode(word):
        mask = (1 << bits) - 1
        return tuple(c for i, c in enumerate(letters) for _ in range((word >> (bits*i)) & mask))

    matrix = defaultdict(set)
    for t in odd(tuple(range(len(board))), (1 << len(board))-1):
        matrix[decode(t >> shift)].add(decode(t & ((1 << shift)-1)))
    odd.cache_clear()
    return dict(matrix)


def odd_words(u, v, w, d):
    """Select the lexicographic Y pivots, one per unit of the coefficient."""
    pivots = {}
    keep = []
    for word, support in sorted(parity_matrix(u, v, w, d).items()):
        while support:
            pivot = min(support)
            if pivot not in pivots:
                keep.append(word)
                pivots[pivot] = support
                break
            support = support ^ pivots[pivot]
    return keep


def verify(n):
    """Compare whole q-polynomials at every target in S_n, without taking samples."""
    from schubmult import q
    from schubmult.combinatorics.permutation import Permutation
    from schubmult.mult.quantum import schubmult_q_fast

    if n < 2:
        raise ValueError("Use n >= 2")
    pairs = list(combinations(range(n), 2))
    length = {p: sum(p[i] > p[j] for i, j in pairs) for p in permutations(range(1, n+1))}
    degrees = defaultdict(list)
    for d in product(range(len(pairs)+1), repeat=n-1):
        if sum(d) <= len(pairs):
            degrees[2*sum(d)].append((d, prod(q[i]**e for i, e in enumerate(d, 1) if e)))
    count, nonzero = [0, 0], [0, 0]
    for u, v in product(length, repeat=2):
        reference = schubmult_q_fast({Permutation(u): 1}, Permutation(v))
        for w in length:
            actual = 0
            for d, monomial in degrees[length[u] + length[v] - length[w]]:
                value = len(odd_words(u, v, w, d))
                group = int(any(d))
                count[group] += 1
                nonzero[group] += int(value > 0)
                actual += value * monomial
            expected = reference.get(Permutation(w), 0)
            if actual != expected:
                raise AssertionError((u, v, w, actual, expected))
    print(f"S_{n}: degree zero {nonzero[0]}/{count[0]}, positive degree {nonzero[1]}/{count[1]} nonzero")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=int, nargs="+", metavar="N", help="check all ordered inputs in S_N")
    args = parser.parse_args()
    if args.verify:
        for rank in args.verify:
            verify(rank)
    else:
        for sample in ("21 21 12 1", "1324 1432 1342 010", "231 312 123 11", "312 312 123 11",
                       "32154 32154 23451 1100", "4321 4321 1234 222"):
            example = [tuple(map(int, p)) for p in sample.split()]
            print(sample, "->", len(odd_words(*example)))
