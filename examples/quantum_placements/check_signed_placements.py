"""Checks for quantum_placements_bcd.tex. Run with SageMath's Python and schubmult.

The word ranks in the two-variable chart are exact. The larger tests evaluate
the one-alphabet root determinant, not the two-alphabet multiplicity formula.
"""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb
from random import Random

from sage.all import GF, LaurentPolynomialRing, PolynomialRing, identity_matrix, matrix

from schubmult import AffineSignedPermutation, SignedPermutation
from schubmult.mult.quantum_classical import quantum_classical_structure_constants


def check_word_ranks():
    """Build the divided differences and count the selected binary row pivots."""
    ring = PolynomialRing(GF(2), names="x,u,z1,z2,y,v")
    x, u, z1, z2, y, v = ring.gens()

    def phi(t, s):
        a = t**2 + s
        return a, s + a**2

    first, middle, last = phi(x, u), phi(x, v), phi(y, v)
    delta = matrix(ring, [[(b - c) // (x - y), (a - b) // (u - v)] for a, b, c in zip(first, middle, last)]).det()
    expected = quantum_classical_structure_constants([2, -1], [2, -1], 2, "C")[SignedPermutation([-2, 1]), (0, 1)]
    for bound in (0, 3):
        mask = sum((z1 * last[0]) ** i * (z2 * last[1]) ** j for i in range(bound + 1) for j in range(bound + 1 - i))
        rows = defaultdict(set)
        for a, b, i, j, c, d in (delta * mask).dict():
            rows[-a, -b, i, j].add((c, d))
        pivots = {}
        central = []
        for word, row in sorted(rows.items()):
            while row:
                column = min(row)
                if column not in pivots:
                    pivots[column] = row
                    if word[2:] == (1, 1):
                        central.append(tuple(-i for i in word[:2]))
                    break
                row = row ^ pivots[column]
        size = comb(bound + 2, 2)
        assert len(pivots) == 2 * (size + bound + 1)
        if bound:
            assert len(pivots) // size == len(central) == expected
        print(f"C2, T={bound}: rank {len(pivots)}, center {central}")


def root_vectors(typ, n):
    """Positive roots and the linear parts of the negative and positive root matrices."""
    e = [tuple(int(i == j) for i in range(1, n + 1)) for j in range(n + 1)]
    sign = 1 if typ == "C" else -1
    for j in range(1, n + 1):
        for i in range(1, j):
            yield tuple(b - a for a, b in zip(e[i], e[j])), [(i, j, 1), (-j, -i, -1)], [(j, i, 1), (-i, -j, -1)]
            yield tuple(b + a for a, b in zip(e[i], e[j])), [(-i, j, 1), (-j, i, sign)], [(j, -i, 1), (i, -j, sign)]
        if typ == "C":
            yield tuple(2 * x for x in e[j]), [(-j, j, 1)], [(j, -j, 1)]
        if typ == "B":
            yield e[j], [(0, j, 1), (-j, 0, -2)], [(0, -j, 1), (j, 0, -2)]


class RootBoard:
    """Use one reproducible assignment per marked point and degree."""

    def __init__(self, typ, n, factors):
        self.typ, self.n, self.factors = typ, n, factors
        self.field = GF(1000003)
        self.ring = LaurentPolynomialRing(self.field, "z")
        self.roots, self.lower, self.upper = zip(*root_vectors(typ, n))
        self.pivots = [(a + n, b + n) for (a, b, _), *_ in self.lower]
        rng = Random(17)
        self.marks = [self.adjoint(self.field, [rng.randrange(1000003) for _ in self.roots]) for _ in range(factors + 1)]

    def adjoint(self, ring, letters):
        n = self.n
        unit = identity_matrix(ring, 2 * n + 1)

        def generator(entries):
            return matrix(ring, 2 * n + 1, {(a + n, b + n): c for a, b, c in entries})

        g = inverse = unit
        for entries, t in zip(self.upper, letters):
            if t:
                h = t * generator(entries)
                # Only short roots in B have a nonzero quadratic term.
                even = unit + (h * h) * self.field(2) ** -1
                g = g * (even + h)
                inverse = (even - h) * inverse
        rows = []
        for entries in self.lower:
            image = g * generator(entries) * inverse
            rows.append([image[a, b] for a, b in self.pivots])
        return matrix(ring, rows).transpose()

    @cache
    def inversions(self, w):
        signed = AffineSignedPermutation(self.typ, self.n, w)
        result = []
        for beta in self.roots:
            image, _ = signed.action((beta, 0))
            result.append(next(x for x in reversed(image) if x) < 0)
        assert sum(result) == signed.length
        return tuple(result)

    @cache
    def layers(self, degree):
        d = (*degree, 0)
        coroot = [d[i] - d[i + 1] for i in range(self.n)]
        if self.typ == "B":
            coroot[0] += d[0]
        if self.typ == "D":
            coroot[1] += d[0]
        heights = [sum(x * y for x, y in zip(beta, coroot)) for beta in self.roots]
        assert sum(heights) == 2 * sum(degree)
        width = max(map(abs, heights))
        z = self.ring.gen()
        rng = Random(23)
        letters = [sum((rng.randrange(1000003) * z**t for t in range(1 - h, 0)), self.ring.zero()) for h in heights]
        transition = self.adjoint(self.ring, letters)
        overlap = ((i, t) for i, h in enumerate(heights) for t in range(h - width, width + 1))
        rows = {key: i for i, key in enumerate(overlap)}
        half = len(heights) * (width + 1)
        board = matrix(self.field, len(rows) + len(self.marks) * len(heights), 2 * half)
        for j, h in enumerate(heights):
            for k in range(width + 1):
                col = j * (width + 1) + k
                board[rows[j, k], col] = 1
                for i in range(len(heights)):
                    for t, c in transition[i, j].dict().items():
                        board[rows[i, h + t - k], half + col] -= c
                    for e, mark in enumerate(self.marks):
                        row = len(rows) + e * len(heights) + i
                        if e < self.factors:
                            board[row, col] = mark[i, j] * e**k
                        elif not k:
                            board[row, half + col] = mark[i, j]
        return board, len(rows), heights

    def check(self, inputs, w, degree, coefficient):
        board, internal, heights = self.layers(degree)
        boxes = [self.inversions(u) for u in inputs] + [tuple(not b for b in self.inversions(w))]
        rows = list(range(internal)) + [internal + e * len(heights) + i for e, mark in enumerate(boxes) for i, b in enumerate(mark) if b]
        assert len(rows) == board.ncols()
        value = board.matrix_from_rows(rows).det()
        if bool(value) != bool(coefficient):
            raise AssertionError((self.typ, inputs, w, degree, coefficient, value))
        balanced = all(sum(bits) == 1 + h for bits, h in zip(zip(*boxes), heights))
        if self.typ == "C" and balanced:
            assert coefficient == 1
        return balanced


def check_orthogonal_balance():
    cases = [
        ("B", (3, 1, -2), (1, 3, -2), (-3, 2, -1), (0, 1, 1)),
        ("D", (-1, 4, 2, -3), (-1, 2, 4, -3), (1, -4, 3, -2), (0, 0, 1, 1)),
    ]
    for typ, n in (("B", 3), ("B", 4), ("D", 4)):
        prefix = tuple(range(1, n - 2))
        degree = AffineSignedPermutation(typ, n).coroot_coordinates((0,) * (n - 2) + (1, 1))
        cases.append((typ, (*prefix, -n, n - 2, 1 - n), (*prefix, n - 2, -n, 1 - n), (*prefix, -n, n - 1, 2 - n), degree))
    for typ, left, right, output, degree in cases:
        n = len(degree)
        u, v, w = map(SignedPermutation, (left, right, output))
        count = quantum_classical_structure_constants(u, v, n, typ)[w, degree]
        balanced = RootBoard(typ, n, 2).check((u, v), w, degree, count)
        assert balanced and count == 2
        print(f"{typ}{n}, degree {degree}, balanced multiplicity {count}")


def check_rank_two(typ, factors):
    board = RootBoard(typ, 2, factors)
    group = list(SignedPermutation.all_permutations(2))
    checked, positive = [0, 0], [0, 0]
    for inputs in product(group, repeat=factors):
        terms = {(inputs[0], (0, 0)): 1}
        for v in inputs[1:]:
            result = defaultdict(int)
            for (u, (a, b)), c in terms.items():
                for (w, (i, j)), k in quantum_classical_structure_constants(u, v, 2, typ).items():
                    result[w, (a + i, b + j)] += c * k
            terms = result
        for w in group:
            excess = sum(u.inv for u in inputs) - w.inv
            if excess < 0 or excess % 2:
                continue
            for j in range(excess // 2 + 1):
                degree = (excess // 2 - j, j)
                count = terms.get((w, degree), 0)
                board.check(inputs, w, degree, count)
                checked[excess > 0] += 1
                positive[excess > 0] += int(count > 0)
    print(f"{typ}2, {factors} factors: nonzero/tested d=0 {positive[0]}/{checked[0]}, d>0 {positive[1]}/{checked[1]}")


def check_longest(typ, n):
    board = RootBoard(typ, n, 2)
    longest = SignedPermutation(range(-1, -n - 1, -1))
    count = 0
    for node in range(n):
        s = AffineSignedPermutation.simple(typ, n, node).finite
        for (w, degree), c in quantum_classical_structure_constants(s, longest, n, typ).items():
            board.check((s, longest), w, degree, c)
            count += 1
    print(f"{typ}{n}, divisors times longest: {count} nonzero terms")


if __name__ == "__main__":
    check_word_ranks()
    check_orthogonal_balance()
    for family in ("B", "C"):
        check_rank_two(family, 2)
        check_rank_two(family, 3)
        check_longest(family, 3)
    check_longest("D", 4)
