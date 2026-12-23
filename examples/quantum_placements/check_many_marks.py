"""New rank-six examples for quantum_placements.tex. Run with Sage's Python.

Compute finite evaluation minors, not an expansion of the word matrix.
The ranks give lower bounds; the independent upper bounds in the paper
use the Pieri rule and the hook-length formula. No Schubert package is used.
"""

from itertools import combinations
from random import Random

from sage.all import GF, matrix


def graph(factors, output, degree, marks, field):
    """Return a matrix template with scalar, X and Y indices at each nonzero."""
    n = len(output)
    if len(marks) != len(factors) or len(set(marks)) != len(marks):
        raise ValueError("Each factor needs a distinct finite mark")
    if any(sorted(p) != list(range(1, n+1)) for p in (*factors, output)):
        raise ValueError("Expected one-line permutations of the same rank")
    if len(degree) != n-1 or any(d < 0 for d in degree):
        raise ValueError("Invalid multidegree")
    a = [u-v for u, v in zip([0, *degree], [*degree, 0])]
    height = max(a) - min(a)
    pairs = list(combinations(range(n), 2))
    rows = {(i, j, t): [] for i, j in pairs for t in range(a[j]-height, a[i]+height+1)}
    columns = [(sign, i, j, k) for sign in (1, -1) for i, j in pairs for k in range(height+1)]
    for col, (sign, i, j, k) in enumerate(columns):
        t = a[i]+k if sign == 1 else a[j]-k
        rows[i, j, t].append((col, field(sign), None, None))
        for h in range(i+1, j):
            if sign == 1:
                for t in range(a[i]+1, a[h]):
                    rows[h, j, t+k].append((col, field.one(), None, ("glue", i, h, t)))
            else:
                for t in range(a[h]+1, a[j]):
                    rows[i, h, t-k].append((col, -field.one(), ("glue", h, j, t), None))
    template = list(rows.values())
    dual = tuple(n+1-x for x in output)
    for e, sigma in enumerate((*factors, dual)):
        for p, q in pairs:
            if sigma[p] < sigma[q]:
                continue
            row = []
            for col, (sign, i, j, k) in enumerate(columns):
                if not i <= p < q <= j:
                    continue
                if e == len(marks):
                    if sign != -1 or k != 0:
                        continue
                    weight = field.one()
                else:
                    if sign != 1:
                        continue
                    weight = marks[e]**k if k else field.one()
                if weight:
                    row.append((col, weight, (e, q, j) if q < j else None, (e, i, p) if i < p else None))
            template.append(row)
    if len(template) != len(columns):
        raise ValueError("Incompatible lengths and degree")
    return template


def evaluation_rank(template, field, size, seed):
    rng = Random(seed)

    def assignments(index):
        letters = dict.fromkeys(term[index] for row in template for term in row if term[index] is not None)
        return [{None: field.one(), **{a: field.from_integer(rng.randrange(field.order())) for a in letters}}
                for _ in range(size)]

    x, y = assignments(2), assignments(3)
    b = len(template)
    def entry(i, j):
        m = matrix(field, b, b)
        for r, row in enumerate(template):
            for c, scale, left, right in row:
                m[r, c] = scale * x[i][left] * y[j][right]
        return m.det()

    return matrix(field, size, size, entry).rank()


if __name__ == "__main__":
    F = GF(16, "a", modulus=[1, 1, 0, 0, 1])
    cases = [
        (["246135", "135246"], "351624", (0, 0, 1, 0, 0), 5, 2),
        (["124356"]*9 + ["126345"]*6, "456123", (1, 2, 3, 2, 1), 48, 42),
    ]
    for words, target, d, size, expected in cases:
        factors = [tuple(map(int, p)) for p in words]
        points = [F.from_integer(i) for i in range(len(words))]
        template = graph(factors, tuple(map(int, target)), d, points, F)
        rank = evaluation_rank(template, F, size, seed=1729)
        print(f"{len(words)} factors, graph size {len(template)}, evaluation size {size}, rank {rank}")
        if rank != expected:
            raise AssertionError((rank, expected))
