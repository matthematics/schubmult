"""Boundary orders and exact interpolation for quantum_placements.tex.

Put quantum_layers.py beside this file and run with Sage's Python.
The outer variables of the identity are never sampled.
"""

from collections import Counter
from functools import lru_cache
from math import prod

from sage.all import QQ, ZZ, PolynomialRing, identity_matrix, matrix

from quantum_layers import layer_board, parity_matrix

P = (3, 2, 1, 5, 4)
CASE = P, P, (2, 3, 4, 5, 1), (1, 1, 0, 0)


def check_tail():
    """Example 9.5: differentiate the pencils at fixed source coordinate z."""
    R = PolynomialRing(QQ, names=("z", "p", "tau", "eta", "zeta"))
    z, p, tau, eta, zeta = R.gens()
    for marks in (0, 1):
        center = tau*zeta if marks else p
        w = z - center
        num = eta*w + tau
        # Coefficients in 1,z,z^2 instead of 1,w,w^2: translation has determinant one.
        def columns(polys):
            return matrix(R, [[f.coefficient({z: i}) for f in polys] for i in range(3)])

        first = columns([w*num.derivative(v) - num*w.derivative(v)
                         for v in (eta, tau, zeta if marks else p)])
        second = columns([w*w, num*w, num*num])
        mixed = columns([tau, w, w*w]).det()**2
        self_comparison = columns([tau*tau, tau*w, w*w]).det()**2
        derivative = first.det() * second.det()
        assert derivative == tau**(4 + marks)
        assert derivative * tau**(2 - marks) == self_comparison
        assert derivative == tau**marks * mixed**2
        print(f"Q=2, marks={marks}: domain order {marks-2}, comparison order {marks}")


def signed_matrix():
    """Use the graph's row order and sort the columns (+ first, then -)."""
    board = layer_board(*CASE)
    n = len(board)
    assert n == 60
    order = sorted({col for row in board for col, _, _ in row})
    rows = [
        [(order.index(col), x, y, -1 if i < n - 14 and col[0] else 1) for col, x, y in row]
        for i, row in enumerate(board)
    ]

    @lru_cache(None)
    def minor(remaining, columns):
        if not remaining:
            return {((), ()): 1}
        i = min(remaining, key=lambda k: sum((columns >> j) & 1 for j, *_ in rows[k]))
        rest = tuple(k for k in remaining if k != i)
        result = Counter()
        for j, x, y, weight in rows[i]:
            if not (columns >> j) & 1:
                continue
            parity = (remaining.index(i) + (columns & ((1 << j) - 1)).bit_count()) % 2
            for (a, b), c in minor(rest, columns ^ (1 << j)).items():
                left = tuple(sorted((*a, x))) if x else a
                right = tuple(sorted((*b, y))) if y else b
                result[left, right] += (-weight if parity else weight) * c
        return {key: value for key, value in result.items() if value}

    coeffs = minor(tuple(range(n)), (1 << n) - 1)
    minor.cache_clear()
    xs = sorted({x for x, _ in coeffs})
    ys = sorted({y for _, y in coeffs})
    coefficients = matrix(ZZ, [[coeffs.get((x, y), 0) for x in xs] for y in ys])
    parity = {y: {x for x in xs if coeffs.get((x, y), 0) % 2} for y in ys}
    assert {y: row for y, row in parity.items() if row} == parity_matrix(*CASE)
    return xs, ys, coefficients


def point(root):
    """Use a filtered bundle and fixed outside flags, not a rank factorization."""
    s = QQ(root)
    assert s*s + s - 2 == 0
    k = -5*s/2
    t = k/2
    x, y = {}, {}
    x[3, 1, 3, 0] = y[3, 1, 3, 0] = -1/t
    L = identity_matrix(QQ, 5)
    L[4, 0] = L[4, 1] = s
    # At infinity the frame is already adapted, so its off-diagonal letters vanish.
    for e in (0, 1):
        N = matrix(QQ, [[1, 0, 0, 0, 0], [-2, 3, e, e, 0], [e, e, 1, e, 1],
                        [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]])
        U = matrix(QQ, [[QQ(3)/2 + t*e, -1, 1, 0, 0], [1, 1, 0, 0, 0],
                        [k, 0, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]])
        f = N * L * U
        lower = identity_matrix(QQ, 5)
        lower[3:, :3] = f[3:, :3] * f[:3, :3].inverse()
        upper = lower.inverse() * f
        assert upper.det() and all(upper[i, j] == 0 for i in range(5) for j in range(i))
        X = matrix(QQ, 5, 5, lambda i, j: upper[i, j] / upper[i, i])
        Y = X.inverse()
        for i in range(5):
            for j in range(i + 1, 5):
                x[e, i + 1, j + 1] = X[i, j]
                y[e, i + 1, j + 1] = Y[i, j]
    return x, y


def evaluations(words, assignments):
    return matrix(QQ, [[prod(values.get(letter, 0) for letter in word) for word in words]
                       for values in assignments])


if __name__ == "__main__":
    check_tail()
    xs, ys, C = signed_matrix()
    x_points, y_points = zip(point(1), point(-2))
    left = evaluations(xs, x_points)
    right = evaluations(ys, y_points)
    pair = right * C * left.transpose()
    assert pair == matrix(QQ, [[-QQ(12)/125, 0], [0, QQ(3)/125]])
    # C has Y rows and X columns. Project onto the two point evaluations.
    residual = C - (C * left.transpose()) * pair.inverse() * (right * C)
    assert residual.is_zero()
    print("Signed coefficient matrix:", C.dimensions(), "Smith factors:", C.elementary_divisors())
    print("Comparison at the two maps:\n", pair)
    print("All", C.nrows()*C.ncols(), "coefficient identities passed over QQ.")
