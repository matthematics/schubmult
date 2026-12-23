"""Print the positive mixed and equivariant Schubert coefficients c^t_{a,b}.

Theorem 1.1 of Matthew J. Samuel, "Positive formulas for mixed and
equivariant Schubert products via variable splitting".

Run from the repository root with SageMath:
    sage examples/schubert_double_rule.sage 1432 2413 3412
    sage examples/schubert_double_rule.sage 1,4,3,2 2,4,1,3 3,4,1,2
"""

import argparse
from itertools import combinations, product

from sage.all import QQ, PolynomialRing, TermOrder, matrix


def _inversions(w):
    return [(a, b) for a, b in combinations(range(len(w)), 2) if w[a] > w[b]]


def _cell(ring, w, variables):
    frame = matrix(ring, len(w))
    for a, pivot in enumerate(w):
        frame[pivot - 1, a] = 1
    for a, b in _inversions(w):
        frame[w[b] - 1, a] = next(variables)
    return frame


def _multiplicity(leads, keep):
    """Set every unmarked node to 1 and count standard monomials."""
    generators = [tuple(m[i] for i in keep) for m in leads]
    if any(not any(g) for g in generators):
        return 0
    bounds = [min(g[i] for g in generators if g[i] and sum(g) == g[i]) for i in range(len(keep))]
    return sum(not any(all(a >= b for a, b in zip(m, g)) for g in generators)
               for m in product(*(range(d) for d in bounds)))


def nodes(w, u, v, word, equivariant=False):
    """Return {marked node set: multiplicity} for the split w -> (u,v)."""
    n = max(2, len(w), len(u), len(v), len(word) + 1)
    w, u, v = (tuple(p) + tuple(range(len(p) + 1, n + 1)) for p in (w, u, v))
    f = len(_inversions(u)) + len(_inversions(v))
    k = len(_inversions(w)) - f
    if k < 0:
        return {}
    grid = [(i, j) for i in range(1, n + 1) for j in range(1, n + 1) if not equivariant or i > j]
    order = TermOrder("degrevlex", len(grid))
    if f:
        order = TermOrder("degrevlex", f) + order
    names = [f"t{i}" for i in range(f)] + [f"m{i}_{j}" for i, j in grid]
    ring = PolynomialRing(QQ, len(names), names, order=order)
    variables = iter(ring.gens())
    left, right = _cell(ring, u, variables), _cell(ring, v, variables)
    move = matrix.identity(ring, n) if equivariant else matrix(ring, n)
    for i, j in grid:
        move[i - 1, j - 1] = next(variables)
    columns = {"A": iter(left.columns()), "B": iter((move * right).columns())}
    shuffled = matrix(ring, [next(columns[c]) for c in word.ljust(n, "A")]).transpose()

    # Southeast corners of the Rothe diagram suffice for the rank conditions.
    minors = []
    for p, q in product(range(1, n), repeat=2):
        if w[p] <= q < w[p - 1] and w.index(q + 1) < p <= w.index(q):
            rank = sum(a <= q for a in w[:p])
            minors.extend(shuffled[:q, :p].minors(rank + 1))
    basis = ring.ideal(minors).groebner_basis()
    leads = [tuple(g.lm().exponents()[0]) for g in basis if g]

    # Only node sets hitting every node-only leading monomial can survive.
    choices = {frozenset()}
    for m in leads:
        if any(m[:f]):
            continue
        support = {i for i, a in enumerate(m) if a}
        choices = {s | {i} for s in choices for i in (s & support or support) if len(s | {i}) <= k}
    result = {}
    for s in choices:
        if len(s) == k:
            size = _multiplicity(leads, [*range(f), *sorted(s)])
            if size:
                result[tuple(grid[i - f] for i in sorted(s))] = size
    return result


def product_nodes(a, b, t, equivariant=False):
    """Lift the product to the odd/even split on the doubled staircase."""
    n = max(len(a), len(b), len(t))
    a, b, t = (tuple(p) + tuple(range(len(p) + 1, n + 1)) for p in (a, b, t))
    lifted = [x for i in range(n) for x in (t[n - 1 - i], n + 1 + i)][:-1]
    return nodes(tuple(lifted), a[::-1], b[::-1], "AB" * (n - 1), equivariant)


def permutation(text):
    text = text.strip()
    if (text[:1], text[-1:]) in (("[", "]"), ("(", ")")):
        text = text[1:-1].strip()
    if "," in text:
        entries = text.split(",")
    elif text.isdecimal():
        entries = list(text)
    else:
        entries = text.split()
    if not entries or not all(entry.strip().isdecimal() for entry in entries):
        raise argparse.ArgumentTypeError("expected a one-line permutation, e.g. 2413 or 2,4,1,3")
    perm = tuple(map(int, entries))
    if sorted(perm) != list(range(1, len(perm) + 1)):
        raise argparse.ArgumentTypeError(f"{text!r} must contain each integer from 1 to {len(perm)} once")
    return perm


def positive_sum(counts, second):
    terms = []
    for cells, multiplicity in sorted(counts.items()):
        factors = [f"(y{i} - {second}{j})" for i, j in cells]
        if multiplicity != 1 or not cells:
            factors.insert(0, str(multiplicity))
        terms.append("*".join(factors))
    return " + ".join(terms) or "0"


def main():
    parser = argparse.ArgumentParser(
        description="Compute c^t_{a,b} by the positive node rule on two separate grids.",
        epilog="Use one-line notation (2413 or 2,4,1,3). Use commas for entries >= 10. "
               "Shorter permutations are padded with fixed points.",
    )
    parser.add_argument("a", type=permutation, help="first factor, with parameters y")
    parser.add_argument("b", type=permutation, help="second factor, with parameters z or y")
    parser.add_argument("t", type=permutation, help="target permutation")
    args = parser.parse_args()
    mixed = product_nodes(args.a, args.b, args.t)
    print("Mixed:", positive_sum(mixed, "z"), flush=True)
    equivariant = product_nodes(args.a, args.b, args.t, equivariant=True)
    print("Equivariant:", positive_sum(equivariant, "y"))


main()
