"""Print positive mixed and equivariant quantum Schubert coefficients.

The quantum node rule from Matthew J. Samuel, "Positive formulas for mixed
quantum Schubert products and equivariant Gromov-Witten invariants of partial
flag varieties".

Run from the repository root with SageMath:
    sage examples/quantum_schubert_double_rule.sage 213 213 123
    python examples/quantum_schubert_double_rule.sage 132 132 123 --degree 0,1

Use SageMath's Python for --degree, since some Sage launchers intercept options.
Without --degree, all degree-eligible coefficients are computed, and nonzero
terms are printed separately for the mixed and equivariant formulas.
"""

import argparse
from itertools import combinations, product

from sage.all import QQ, ZZ, IntegerVectors, PolynomialRing, TermOrder, matrix


def _inversions(w):
    return [(a, b) for a, b in combinations(range(len(w)), 2) if w[a] > w[b]]


def _le(left, right):
    return all(i <= j for i, j in zip(left, right))


def _multiplicity(leads, keep):
    """Set every unmarked node to 1 and count standard monomials."""
    generators = [tuple(m[i] for i in keep) for m in leads]
    if any(not any(g) for g in generators):
        return 0
    bounds = [
        min(g[i] for g in generators if g[i] and sum(g) == g[i])
        for i in range(len(keep))
    ]
    return sum(
        not any(all(a >= b for a, b in zip(m, g)) for g in generators)
        for m in product(*(range(d) for d in bounds))
    )


def _incidence(a, b, t, degree, equivariant):
    """Construct the polynomial incidence ideal, chart factors and node grid."""
    n = len(a)
    rows = range(n)
    inverse = [a.index(i) for i in range(1, n + 1)]
    fixed, free = {}, []
    for p, degree_p in enumerate(degree, 1):
        start, end = sorted(a[:p]), sorted(t[:p])
        for indices in combinations(rows, p):
            labels = sorted(a[i] for i in indices)
            for r in range(degree_p + 1):
                if (r == 0 and not _le(start, labels)) or (r == degree_p and not _le(labels, end)):
                    fixed[indices, r] = 0
                elif r == 0 and labels == start:
                    fixed[indices, r] = 1
                else:
                    free.append((indices, r))

    grid = [
        (i, j)
        for i in range(1, n + 1)
        for j in range(1, n)
        if not equivariant or i > j
    ]
    order = TermOrder("degrevlex", len(grid))
    if free:
        order = TermOrder("degrevlex", len(free)) + order
    names = [f"f{i}" for i in range(len(free))] + [f"m{i}_{j}" for i, j in grid]
    ring = PolynomialRing(QQ, len(names), names, order=order)
    forms = PolynomialRing(ring, "s")
    coeff = {**fixed, **dict(zip(free, ring.gens()))}
    equations, factors, columns = [], [], []
    previous = {(): forms.one()}
    pivot = forms.one()

    for p, degree_p in enumerate(degree, 1):
        plucker = {
            indices: forms([coeff[indices, r] for r in range(degree_p + 1)])
            for indices in combinations(rows, p)
        }
        prefix = tuple(range(p - 1))
        column = [
            forms.zero() if i < p - 1 else plucker[prefix + (i,)]
            for i in rows
        ]
        for indices, value in plucker.items():
            wedge = sum(
                (-1) ** (p - 1 - j)
                * previous[indices[:j] + indices[j + 1:]]
                * column[i]
                for j, i in enumerate(indices)
            )
            equations.extend((wedge - pivot * value).coefficients())
        previous, pivot = plucker, column[p - 1]
        end = tuple(sorted(inverse[i - 1] for i in t[:p]))
        factors.extend((pivot(1), plucker[end][degree_p]))
        columns.append([column[i](1) for i in inverse])

    move = matrix.identity(ring, n) if equivariant else matrix(ring, n - 1, n)
    node_variables = ring.gens()[len(free):]
    for (i, j), variable in zip(grid, node_variables):
        move[j - 1, i - 1] = variable
    moved = move * matrix(ring, columns).transpose()

    for p, q in product(range(1, n), repeat=2):
        if b[p] <= q < b[p - 1] and b.index(q + 1) < p <= b.index(q):
            rank = sum(i <= q for i in b[:p])
            equations.extend(moved[:q, :p].minors(rank + 1))
    return ring.ideal(equations), factors, grid


def quantum_nodes(a, b, t, degree, equivariant=False):
    """Return {marked node set: positive integer multiplicity} for q^degree."""
    a, b, t, degree = map(tuple, (a, b, t, degree))
    if any(sorted(w) != list(range(1, len(w) + 1)) for w in (a, b, t)):
        raise ValueError("Expected one-line permutations")
    if any(e not in ZZ or e < 0 for e in degree):
        raise ValueError("Expected a nonnegative integral multidegree")
    n = max(2, len(a), len(b), len(t), len(degree) + 1)
    a, b, t = (w + tuple(range(len(w) + 1, n + 1)) for w in (a, b, t))
    degree = tuple(map(int, degree)) + (0,) * (n - 1 - len(degree))
    k = len(_inversions(a)) + len(_inversions(b)) - len(_inversions(t)) - 2 * sum(degree)
    if k < 0 or any(
        degree_p == 0 and not _le(sorted(a[:p]), sorted(t[:p]))
        for p, degree_p in enumerate(degree, 1)
    ):
        return {}

    # This degree bound forces the relevant stable-map locus to have positive
    # dimensional fibers, so its pushforward, and hence the coefficient, is 0.
    extended = (0,) + degree + (0,)
    if any(
        2 * degree_p - extended[i] - extended[i + 2] + (t[i] > t[i + 1])
        > (a[i] > a[i + 1]) + (b[i] > b[i + 1])
        for i, degree_p in enumerate(degree)
    ):
        return {}

    ideal, factors, grid = _incidence(a, b, t, degree, equivariant)
    ring = ideal.ring()
    for factor in factors:
        if not factor:
            return {}
        if not factor.is_constant():
            ideal = ideal.saturation(ring.ideal(factor))[0]
    leads = [tuple(g.lm().exponents()[0]) for g in ideal.groebner_basis() if g]
    frame_variables = ring.ngens() - len(grid)
    if any(not any(m) for m in leads):
        return {}

    result = {}
    for marked in combinations(range(frame_variables, ring.ngens()), k):
        multiplicity = _multiplicity(leads, [*range(frame_variables), *marked])
        if multiplicity:
            result[tuple(grid[i - frame_variables] for i in marked)] = multiplicity
    return result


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
    values = tuple(map(int, entries))
    if sorted(values) != list(range(1, len(values) + 1)):
        raise argparse.ArgumentTypeError(f"{text!r} must contain each integer from 1 to {len(values)} once")
    return values


def degree_vector(text):
    try:
        degree = tuple(int(entry) for entry in text.split(","))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("degree must be comma-separated nonnegative integers") from exc
    if not degree or any(entry < 0 for entry in degree):
        raise argparse.ArgumentTypeError("degree must be comma-separated nonnegative integers")
    return degree


def positive_sum(counts, second):
    terms = []
    for cells, multiplicity in sorted(counts.items()):
        factors = [f"(y{i} - {second}{j})" for i, j in cells]
        if multiplicity != 1 or not cells:
            factors.insert(0, str(multiplicity))
        terms.append("*".join(factors))
    return " + ".join(terms) or "0"


def quantum_monomial(degree):
    factors = [f"q{i}^{power}" if power != 1 else f"q{i}" for i, power in enumerate(degree, 1) if power]
    return "*".join(factors) or "1"


def main():
    parser = argparse.ArgumentParser(
        description="Compute positive mixed and equivariant quantum Schubert coefficients.",
        epilog=(
            "Use one-line notation (2413 or 2,4,1,3); shorter permutations are padded "
            "with fixed points. Without --degree, all degree-eligible terms are computed."
        ),
    )
    parser.add_argument("a", type=permutation, help="first factor, with parameters y")
    parser.add_argument("b", type=permutation, help="second factor, with parameters z or y")
    parser.add_argument("t", type=permutation, help="target permutation")
    parser.add_argument(
        "--degree",
        type=degree_vector,
        help="calculate only this degree, as a comma-separated vector (e.g. 1,0)",
    )
    args = parser.parse_args()
    n = max(2, len(args.a), len(args.b), len(args.t))
    if args.degree is not None and len(args.degree) != n - 1:
        parser.error(f"--degree must have {n - 1} entries for permutations padded to S_{n}")

    length_difference = (
        len(_inversions(args.a)) + len(_inversions(args.b)) - len(_inversions(args.t))
    )
    if args.degree is not None:
        degrees = [args.degree]
    else:
        max_quantum_degree = max(0, length_difference // 2)
        degrees = [
            tuple(vector)
            for total in range(max_quantum_degree + 1)
            for vector in IntegerVectors(total, n - 1)
        ]

    printed = 0
    for degree in degrees:
        mixed = quantum_nodes(args.a, args.b, args.t, degree)
        equivariant = quantum_nodes(args.a, args.b, args.t, degree, equivariant=True)
        if not mixed and not equivariant:
            continue
        print(f"Degree d={degree}; quantum monomial {quantum_monomial(degree)}")
        print(f"Mixed c^{{t,d}}(y;z): {positive_sum(mixed, 'z')}")
        print(f"Equivariant c^{{t,d}}(y;y): {positive_sum(equivariant, 'y')}")
        print()
        printed += 1
    if not printed:
        print("No nonzero degree-eligible coefficients.")


# The Sage CLI can execute .sage files in the sage.all namespace.
if __name__ in ("__main__", "sage.all"):
    main()
