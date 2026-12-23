"""Independent exact check for quantum_placements.tex (standard Python 3.10+).

Solve the Laurent gluing equation first, then take a mod-two exterior
product. Compare to multiplication reconstructed solely from quantum Monk
operators. Neither side imports quantum_layers, schubmult or Sage.
Use --intervals for the separate checks of the thin interval formulas.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb


def inversions(w):
    return [(i, j) for i, j in combinations(range(len(w)), 2) if w[i] > w[j]]


def monomial_sum(a, b):
    return tuple(x+y for x, y in zip(a, b))


def monk_products(n):
    """Yield (left factor, table indexed by right factor) over Z[q]."""
    identity = tuple(range(1, n+1))
    zero = (0,) * (n-1)
    length = {w: len(inversions(w)) for w in permutations(identity)}
    edges = defaultdict(list)
    for w in length:
        for i, j in combinations(range(n), 2):
            v = w[:i] + (w[j],) + w[i+1:j] + (w[i],) + w[j+1:]
            diff = length[v] - length[w]
            if diff not in (1, 1 - 2*(j-i)):
                continue
            shift = zero if diff == 1 else tuple(int(i <= h < j) for h in range(n-1))
            for k in range(i, j):
                edges[w, k].append((v, shift))

    # Isolate a single unknown in a divisor product, checking that the
    # resulting identities really give every basis element in these ranks.
    known = {identity}
    recipes = []
    while len(known) < len(length):
        before = len(known)
        for (x, k), terms in edges.items():
            if x not in known:
                continue
            unknown = [(w, d) for w, d in terms if w not in known]
            if len(unknown) == 1 and unknown[0][1] == zero:
                w = unknown[0][0]
                recipes.append((w, x, k, [(v, d) for v, d in terms if v != w]))
                known.add(w)
        if before == len(known):
            raise ArithmeticError("Monk equations did not isolate every class")

    for u in length:
        table = {identity: {(u, zero): 1}}
        for w, x, k, subtract in recipes:
            result = Counter()
            for (v, d), coefficient in table[x].items():
                for t, shift in edges[v, k]:
                    result[t, monomial_sum(d, shift)] += coefficient
            for v, shift in subtract:
                for (t, d), coefficient in table[v].items():
                    result[t, monomial_sum(d, shift)] -= coefficient
            table[w] = {key: value for key, value in result.items() if value}
        yield u, table


def extend(terms, x=(), y=()):
    """Multiply a sparse linear form by one monomial on each side."""
    return {(col, tuple(sorted(a+x)), tuple(sorted(b+y))) for col, a, b in terms}


@lru_cache(None)
def gluing(d):
    """Return the free sections, obstruction rows and evaluations at 0,1,infinity."""
    a = [l-r for l, r in zip((0,)+d, d+(0,))]
    n = len(a)
    finite, infinity = {}, {}
    holes = []
    count = 0
    for i, j in sorted(combinations(range(n), 2), key=lambda ij: ij[0]-ij[1]):
        # In characteristic two: z^a_i P_ji + z^a_j Q_ji = rhs.
        # All coefficients on the right come from strictly longer intervals.
        rhs = defaultdict(set)
        for h in range(i):
            for power, form in finite[h, j].items():
                for t in range(a[h]+1, a[i]):
                    rhs[power+t] ^= extend(form, y=((3, h, i, t),))
        for h in range(j+1, n):
            for power, form in infinity[i, h].items():
                for t in range(a[j]+1, a[h]):
                    rhs[power+t] ^= extend(form, x=((3, j, h, t),))
        P, Q = {}, {}
        for t in range(a[i], a[j]+1):
            P[t-a[i]] = {(count, (), ())}
            count += 1
            Q[t-a[j]] = rhs.pop(t, set()) ^ P[t-a[i]]
        for t in range(a[j]+1, a[i]):
            holes.append(rhs.pop(t, set()))
        for t, form in rhs.items():
            if t >= a[i]:
                P[t-a[i]] = form
            else:
                Q[t-a[j]] = form
        finite[i, j], infinity[i, j] = P, Q

    at_one = {}
    for ij, values in finite.items():
        at_one[ij] = set()
        for form in values.values():
            at_one[ij] ^= form
    at_zero = {ij: p.get(0, set()) for ij, p in finite.items()}
    at_infty = {ij: q.get(0, set()) for ij, q in infinity.items()}
    return count, holes, (at_zero, at_one, at_infty)


@lru_cache(None)
def marked(d, e, p, q):
    # Lower entry (q,p) of X^e times the evaluation times Y^e.
    row = set()
    for (i, j), form in gluing(d)[2][e].items():
        if j >= q and i <= p:
            x = ((e, q, j),) if q != j else ()
            y = ((e, i, p),) if i != p else ()
            row ^= extend(form, x, y)
    return row


def cech_rank(u, v, w, d):
    count, holes, _ = gluing(d)
    rows = holes.copy()
    for e, sigma in enumerate((u, v, tuple(len(w)+1-i for i in w))):
        rows.extend(marked(d, e, p, q) for p, q in inversions(sigma))
    if len(rows) != count:
        raise ValueError("Not a size-compatible term")

    # A repeated or zero column already forces the exterior product to vanish.
    columns = [set() for _ in range(count)]
    for r, row in enumerate(rows):
        for col, x, y in row:
            columns[col].add((r, x, y))
    if not all(columns) or len({frozenset(c) for c in columns}) != count:
        return 0
    wedge = {(0, (), ())}
    for row in sorted(rows, key=len):
        next_wedge = set()
        for mask, xs, ys in wedge:
            for col, x, y in row:
                if not mask & (1 << col):
                    term = mask | (1 << col), tuple(sorted(xs+x)), tuple(sorted(ys+y))
                    next_wedge.symmetric_difference_update((term,))
        wedge = next_wedge
        if not wedge:
            return 0

    # Reduce the transpose of the word matrix.
    supports = defaultdict(set)
    for _, x, y in wedge:
        supports[x].add(y)
    pivots = {}
    for row in supports.values():
        while row and max(row) in pivots:
            row ^= pivots[max(row)]
        if row:
            pivots[max(row)] = row
    return len(pivots)


def verify(n):
    length = {p: len(inversions(p)) for p in permutations(range(1, n+1))}
    degrees = defaultdict(list)
    top = max(length.values())
    for d in product(range(top+1), repeat=n-1):
        if sum(d) <= top:
            degrees[2*sum(d)].append(d)
    stats = Counter()
    sample = (3, 2, 1, 5, 4)
    for u, table in monk_products(n):
        for v, expected in table.items():
            if n <= 4 or u == v == sample:
                tests = ((w, d) for w in length for d in degrees[length[u]+length[v]-length[w]])
            else:
                tests = (key for key, value in expected.items() if value >= 2)
            for w, d in tests:
                actual = cech_rank(u, v, w, d)
                if actual != expected.get((w, d), 0):
                    raise AssertionError((u, v, w, d, actual, expected.get((w, d), 0)))
                stats[actual] += 1
    print(f"S_{n}: {stats.total()} comparisons; coefficient frequencies {dict(sorted(stats.items()))}")


def iterated_product(tables, factors):
    result = tables[factors[0]][factors[1]]
    for v in factors[2:]:
        terms = Counter()
        for (u, d), multiplicity in result.items():
            for (w, shift), coefficient in tables[u][v].items():
                terms[w, monomial_sum(d, shift)] += multiplicity * coefficient
        result = terms
    return result


def interval_prediction(n, delta):
    """The formulas in ranks 3 and 4, with zero-based interval endpoints."""
    h, k = -delta[0, 1], -delta[n-2, n-1]
    if n == 3:
        return comb(h+k, h) if min(h, k) >= 0 else 0
    if n != 4 or delta[0, 3]:
        raise ValueError("Expected rank four with balanced outer interval")
    p, q = delta[0, 2]-h, delta[1, 3]-k
    if min(h, k, p, q) < 0:
        return 0
    if p*q == 0:
        return comb(h+p, p) * comb(k+q, q)
    if p != 1 or q != 1 or h != k:
        raise AssertionError(delta)
    return (h+1)*(h+2)


def verify_intervals():
    for n, limit in ((3, 8), (4, 3)):
        tables = dict(monk_products(n))
        inv = {v: inversions(v) for v in tables}
        inputs = [v for v in tables if inv[v]]
        pairs = list(combinations(range(n), 2))
        bound = limit * len(pairs) // 2
        degrees = defaultdict(list)
        for d in product(range(bound+1), repeat=n-1):
            if sum(d) <= bound:
                a = [x-y for x, y in zip((0, *d), (*d, 0))]
                degrees[2*sum(d)].append((d, a))
        total = 0
        for r in range(2, limit+1):
            for factors in combinations_with_replacement(inputs, r):
                reference = iterated_product(tables, factors)
                counts = Counter(ij for v in factors for ij in inv[v])
                for w, boxes in inv.items():
                    for d, a in degrees[counts.total()-len(boxes)]:
                        if n == 4 and a[3]-a[0] + ((0, 3) in boxes) != counts[0, 3]:
                            continue
                        delta = {(i, j): a[j]-a[i]+((i, j) in boxes)-counts[i, j] for i, j in pairs}
                        predicted = interval_prediction(n, delta)
                        if predicted != reference.get((w, d), 0):
                            raise AssertionError((factors, w, d, predicted, reference.get((w, d), 0)))
                        total += 1
        print(f"S_{n}: {total} interval comparisons, no disagreements")

    for h in range(7):
        result = iterated_product(tables, [(3, 1, 4, 2)]*(2*h+3))
        actual = result.get(((4, 2, 3, 1), (h+1, h, h+1)), 0)
        if actual != (h+1)*(h+2):
            raise AssertionError((h, actual))
    factors = [(1, 3, 5, 4, 2), (5, 2, 3, 4, 1), (4, 3, 1, 2, 5)]
    result = iterated_product(dict(monk_products(5)), factors)
    actual = result.get(((4, 5, 3, 1, 2), (1, 1, 1, 1)), 0)
    if actual != 2:
        raise AssertionError((factors, actual))
    print("S_4 interacting family (h=0,...,6) and S_5 long transfer agree")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", action="store_true", help="test the interval formulas instead")
    if parser.parse_args().intervals:
        verify_intervals()
    else:
        for rank in (3, 4, 5):
            verify(rank)
