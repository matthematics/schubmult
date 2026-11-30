"""Exhaustively check the Molev-Sagan two-step diamond rule at a fixed n.

Run from the repository root, e.g. ``python verify_ms_twostep.py 4``, with
schubmult installed. No Sage or pytest is needed. For every 0 < a < b < n
and every ordered triple of 012-strings for Fl(a,b;n), compare the diamond
sum to the coefficient of S_w(x;y) in S_u(x;y) S_v(x;z), as polynomials.
This checks only w in the specified finite flag variety, not stable outputs
outside S_n. Exit 1 and print the first counterexample on a mismatch.
"""

import argparse
import sys
from collections import defaultdict
from itertools import combinations

from schubmult import GeneratingSet, Permutation
from schubmult.mult.double import schubmult_double
from schubmult.symbolic import S, expand


def cell_options():
    """Index (SW, SE, equivariant) choices by the incoming (NW, NE) labels."""
    # Cyclic edge order: (NW, horizontal, NE) above, (horizontal, SW, SE) below.
    seeds = (
        ("0", "0", "0"), ("1", "1", "1"), ("2", "2", "2"),
        ("0", "1", "10"), ("0", "2", "20"), ("1", "2", "21"),
        ("10", "2", "2(10)"), ("0", "21", "(21)0"),
    )
    triangles = sorted({t[i:] + t[:i] for t in seeds for i in range(3)})
    cells = defaultdict(list)
    for nw, mid, ne in triangles:
        for top, sw, se in triangles:
            if mid == top:
                cells[nw, ne].append((sw, se, False))

    # Buch, arXiv:1401.3065, section 2.2: all eight vertical rhombi.
    for nw, ne in (
        ("0", "1"), ("1", "2"), ("0", "2"), ("10", "2"),
        ("0", "21"), ("10", "21"), ("0", "2(10)"), ("(21)0", "2"),
    ):
        cells[nw, ne].append((ne, nw, True))
    return dict(cells)


def words_and_permutations(n, a, b):
    """Choose zero and one positions; their sorted positions form the first two blocks of w."""
    positions = range(1, n + 1)
    for zeros in combinations(positions, a):
        rest = [i for i in positions if i not in zeros]
        for ones in combinations(rest, b - a):
            twos = tuple(i for i in rest if i not in ones)
            word = "".join("0" if i in zeros else "1" if i in ones else "2" for i in positions)
            yield word, Permutation(zeros + ones + twos)


def diamond_coefficients(identity, u, v, cells, weights):
    """Fill the diamond row by row; sum weights by outgoing word w."""
    n = len(identity)
    nw, sw = u[::-1], v[::-1]
    incoming = list(identity)  # NE labels for the next cell in each column
    east = [""] * n
    coefficients = defaultdict(lambda: S.Zero)

    def visit(index, west, weight):
        if index == n * n:
            coefficients["".join(reversed(east))] += weight
            return
        r, c = divmod(index, n)
        north = incoming[c]
        for south, right, equivariant in cells.get((nw[r] if c == 0 else west, north), ()):
            if r == n - 1 and south != sw[c]:
                continue
            if c == n - 1:
                if right not in ("0", "1", "2"):
                    continue
                east[r] = right
            incoming[c] = south
            visit(index + 1, right, weight * weights[r][c] if equivariant else weight)
        incoming[c] = north

    visit(0, "", S.One)
    return coefficients


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="ambient permutation size (at least 3); start with 3 or 4")
    args = parser.parse_args()
    n = args.n
    if n < 3:
        parser.error("n must be at least 3 for a two-step flag variety")

    y, z = GeneratingSet("y"), GeneratingSet("z")
    weights = [[y[n - r] - z[n - c] for c in range(n)] for r in range(n)]
    cells = cell_options()
    total = 0
    for a, b in combinations(range(1, n), 2):
        flags = dict(words_and_permutations(n, a, b))
        identity = "0" * a + "1" * (b - a) + "2" * (n - b)
        print(f"Fl({a},{b};{n}): checking {len(flags) ** 3:,} triples", flush=True)
        for u_word, u in flags.items():
            for v_word, v in flags.items():
                product = schubmult_double({u: S.One}, v, y, z)
                puzzles = diamond_coefficients(identity, u_word, v_word, cells, weights)
                for w_word, w in flags.items():
                    expected = product.get(w, S.Zero)
                    actual = puzzles.get(w_word, S.Zero)
                    difference = expand(actual - expected)
                    if difference != 0:
                        print(
                            f"FAIL Fl({a},{b};{n}), 012-strings u={u_word}, v={v_word}, w={w_word}\n"
                            f"  diamond: {expand(actual)}\n  schubmult_double: {expand(expected)}\n"
                            f"  diamond - schubmult_double: {difference}",
                            file=sys.stderr,
                        )
                        return 1
                    total += 1
    print(f"PASS: {total:,} exact mixed coefficient checks at n={n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
