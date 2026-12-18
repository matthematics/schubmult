"""Check the geometric monomial rule against independent multiplication."""

import runpy
from itertools import permutations, product
from pathlib import Path

import pytest

sage = pytest.importorskip("sage.all")
rule = runpy.run_path(str(Path(__file__).resolve().parents[2] / "examples" / "grothendieck_monomial_rule.py"))


def test_projection_needs_last_candidate():
    # On these two points of P^1, x + s*y fails for both s=0 and s=1.
    ring = sage.PolynomialRing(sage.QQ, names=("x", "y"))
    x, y = ring.gens()
    ideal = ring.ideal(x * (x + y))
    forms = rule["_find_noether_forms"](ring, ideal, 0)
    assert (ideal + ring.ideal(forms)).dimension() == 0


@pytest.mark.parametrize("n", [2, 3])
def test_all_small_triples(n):
    from schubmult import Gx, Permutation

    group = list(map(list, permutations(range(1, n + 1))))
    for u, v in product(group, repeat=2):
        expansion = Gx(Permutation(u)) * Gx(Permutation(v))
        for w in group:
            d, count = rule["coefficient"](u, v, w)
            actual = count * Gx.beta**d if count else 0
            assert actual == expansion.get(Permutation(w), 0), (u, v, w)
