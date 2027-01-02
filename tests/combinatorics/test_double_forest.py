from itertools import combinations

import pytest

from schubmult.abc import x, y
from schubmult.combinatorics.double_forest import (
    _forest_subword_indices,
    canonical_forest_from_word,
    double_forest_polynomial,
    forest_from_code,
    letter_weight,
    long_word,
    reflection_subword_polynomial,
    sylvester_word,
)
from schubmult.symbolic import expand


def _exhaustive_forest_polynomial(code, n):
    forest = forest_from_code(code)
    target = canonical_forest_from_word(sylvester_word(forest))
    word = long_word(n)
    total = 0
    for indices in combinations(range(len(word)), sum(code)):
        values = [word[index]["value"] for index in indices]
        if canonical_forest_from_word(values) != target:
            continue
        weight = 1
        for index in indices:
            weight *= letter_weight(word[index], x, y)
        total += weight
    return expand(total)


@pytest.mark.parametrize(
    ("code", "n"),
    [
        ([], 1),
        ([0, 1, 0, 1], 4),
        ([0, 1, 0, 1, 0], 4),
    ],
)
def test_forest_subword_pruning_matches_exhaustive_enumeration(code, n):
    expected = _exhaustive_forest_polynomial(code, n)
    assert expand(double_forest_polynomial(code, x, y, n=n) - expected) == 0
    assert expand(reflection_subword_polynomial(code, x, y, n=n) - expected) == 0


def test_forest_subword_pruning_preserves_inferred_rank_and_rank_error():
    code = [0, 1, 0, 1]
    assert expand(double_forest_polynomial(code, x, y) - double_forest_polynomial(code, x, y, n=4)) == 0
    assert expand(reflection_subword_polynomial(code, x, y) - reflection_subword_polynomial(code, x, y, n=4)) == 0

    with pytest.raises(ValueError, match=r"n=3 too small; need n >= 4"):
        double_forest_polynomial(code, x, y, n=3)
    with pytest.raises(ValueError, match=r"n=3 too small; need n >= 4"):
        reflection_subword_polynomial(code, x, y, n=3)


def test_schubert_mode_still_scans_general_reduced_words():
    from schubmult import Permutation, uncode

    code = [0, 1, 0, 1]
    n = 4
    perm = uncode(code)
    word = long_word(n)
    expected = 0
    for indices in combinations(range(len(word)), sum(code)):
        values = tuple(word[index]["value"] for index in indices)
        if Permutation.ref_product(*values) != perm:
            continue
        weight = 1
        for index in indices:
            weight *= letter_weight(word[index], x, y)
        expected += weight

    actual = reflection_subword_polynomial(code, x, y, n=n, mode="schubert")
    assert expand(actual - expected) == 0


def test_pruned_search_matches_issue_232_candidate_and_survivor_counts():
    code = [0, 0, 0, 0, 4]
    n = 8
    forest = forest_from_code(code)
    target_values = sylvester_word(forest)
    target = canonical_forest_from_word(target_values)
    word = long_word(n)
    candidates = tuple(_forest_subword_indices(word, target_values))
    assert len(candidates) == 19_305

    accepted = []
    expected = 0
    for indices in candidates:
        values = [word[index]["value"] for index in indices]
        if canonical_forest_from_word(values) != target:
            continue
        accepted.append(indices)
        weight = 1
        for index in indices:
            weight *= letter_weight(word[index], x, y)
        expected += weight

    assert len(accepted) == 321
    actual = double_forest_polynomial(code, x, y, n=n)
    assert expand(actual - expected) == 0
