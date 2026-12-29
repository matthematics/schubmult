import pytest

from schubmult.combinatorics.set_word import SetLetter


def test_set_letter_respects_rank_boundary():
    letter = SetLetter({2}, length=2)
    assert letter.crystal_length() == 2
    assert letter.crystal_weight == (0, 1)
    assert letter.lowering_operator(2) is None
    assert letter.raising_operator(0) is None


def test_set_letter_rank_above_100():
    letter = SetLetter({101}, length=101)
    assert letter.crystal_weight == (0,) * 100 + (1,)


def test_set_letter_infers_rank_from_distinct_labels():
    letter = SetLetter(iter([3, 1, 3]))
    assert letter.crystal_length() == 3
    assert letter.crystal_weight == (1, 0, 1)
    assert SetLetter(iter([])).crystal_weight == ()
    assert SetLetter([], length=2).crystal_weight == (0, 0)


def test_set_letter_operators_preserve_unused_coordinates():
    letter = SetLetter({1, 2}, length=3)
    raised = letter.raising_operator(1)
    assert raised.crystal_weight == (1, 0, 0)
    assert raised.crystal_length() == 3
    lowered = raised.lowering_operator(1)
    assert lowered.crystal_weight == letter.crystal_weight
    assert lowered.crystal_length() == 3


@pytest.mark.parametrize(("labels", "length"), [([], -1), ([-1], 2), ([0], None), ([1], 0), ([3], 2)])
def test_set_letter_rejects_invalid_rank_or_labels(labels, length):
    with pytest.raises(ValueError):
        SetLetter(labels, length=length)
