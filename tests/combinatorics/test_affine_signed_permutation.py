import pytest

from schubmult import AffineSignedPermutation as Affine


@pytest.mark.parametrize(
    "typ,rank,edges",
    [
        ("B", 2, {(0, 1): 4, (0, 2): 4}),
        ("C", 2, {(0, 1): 4, (1, 2): 4}),
        ("D", 4, {(0, 2): 3, (1, 2): 3, (2, 3): 3, (2, 4): 3}),
    ],
)
def test_affine_coxeter_relations(typ, rank, edges):
    identity = Affine(typ, rank)
    for i in range(rank + 1):
        si = Affine.simple(typ, rank, i)
        assert si * si == identity
        for j in range(i + 1, rank + 1):
            m = edges.get((i, j), 2)
            left = Affine.from_word(typ, rank, ([i, j] * m)[:m])
            right = Affine.from_word(typ, rank, ([j, i] * m)[:m])
            assert left == right
            assert left.length == m
    w = Affine.from_word(typ, rank, [rank, 0, 1, rank, 1, 0])
    assert w * ~w == identity
    assert len(w.reduced_word()) == w.length
    assert Affine.from_word(typ, rank, w.reduced_word()) == w


@pytest.mark.parametrize("typ,rank,word", [("B", 3, [0, 1, 2]), ("C", 3, [2, 1, 0]), ("D", 4, [0, 2, 1, 3])])
def test_peterson_lift_and_translation_factorization(typ, rank, word):
    w = Affine.from_word(typ, rank, word)
    lifted, lam = w.peterson_lift()
    translation = Affine(typ, rank, translation=lam)
    assert lifted == w * translation
    assert lifted.right_translation == lam
    assert lifted.is_grassmannian
    assert lifted.length == translation.length - w.length
    assert Affine(typ, rank, translation=lifted.translation).to_grassmannian() == lifted


def test_parabolic_reduction_accepts_one_shot_node_iterables():
    w = Affine("C", 3, [3, 2, 1])
    expected = w.parabolic_reduce((0, 1))
    actual = w.parabolic_reduce(iter((0, 1)))
    assert actual == expected
    assert actual.is_minimal((0, 1))


@pytest.mark.parametrize(
    "typ,rank,finite,translation",
    [("D", 4, [-1], ()), ("B", 2, [], (1, 0)), ("C", 2, [], (1,)), ("C", 2, [1, 3, 2], ())],
)
def test_reject_nonmembers(typ, rank, finite, translation):
    with pytest.raises(ValueError):
        Affine(typ, rank, finite, translation)
