import itertools
import pickle
from collections import deque

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation as SP

W3 = SP.all_permutations(3)


def test_length_descents_and_reduced_words_match_the_coxeter_group():
    distance = {SP([]): 0}
    queue = deque(distance)
    while queue:
        w = queue.popleft()
        for i in range(3):
            if (x := w.mul_simple(i)) not in distance:
                distance[x] = distance[w] + 1
                queue.append(x)
    assert len(distance) == len(set(W3)) == 48
    for w in W3:
        assert w.inv == distance[w]
        assert SP.ref_product(*w.reduced_word()) == w and len(w.reduced_word()) == w.inv
        assert w.descents() == {i for i in range(3) if w.mul_simple(i).inv < w.inv}
        assert w.sign_changes == list(w.reduced_word()).count(0)
    assert SP.w0(3).inv == 9


def test_group_law_on_signed_values():
    for u, v in itertools.product(W3[::5], W3[::3]):
        for i in (1, 2, 3, -1, -3):
            assert (u * v)(i) == u(v(i)) == -(u * v)(-i)
        assert u * ~u == SP([])
    assert SP([2, 1]) * Permutation([1, 3, 2]) == SP([2, 3, 1])


def test_stable_embedding_equality_and_pickling():
    assert SP([-1]) == SP([-1, 2, 3])
    assert hash(SP([-1])) == hash(SP([-1, 2]))
    assert SP([2, 1]) != Permutation([2, 1])
    assert Permutation([2, 1]) != SP([2, 1])
    assert pickle.loads(pickle.dumps(SP([3, -1, 2]))) == SP([3, -1, 2])
    assert str(SP([-2, 1])) == "(-2, 1)"


def test_grassmannian_decomposition_is_length_additive():
    assert SP.grassmannian((4, 2, 1)) == SP([-4, -2, -1, 3])
    for w in W3:
        lam, b = w.grassmannian_decomposition()
        assert SP.grassmannian(lam) * b == w
        assert SP.grassmannian(lam).inv + b.inv == w.inv


def test_bruhat_order_is_the_subword_order():
    for v in W3:
        word = v.reduced_word()
        below = {SP.ref_product(*sub) for r in range(len(word) + 1) for sub in itertools.combinations(word, r)}
        assert {u for u in W3 if u.bruhat_leq(v)} == below
