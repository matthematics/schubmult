"""The Sage Schubert bialgebra and its duality with fixed-variable polynomials."""

import pytest

pytest.importorskip("sage.all")

from sage.all import QQ, ZZ, Bialgebras, GF, tensor
from sage.misc.sage_unittest import TestSuite as SageTestSuite

from schubmult import AGx, ASx, FA, WordBasis
from schubmult.sage import PolynomialAlgebra, SchubertBialgebra
from schubmult.symbolic import Symbol


def test_word_bialgebra():
    A = SchubertBialgebra(ZZ)
    W = A.word()
    SageTestSuite(A).run(raise_on_failure=True)
    assert A in Bialgebras(ZZ).Cocommutative()
    assert W in Bialgebras(ZZ).WithBasis().Graded()
    assert W[()] == W.one() != W[0] == A.algebra_generators()[0]
    assert W[1] * W[0] == W[1, 0] != W[0] * W[1]
    assert W[0].coproduct() == tensor([W[0], W[0]])
    assert W[2].coproduct() == tensor([W[0], W[2]]) + tensor([W[1], W[1]]) + tensor([W[2], W[0]])
    assert W[1, 0].coproduct() == tensor([W[0, 0], W[1, 0]]) + tensor([W[1, 0], W[0, 0]])
    assert W[2, 0, 1].coproduct() == W[2].coproduct() * W[0, 1].coproduct()
    assert (W.one() + 2 * W[0] - W[0, 0] + W[1, 0]).counit() == 2
    assert W[1, 0].coproduct_iterated(2) == sum(tensor([W[a, 0], W[b, 0], W[c, 0]]) for a, b, c in [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
    with pytest.raises(ValueError):
        W[1, -1]


def test_schubert_indices_and_skew():
    A = SchubertBialgebra(QQ)
    W, S = A.word(), A.schubert()
    w = [2, 1, 3]
    assert S[w] == S[2, 1] == S[[2, 1], 1] != S[w, 2]
    assert W(S(w, 2)) == W[1, 0] - W[0, 1]
    assert S(A.composition_schubert()[1, 0]) == S[w, 2]
    assert S[[], 2] == S(W[0, 0]) != S.one()
    assert S[w, 2] / [2, 1] == S[[], 2]
    assert W(S[w, 2] / 2) == (W[1, 0] - W[0, 1]) / 2
    with pytest.raises(ValueError, match="descent"):
        S[[1, 3, 2], 1]
    with pytest.raises(ValueError):
        A.elementary()[(2, 0), 2]


@pytest.mark.parametrize("name", SchubertBialgebra(QQ).basis_names())
def test_realizations(name):
    A = SchubertBialgebra(QQ)
    W, B = A.word(), A.basis(name)
    SageTestSuite(B).run(raise_on_failure=True)
    f = W.one() + W[1, 1] - 2 * W[0, 1] + W[0]
    g = W[1] + W[0]
    assert W(B(f)) == f
    assert W(B(f) * B(g)) == f * g
    assert B(f).counit() == f.counit()
    assert W.tensor_square()(B(f).coproduct()) == f.coproduct()
    assert W.tensor_square()(B(f).bcoproduct()) == f.bcoproduct()
    assert B(f).coproduct().parent() is B.tensor_square()


@pytest.mark.parametrize("name", PolynomialAlgebra(QQ, 2).basis_names())
def test_dual_bases(name):
    P = PolynomialAlgebra(QQ, 2).basis(name)
    B = P.dual_basis()
    assert B.dual_basis(2) is P
    if name in ("schubert", "grothendieck"):
        keys = [(1, 3, 2), (2, 3, 1)]
    else:
        keys = [(0, 1), (1, 1)]
    duals = [B[k, 2] if name in ("schubert", "grothendieck", "elementary") else B[k] for k in keys]
    p = P[keys[0]] - 3 * P[keys[1]]
    assert duals[0].pairing(p) == 1
    assert p.apply_dual_element(duals[1]) == -3


def test_coproduct_is_adjoint_to_polynomial_multiplication():
    S = SchubertBialgebra(ZZ).schubert()
    P = PolynomialAlgebra(QQ, 2).schubert()
    f = S[[2, 3, 1], 2] + 3 * S[[3, 1, 2], 2] + S[[2, 1], 1]
    a, b = P[2, 1], P[1, 3, 2] / 2
    pairing = sum(c * S[i].pairing(a) * S[j].pairing(b) for (i, j), c in f.coproduct())
    assert pairing == f.pairing(a * b) == 2
    assert f.pairing(a) == 0
    assert f.pairing(PolynomialAlgebra(QQ).schubert()[2, 1]) == 1


def test_native_round_trips():
    A = SchubertBialgebra(QQ)
    assert FA.to_sage() is A.word()
    assert ASx.to_sage() is A.schubert()
    f = FA(1, 0) + Symbol("t") * FA(1) - FA.one
    assert FA.from_sage(f.to_sage()) == f
    g = ASx([2, 1], 2) + ASx([], 3)
    assert ASx.from_sage(g.to_sage()) == g
    assert A.word().tensor_square()(g.to_sage().coproduct()) == g.change_basis(WordBasis).to_sage().coproduct()
    h = AGx([2, 3, 1], 2)
    assert A.word()(h.to_sage()) == h.change_basis(WordBasis).to_sage()
    assert AGx.from_sage(h.to_sage()) == h
    with pytest.raises(TypeError):
        FA.from_sage(PolynomialAlgebra(QQ, 2).key()[0, 1])


def test_word_operations_over_sage_scalars():
    R = QQ["t"]
    t = R.gen()
    A = SchubertBialgebra(R)
    S, W = A.schubert(), A.word()
    f = t * S(W[1, 0]) + S(W[1, 2])
    assert W(f.prefix(1)) == (t + 1) * W[1]
    assert W(f.suffix(1)) == t * W[0] + W[2]
    assert W(f.inject(1, W[3])) == t * W[1, 3, 0] + W[1, 3, 2]
    assert W.tensor_square()(f.factorize(1)) == tensor([W[1], t * W[0] + W[2]])
    assert W(f.remove_zeros(t)) == t**2 * W[1] + W[1, 2]
    assert W[2, 1].internal_product(W[1, 2]) == W[2, 1] + W[1, 1, 1]
    F = SchubertBialgebra(GF(2))
    assert F.word()(F.elementary()(F.word()[1, 1])) == F.word()[1, 1]
