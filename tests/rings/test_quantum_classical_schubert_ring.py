import subprocess
import sys

import pytest

from schubmult import AffineSignedPermutation, ClassicalSchubertRing, DSx, Permutation, QSBx, QSCx, QSDx, QuantumClassicalSchubertRing, SignedPermutation
from schubmult.mult import quantum_classical, quantum_classical_structure_constants, schubmult_classical_q
from schubmult.mult.quantum import schubmult_q_fast
from schubmult.symbolic.poly.variables import CustomGeneratingSet, GeneratingSet, MaskedGeneratingSet


@pytest.mark.parametrize(("typ", "rank"), [("B", 2), ("C", 2), ("D", 3)])
def test_divisor_fast_path_matches_peterson(typ, rank, monkeypatch):
    reference = quantum_classical._peterson_structure_constants
    monkeypatch.setattr(quantum_classical, "_peterson_structure_constants", lambda *_: pytest.fail("divisor used localization"))
    for w in SignedPermutation.all_permutations(rank):
        if typ == "D" and w.sign_changes % 2:
            continue
        v = AffineSignedPermutation(typ, rank, w)
        for i in range(rank):
            s = AffineSignedPermutation.simple(typ, rank, i)
            expected = {(x, d): c for x, d, c in reference(s, v)}
            assert quantum_classical_structure_constants(s.finite, w, rank, typ) == expected


@pytest.mark.parametrize(("typ", "rank"), [("B", 3), ("C", 3), ("D", 4)])
def test_grassmannian_ascent_matches_length_and_minimality(typ, rank):
    loc = quantum_classical._PetersonLocalization(typ, rank)
    frontier = {loc.identity}
    for _ in range(8):
        following = set()
        for v in frontier:
            for i, s in enumerate(loc.simple):
                sv = s * v
                expected = sv if sv.length > v.length and sv.is_grassmannian else None
                assert loc._grassmannian_ascent(i, v) == expected
                if expected is not None:
                    following.add(expected)
        frontier = following


@pytest.mark.parametrize(
    "typ,rank,u,v,c,qi",
    [
        ("B", 2, [-1], [-2, 1], 1, 1),
        ("C", 2, [-1], [-2, 1], 2, 1),
        ("B", 3, [1, 3, 2], [2, 3, 1], 1, 3),
        ("C", 3, [1, 3, 2], [2, 3, 1], 1, 3),
        ("D", 4, [-2, -1], [-3, -1, 2], 1, 1),
        ("D", 4, [2, 1], [3, 1, 2], 1, 2),
    ],
)
def test_quantum_divisor_squares_and_classical_limit(typ, rank, u, v, c, qi):
    Q = QuantumClassicalSchubertRing(rank, typ)
    result = Q(u) ** 2
    assert result == c * Q(v) + Q.q_var[qi]
    classical = ClassicalSchubertRing("x", typ=typ)
    expected = {w: coefficient for w, coefficient in (classical(u) ** 2).items() if w.rank <= rank}
    specialized = {w: coefficient.subs({Q.q_var[i]: 0 for i in range(1, rank + 1)}) for w, coefficient in result.items()}
    assert {w: coefficient for w, coefficient in specialized.items() if coefficient != 0} == expected


@pytest.mark.parametrize("typ", ["B", "C"])
def test_rank_one_and_nondivisor_products(typ):
    Q = QuantumClassicalSchubertRing(2, typ, q_var="z")
    q = Q.q_var
    u, v = SignedPermutation([-2, 1]), SignedPermutation([2, -1])
    assert Q(u) * Q(v) == Q([-1, -2]) + q[1] * q[2]
    assert quantum_classical_structure_constants([-1], [-1], 1, typ) == {(SignedPermutation(), (1,)): 1}
    expected = Q(u) * Q(v) + 2 * Q(v)
    assert schubmult_classical_q({u: 1, SignedPermutation(): 2}, v, 2, typ, q) == dict(expected)


def test_quantum_alphabet_can_share_primary_variable_label():
    Q = QuantumClassicalSchubertRing(1, "C", q_var="x")
    assert Q([-1]) ** 2 == Q.q_var[1] * Q.one


@pytest.mark.parametrize("u,v", [([-3, -1, 2], [-3, -1, 2]), ([-3, -2, 1], [3, -2, -1])])
def test_d3_nondivisor_quantum_products_match_a3(u, v):
    Q = QuantumClassicalSchubertRing(3, "D")
    q = Q.q_var
    node = {0: 1, 2: 2, 1: 3}

    def to_a(w):
        return Permutation.ref_product(*(node[i] for i in AffineSignedPermutation("D", 3, w).reduced_word()))

    result = Q(u) * Q(v)
    assert any(coefficient.free_symbols for coefficient in result.values())
    expected = schubmult_q_fast({to_a(u): 1}, to_a(v), q_var=CustomGeneratingSet([0, q[1], q[3], q[2]]))
    assert {to_a(w): c for w, c in result.items()} == {w: c for w, c in expected.items() if len(w) <= 4 and c != 0}


def test_ring_arithmetic_and_incompatible_inputs():
    Q = QuantumClassicalSchubertRing(2, "C")
    a, b, c = Q([-1]), Q([2, 1]), Q([-2, 1])
    assert ((a * b) * c).expand(deep=False) == (a * (b * c)).expand(deep=False)
    assert (a + 2) * b == a * b + 2 * b
    assert QuantumClassicalSchubertRing(2, "C")(a) == a
    for operation in [lambda: Q([1, 3, 2]), lambda: Q.from_dict({SignedPermutation([1, 3, 2]): 1}), lambda: a + QuantumClassicalSchubertRing(3, "C")([-1])]:
        with pytest.raises(ValueError):
            operation()
    with pytest.raises(TypeError):
        a * QuantumClassicalSchubertRing(2, "B")([-1])
    classical, quantum = DSx([]), QSCx(SignedPermutation([2, 1]), 2)
    with pytest.raises(TypeError, match="identical rings"):
        classical * quantum
    with pytest.raises(TypeError, match="identical rings"):
        quantum * classical
    with pytest.raises(ValueError):
        QuantumClassicalSchubertRing(4, "D")([-1])
    with pytest.raises(NotImplementedError):
        a.expand()
    assert str(a * a)
    assert (a * a).as_expr() is not None


@pytest.mark.parametrize(("factory", "typ", "w"), [(QSBx, "B", [-1]), (QSCx, "C", [-1]), (QSDx, "D", [-2, -1])])
def test_named_quantum_constructors(factory, typ, w):
    w = SignedPermutation(w)
    a = factory(w, 3)
    assert a == QuantumClassicalSchubertRing(3, typ)(w)
    assert a.ring is factory(w, rank=3).ring
    assert str(a) == f"QS{typ}x({w}, 3)"
    assert str(factory(w, 3, q_var="z")) == f"QS{typ}x({w}, 3, z)"


def test_maximal_isotropic_quantum_products():
    w = SignedPermutation([-2, -1])
    pt = QSCx(w, 2, parabolic=(1,))  # LG(2,4), the three-dimensional quadric
    assert pt * pt == pt.ring.q_var[1] ** 2 * pt.ring.one
    b = QSBx(w, 2, parabolic=(1,))  # OG(2,5) = P^3
    assert b * b == b.ring.q_var[1] * b.ring([-2, 1])
    for nodes, point in [((1, 2, 3), [-4, -3, -2, -1]), ((0, 2, 3), [4, -3, -2, 1])]:
        p = QSDx(SignedPermutation(point), 4, parabolic=nodes)
        assert p * p == p.ring.q_var[1] ** 2 * p.ring.one


def test_two_step_d3_agrees_with_a3_peterson_woodward():
    from schubmult.mult.quantum_double import apply_peterson_woodward

    Q = QuantumClassicalSchubertRing(3, "D", parabolic=(2,))
    w = SignedPermutation([1, -3, -2])
    node = {0: 1, 2: 2, 1: 3}

    def to_a(w):
        return Permutation.ref_product(*(node[i] for i in AffineSignedPermutation("D", 3, w).reduced_word()))

    a = to_a(w)
    expected = apply_peterson_woodward(schubmult_q_fast({a: 1}, a), [2], n=4)
    result = Q(w) ** 2
    assert any(c == Q.q_var[1] * Q.q_var[2] for c in result.values())
    assert {to_a(k): c for k, c in result.items()} == {k: c for k, c in expected.items() if c != 0}


def test_partial_flag_checks_indices_and_ambient_ring():
    w = SignedPermutation([-1])
    a = QSCx(w, 2, parabolic=(1,))
    assert str(a) == f"QSCx({w}, 2, parabolic=(1,))"
    with pytest.raises(ValueError, match="minimal"):
        QSCx(w, 2, parabolic=(0,))
    with pytest.raises(TypeError):
        a * QSCx(w, 2)
    with pytest.raises(ValueError, match="nodes"):
        quantum_classical_structure_constants(w, w, 2, parabolic=(2,))


def test_quantum_atoms_keep_basis_identity_in_sympy():
    Q = QuantumClassicalSchubertRing(2, "C")
    first, second = Q([-1]).as_expr(), Q([2, 1]).as_expr()
    assert first != second
    assert first.subs(second, 7) == first

    q = GeneratingSet("q")
    q1 = CustomGeneratingSet((q[0], q[2], q[1]))
    q2 = CustomGeneratingSet((q[0], q[1], q[2]))
    first = QSCx(SignedPermutation([-1]), 2, q_var=q1).as_expr()
    second = QSCx(SignedPermutation([-1]), 2, q_var=q2).as_expr()
    assert first != second
    assert first.subs(second, 7) == first

    masked = QSCx(SignedPermutation([-1]), 2, q_var=MaskedGeneratingSet(q, (1,))).as_expr()
    assert masked != QSCx(SignedPermutation([-1]), 2).as_expr()
    assert "q_var=" in str(masked)


def test_reject_mixed_quantum_and_classical_arithmetic_in_both_orders():
    w = SignedPermutation([-1])
    q, classical = QSCx(w, 2), ClassicalSchubertRing("x", typ="C")(w)
    for operation in (lambda: q + classical, lambda: classical + q, lambda: q - classical, lambda: classical - q):
        with pytest.raises(ValueError, match="identical rings"):
            operation()


def test_unsupported_quantum_basis_conversions_fail_explicitly():
    q = QSCx(SignedPermutation([-1]), 2)
    for operation in (q.as_classical, q.as_quantum, q.in_SEM_basis):
        with pytest.raises(NotImplementedError):
            operation()
    with pytest.raises(NotImplementedError, match="primary-variable"):
        q * q.ring.genset[1]


def test_raw_quantum_kernel_normalizes_q_alphabet_and_printing_coefficient_dict():
    w = SignedPermutation([-1])
    assert schubmult_classical_q({w: 1}, w, 1, "C", q_var="z") == {SignedPermutation(): GeneratingSet("z")[1]}
    q = QSCx(w, 2)
    assert q.as_coefficients_dict()


def test_basic_quantum_product_does_not_import_sage():
    script = """
import importlib.abc
import sys
class NoSage(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "sage" or fullname.startswith("sage."):
            raise AssertionError("basic quantum functionality must not import Sage")
sys.meta_path.insert(0, NoSage())
from schubmult import QSCx, SignedPermutation
a, b = QSCx(SignedPermutation([-2, 1]), 2), QSCx(SignedPermutation([2, -1]), 2)
assert a * b == QSCx(SignedPermutation([-1, -2]), 2) + a.ring.q_var[1] * a.ring.q_var[2]
pt = QSCx(SignedPermutation([-2, -1]), 2, parabolic=(1,))
assert pt * pt == pt.ring.q_var[1] ** 2 * pt.ring.one
"""
    subprocess.run([sys.executable, "-c", script], check=True, timeout=30)
