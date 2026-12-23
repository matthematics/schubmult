"""Tests for ``schubmult.mult._accel`` (the compiled ``schubmult_cpp`` dispatch layer)."""

import sys
import warnings

import sympy

from schubmult import GeneratingSet, Permutation
from schubmult.combinatorics.permutation import s
from schubmult.mult import _accel
from schubmult.mult import classical_single
from schubmult.combinatorics.signed_permutation import SignedPermutation as SP
from schubmult.mult.double import schubmult_double, schubmult_double_alt_from_elems, schubmult_double_from_elems
from schubmult.symbolic.common_polys import elem_sym_poly
from schubmult.symbolic.poly.variables import CustomGeneratingSet, MaskedGeneratingSet
from schubmult.abc import y, z
from schubmult.symbolic.poly.schub_poly import _vars

q = _vars.q_var


def test_available_in_normal_environment():
    assert _accel.available is True


def test_is_int():
    assert _accel._is_int(3) is True
    assert _accel._is_int(sympy.Integer(3)) is True
    assert _accel._is_int(sympy.Rational(1, 2)) is False
    assert _accel._is_int(sympy.Symbol("a")) is False


def test_call_falls_back_to_none_when_extension_raises_runtime_error():
    from schubmult import schubmult_cpp as cpp

    n = cpp.MAXN + 2
    big_v = list(range(n, 0, -1))
    assert _accel._call(cpp.schubmult_py, {tuple(range(1, n + 1)): 1}, big_v) is None


def test_schubmult_py_non_int_coefficient_returns_none():
    d = {Permutation([2, 1]): sympy.Symbol("a")}
    assert _accel.schubmult_py(d, [2, 1]) is None


def test_schubmult_py_int_coefficient_direct_call():
    u, v = Permutation([2, 1]), Permutation([2, 1])
    assert _accel.schubmult_py({u: 1}, v) == {Permutation([3, 1, 2]): 1}


def test_classical_pieri_actions_match_python_and_fall_back(monkeypatch):
    bcd = [SP([]), SP([-1]), SP([2, -1])]
    d_type = [SP([]), SP([-2, -1]), SP([2, 1])]
    cases = []
    for v in bcd:
        for k in range(3):
            for p in range(min(k, 2) + 1):
                cases.append(("theta", tuple(v), k, p, _accel.classical_theta_pieri(tuple(v), k, p)))
                cases.append(("elem_c", tuple(v), k, p, _accel.classical_elem_pieri(tuple(v), k, p, "C")))
    for v in d_type:
        for k in range(3):
            for p in range(min(k, 2) + 1):
                cases.append(("elem_d", tuple(v), k, p, _accel.classical_elem_pieri(tuple(v), k, p, "D")))
        for p in range(3):
            cases.append(("qrow_d", tuple(v), 0, p, _accel.classical_d_qrow(tuple(v), p)))
        for a in range(2):
            cases.append(("chevalley_d", tuple(v), a, 0, _accel.classical_d_chevalley(tuple(v), a)))

    # Mixed signs and ranks, so merged chains cancel and type D rows split into several rank-m groups.
    states = {
        "C": {(2, -1): 2, (-2, 1): -1, (-1, 3, -2): 3, (1, -3, -2): -1, (-2, -1, 4, 3): 1},
        "D": {(-2, -1): 2, (2, 1): -1, (-2, 1, -3): 3, (1, -3, -2): -1, (-1, -2, 4, 3): 1},
    }
    native_rows = {(typ, p): _accel.classical_row_pieri(state, p, typ) for typ, state in states.items() for p in range(1, 4)}
    assert _accel.classical_theta_pieri((), _accel._cpp.MAXN, 1) is None

    monkeypatch.setattr(_accel, "available", False)
    for cached in (
        classical_single._theta,
        classical_single._elem,
        classical_single._d_chevalley,
        classical_single._d_elem,
        classical_single._d_qrow,
    ):
        cached.cache_clear()

    for kind, v, k, p, native in cases:
        if kind == "theta":
            python = classical_single._theta_python(v, k, p)
        elif kind == "elem_c":
            python = classical_single._elem_python(v, k, p)
        elif kind == "elem_d":
            python = classical_single._d_elem_python(v, k, p)
        elif kind == "qrow_d":
            python = classical_single._d_qrow_python(v, p)
        else:
            python = classical_single._d_chevalley_python(v, k)
        assert dict(native) == dict(python), (kind, v, k, p)

    for (typ, p), native in native_rows.items():
        python = {}
        for v, c in states[typ].items():
            action = classical_single._d_qrow_python(v, p) if typ == "D" else classical_single._theta_python(v, 0, p)
            for w, m in action:
                python[w] = python.get(w, 0) + c * m
        python = {w: c for w, c in python.items() if c}
        merged = classical_single._row(states[typ], p, typ == "D")
        assert dict(native) == python == merged, (typ, p)


def test_schubmult_double_direct_call():
    u, v = Permutation([2, 1, 3]), Permutation([1, 3, 2])
    assert _accel.schubmult_double({u: 1}, v, y, z) == schubmult_double({u: 1}, v, y, z)


def test_schubmult_q_fast_int_and_fractional_coefficients():
    u = v = Permutation([2, 1])
    int_res = _accel.schubmult_q_fast({u: 1}, v, q)
    frac_res = _accel.schubmult_q_fast({u: sympy.Rational(1, 2)}, v, q)
    assert frac_res == {w: c / 2 for w, c in int_res.items()}


def test_schubmult_q_fast_quantum_pieri_weights():
    # Swapping 4 with 1 crosses both intermediate values; swapping 4 with 3 is blocked by 2.
    result = _accel.schubmult_q_fast({Permutation([4, 2, 3, 1]): 1}, Permutation([2, 1]), q)
    assert result == {Permutation([]): q[1] * q[2] * q[3], Permutation([2, 4, 3, 1]): q[1], Permutation([5, 2, 3, 1, 4]): 1}


def test_schubmult_q_fast_fractional_coefficient_none_on_oversized_permutation():
    from schubmult import schubmult_cpp as cpp

    n = cpp.MAXN + 2
    big_v = tuple(range(n, 0, -1))
    u = Permutation([2, 1])
    assert _accel.schubmult_q_fast({u: sympy.Rational(1, 2)}, big_v, q) is None


def test_schubmult_q_double_fast_direct_call():
    from schubmult.mult.quantum_double import schubmult_q_double_fast

    u, v = Permutation([2, 1]), Permutation([2, 1])
    assert _accel.schubmult_q_double_fast({u: 1}, v, y, z, q) == schubmult_q_double_fast({u: 1}, v, y, z, q)


def test_native_quantum_double_uses_uncached_generators():
    # The divisor square needs y_11, z_10 and q_10 on the very first call.
    left, right, quantum = (GeneratingSet(name) for name in ("native_y", "native_z", "native_q"))
    u = s(10)
    result = _accel.schubmult_q_double_fast({u: 1}, u, left, right, quantum)
    assert result is not None
    assert result[u] == sum(left[u[j]] - right[j + 1] for j in range(10))
    assert result[Permutation([])] == quantum[10]


def test_native_double_distinguishes_masked_and_finite_generators():
    base = GeneratingSet("native_masked")
    left = MaskedGeneratingSet(base, range(1, 10))
    right = CustomGeneratingSet((0, 3))
    u = s(1)
    result = _accel.schubmult_double({u: 1}, u, left, right)
    assert result is not None
    assert result[u] == base[11] - 3
    # The same index really is unavailable in the finite alphabet.
    assert _accel.schubmult_double({u: 1}, u, right, right) is None


def test_schubmult_double_from_elems_matches_schubmult_double():
    u, v = Permutation([2, 1, 3]), Permutation([1, 3, 2])
    d = {u: 1}
    assert schubmult_double_from_elems(d, v, y, z, elem_sym_poly) == schubmult_double(d, v, y, z)
    assert schubmult_double_alt_from_elems(d, v, y, z, elem_sym_poly) == schubmult_double(d, v, y, z)


def test_no_cpp_env_var_warns_and_disables_extension(monkeypatch):
    # reimport in-process (rather than via subprocess) so coverage instrumentation sees it
    import schubmult.mult as mult_pkg

    monkeypatch.setenv("SCHUBMULT_NO_CPP", "1")
    sys.modules.pop("schubmult.mult._accel", None)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            import schubmult.mult._accel as reimported
            assert reimported.available is False
            assert any("SCHUBMULT_NO_CPP" in str(w.message) for w in caught)
    finally:
        # undo the reimport's side effect of overwriting schubmult.mult._accel with the stub
        sys.modules["schubmult.mult._accel"] = _accel
        mult_pkg._accel = _accel
