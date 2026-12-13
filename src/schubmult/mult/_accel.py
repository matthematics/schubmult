"""C++ multiplication kernels (the ``schubmult_cpp`` extension, built from ``cpp/`` by setup.py).

``schubmult_py``, the classical B/C/D Pieri actions, ``schubmult_double``, ``schubmult_q_fast``,
``schubmult_q_double_fast`` and the ``*_from_elems`` kernels dispatch here. The extension is a
required part of the package; the pure-Python kernels remain as the fallback when a classical
signed action exceeds the compiled MAXN or native integer range (the wrappers return ``None``).
Set ``SCHUBMULT_NO_CPP=1`` to force the Python kernels.
"""

import os
import warnings

if os.environ.get("SCHUBMULT_NO_CPP"):
    _cpp = None
    warnings.warn(
        "schubmult: SCHUBMULT_NO_CPP is set; classical B/C/D Pieri, schubmult_py/"
        "schubmult_double/schubmult_q_fast/"
        "schubmult_q_double_fast will use the (much slower) pure-Python kernels.",
        RuntimeWarning,
        stacklevel=2,
    )
else:
    try:
        from schubmult import schubmult_cpp as _cpp
    except ImportError as e:
        raise ImportError("the schubmult_cpp extension is missing; reinstall the package (`pip install .`), which compiles it") from e

available = _cpp is not None


def _is_int(x):
    """Whether ``x`` is (numerically) an integer."""
    try:
        return int(x) == x
    except Exception:
        return False


def _call(f, *args):
    """Call an extension function; return ``None`` on its native-kernel fallback signal."""
    # RuntimeError is the extension's size or integer range signal; let the caller fall back
    try:
        return f(*args)
    except RuntimeError:
        return None


def schubmult_py(perm_dict, v):
    """C++ ``schubmult_py``; returns ``None`` if any coefficient is non-integer or the size exceeds ``MAXN``."""
    if not all(_is_int(c) for c in perm_dict.values()):
        return None
    return _call(_cpp.schubmult_py, {k: int(c) for k, c in perm_dict.items()}, v)


def schubmult_py_transition(perm_dict, v):
    """C++ transition + Monk kernel; same contract as `schubmult_py`."""
    if not all(_is_int(c) for c in perm_dict.values()):
        return None
    return _call(_cpp.schubmult_py_transition, {k: int(c) for k, c in perm_dict.items()}, v)


def schubmult_py_hybrid(perm_dict, v):
    """C++ cost-model dispatch between the v-path and transition kernels; same contract as `schubmult_py`."""
    if not all(_is_int(c) for c in perm_dict.values()):
        return None
    return _call(_cpp.schubmult_py_hybrid, {k: int(c) for k, c in perm_dict.items()}, v)


def classical_theta_pieri(v, k, p):
    """C++ type B/C increasing-label Bruhat-chain action as ``((perm, coeff), ...)``."""
    return _call(_cpp.classical_theta_pieri, v, k, p)


def classical_elem_pieri(v, k, p, typ):
    """C++ classical B/C/D elementary Pieri action as ``((perm, coeff), ...)``."""
    return _call(_cpp.classical_elem_pieri, v, k, p, typ)


def classical_d_chevalley(v, a):
    """C++ type D Chevalley action; ``None`` outside the compiled rank."""
    return _call(_cpp.classical_d_chevalley, v, a)


def classical_d_qrow(v, p):
    """C++ type D Schur Q row action as ``((perm, coeff), ...)``."""
    return _call(_cpp.classical_d_qrow, v, p)


def classical_row_pieri(state, p, typ):
    """Apply a C/D row to a whole integer state, merging terms before each step; ``((perm, coeff), ...)``."""
    return _call(_cpp.classical_row_pieri, state, p, typ)


def pipe_dream_count(v):
    """C++ ``S_v(1, ..., 1)``; returns ``None`` if the size or count exceeds the native range."""
    return _call(_cpp.pipe_dream_count, v)


def _evaluator(probabilistic):
    if not probabilistic:
        return None
    from schubmult.mult._shadow import ShadowEvaluator

    return ShadowEvaluator()


def schubmult_double(perm_dict, v, var2, var3, probabilistic=False):
    """C++ ``schubmult_double``; returns ``None`` if the size exceeds ``MAXN``."""
    return _call(_cpp.schubmult_double, perm_dict, v, var2, var3, None, _evaluator(probabilistic))


def schubmult_q_fast(perm_dict, v, q_var):
    """C++ ``schubmult_q_fast``; non-integer coefficients are handled by linearity, one key at a time."""
    if all(_is_int(c) for c in perm_dict.values()):
        return _call(_cpp.schubmult_q_fast, {k: int(c) for k, c in perm_dict.items()}, v, q_var)
    # the kernel is linear in the coefficients
    ret = {}
    for k, c in perm_dict.items():
        part = _call(_cpp.schubmult_q_fast, {k: 1}, v, q_var)
        if part is None:
            return None
        for w, val in part.items():
            ret[w] = ret.get(w, 0) + c * val
    return ret


def schubmult_q_double_fast(perm_dict, v, var2, var3, q_var, probabilistic=False):
    """C++ ``schubmult_q_double_fast``; returns ``None`` if the size exceeds ``MAXN``."""
    return _call(_cpp.schubmult_q_double_fast, perm_dict, v, var2, var3, q_var, _evaluator(probabilistic))


def schubmult_double_from_elems(perm_dict, v, var2, var3, elem_func, probabilistic=False):
    """C++ ``schubmult_double`` with a custom elementary-symmetric ``elem_func``; ``None`` if size exceeds ``MAXN``."""
    return _call(_cpp.schubmult_double, perm_dict, v, var2, var3, elem_func, _evaluator(probabilistic))


def schubmult_double_alt_from_elems(perm_dict, v, var2, var3, elem_func):
    """C++ ``schubmult_double_alt_from_elems``; ``None`` if size exceeds ``MAXN``."""
    return _call(_cpp.schubmult_double_alt_from_elems, perm_dict, v, var2, var3, elem_func)
