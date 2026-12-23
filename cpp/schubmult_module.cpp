// schubmult_module.cpp: the `schubmult.schubmult_cpp` extension module, written against the
// plain Python C API. Coefficients are Python symengine objects throughout (expr.h with
// SCHUB_PYEXPR), so building this needs only a C++17 compiler and Python headers.
//
//   schubmult_py(perm_dict, v)                          {Permutation: int} -> {Permutation: int}
//   schubmult_py_transition(perm_dict, v)               same product, transition + Monk kernel
//   schubmult_py_hybrid(perm_dict, v)                   same product, cost-model choice of kernel
//   pipe_dream_count(v)                                 S_v(1, ..., 1)
//   schubmult_double(perm_dict, v, var2, var3[, elem_func[, evaluator]])
//                                                       evaluator: ShadowEvaluator for probabilistic zero testing
//   schubmult_double_alt_from_elems(perm_dict, v, var2, var3, elem_func)
//   schubmult_q_fast(perm_dict, v, q_var)               integer input coefficients
//   schubmult_q_double_fast(perm_dict, v, var2, var3, q_var[, evaluator])
//
// Permutations are anything iterable over ints (one-line notation); results are keyed by
// schubmult.combinatorics.permutation.Permutation. A RuntimeError signals "exceeds MAXN".

#ifndef SCHUB_PYEXPR
#define SCHUB_PYEXPR
#endif
#define PY_SSIZE_T_CLEAN
#include <Python.h>  // must precede every standard header

#include "schubmult_api.h"

namespace {

// Lazily imported: the module lives inside the schubmult package, so importing Permutation at
// module-init time would be circular.
PyObject* permutation_class() {
    static PyObject* cls = nullptr;
    if (!cls) {
        Expr mod = pyexpr_detail::checked(PyImport_ImportModule("schubmult.combinatorics.permutation"));
        cls = pyexpr_detail::checked(PyObject_GetAttrString(mod.get(), "Permutation")).release();
    }
    return cls;
}

PyPerm perm_in(PyObject* obj) {
    Expr seq = pyexpr_detail::checked(PySequence_Fast(obj, "permutation must be iterable"));
    Py_ssize_t n = PySequence_Fast_GET_SIZE(seq.get());
    PyPerm p;
    p.reserve((size_t)n);
    for (Py_ssize_t i = 0; i < n; ++i) {
        long x = PyLong_AsLong(PySequence_Fast_GET_ITEM(seq.get(), i));
        if (x == -1 && PyErr_Occurred()) throw PyErrorSet();
        p.push_back((int)x);
    }
    return p;
}

Expr perm_out(const PyPerm& p) {
    Expr tup = pyexpr_detail::checked(PyTuple_New((Py_ssize_t)p.size()));
    for (size_t i = 0; i < p.size(); ++i) PyTuple_SET_ITEM(tup.get(), (Py_ssize_t)i, pyexpr_detail::checked(PyLong_FromLong(p[i])).release());
    return pyexpr_detail::checked(PyObject_CallFunctionObjArgs(permutation_class(), tup.get(), nullptr));
}

ClassicalPerm classical_perm_in(PyObject* obj) {
    Expr seq = pyexpr_detail::checked(PySequence_Fast(obj, "signed permutation must be iterable"));
    Py_ssize_t n = PySequence_Fast_GET_SIZE(seq.get());
    if (n > MAXN) die("signed permutation longer than MAXN; rebuild with a larger -DMAXN");
    ClassicalPerm out;
    out.reserve((size_t)n);
    std::vector<char> seen((size_t)n + 1, 0);
    for (Py_ssize_t i = 0; i < n; ++i) {
        long x = PyLong_AsLong(PySequence_Fast_GET_ITEM(seq.get(), i));
        if (x == -1 && PyErr_Occurred()) throw PyErrorSet();
        if (!x || x < -n || x > n || seen[(size_t)std::abs(x)]) die("input is not a signed permutation");
        seen[(size_t)std::abs(x)] = 1;
        out.push_back((int)x);
    }
    for (Py_ssize_t i = 1; i <= n; ++i)
        if (!seen[(size_t)i]) die("input is not a signed permutation");
    return classical_trim(std::move(out));
}

Expr classical_perm_tuple(const ClassicalPerm& p) {
    Expr tuple = pyexpr_detail::checked(PyTuple_New((Py_ssize_t)p.size()));
    for (size_t i = 0; i < p.size(); ++i)
        PyTuple_SET_ITEM(tuple.get(), (Py_ssize_t)i, pyexpr_detail::checked(PyLong_FromLong(p[i])).release());
    return tuple;
}

Expr classical_action_out(const ClassicalAction& action) {
    Expr result = pyexpr_detail::checked(PyTuple_New((Py_ssize_t)action.size()));
    Py_ssize_t i = 0;
    for (const auto& term : action) {
        Expr pair = pyexpr_detail::checked(PyTuple_New(2));
        PyTuple_SET_ITEM(pair.get(), 0, classical_perm_tuple(term.first).release());
        PyTuple_SET_ITEM(pair.get(), 1, pyexpr_detail::checked(PyLong_FromLongLong(term.second)).release());
        PyTuple_SET_ITEM(result.get(), i++, pair.release());
    }
    return result;
}

ClassicalAction classical_action_in(PyObject* obj) {
    if (!PyDict_Check(obj)) die("classical action input must be a dict");
    ClassicalAction out;
    PyObject *key, *value;
    Py_ssize_t pos = 0;
    while (PyDict_Next(obj, &pos, &key, &value)) {
        Expr index = pyexpr_detail::checked(PyNumber_Index(value));
        long long c = PyLong_AsLongLong(index.get());
        if (c == -1 && PyErr_Occurred()) {
            PyErr_Clear();
            die("classical action coefficient exceeds the native integer range");
        }
        out.emplace(classical_perm_in(key), c);
    }
    return out;
}

PyIntDict int_dict_in(PyObject* d) {
    PyIntDict out;
    PyObject *k, *v;
    Py_ssize_t pos = 0;
    while (PyDict_Next(d, &pos, &k, &v)) {
        Expr idx = pyexpr_detail::checked(PyNumber_Index(v));  // symbolic coefficients raise TypeError
        long c = PyLong_AsLong(idx.get());
        if (c == -1 && PyErr_Occurred()) throw PyErrorSet();
        out.push_back({perm_in(k), (int)c});
    }
    return out;
}

PyExprDict expr_dict_in(PyObject* d) {
    PyExprDict out;
    PyObject *k, *v;
    Py_ssize_t pos = 0;
    while (PyDict_Next(d, &pos, &k, &v)) out.push_back({perm_in(k), ex_sympify(Expr(v, false))});
    return out;
}

Expr int_dict_out(const PyIntDict& d) {
    Expr r = pyexpr_detail::checked(PyDict_New());
    for (const auto& kv : d) {
        Expr key = perm_out(kv.first), val = pyexpr_detail::checked(PyLong_FromLong(kv.second));
        if (PyDict_SetItem(r.get(), key.get(), val.get()) < 0) throw PyErrorSet();
    }
    return r;
}

Expr expr_dict_out(const PyExprDict& d) {
    Expr r = pyexpr_detail::checked(PyDict_New());
    for (const auto& kv : d) {
        Expr key = perm_out(kv.first);
        if (PyDict_SetItem(r.get(), key.get(), kv.second.get()) < 0) throw PyErrorSet();
    }
    return r;
}

// For infinite generating sets len() describes the cache, not the available indices.
// Only finite sequences should leave null entries for the kernel to check on use.
PyVars vars_in(PyObject* genset) {
    Expr infinite(PyObject_GetAttrString(genset, "is_infinite"));
    if (infinite.is_null()) {
        if (!PyErr_ExceptionMatches(PyExc_AttributeError)) throw PyErrorSet();
        PyErr_Clear();  // Ordinary Python sequences have no is_infinite marker.
    }
    Py_ssize_t n = MAXN + 1;
    if (infinite.get() != Py_True) {
        Py_ssize_t len = PyObject_Length(genset);
        if (len < 0) {
            if (!PyErr_ExceptionMatches(PyExc_TypeError)) throw PyErrorSet();
            PyErr_Clear();
        } else {
            n = std::min(n, len);
        }
    }
    PyVars out(MAXN + 1);
    for (Py_ssize_t i = 0; i < n; ++i) {
        Expr item = pyexpr_detail::checked(PySequence_GetItem(genset, i));
        out[i] = ex_sympify(item);
    }
    return out;
}

// Runs f, converting C++ failures to Python exceptions.
template <typename F>
PyObject* guarded(F f) {
    try {
        return f().release();
    } catch (const PyErrorSet&) {
        return nullptr;  // the Python error is already set
    } catch (const std::exception& e) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_RuntimeError, e.what());
        return nullptr;
    }
}

PyObject* py_schubmult_py(PyObject*, PyObject* args) {
    PyObject *d, *v;
    if (!PyArg_ParseTuple(args, "O!O", &PyDict_Type, &d, &v)) return nullptr;
    return guarded([&] { return int_dict_out(api_schubmult_py(int_dict_in(d), perm_in(v))); });
}

PyObject* py_schubmult_py_transition(PyObject*, PyObject* args) {
    PyObject *d, *v;
    if (!PyArg_ParseTuple(args, "O!O", &PyDict_Type, &d, &v)) return nullptr;
    return guarded([&] { return int_dict_out(api_schubmult_py(int_dict_in(d), perm_in(v), 1)); });
}

PyObject* py_schubmult_py_hybrid(PyObject*, PyObject* args) {
    PyObject *d, *v;
    if (!PyArg_ParseTuple(args, "O!O", &PyDict_Type, &d, &v)) return nullptr;
    return guarded([&] { return int_dict_out(api_schubmult_py(int_dict_in(d), perm_in(v), 2)); });
}

PyObject* py_classical_theta_pieri(PyObject*, PyObject* args) {
    PyObject* v;
    int k, p;
    if (!PyArg_ParseTuple(args, "Oii", &v, &k, &p)) return nullptr;
    return guarded([&] { return classical_action_out(classical_theta(classical_perm_in(v), k, p)); });
}

PyObject* py_classical_elem_pieri(PyObject*, PyObject* args) {
    PyObject* v;
    int k, p;
    const char* typ;
    if (!PyArg_ParseTuple(args, "Oiis", &v, &k, &p, &typ)) return nullptr;
    if (strcmp(typ, "B") && strcmp(typ, "C") && strcmp(typ, "D")) {
        PyErr_SetString(PyExc_ValueError, "type must be B, C or D");
        return nullptr;
    }
    return guarded([&] {
        return classical_action_out(classical_elem_pieri(classical_perm_in(v), k, p, !strcmp(typ, "D")));
    });
}

PyObject* py_classical_d_chevalley(PyObject*, PyObject* args) {
    PyObject* v;
    int a;
    if (!PyArg_ParseTuple(args, "Oi", &v, &a)) return nullptr;
    return guarded([&] { return classical_action_out(classical_d_chevalley(classical_perm_in(v), a)); });
}

PyObject* py_classical_d_qrow(PyObject*, PyObject* args) {
    PyObject* v;
    int p;
    if (!PyArg_ParseTuple(args, "Oi", &v, &p)) return nullptr;
    return guarded([&] { return classical_action_out(classical_d_qrow(classical_perm_in(v), p)); });
}

PyObject* py_classical_row_pieri(PyObject*, PyObject* args) {
    PyObject* state;
    int p;
    const char* typ;
    if (!PyArg_ParseTuple(args, "Ois", &state, &p, &typ)) return nullptr;
    if (strcmp(typ, "C") && strcmp(typ, "D")) {
        PyErr_SetString(PyExc_ValueError, "type must be C or D");
        return nullptr;
    }
    return guarded([&] {
        return classical_action_out(classical_row_pieri(classical_action_in(state), p, !strcmp(typ, "D")));
    });
}

PyObject* py_pipe_dream_count(PyObject*, PyObject* args) {
    PyObject* v;
    if (!PyArg_ParseTuple(args, "O", &v)) return nullptr;
    return guarded([&] {
        PyPerm vp = perm_in(v);
        int n = std::max(2, perm_len(vp));
        if (n > MAXN) die("permutation longer than MAXN");
        long count = pipe_dream_count(perm_from_py(vp), n);
        if (count < 0) die("pipe dream count exceeds the native integer range");
        return pyexpr_detail::checked(PyLong_FromLong(count));
    });
}

PyObject* py_schubmult_double(PyObject*, PyObject* args) {
    PyObject *d, *v, *var2, *var3, *elem_func = Py_None, *evaluator = Py_None;
    if (!PyArg_ParseTuple(args, "O!OOO|OO", &PyDict_Type, &d, &v, &var2, &var3, &elem_func, &evaluator)) return nullptr;
    return guarded([&] {
        Expr ef = elem_func == Py_None ? Expr() : Expr(elem_func, false);
        Expr ev = evaluator == Py_None ? Expr() : Expr(evaluator, false);
        return expr_dict_out(api_schubmult_double(expr_dict_in(d), perm_in(v), vars_in(var2), vars_in(var3), ef, ev));
    });
}

PyObject* py_schubmult_double_alt_from_elems(PyObject*, PyObject* args) {
    PyObject *d, *v, *var2, *var3, *elem_func;
    if (!PyArg_ParseTuple(args, "O!OOOO", &PyDict_Type, &d, &v, &var2, &var3, &elem_func)) return nullptr;
    return guarded([&] { return expr_dict_out(api_schubmult_double_alt_from_elems(expr_dict_in(d), perm_in(v), vars_in(var2), vars_in(var3), Expr(elem_func, false))); });
}

PyObject* py_schubmult_q_fast(PyObject*, PyObject* args) {
    PyObject *d, *v, *q;
    if (!PyArg_ParseTuple(args, "O!OO", &PyDict_Type, &d, &v, &q)) return nullptr;
    return guarded([&] { return expr_dict_out(api_schubmult_q(int_dict_in(d), perm_in(v), vars_in(q))); });
}

PyObject* py_schubmult_q_double_fast(PyObject*, PyObject* args) {
    PyObject *d, *v, *var2, *var3, *q, *evaluator = Py_None;
    if (!PyArg_ParseTuple(args, "O!OOOO|O", &PyDict_Type, &d, &v, &var2, &var3, &q, &evaluator)) return nullptr;
    return guarded([&] {
        Expr ev = evaluator == Py_None ? Expr() : Expr(evaluator, false);
        return expr_dict_out(api_schubmult_q_double(expr_dict_in(d), perm_in(v), vars_in(var2), vars_in(var3), vars_in(q), ev));
    });
}

PyMethodDef methods[] = {
    {"schubmult_py", py_schubmult_py, METH_VARARGS, "Ordinary Schubert product: {Permutation: int} -> {Permutation: int}."},
    {"schubmult_py_transition", py_schubmult_py_transition, METH_VARARGS, "Ordinary Schubert product by transition expansion of S_v + Monk (lrcalc's algorithm)."},
    {"schubmult_py_hybrid", py_schubmult_py_hybrid, METH_VARARGS, "Ordinary Schubert product, choosing the v-path or transition kernel by a cost model."},
    {"classical_theta_pieri", py_classical_theta_pieri, METH_VARARGS, "Type B/C increasing-label Bruhat-chain Pieri action."},
    {"classical_elem_pieri", py_classical_elem_pieri, METH_VARARGS, "Classical B/C/D elementary Pieri action."},
    {"classical_d_chevalley", py_classical_d_chevalley, METH_VARARGS, "Type D Chevalley action."},
    {"classical_d_qrow", py_classical_d_qrow, METH_VARARGS, "Type D Schur Q row action."},
    {"classical_row_pieri", py_classical_row_pieri, METH_VARARGS, "Apply a classical B/C/D Pieri row to an integer state."},
    {"pipe_dream_count", py_pipe_dream_count, METH_VARARGS, "S_w(1, ..., 1): the number of pipe dreams of w."},
    {"schubmult_double", py_schubmult_double, METH_VARARGS, "Double Schubert product; var2/var3 are generating sets, optional elem_func builds the elementary symmetric objects, optional evaluator enables probabilistic zero testing."},
    {"schubmult_double_alt_from_elems", py_schubmult_double_alt_from_elems, METH_VARARGS, "Pull-out-variable recursion with elem_func (positivity)."},
    {"schubmult_q_fast", py_schubmult_q_fast, METH_VARARGS, "Quantum Schubert product; integer input coefficients."},
    {"schubmult_q_double_fast", py_schubmult_q_double_fast, METH_VARARGS, "Quantum double Schubert product; optional evaluator enables probabilistic zero testing."},
    {nullptr, nullptr, 0, nullptr},
};

PyModuleDef moduledef = {PyModuleDef_HEAD_INIT, "schubmult_cpp", "C++ Schubert multiplication kernels.", -1, methods, nullptr, nullptr, nullptr, nullptr};

}  // namespace

PyMODINIT_FUNC PyInit_schubmult_cpp() {
    PyObject* m = PyModule_Create(&moduledef);
    if (m) PyModule_AddIntConstant(m, "MAXN", MAXN);
    return m;
}
