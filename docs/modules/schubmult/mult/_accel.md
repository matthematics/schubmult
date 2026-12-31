<a id="schubmult.mult._accel"></a>

# schubmult.mult.\_accel

C++ multiplication kernels (the ``schubmult_cpp`` extension, built from ``cpp/`` by setup.py).

``schubmult_py``, the classical B/C/D Pieri actions, ``schubmult_double``, ``schubmult_q_fast``,
``schubmult_q_double_fast`` and the ``*_from_elems`` kernels dispatch here. The extension is a
required part of the package; the pure-Python kernels remain as the fallback when a classical
signed action exceeds the compiled MAXN or native integer range (the wrappers return ``None``).
Set ``SCHUBMULT_NO_CPP=1`` to force the Python kernels.

<a id="schubmult.mult._accel.schubmult_py"></a>

#### schubmult\_py

```python
def schubmult_py(perm_dict, v)
```

C++ ``schubmult_py``; returns ``None`` if any coefficient is non-integer or the size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_py_transition"></a>

#### schubmult\_py\_transition

```python
def schubmult_py_transition(perm_dict, v)
```

C++ transition + Monk kernel; same contract as `schubmult_py`.

<a id="schubmult.mult._accel.schubmult_py_hybrid"></a>

#### schubmult\_py\_hybrid

```python
def schubmult_py_hybrid(perm_dict, v)
```

C++ cost-model dispatch between the v-path and transition kernels; same contract as `schubmult_py`.

<a id="schubmult.mult._accel.classical_theta_pieri"></a>

#### classical\_theta\_pieri

```python
def classical_theta_pieri(v, k, p)
```

C++ type B/C increasing-label Bruhat-chain action as ``((perm, coeff), ...)``.

<a id="schubmult.mult._accel.classical_elem_pieri"></a>

#### classical\_elem\_pieri

```python
def classical_elem_pieri(v, k, p, typ)
```

C++ classical B/C/D elementary Pieri action as ``((perm, coeff), ...)``.

<a id="schubmult.mult._accel.classical_d_chevalley"></a>

#### classical\_d\_chevalley

```python
def classical_d_chevalley(v, a)
```

C++ type D Chevalley action; ``None`` outside the compiled rank.

<a id="schubmult.mult._accel.classical_d_qrow"></a>

#### classical\_d\_qrow

```python
def classical_d_qrow(v, p)
```

C++ type D Schur Q row action as ``((perm, coeff), ...)``.

<a id="schubmult.mult._accel.classical_row_pieri"></a>

#### classical\_row\_pieri

```python
def classical_row_pieri(state, p, typ)
```

Apply a C/D row to a whole integer state, merging terms before each step; ``((perm, coeff), ...)``.

<a id="schubmult.mult._accel.pipe_dream_count"></a>

#### pipe\_dream\_count

```python
def pipe_dream_count(v)
```

C++ ``S_v(1, ..., 1)``; returns ``None`` if the size or count exceeds the native range.

<a id="schubmult.mult._accel.schubmult_double"></a>

#### schubmult\_double

```python
def schubmult_double(perm_dict, v, var2, var3, probabilistic=False)
```

C++ ``schubmult_double``; returns ``None`` if the size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_q_fast"></a>

#### schubmult\_q\_fast

```python
def schubmult_q_fast(perm_dict, v, q_var)
```

C++ ``schubmult_q_fast``; non-integer coefficients are handled by linearity, one key at a time.

<a id="schubmult.mult._accel.schubmult_q_double_fast"></a>

#### schubmult\_q\_double\_fast

```python
def schubmult_q_double_fast(perm_dict,
                            v,
                            var2,
                            var3,
                            q_var,
                            probabilistic=False)
```

C++ ``schubmult_q_double_fast``; returns ``None`` if the size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_double_from_elems"></a>

#### schubmult\_double\_from\_elems

```python
def schubmult_double_from_elems(perm_dict,
                                v,
                                var2,
                                var3,
                                elem_func,
                                probabilistic=False)
```

C++ ``schubmult_double`` with a custom elementary-symmetric ``elem_func``; ``None`` if size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_double_alt_from_elems"></a>

#### schubmult\_double\_alt\_from\_elems

```python
def schubmult_double_alt_from_elems(perm_dict, v, var2, var3, elem_func)
```

C++ ``schubmult_double_alt_from_elems``; ``None`` if size exceeds ``MAXN``.

