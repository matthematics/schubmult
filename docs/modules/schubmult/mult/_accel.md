<a id="schubmult.mult._accel"></a>

# schubmult.mult.\_accel

C++ multiplication kernels (the ``schubmult_cpp`` extension, built from ``cpp/`` by setup.py).

``schubmult_py``, the signed classical B/C/D Pieri actions, ``schubmult_double``,
``schubmult_q_fast``, ``schubmult_q_double_fast`` and the ``*_from_elems`` kernels dispatch here.
The extension is a required part of the package; the pure-Python kernels remain as the fallback
when a signed action exceeds the compiled ``MAXN`` or its coefficient exceeds the native integer
range (the wrappers return ``None`` in those cases). Set ``SCHUBMULT_NO_CPP=1`` to force the Python
kernels.

The classical actions use trimmed signed one-line permutations. ``classical_theta_pieri`` computes
the type B/C increasing-label Bruhat-chain action; ``classical_elem_pieri`` computes the B/C
elementary action or its type D Chevalley recursion; ``classical_d_qrow`` computes a type D row;
and ``classical_row_pieri`` applies a row to a whole integer state in one native call. It merges
the type C chains of all terms by permutation and last letter, and the type D columns of terms
sharing a rank bound, dropping cancelled terms after every step. Results are
returned as tuples of ``(permutation_tuple, integer_coefficient)`` pairs to avoid constructing
Python permutation objects for intermediate states.

<a id="schubmult.mult._accel.schubmult_py"></a>

#### schubmult\_py

```python
def schubmult_py(perm_dict, v)
```

C++ ``schubmult_py``; returns ``None`` if any coefficient is non-integer or the size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_double"></a>

#### schubmult\_double

```python
def schubmult_double(perm_dict, v, var2, var3)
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
def schubmult_q_double_fast(perm_dict, v, var2, var3, q_var)
```

C++ ``schubmult_q_double_fast``; returns ``None`` if the size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_double_from_elems"></a>

#### schubmult\_double\_from\_elems

```python
def schubmult_double_from_elems(perm_dict, v, var2, var3, elem_func)
```

C++ ``schubmult_double`` with a custom elementary-symmetric ``elem_func``; ``None`` if size exceeds ``MAXN``.

<a id="schubmult.mult._accel.schubmult_double_alt_from_elems"></a>

#### schubmult\_double\_alt\_from\_elems

```python
def schubmult_double_alt_from_elems(perm_dict, v, var2, var3, elem_func)
```

C++ ``schubmult_double_alt_from_elems``; ``None`` if size exceeds ``MAXN``.

