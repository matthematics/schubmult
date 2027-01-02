<a id="schubmult.mult.transition"></a>

# schubmult.mult.transition

Ordinary Schubert products by transition + Monk, and the cost-model hybrid with `schubmult_py`.

This is the algorithm of Buch's ``lrcalc``: expand one factor into monomials with the
Lascoux--Schützenberger transition recursion ``S_w = x_r S_v + sum_i S_{v t_{ir}}`` (``r`` the last
descent of ``w``), then multiply the monomials into the other factor one variable at a time by Monk's
rule, as a Horner scheme over the Schubert basis.  Its cost is governed by the number of pipe dreams
of the expanded factor, where the v-path kernel's is governed by the size of its v-path structure;
the two are complementary, and `schubmult_py_hybrid` picks between them with a cost model fitted on
exhaustive timings over ``S_7`` (see ``cpp/kernel_transition.h``).

The compiled kernels in ``schubmult_cpp`` do the work; the Python implementations here are the
reference and the fallback for permutations beyond the extension's ``MAXN``.

<a id="schubmult.mult.transition.Monomial"></a>

#### Monomial

Exponent vector ``(a_1, a_2, ...)`` of ``x_1^{a_1} x_2^{a_2} ...``, trailing zeros trimmed.

<a id="schubmult.mult.transition.transition_monomials"></a>

#### transition\_monomials

```python
def transition_monomials(w: PermLike) -> dict[Monomial, int]
```

The monomial expansion of ``S_w`` as ``{exponent vector: coefficient}`` by the transition recursion.

<a id="schubmult.mult.transition.mult_monomials_py"></a>

#### mult\_monomials\_py

```python
def mult_monomials_py(perm_dict: PermCoeffDict,
                      monomials: dict[Monomial, int]) -> PermCoeffDict
```

``(sum_u coeff_u S_u) * (sum of monomials)`` in the Schubert basis, Horner over the variables with Monk's rule.

<a id="schubmult.mult.transition.pipe_dream_count"></a>

#### pipe\_dream\_count

```python
def pipe_dream_count(w: PermLike) -> int
```

``S_w(1, ..., 1)``, the number of pipe dreams (RC graphs) of ``w``.

<a id="schubmult.mult.transition.schubmult_py_transition"></a>

#### schubmult\_py\_transition

```python
def schubmult_py_transition(perm_dict: PermCoeffDict,
                            v: PermLike) -> PermCoeffDict
```

``(sum_u coeff_u S_u) * S_v`` by expanding ``S_v`` into monomials and multiplying them in by Monk's rule.

Same contract as `schubmult_py`; faster when ``v`` has few pipe dreams relative to the size of
its v-path structure (many descents, large theta entries), slower otherwise.

<a id="schubmult.mult.transition.schubmult_py_hybrid"></a>

#### schubmult\_py\_hybrid

```python
def schubmult_py_hybrid(perm_dict: PermCoeffDict,
                        v: PermLike) -> PermCoeffDict
```

``(sum_u coeff_u S_u) * S_v`` by whichever of `schubmult_py` and `schubmult_py_transition` a cost model predicts to be faster.

For a single ``u`` either factor may be expanded or recursed on; for several only ``v`` is.

