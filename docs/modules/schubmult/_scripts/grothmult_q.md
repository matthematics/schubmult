<a id="schubmult._scripts.grothmult_q"></a>

# schubmult.\_scripts.grothmult\_q

``grothmult_q`` console script: products of quantum Grothendieck polynomials.

Proved type A quantum K-theory Pieri rule (Naito--Sagaki), the single-variable specialization
of ``grothmult_q_double``. ``--parabolic`` projects to ``QK(G/P)`` via Kato's homomorphism;
``--mult`` is not yet supported.

**Example**:

  grothmult_q 3 1 2 - 2 1 3
  grothmult_q 1 3 2 4 - 2 4 1 3 --parabolic 2 2

<a id="schubmult._scripts.grothmult_q.main"></a>

#### main

```python
def main(argv=None)
```

Entry point for the ``grothmult_q`` console script.

Parses permutations (or, with ``--code``, Lehmer codes) from ``argv``, multiplies
their quantum Grothendieck polynomials via `schubmult.mult.groth_quantum.grothmult_q`,
and prints the resulting coefficient dictionary ``{Permutation: coefficient}``
(coefficients are polynomials in the quantum parameters ``q_i`` and the K-theory
parameter ``beta``). With ``--parabolic g1 g2 ...`` (block sizes of a parabolic subgroup
``S_{g1} x S_{g2} x ...``), the result is projected to ``QK(G/P)`` by the ``beta``-homogeneous
form of Kato's ring homomorphism (`schubmult.mult.groth_quantum_double.apply_kato`); the input
permutations must then be minimal coset representatives (increasing on each block), since only
those index Schubert classes of ``G/P``. ``--mult`` is not yet supported and causes an early
exit. Returns the raw result dict when the caller passes a ``None`` formatter (e.g. from
tests); otherwise prints and returns ``None``.
