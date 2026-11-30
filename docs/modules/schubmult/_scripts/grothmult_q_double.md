<a id="schubmult._scripts.grothmult_q_double"></a>

# schubmult.\_scripts.grothmult\_q\_double

``grothmult_q_double`` console script: products of quantum double Grothendieck polynomials.

Proved type A equivariant quantum K-theory Pieri rule. ``--parabolic`` projects to
``QK_T(G/P)`` via Kato's homomorphism; ``--display-positive``, ``--mult``, and
``--nil-hecke``/``--nil-hecke-apply`` are not yet supported.

**Example**:

  grothmult_q_double 3 1 2 - 2 1 3 --mixed-var
  grothmult_q_double 1 3 2 4 - 2 4 1 3 --parabolic 2 2

<a id="schubmult._scripts.grothmult_q_double.main"></a>

#### main

```python
def main(argv=None)
```

Entry point for the ``grothmult_q_double`` console script.

Parses permutations (or, with ``--code``, Lehmer codes) from ``argv``, multiplies
their quantum double Grothendieck polynomials via
`schubmult.mult.groth_quantum_double.grothmult_q_double`, and prints the resulting
coefficient dictionary ``{Permutation: coefficient}`` in the ``y``/``z`` coefficient
variables and quantum parameters ``q_i``. With ``--simplify`` coefficients are printed in
cancelled form ``numer / prod (1 + beta*y_i)**e``.
``--multiplicative-variables`` selects ``beta=-1`` and ``1-1/y_i`` coefficient
coordinates (also ``1-1/z_i`` with ``--mixed-var``).
With ``--parabolic g1 g2 ...`` (block
sizes of a parabolic subgroup) the result is projected to ``QK_T(G/P)`` by the
``beta``-homogeneous form of Kato's ring homomorphism
(`schubmult.mult.groth_quantum_double.apply_kato`); inputs must be minimal coset
representatives. ``--display-positive``, ``--nil-hecke``/``--nil-hecke-apply``, and ``--mult`` are not yet supported
and cause an early exit.
Returns the raw result dict when the caller passes a ``None`` formatter (e.g. from
tests); otherwise prints and returns ``None``.
