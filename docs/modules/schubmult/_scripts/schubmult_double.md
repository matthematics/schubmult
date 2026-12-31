<a id="schubmult._scripts.schubmult_double"></a>

# schubmult.\_scripts.schubmult\_double

``schubmult_double`` console script: products of double Schubert polynomials.

**Example**:

  schubmult_double 3 1 2 - 2 1 3 --display-positive
  schubmult_double --code 2 0 - 1 0 --mixed-var
  schubmult_double --type C -1 - 2 1 --mixed-var

<a id="schubmult._scripts.schubmult_double.sv_posify"></a>

#### sv\_posify

```python
def sv_posify(val, typ="A", memo=None)
```

A same-variable coefficient as a polynomial in the negative simple roots ``r_i`` (Graham positivity).

The roots are ``r_i = y_{i+1} - y_i`` for ``i >= 1`` and, in types B/C/D, ``r_0 = y_1``, ``2 y_1`` or ``y_1 + y_2``,
so ``y_i = c + r_1 + ... + r_{i-1}`` with ``c = y_1`` (A, where it cancels), ``r_0``, ``r_0/2`` or ``(r_0 - r_1)/2``.
The result is expanded in the roots and the halves from C/D are cleared; a denominator survives (as an overall
factor) only if the coefficient is not in the integer span of the roots.  Share ``memo`` across the coefficients
of one product (same ``typ``).

<a id="schubmult._scripts.schubmult_double.main"></a>

#### main

```python
def main(argv=None)
```

Entry point for the ``schubmult_double`` console script.

Type A (default) accepts permutations or ``--code``; types B/C/D use the
factorial Pieri kernel on signed permutations. All factors use ``y`` unless ``--mixed-var``
selects ``z`` for every factor after the first. The output basis always uses ``y``.
With ``--display-positive``, same-variable coefficients are written as polynomials in the
negative simple roots ``r_i = y_{i+1} - y_i`` and, in types B/C/D, ``r_0 = y_1`` (B), ``2 y_1`` (C)
or ``y_1 + y_2`` (D). Mixed-variable type A coefficients are written positively in ``y_i - z_j``;
types B/C/D display each in ``Z_{>=0}[y][y_i - z_j]`` (type D: ``Z_{>=0}[y_i + y_j][y_i - z_j]``).
In raw display mode return the coefficient dict (or positive forms); otherwise
print the formatted result unless ``--no-print``.

