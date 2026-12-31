<a id="schubmult.mult._classical_pieri_rows"></a>

# schubmult.mult.\_classical\_pieri\_rows

Factorial one-row actions on the B/C/D double Schubert basis.

The ordinary row of degree d supplies the endpoints of length difference d.
The triple Pieri weights use moved and fixed-negative values in B/C and
marked deletions for the spinor column in D (``triple_classical.tex``).
All variable lists below are in values, not positions. A path weight is
the factorial complete function in its nodes and shifts.

<a id="schubmult.mult._classical_pieri_rows.factorial_row"></a>

#### factorial\_row

```python
@lru_cache(maxsize=2048)
def factorial_row(u: SP, p: int, y, zs: tuple, typ: str) -> dict
```

Action of the factorial Q row (C) or P row (B/D), p > 0.

``zs`` has p-1 entries in B/C and p in D. ``y`` is the output alphabet,
including an explicit zero generating set for a single output basis.

