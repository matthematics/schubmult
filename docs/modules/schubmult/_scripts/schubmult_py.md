<a id="schubmult._scripts.schubmult_py"></a>

# schubmult.\_scripts.schubmult\_py

``schubmult_py`` console script: products of ordinary Schubert polynomials.

**Examples**:

  schubmult_py 3 1 2 - 2 1 3
  schubmult_py --code 2 0 - 1 0
  schubmult_py --type B 3 -1 -2 - 2 3 -4 1
  schubmult_py --coprod --code 2 0 3 0 1 - 2 4

<a id="schubmult._scripts.schubmult_py.main"></a>

#### main

```python
def main(argv=None)
```

Entry point for the ``schubmult_py`` console script.

Parses permutations (or, for type A with ``--code``, Lehmer codes) from ``argv``.
Type A products use `schubmult.mult.single.schubmult_py`; types B/C/D use
`schubmult.mult.classical_single.schubmult_classical_py` for single
Billey–Haiman Schubert polynomials. With ``--coprod``, computes a type A
coproduct instead (see `schub_coprod_py`). Returns the raw coefficient dict
when the caller passes a ``None`` formatter; otherwise prints and returns ``None``.

