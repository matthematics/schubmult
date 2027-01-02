<a id="schubmult.sage._type_a"></a>

# schubmult.sage.\_type\_a

Basis-preserving conversions for native type A rings with a Sage counterpart.

<a id="schubmult.sage._type_a.to_sage"></a>

#### to\_sage

```python
def to_sage(ring, elem)
```

Keep the permutation basis, translating coefficients into the target parent's convention.

<a id="schubmult.sage._type_a.from_sage"></a>

#### from\_sage

```python
def from_sage(ring, elem)
```

Read coordinates only in the matching family, alphabet and parabolic; never relabel another basis.

