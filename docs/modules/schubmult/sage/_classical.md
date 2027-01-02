<a id="schubmult.sage._classical"></a>

# schubmult.sage.\_classical

Type B/C/D double Schubert polynomials converted to Sage's ring of Schur ``Q``-/``P``-functions.

``ClassicalSchubertElement.to_sage()`` lands here. It converts the Sage-free expansion
``ClassicalSchubertRing.as_polynomial``, ``sum c_lambda F_lambda`` with ``F = Q`` in type C and ``F = P`` in
types B/D, to the Hall--Littlewood ``Q`` (type C) or ``P`` (types B/D) basis at ``t = -1``. Its elements indexed
by strict partitions are the Schur ``Q``-/``P``-functions. Indexed coefficients lie in an
``InfinitePolynomialRing`` over ``QQ`` containing the ring's alphabets and any additional alphabets from mixed
products. With unindexed symbols we use the finite polynomial ring in the coefficient variables instead.
Unlike the type A Schubert parents, variables keep schubmult's 1-based indices: ``x_1`` stays ``x_1``.

<a id="schubmult.sage._classical.gamma_parent"></a>

#### gamma\_parent

```python
@cache
def gamma_parent(letters, typ)
```

Sage's Schur ``Q``-functions (type C) or ``P``-functions (types B/D) over ``QQ[letters]``.

<a id="schubmult.sage._classical.to_sage"></a>

#### to\_sage

```python
def to_sage(ring, elem)
```

Convert a classical Schubert expansion or an element already in the Schur Q/P basis.

<a id="schubmult.sage._classical.from_sage"></a>

#### from\_sage

```python
def from_sage(ring, elem)
```

Read strict-partition coordinates at t=-1, then invert the mixed expansion if necessary.

