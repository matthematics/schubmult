<a id="schubmult.rings.schubert.classical_schubert_ring"></a>

# schubmult.rings.schubert.classical\_schubert\_ring

Double Schubert polynomials of types B, C and D (Ikeda–Mihalcea–Naruse).

`ClassicalSchubertRing` has basis ``C_w(z, t; x)`` (type C) or ``B_w = 2^{-s(w)} C_w`` (type B), indexed by
signed permutations ``w``. Here ``z`` is ``genset`` (``x`` by default), ``t`` is ``coeff_genset`` (``y`` by
default, or zero for the single Billey–Haiman polynomials), and ``x`` is the alphabet of the Schur ``Q``- and
``P``-functions. In type D the basis ``D_w`` uses even signed permutations and Schur ``P``-functions.
The structure constants are those of torus-equivariant cohomology of the corresponding complete flag
varieties; see `schubmult.mult.classical_double` for the algorithm.

``expand()`` is Sage-free: it returns an element of `schubmult.rings.schur_q_functions.SchurQFunctionRing`,
whose Schur ``Q``/``P``-functions multiply correctly. ``to_sage()`` converts to Sage's symmetric functions
when SageMath is installed.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertElement"></a>

## ClassicalSchubertElement Objects

```python
class ClassicalSchubertElement(BaseSchubertElement)
```

A linear combination of type B/C/D Schubert polynomials, stored as ``{SignedPermutation: coeff}``.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertElement.as_mixed"></a>

#### as\_mixed

```python
def as_mixed()
```

``{(lambda, b): f}`` with ``self = sum f(t) F_lambda(x) S_b(z)``, ``F = Q`` in C and ``P`` in B/D.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertElement.localize"></a>

#### localize

```python
def localize(v)
```

The restriction to the torus-fixed point indexed by the signed permutation ``v``.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertElement.as_polynomial"></a>

#### as\_polynomial

```python
def as_polynomial()
```

``sum_lambda c_lambda F_lambda`` in the ring of Schur ``Q``-functions (type C) or ``P``-functions
(types B/D), with unexpanded coefficients ``c_lambda`` in ``genset`` and the coefficient alphabets.
The ``F_lambda`` multiply as symmetric functions (``Q_1^2 = 2 Q_2``); no SageMath is needed.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertElement.expand"></a>

#### expand

```python
def expand(deep=True, *args, **kwargs)
```

With ``deep=True`` (default) `as_polynomial` with expanded coefficients; with ``deep=False``
only expand each coefficient, keeping the Schubert basis.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing"></a>

## ClassicalSchubertRing Objects

```python
class ClassicalSchubertRing(BaseSchubertRing)
```

The ring of type ``typ`` (``"B"``, ``"C"`` or ``"D"``) double Schubert polynomials in ``genset`` and ``coeff_genset``.

Call the ring with a signed permutation (a `SignedPermutation` or its one-line notation, e.g. ``[-2, 1]``) or
with a polynomial in ``genset`` to construct an element. ``coeff_genset=None`` gives the single
(Billey–Haiman) polynomials, with integer structure constants.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.printing_term"></a>

#### printing\_term

```python
def printing_term(k)
```

The ``ClassicalSchubPoly`` display symbol for basis element ``k``.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.from_dict"></a>

#### from\_dict

```python
def from_dict(element)
```

Construct from basis coefficients; in type D every index must have even sign parity.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.new"></a>

#### new

```python
def new(x)
```

Build an element from a signed permutation (or its one-line notation), a `Permutation` (embedded via
``S_infinity`` in ``W_infinity``), an element of this ring, or a polynomial expression in ``genset``.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.mul"></a>

#### mul

```python
def mul(elem, other)
```

Multiply in the left operand's basis, allowing distinct ``coeff_genset`` alphabets.

Both factors must have the same classical type and primary generating set; the auxiliary
Schur Q/P alphabet is shared. Scalars and expressions go through `BaseRing.mul`.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.mul_expr"></a>

#### mul\_expr

```python
def mul_expr(elem, x)
```

Multiply ``elem`` by a polynomial ``x`` in ``genset`` (the ``z`` variables) with coefficients in ``coeff_genset``.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.as_mixed"></a>

#### as\_mixed

```python
def as_mixed(elem)
```

``{(lambda, b): f}`` with ``elem = sum f(t) F_lambda(x) S_b(z)``, ``F = Q`` in C and ``P`` in B/D.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.from_mixed"></a>

#### from\_mixed

```python
def from_mixed(mixed)
```

The element ``sum f(t) F_lambda(x) S_b(z)`` for ``mixed = {(lambda, b): f}`` (inverse of `as_mixed`).

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.localize"></a>

#### localize

```python
def localize(elem, v)
```

The torus-fixed-point restriction ``Phi_v(elem)``, a polynomial in ``coeff_genset`` (IMN §6).

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.schur_ring"></a>

#### schur\_ring

```python
@property
def schur_ring()
```

The `SchurQFunctionRing` of `as_polynomial`: ``Q``-functions in type C, ``P``-functions in types B/D.

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.as_polynomial"></a>

#### as\_polynomial

```python
def as_polynomial(elem)
```

``elem`` in `schur_ring`, with unexpanded polynomial coefficients (see `as_mixed`).

<a id="schubmult.rings.schubert.classical_schubert_ring.ClassicalSchubertRing.cached_schubpoly"></a>

#### cached\_schubpoly

```python
@cache
def cached_schubpoly(k)
```

``X_k`` expanded in `schur_ring`.

<a id="schubmult.rings.schubert.classical_schubert_ring.DSCx"></a>

#### DSCx

```python
def DSCx(w, genset=GeneratingSet("y"))
```

The type C double Schubert polynomial ``C_w(x, genset)``.

<a id="schubmult.rings.schubert.classical_schubert_ring.DSBx"></a>

#### DSBx

```python
def DSBx(w, genset=GeneratingSet("y"))
```

The type B double Schubert polynomial ``B_w(x, genset) = 2^{-s(w)} C_w``.

<a id="schubmult.rings.schubert.classical_schubert_ring.DSDx"></a>

#### DSDx

```python
def DSDx(w, genset=GeneratingSet("y"))
```

The type D double Schubert polynomial ``D_w(x, genset)`` for an even signed permutation.

