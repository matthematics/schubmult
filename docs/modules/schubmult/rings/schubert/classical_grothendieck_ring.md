<a id="schubmult.rings.schubert.classical_grothendieck_ring"></a>

# schubmult.rings.schubert.classical\_grothendieck\_ring

Single and double Grothendieck rings of types B, C and D (Kirillov--Naruse).

Products use ``grothmult_classical`` directly, including distinct coefficient alphabets
and single/double factors, with output in the left operand's basis. The primary and
auxiliary alphabets are shared. No polynomial expansion or simplification is used.

This module supplies the multiplication API, not explicit polynomial expansion,
localization, mixed-basis conversion, or conversion of primary-variable polynomials.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckElement"></a>

## ClassicalGrothendieckElement Objects

```python
class ClassicalGrothendieckElement(FormalSchubertClassElement)
```

A linear combination ``{SignedPermutation: coefficient}`` of B/C/D Grothendieck classes.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing"></a>

## ClassicalGrothendieckRing Objects

```python
class ClassicalGrothendieckRing(BaseSchubertRing)
```

Grothendieck classes of type ``typ`` with deformation parameter ``beta``.

``genset`` is the primary alphabet. ``coeff_genset`` is the equivariant alphabet
(a generating set or label); ``None``, ``"0"`` and ``ZeroGeneratingSet()`` select
single classes. ``beta=-1`` is ordinary K-theory. At ``beta=0`` the product agrees
with ``ClassicalSchubertRing`` after negating its coefficient alphabet.

Construct elements from signed permutations, one-line lists/tuples, ordinary
permutations, or scalar coefficients. Multiplication allows different coefficient
alphabets, but requires equal types, primary alphabets and beta. Addition and
subtraction require the same basis; use ``ring.one * element`` to change alphabets.
``expand(deep=False)`` expands coefficients only; full expansion is not implemented.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing.beta"></a>

#### beta

```python
@property
def beta()
```

The K-theoretic deformation parameter.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing.new"></a>

#### new

```python
def new(value)
```

Construct from a permutation, an element of this ring, or a coefficient.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing.from_dict"></a>

#### from\_dict

```python
def from_dict(coefficients)
```

Normalize signed indices, enforce type D parity, and drop exact zeros.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing.mul"></a>

#### mul

```python
def mul(elem, other)
```

Multiply in the left basis, passing both coefficient alphabets to the kernel.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.ClassicalGrothendieckRing.mul_expr"></a>

#### mul\_expr

```python
def mul_expr(elem, expr)
```

Multiply by a scalar coefficient, refusing primary-variable polynomial conversion.

<a id="schubmult.rings.schubert.classical_grothendieck_ring.DGBx"></a>

#### DGBx

```python
def DGBx(w, genset=GeneratingSet("y"), beta=None)
```

Type B double Grothendieck class; ``genset`` selects the coefficient alphabet (``"0"`` for single).

<a id="schubmult.rings.schubert.classical_grothendieck_ring.DGCx"></a>

#### DGCx

```python
def DGCx(w, genset=GeneratingSet("y"), beta=None)
```

Type C double Grothendieck class; ``genset`` selects the coefficient alphabet (``"0"`` for single).

<a id="schubmult.rings.schubert.classical_grothendieck_ring.DGDx"></a>

#### DGDx

```python
def DGDx(w, genset=GeneratingSet("y"), beta=None)
```

Type D double Grothendieck class indexed by an even signed permutation.

