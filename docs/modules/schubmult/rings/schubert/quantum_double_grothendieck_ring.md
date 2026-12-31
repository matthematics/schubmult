<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring"></a>

# schubmult.rings.schubert.quantum\_double\_grothendieck\_ring

Quantum double Grothendieck polynomials: the ``QDGx`` interface.

Multiplication uses the proved type A equivariant quantum K-Pieri kernel;
explicit polynomial expansion uses Lenart--Maeno quantization. This is the
stable polynomial ring: terms outside a chosen finite symmetric group are
not discarded.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckElement"></a>

## QuantumDoubleGrothendieckElement Objects

```python
class QuantumDoubleGrothendieckElement(BaseSchubertElement)
```

A linear combination of quantum double Grothendieck polynomials.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckElement.as_expr"></a>

#### as\_expr

```python
def as_expr()
```

Return display atoms through SymPy, which supports the ring's printing terms.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckElement.simplify"></a>

#### simplify

```python
def simplify(factor=True)
```

Cancel coefficients, optionally factoring their numerators.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckElement.mult_poly"></a>

#### mult\_poly

```python
def mult_poly(poly)
```

Multiply by a coefficient; conversion of arbitrary x-polynomials is not implemented.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing"></a>

## QuantumDoubleGrothendieckRing Objects

```python
class QuantumDoubleGrothendieckRing(BaseSchubertRing)
```

Stable quantum double Grothendieck polynomials with parameter ``beta``.

Products, including mixed coefficient alphabets, use ``grothmult_q_double``
directly. ``as_polynomial()`` and ``expand()`` use ``qgroth_poly``.
Construction from arbitrary expressions involving x is not implemented;
construct basis elements from permutations instead.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.beta"></a>

#### beta

```python
@property
def beta()
```

The K-theoretic deformation parameter.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.new"></a>

#### new

```python
def new(value)
```

Construct from a permutation, an element of this ring, or a coefficient.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.from_dict"></a>

#### from\_dict

```python
def from_dict(coefficients)
```

Construct from permutation coefficients, dropping exact zeros.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.mul"></a>

#### mul

```python
def mul(elem, other)
```

Multiply through the quantum double Grothendieck kernel.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.cached_product"></a>

#### cached\_product

```python
@cache
def cached_product(u, v, basis2)
```

Kernel structure constants in the left factor's coefficient alphabet.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.cached_positive_product"></a>

#### cached\_positive\_product

```python
@cache
def cached_positive_product(u, v, basis2)
```

Use the same kernel, without a separate positivity transformation.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.cached_schubpoly"></a>

#### cached\_schubpoly

```python
@cache
def cached_schubpoly(perm)
```

The explicit Lenart--Maeno quantum double Grothendieck polynomial.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.mul_expr"></a>

#### mul\_expr

```python
def mul_expr(elem, expr)
```

Multiply by a coefficient, refusing unsupported x-polynomial conversion.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QuantumDoubleGrothendieckRing.in_classical_basis"></a>

#### in\_classical\_basis

```python
def in_classical_basis(elem)
```

Re-express the explicit polynomial in the classical double Grothendieck basis.

<a id="schubmult.rings.schubert.quantum_double_grothendieck_ring.QDGx"></a>

#### QDGx

```python
def QDGx(value, genset=GeneratingSet("y"), beta=None)
```

Construct a quantum double Grothendieck element; ``genset`` selects y (or z).

``beta=-1`` uses the usual K-theory convention; ``genset="0"`` gives
non-equivariant quantum Grothendieck polynomials.

