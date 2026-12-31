<a id="schubmult.rings.schubert.quantum_classical_schubert_ring"></a>

# schubmult.rings.schubert.quantum\_classical\_schubert\_ring

Finite-rank quantum cohomology of flags in types B/C/D, without Sage.

This is a Schubert-class multiplication API, not a quantum polynomial
presentation. Full flags use quantum Chevalley for divisors and Peterson localization otherwise.
Partial flags use Peterson--Woodward or, for maximal isotropic spaces, classical multiplication.

<a id="schubmult.rings.schubert.quantum_classical_schubert_ring.QuantumClassicalSchubertElement"></a>

## QuantumClassicalSchubertElement Objects

```python
class QuantumClassicalSchubertElement(FormalSchubertClassElement)
```

A dict ``{SignedPermutation: coefficient}`` in finite-rank quantum cohomology.

<a id="schubmult.rings.schubert.quantum_classical_schubert_ring.QuantumClassicalSchubertRing"></a>

## QuantumClassicalSchubertRing Objects

```python
class QuantumClassicalSchubertRing(BaseSchubertRing)
```

``QH*(G/P)`` for type ``typ`` and fixed ``rank``, in the Schubert basis.

Indices are signed permutations (even sign parity in D). Quantum variables
``q_var[1], ..., q_var[rank]`` correspond to finite nodes ``0, ..., rank-1``.
Thus ``q_var[1]`` is the sign-change coroot in B/C, or the ``[-2, -1]`` fork
coroot in D; ``q_var[2]`` is the ``[2, 1]`` coroot.

For partial flags, give the Levi simple nodes as ``parabolic``. Indices must
have no right descents there. Quantum variables are reindexed consecutively
starting at 1 on the remaining nodes, in increasing order.

Supports construction, addition, scalar multiplication and quantum products,
all Sage-free. ``expand(deep=False)`` expands coefficients only; polynomial
expansion is not implemented. Localization is best suited to small ranks.

<a id="schubmult.rings.schubert.quantum_classical_schubert_ring.QSBx"></a>

#### QSBx

```python
def QSBx(w, rank, q_var="q", *, parabolic=())
```

The type B quantum Schubert class of the signed permutation ``w`` in ``QH*(G/P)`` of rank ``rank``.

For example ``QSBx(SignedPermutation([-2, 1]), 2)``; its ring is ``QSBx(w, rank).ring``.

<a id="schubmult.rings.schubert.quantum_classical_schubert_ring.QSCx"></a>

#### QSCx

```python
def QSCx(w, rank, q_var="q", *, parabolic=())
```

The type C quantum Schubert class of the signed permutation ``w`` in ``QH*(G/P)`` of rank ``rank``.

<a id="schubmult.rings.schubert.quantum_classical_schubert_ring.QSDx"></a>

#### QSDx

```python
def QSDx(w, rank, q_var="q", *, parabolic=())
```

The type D quantum Schubert class of the signed permutation ``w`` (even sign parity) in rank ``rank``.

