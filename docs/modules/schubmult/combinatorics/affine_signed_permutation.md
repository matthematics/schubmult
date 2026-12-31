<a id="schubmult.combinatorics.affine_signed_permutation"></a>

# schubmult.combinatorics.affine\_signed\_permutation

Untwisted affine Weyl groups B/C/D, as ``t_translation * finite``.

Finite nodes are ``0, ..., rank-1`` in the package's signed-permutation convention:
node 0 negates the first entry in B/C, and exchanges and negates the first two in D.
The affine node is ``rank``. Translations are epsilon-coordinate vectors in the
coroot lattice (integer vectors in C, even-sum integer vectors in B/D).

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation"></a>

## AffineSignedPermutation Objects

```python
@dataclass(frozen=True, init=False)
class AffineSignedPermutation()
```

An element ``t_lambda w`` of the affine Weyl group of a fixed type and rank.

``finite`` is a signed permutation, ``translation`` is ``lambda`` in epsilon
coordinates. Unlike a stable signed permutation, type and rank are part of
the element's identity. No SageMath dependency is needed.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.simple"></a>

#### simple

```python
@classmethod
def simple(cls, typ: str, rank: int, i: int) -> AffineSignedPermutation
```

Simple reflection at node ``i``; node ``rank`` is the affine node.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.from_word"></a>

#### from\_word

```python
@classmethod
def from_word(cls, typ: str, rank: int,
              word: Iterable[int]) -> AffineSignedPermutation
```

Multiply the indicated simple reflections in order.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.mul_simple"></a>

#### mul\_simple

```python
def mul_simple(i: int) -> AffineSignedPermutation
```

Right multiply by the simple reflection at node ``i``.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.action"></a>

#### action

```python
def action(root: AffineRoot) -> AffineRoot
```

Act on ``(beta, k)``, representing the real affine root ``beta + k*delta``.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.has_descent"></a>

#### has\_descent

```python
def has_descent(i: int) -> bool
```

Whether right multiplication by node ``i`` decreases length.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.reduced_word"></a>

#### reduced\_word

```python
def reduced_word() -> tuple[int, ...]
```

A reduced word in the finite nodes and affine node ``rank``.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.is_grassmannian"></a>

#### is\_grassmannian

```python
@cached_property
def is_grassmannian() -> bool
```

Whether this is the minimal representative modulo the finite Weyl group on the right.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.is_minimal"></a>

#### is\_minimal

```python
def is_minimal(nodes: Iterable[int]) -> bool
```

Whether this is the minimal right-coset representative modulo the nodes.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.parabolic_reduce"></a>

#### parabolic\_reduce

```python
def parabolic_reduce(nodes: Iterable[int]) -> AffineSignedPermutation
```

Return the minimal right-coset representative modulo the nodes.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.right_translation"></a>

#### right\_translation

```python
@cached_property
def right_translation() -> Vector
```

``nu`` in the alternative factorization ``self = w t_nu``.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.coroot_coordinates"></a>

#### coroot\_coordinates

```python
def coroot_coordinates(translation: Sequence[int]) -> Vector
```

Convert an epsilon-coordinate coroot to finite simple-coroot coordinates, nodes 0..rank-1.

<a id="schubmult.combinatorics.affine_signed_permutation.AffineSignedPermutation.peterson_lift"></a>

#### peterson\_lift

```python
def peterson_lift() -> tuple[AffineSignedPermutation, Vector]
```

For a finite element, return ``(w t_lambda, lambda)`` with an antidominant coroot lift.

Strict negativity is only needed at right descents of ``w``. Small lifts
keep localization intervals substantially smaller than a regular shift.

