<a id="schubmult.combinatorics.signed_permutation"></a>

# schubmult.combinatorics.signed\_permutation

Signed permutations: the hyperoctahedral group ``W_infinity`` of types B and C.

A `SignedPermutation` ``w`` is a bijection of ``{..., -2, -1, 1, 2, ...}`` with
``w(-i) = -w(i)`` that fixes all but finitely many ``i``. It is written in one-line
notation ``(w(1), ..., w(n))``, e.g. ``SignedPermutation([-2, 1])``. The simple
reflections are ``s_0``, which negates the first entry, and ``s_i = (i, i+1)(-i, -(i+1))``
for ``i >= 1``; ``w * s_i`` acts on positions and ``s_i * w`` on values.

The class subclasses `Permutation`. It stores the ordinary permutation ``pi`` obtained by
relabelling ``i -> 2i - 1`` and ``-i -> 2i``, so ``s_0 = (1 2)`` and
``s_i = (2i-1, 2i+1)(2i, 2i+2)``. This relabelling is the identity on fixed points past the
window, so ``W_n`` sits inside ``W_{n+1}`` without re-encoding: ``[-1]`` and ``[-1, 2]`` are
the same object, as for `Permutation`. Composition and inversion are those of ``pi``.

The group-theoretic methods (length, descents, Bruhat order, printing, iteration) are
overridden with their type B meanings. Type A combinatorics that is not overridden here
(Lehmer codes, theta, patterns) acts on the encoded permutation `encoded`.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation"></a>

## SignedPermutation Objects

```python
class SignedPermutation(Permutation)
```

A signed permutation, i.e. an element of the type B/C Weyl group ``W_infinity``.

``w[i]`` is the 0-indexed one-line entry ``w(i + 1)`` and ``w(i)`` is 1-indexed, accepting
negative ``i`` (``w(-i) = -w(i)``); both extend by fixed points past the window. ``len(w)``
is the rank, the largest ``i`` with ``w(i) != i``. A signed permutation never equals a plain
`Permutation`; use `from_permutation` to embed ``S_infinity``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.encoded"></a>

#### encoded

```python
@property
def encoded() -> Permutation
```

The ordinary permutation ``pi`` with ``pi(enc(i)) = enc(w(i))``, ``enc(i) = 2i - 1``, ``enc(-i) = 2i``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.rank"></a>

#### rank

```python
@property
def rank() -> int
```

The smallest ``n`` with ``self`` in ``W_n``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.from_permutation"></a>

#### from\_permutation

```python
@classmethod
def from_permutation(cls,
                     perm: Permutation | Sequence[int]) -> SignedPermutation
```

The image of an ordinary permutation under ``S_infinity`` inside ``W_infinity``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.to_permutation"></a>

#### to\_permutation

```python
def to_permutation() -> Permutation
```

The ordinary permutation equal to ``self``; raises if ``self`` has a negative entry.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.is_unsigned"></a>

#### is\_unsigned

```python
@property
def is_unsigned() -> bool
```

Whether ``self`` lies in ``S_infinity`` (no negative entries).

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.sign_changes"></a>

#### sign\_changes

```python
@cached_property
def sign_changes() -> int
```

The number of negative entries, which is the number of ``s_0`` in any reduced word.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.__call__"></a>

#### \_\_call\_\_

```python
def __call__(*tup)
```

``w(i)`` for a nonzero integer ``i`` (``w(-i) = -w(i)``); several arguments or a sequence give a tuple.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.swap"></a>

#### swap

```python
def swap(i: int, j: int) -> SignedPermutation
```

``self`` times the reflection exchanging 0-indexed positions ``i`` and ``j`` (and their negatives).

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.mul_simple"></a>

#### mul\_simple

```python
def mul_simple(i: int, left: bool = False) -> SignedPermutation
```

``self * s_i``, or ``s_i * self`` if ``left``; ``s_0`` is the sign change of 1.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.simple"></a>

#### simple

```python
@classmethod
def simple(cls, i: int) -> SignedPermutation
```

The simple reflection ``s_i`` (``i >= 0``).

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.ref_product"></a>

#### ref\_product

```python
@classmethod
def ref_product(cls, *args: int) -> SignedPermutation
```

The product ``s_{a_1} s_{a_2} ...`` of the simple reflections in ``args``, applied left to right.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.w0"></a>

#### w0

```python
@classmethod
def w0(cls, n: int) -> SignedPermutation
```

The longest element ``(-1, -2, ..., -n)`` of ``W_n``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.all_permutations"></a>

#### all\_permutations

```python
@classmethod
def all_permutations(cls, n: int) -> list[SignedPermutation]
```

All ``2^n n!`` elements of ``W_n``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.grassmannian"></a>

#### grassmannian

```python
@classmethod
def grassmannian(cls, strict_partition: Sequence[int]) -> SignedPermutation
```

The Grassmannian element ``w_lambda``: increasing one-line notation with negative entries ``-lambda_i``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.type_d_grassmannian"></a>

#### type\_d\_grassmannian

```python
@classmethod
def type_d_grassmannian(cls,
                        strict_partition: Sequence[int]) -> SignedPermutation
```

Type D Grassmannian permutation for a strict partition in Billey--Haiman coordinates.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.grassmannian_decomposition"></a>

#### grassmannian\_decomposition

```python
def grassmannian_decomposition() -> tuple[tuple[int, ...], Permutation]
```

``(lambda, b)`` with ``self = w_lambda * b`` length-additively and ``b`` in ``S_infinity``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.inv"></a>

#### inv

```python
@cached_property
def inv() -> int
```

Type B length: ``inv(w(1), ..., w(n)) - sum of the negative entries``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.has_descent"></a>

#### has\_descent

```python
def has_descent(i: int, left: bool = False) -> bool
```

Whether ``l(w s_i) < l(w)`` (or ``l(s_i w) < l(w)`` if ``left``).

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.descents"></a>

#### descents

```python
def descents(zero_indexed: bool = True) -> set[int]
```

Right descents as Coxeter indices ``{i >= 0 : l(w s_i) < l(w)}``, where ``0`` labels ``s_0``.

The ``zero_indexed`` flag of `Permutation.descents` does not apply, since ``s_0`` is a generator here.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.left_descents"></a>

#### left\_descents

```python
def left_descents() -> set[int]
```

Coxeter indices ``i`` with ``l(s_i w) < l(w)``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.reduced_word"></a>

#### reduced\_word

```python
def reduced_word() -> tuple[int, ...]
```

A reduced word ``(a_1, ..., a_l)`` with ``self = s_{a_1} ... s_{a_l}``.

<a id="schubmult.combinatorics.signed_permutation.SignedPermutation.bruhat_leq"></a>

#### bruhat\_leq

```python
def bruhat_leq(perm, perm2: Permutation) -> bool
```

Bruhat order of type B, which is induced from type A on ``-n..n`` (Björner–Brenti, Cor. 8.1.9).

