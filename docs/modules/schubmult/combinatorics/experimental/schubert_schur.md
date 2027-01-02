<a id="schubmult.combinatorics.experimental.schubert_schur"></a>

# schubmult.combinatorics.experimental.schubert\_schur

Unsigned marginal counts for ordinary Schubert times Schur (not a fast multiplication kernel).

coefficient(u, shape, k, w) computes one stable coefficient. product(u, shape, k)
computes the stable product, not its truncation to the input symmetric group.
The construction uses Pawlowski's positroid diagram theorem (arXiv:1612.00097,
Theorem 1.6 and Proposition 7.10). See the companion note schubert-schur-margins.tex.

<a id="schubmult.combinatorics.experimental.schubert_schur.hook_count"></a>

#### hook\_count

```python
def hook_count(cells: Sequence[Cell], leg: int) -> int
```

Count subsets of non-root components of a forest for a complementary hook.

<a id="schubmult.combinatorics.experimental.schubert_schur.diagram_count"></a>

#### diagram\_count

```python
def diagram_count(cells: Sequence[Cell], mu: Sequence[int]) -> int
```

Multiplicity for a diagram and a partition of its size.

<a id="schubmult.combinatorics.experimental.schubert_schur.coefficient"></a>

#### coefficient

```python
def coefficient(u: Sequence[int], shape: Sequence[int], k: int,
                w: Sequence[int]) -> int
```

Stable ordinary coefficient of S_w in S_u s_shape(x_1,...,x_k).

<a id="schubmult.combinatorics.experimental.schubert_schur.product"></a>

#### product

```python
def product(u: Sequence[int], shape: Sequence[int],
            k: int) -> dict[Permutation, int]
```

Use the support of iterated column Pieri as a finite list of candidate endpoints.

