<a id="schubmult.combinatorics.experimental.inversions_tableau"></a>

# schubmult.combinatorics.experimental.inversions\_tableau

Inversions tableaux and their set-valued extension.

Use the inversion coordinates, rectangle rule and row flags of Ilani Axelrod-Freed's
[Inversions Tableaux](https://arxiv.org/abs/2507.11516v3) (Definition 3.12 and
Lemma 3.15). In the set-valued case, record repeated 0-Hecke comparisons as
additional labels on the same inversion, as in Yoo and Yun's
[canonical set-valued labelling](https://arxiv.org/abs/1305.0129) (Definition 3.6).

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau"></a>

## InversionsTableau Objects

```python
class InversionsTableau()
```

A dict-like assignment of label sets to roots ``(i, j)`` of a permutation, satisfying the
three axioms checked by `is_valid`. Build via the constructor (dict of root -> int-or-set),
`from_rc_graph`, or `from_wc_graph`; convert back via `to_rc_graph`/`to_wc_graph`.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.__init__"></a>

#### \_\_init\_\_

```python
def __init__(_dict, *_, **__)
```

Build from a mapping ``{(i, j): label_or_label_set}`` (roots to integer or set/frozenset labels).

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.iter_keys"></a>

#### iter\_keys

```python
def iter_keys(reverse=False)
```

Iterate over the inversion roots in word order, once per label.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.iter_items"></a>

#### iter\_items

```python
def iter_items(reverse=False)
```

Iterate over (inversion, row label) pairs in word order.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.from_rc_graph"></a>

#### from\_rc\_graph

```python
@classmethod
def from_rc_graph(cls, rc)
```

Build from an `RCGraph`: each left-to-right inversion root gets the row it's crossed at as its label.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.from_wc_graph"></a>

#### from\_wc\_graph

```python
@classmethod
def from_wc_graph(cls, wc)
```

Record the rows of all comparisons of each pair of pipes, including repeated descents.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.perm_word"></a>

#### perm\_word

```python
@cached_property
def perm_word()
```

The possibly non-reduced word of the tableau, with each row read right to left.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.is_valid"></a>

#### is\_valid

```python
@property
def is_valid()
```

Check the inversion shape, row flags, column strictness and rectangle rule.

Unshaded boxes have label zero. For ``i < j < k``, the labels of ``(i, k)``
lie between those of ``(i, j)`` and ``(j, k)``, strictly on the column side.
Repetitions of the earlier arm after the later arm crosses do not bound the corner.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.set_leq"></a>

#### set\_leq

```python
@staticmethod
def set_leq(set1, set2)
```

Check if set1 <= set2, i.e. max(set1) <= min(set2).

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.set_lt"></a>

#### set\_lt

```python
@staticmethod
def set_lt(set1, set2)
```

Check if set1 < set2, i.e. max(set1) < min(set2).

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.all_set_valued_inversions_tableaux"></a>

#### all\_set\_valued\_inversions\_tableaux

```python
@classmethod
def all_set_valued_inversions_tableaux(cls, perm, max_value=None)
```

Enumerate all set-valued inversions tableaux for ``perm``.

Fill only inversions, column by column from top to bottom, so the two
arms of each rectangle are known before its corner. No graphs are
constructed. The optional ``max_value`` bounds every label.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.perm"></a>

#### perm

```python
@cached_property
def perm()
```

The permutation recovered from `perm_word` via the 0-Hecke (Demazure) product.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.compatible_sequence"></a>

#### compatible\_sequence

```python
@cached_property
def compatible_sequence()
```

The row of each letter of `perm_word`, in weakly increasing order.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.is_reduced"></a>

#### is\_reduced

```python
@cached_property
def is_reduced()
```

Whether ``perm_word`` is a reduced word for ``perm``.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.reduced_word"></a>

#### reduced\_word

```python
@cached_property
def reduced_word()
```

A reduced word for ``perm``, retaining only the first comparison of each pair of pipes.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.is_set_valued"></a>

#### is\_set\_valued

```python
@property
def is_set_valued()
```

Whether any root has more than a single label (a genuinely set-valued tableau).

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.to_rc_graph"></a>

#### to\_rc\_graph

```python
def to_rc_graph(length=None)
```

Convert a reduced (non-set-valued) tableau to an `RCGraph` via ``RCGraph.from_reduced_compatible``.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.to_wc_graph"></a>

#### to\_wc\_graph

```python
def to_wc_graph(length=None)
```

Convert to a `WCGraph` with one crossing per label.

<a id="schubmult.combinatorics.experimental.inversions_tableau.InversionsTableau.polyvalue"></a>

#### polyvalue

```python
def polyvalue(x, y=None, *, beta=None, prop_beta=False)
```

Monomial contribution of this tableau to the (beta-deformed) Grothendieck polynomial:
``prod_v x[v] ** |labels at v|``, times a power of ``beta`` accounting for non-reduced excess.

