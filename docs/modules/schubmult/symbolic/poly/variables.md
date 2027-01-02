<a id="schubmult.symbolic.poly.variables"></a>

# schubmult.symbolic.poly.variables

Generating sets: indexed families of variables ``x_0, x_1, x_2, ...`` used as ring generators.

`GeneratingSet("x")` starts with ``DEF_GENSET_SIZE`` symbols and doubles its cache as needed;
nonnegative indexing and bounded slices have no fixed upper limit. Length, iteration, negative
indices, and open-ended slices refer to the currently cached finite prefix. ``gs[i]`` is the symbol
``x_i``, and the polynomial variables are ``x_1, x_2, ...`` (``x_0`` is unused), so an exponent
tuple ``(a_1, ..., a_n)`` means ``x_1^{a_1} ... x_n^{a_n}``. `MaskedGeneratingSet` hides a set of indices of a base set,
`CustomGeneratingSet` wraps an arbitrary sequence of expressions, and `ZeroGeneratingSet`
returns 0 for every index (used for single Schubert polynomials as a degenerate coefficient
set). `genset_dict_from_expr` converts a polynomial expression into ``{exponent_tuple: coeff}``.

<a id="schubmult.symbolic.poly.variables.GeneratingSet_base"></a>

## GeneratingSet\_base Objects

```python
class GeneratingSet_base()
```

Interface for generating sets: indexing, length, ``index(symbol)`` (``-1`` if absent), and ``label``.

<a id="schubmult.symbolic.poly.variables.GeneratingSet_base.index"></a>

#### index

```python
def index(other: object) -> int
```

Position of the symbol ``other`` in this set, or ``-1``.

<a id="schubmult.symbolic.poly.variables.GeneratingSet_base.involves"></a>

#### involves

```python
def involves(expr: Expr) -> bool
```

Whether ``expr`` depends on a generator from this alphabet.

<a id="schubmult.symbolic.poly.variables.ZeroGeneratingSet"></a>

## ZeroGeneratingSet Objects

```python
class ZeroGeneratingSet(GeneratingSet_base)
```

A generating set every entry of which is ``0``; contains no symbols.

<a id="schubmult.symbolic.poly.variables.GeneratingSet"></a>

## GeneratingSet Objects

```python
class GeneratingSet(GeneratingSet_base)
```

The interned family ``name_0, name_1, ...``; ``gs[i]`` is the symbol ``name_i`` and ``gs(i)`` is ``gs[i - 1]``.

<a id="schubmult.symbolic.poly.variables.GeneratingSet.__call__"></a>

#### \_\_call\_\_

```python
def __call__(index: int) -> Expr
```

1-indexed

<a id="schubmult.symbolic.poly.variables.GeneratingSet.label"></a>

#### label

```python
@property
def label() -> str
```

The variable name, e.g. ``"x"``.

<a id="schubmult.symbolic.poly.variables.GeneratingSet.index"></a>

#### index

```python
def index(v: object) -> int
```

Position of the symbol ``v`` in this set, or ``-1``.

<a id="schubmult.symbolic.poly.variables.MaskedGeneratingSet"></a>

## MaskedGeneratingSet Objects

```python
class MaskedGeneratingSet(GeneratingSet_base)
```

A base generating set with the (1-indexed) positions in ``index_mask`` removed and the rest
renumbered consecutively; ``complement()`` gives the set of the masked variables instead.

<a id="schubmult.symbolic.poly.variables.MaskedGeneratingSet.base_genset"></a>

#### base\_genset

```python
@property
def base_genset() -> GeneratingSet_base
```

The underlying unmasked generating set.

<a id="schubmult.symbolic.poly.variables.MaskedGeneratingSet.index_mask"></a>

#### index\_mask

```python
@property
def index_mask() -> tuple[int, ...]
```

Sorted tuple of the hidden 1-indexed positions.

<a id="schubmult.symbolic.poly.variables.MaskedGeneratingSet.complement"></a>

#### complement

```python
def complement() -> MaskedGeneratingSet
```

The masked set on the complementary positions.

<a id="schubmult.symbolic.poly.variables.MaskedGeneratingSet.__call__"></a>

#### \_\_call\_\_

```python
def __call__(index: int) -> Expr
```

1-indexed

<a id="schubmult.symbolic.poly.variables.CustomGeneratingSet"></a>

## CustomGeneratingSet Objects

```python
class CustomGeneratingSet(GeneratingSet_base)
```

A generating set over an explicit sequence of expressions (sympified on construction).

<a id="schubmult.symbolic.poly.variables.CustomGeneratingSet.__call__"></a>

#### \_\_call\_\_

```python
def __call__(index: int) -> Expr
```

1-indexed

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables"></a>

## ChangeOfVariables Objects

```python
class ChangeOfVariables(GeneratingSet_base)
```

An indexed change of variables from ``source`` to expressions in ``target``.

``rule(i, target)`` gives the image of the zero-indexed generator ``source[i]``.
Use ``subs(expr)`` to apply the resulting substitution to an expression.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.source"></a>

#### source

```python
@property
def source() -> GeneratingSet_base
```

The generating set being replaced.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.target"></a>

#### target

```python
@property
def target() -> GeneratingSet_base
```

The generating set used to form replacement expressions.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.label"></a>

#### label

```python
@property
def label() -> str | None
```

The label of the target generating set.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.__call__"></a>

#### \_\_call\_\_

```python
def __call__(index: int) -> Expr
```

Return the image of the 1-indexed source generator.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.index"></a>

#### index

```python
def index(value: object) -> int
```

Position of a source generator, or ``-1`` if it is not in the source.

<a id="schubmult.symbolic.poly.variables.ChangeOfVariables.subs"></a>

#### subs

```python
def subs(expr: Expr) -> Expr
```

Apply this change of variables to ``expr``.

<a id="schubmult.symbolic.poly.variables.NotEnoughGeneratorsError"></a>

## NotEnoughGeneratorsError Objects

```python
class NotEnoughGeneratorsError(ValueError)
```

Raised when an operation needs more generators than a generating set provides.

<a id="schubmult.symbolic.poly.variables.poly_genset"></a>

#### poly\_genset

```python
@cache
def poly_genset(v: str | int | float) -> GeneratingSet_base
```

``GeneratingSet(v)``, or a `ZeroGeneratingSet` for the sentinels ``ZeroVar``/``NoneVar``.

<a id="schubmult.symbolic.poly.variables.genset_dict_from_expr"></a>

#### genset\_dict\_from\_expr

```python
def genset_dict_from_expr(
        expr: Expr,
        genset: GeneratingSet_base,
        length: int | None = None) -> dict[tuple[int, ...], Expr]
```

Write a polynomial in the generators of ``genset`` as ``{exponent_tuple: coeff}``.

Exponent tuples are 0-indexed by generator position ``genset(i) -> tuple[i - 1]`` and have
length ``length`` (default: the largest generator index present). Factors free of the
generators go into the coefficient; a factor mixing generators with other symbols raises.

