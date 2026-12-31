<a id="schubmult.sage.symengine_ring"></a>

# schubmult.sage.symengine\_ring

Unexpanded coefficients: a Sage ring of raw SymEngine expressions

Every native Sage polynomial ring keeps its elements in expanded normal form. For Schubert structure
constants that is an exponential loss: the kernels produce coefficients as products of linear
factors (``(y_1 - y_3)*(y_2 - y_3)``, ``prod (1 + beta*y_i)**e`` denominators) whose expansions are
vastly larger. :class:`SymEngineRing` is a coefficient ring whose elements are SymEngine expression
trees kept exactly as the kernel built them: ``+`` and ``*`` are structural, zero is the literal
``0``, and nothing is ever expanded unless asked for. A
:class:`~sage.combinat.free_module.CombinatorialFreeModule` over it removes zero terms by truth
value, so raw kernel output can be used as module coefficients without any conversion.

Variables keep schubmult's names and 1-based indices (``y_1`` is the first variable), unlike the
polynomial base rings of the other parents in :mod:`schubmult.sage`, which are 0-indexed.

EXAMPLES::

    sage: from schubmult.sage.symengine_ring import SymEngineRing
    sage: E = SymEngineRing(QQ); E
    Ring of SymEngine expressions over Rational Field
    sage: y1, y2, y3 = (E.variable('y', i) for i in (1, 2, 3))
    sage: c = (y1 - y3) * (y2 - y3); c
    (y_1 - y_3)*(y_2 - y_3)
    sage: c.expand()
    y_2*y_1 - y_2*y_3 - y_3*y_1 + y_3**2
    sage: c == c.expand()                          # equality of two expressions is semantic ...
    True
    sage: bool(c - c.expand()), c - c.expand() == 0   # ... zero tests are structural
    (True, False)
    sage: M = CombinatorialFreeModule(E, Permutations())
    sage: v = c * M.monomial(Permutation([2, 1])) + (y1 - y2) * M.monomial(Permutation([1, 3, 2])); v
    (y_1-y_2)*B[[1, 3, 2]] + ((y_1-y_3)*(y_2-y_3))*B[[2, 1]]
    sage: v.map_coefficients(lambda a: a.expand())
    (y_1-y_2)*B[[1, 3, 2]] + (y_2*y_1-y_2*y_3-y_3*y_1+y_3**2)*B[[2, 1]]
    sage: c.to_polynomial(InfinitePolynomialRing(QQ, ['y']))
    y_2^2 - y_2*y_1 - y_2*y_0 + y_1*y_0

Expressions can be moved into a Sage polynomial ring (there the indices become 0-based), and Sage
polynomials and rationals coerce in::

    sage: R.<a0, a1> = QQ[]
    sage: E(a0*a1 + 1) * c
    (y_1 - y_3)*(y_2 - y_3)*(1 + a_2*a_1)
    sage: E(QQ(1)/2) * y1
    (1/2)*y_1

<a id="schubmult.sage.symengine_ring.REPR_TREE_LIMIT"></a>

#### REPR\_TREE\_LIMIT

larger coefficient trees print in normal form

<a id="schubmult.sage.symengine_ring.nonzero_mask"></a>

#### nonzero\_mask

```python
def nonzero_mask(exprs, points=2)
```

For each SymEngine expression, whether it is nonzero at one of ``points`` random points modulo
the prime `2^{61} - 1` (so certainly nonzero as a rational function).

One shared evaluation per point over all the expressions: the coefficients of one product share
most of their subtrees. An expression vanishing at every point is reported zero -- for a nonzero
rational function of degree `d` that happens with probability at most `(d / 2^{61})^{	ext{points}}`;
one undefined at every point (a denominator vanishing there) is reported nonzero.

<a id="schubmult.sage.symengine_ring.is_identically_zero"></a>

#### is\_identically\_zero

```python
def is_identically_zero(expr)
```

Whether the SymEngine expression ``expr`` is zero as a rational function.

Evaluation at a few random points first (one pass over the shared subtrees): a nonzero value
proves nonvanishing, which is the common case. Only an expression vanishing at every point is
expanded (over a common denominator) for a proof.

<a id="schubmult.sage.symengine_ring.symengine_to_sage_scalar"></a>

#### symengine\_to\_sage\_scalar

```python
def symengine_to_sage_scalar(e, R)
```

SymEngine integer or rational -> element of ``R``.

<a id="schubmult.sage.symengine_ring.tree_size"></a>

#### tree\_size

```python
def tree_size(expr, limit)
```

Number of nodes of the expression *tree* (shared subtrees counted each time), stopping past ``limit``.

<a id="schubmult.sage.symengine_ring.SymEngineExpression"></a>

## SymEngineExpression Objects

```python
class SymEngineExpression(CommutativeRingElement)
```

A SymEngine expression as a Sage ring element. Arithmetic is structural (no expansion, no
cancellation); ``bool``, ``is_zero`` and comparison with ``0`` test for the literal zero.
``==`` against anything else is semantic: structural first, then evaluation at random integer
points (which settles the nonzero case cheaply), and only an expression vanishing at every point is
expanded.

EXAMPLES::

    sage: from schubmult.sage.symengine_ring import SymEngineRing
    sage: E = SymEngineRing(ZZ); a = E.variable('a', 1); b = E.variable('b', 1)
    sage: (a + b)^2 - (a + b)^2
    0
    sage: (a + b)^2 - (a^2 + 2*a*b + b^2)
    -(2*a_1*b_1 + a_1**2 + b_1**2) + (a_1 + b_1)**2
    sage: bool(_), _ == 0, _.is_zero(), _.is_identically_zero()
    (True, False, False, True)
    sage: (a + b)^2 == a^2 + 2*a*b + b^2
    True
    sage: hash(a + b) == hash(b + a)
    True

<a id="schubmult.sage.symengine_ring.SymEngineExpression.expr"></a>

#### expr

```python
def expr()
```

The underlying SymEngine expression.

<a id="schubmult.sage.symengine_ring.SymEngineExpression.is_identically_zero"></a>

#### is\_identically\_zero

```python
def is_identically_zero()
```

Whether the expression is zero as a rational function (``is_zero`` tests for the literal zero).

<a id="schubmult.sage.symengine_ring.SymEngineExpression.expand"></a>

#### expand

```python
def expand()
```

The expanded expression (sum of monomials); exponential in the size of the tree.

<a id="schubmult.sage.symengine_ring.SymEngineExpression.factor"></a>

#### factor

```python
def factor()
```

The expression in factored form (via SymPy).

<a id="schubmult.sage.symengine_ring.SymEngineExpression.variables"></a>

#### variables

```python
def variables()
```

The variables occurring in the expression, as ring elements.

<a id="schubmult.sage.symengine_ring.SymEngineExpression.subs"></a>

#### subs

```python
def subs(in_dict=None, **kwds)
```

Substitute; keys may be ring elements, SymEngine symbols, or variable names (``y_1``).

<a id="schubmult.sage.symengine_ring.SymEngineExpression.to_polynomial"></a>

#### to\_polynomial

```python
def to_polynomial(B, named=None)
```

The expression as an element of the Sage ring ``B`` (an infinite or finite polynomial ring,
or the fraction field of one). The 1-based variable ``y_i`` becomes the 0-based ``y_{i-1}``.
``named`` maps unindexed symbol names to elements of ``B``.

<a id="schubmult.sage.symengine_ring.SymEngineExpression.normal_form"></a>

#### normal\_form

```python
def normal_form()
```

The expression as a Sage polynomial (or fraction) in a ring on the symbols that occur, named as
in the expression (``y_3`` stays ``y_3``; ``β`` becomes ``beta``). Computed in libsingular with
the subtrees shared, which is far cheaper than ``expand``; this is how large coefficients print.

EXAMPLES::

    sage: from schubmult.sage.symengine_ring import SymEngineRing
    sage: E = SymEngineRing(ZZ); y = [E.variable('y', i) for i in range(4)]
    sage: ((y[1] - y[3]) * (y[2] - y[3])).normal_form()
    y_1*y_2 - y_1*y_3 - y_2*y_3 + y_3^2
    sage: (y[1] / (1 + E.symbol('β') * y[2])).normal_form()
    y_1/(y_2*beta + 1)

<a id="schubmult.sage.symengine_ring.normal_forms"></a>

#### normal\_forms

```python
def normal_forms(exprs, R)
```

Sage polynomials (or fractions) over ``R`` for a batch of SymEngine expressions, in one ring on
the union of their symbols and with one memo: the coefficients of a product share their subtrees.

<a id="schubmult.sage.symengine_ring.SymEngineRing"></a>

## SymEngineRing Objects

```python
class SymEngineRing(UniqueRepresentation, Parent)
```

The ring of SymEngine expressions with rational (``scalars=QQ``) or integer (``ZZ``) scalars.

This is a commutative ring in Sage's sense -- it is the polynomial ring in all the indexed
variables, presented without a normal form -- with the arithmetic cost model of the kernels:
multiplication of coefficients is concatenation of factor lists.

EXAMPLES::

    sage: from schubmult.sage.symengine_ring import SymEngineRing
    sage: E = SymEngineRing(ZZ); E
    Ring of SymEngine expressions over Integer Ring
    sage: E is SymEngineRing(ZZ), E is loads(dumps(E))
    (True, True)
    sage: TestSuite(E).run()
    sage: E.variable('q', 2) * 3 + 1
    1 + 3*q_2
    sage: E(ZZ(1)/2)
    Traceback (most recent call last):
    ...
    TypeError: 1/2 is not an integer

<a id="schubmult.sage.symengine_ring.SymEngineRing.variable"></a>

#### variable

```python
def variable(letter, i)
```

The schubmult variable ``<letter>_<i>`` (1-based ``i``) as a ring element.

<a id="schubmult.sage.symengine_ring.SymEngineRing.symbol"></a>

#### symbol

```python
def symbol(name)
```

An unindexed symbol (e.g. ``'beta'``) as a ring element.

