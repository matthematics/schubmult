<a id="schubmult.mult.schur_q"></a>

# schubmult.mult.schur\_q

Schur P- and Q-functions, the symmetric-function part of type B/C/D Schubert calculus.

``Gamma = Z[Q_1, Q_2, ...]`` has Z-basis ``Q_lambda`` over strict partitions ``lambda``, and
``Q_lambda = 2^{len(lambda)} P_lambda``. Both are generating functions of marked shifted tableaux
(Macdonald, *Symmetric Functions and Hall Polynomials*, III.8); for ``P_lambda`` the diagonal is
unmarked. Monomial coefficients are computed one variable at a time from the shapes a single
letter can fill. An element of ``Gamma`` is recovered from its coefficients on ``x^mu`` for strict
``mu`` by peeling leading terms in lexicographic order, since the leading monomial of
``P_lambda`` is ``x^lambda`` with coefficient 1.

Strict partitions are tuples of strictly decreasing positive integers, and elements of
``Gamma`` are dicts ``{lambda: coefficient}`` in the ``Q`` (or ``P``) basis.

<a id="schubmult.mult.schur_q.strict_partitions"></a>

#### strict\_partitions

```python
def strict_partitions(n: int) -> Iterator[tuple[int, ...]]
```

Strict partitions of ``n`` in decreasing lexicographic order.

<a id="schubmult.mult.schur_q.p_monomial_coefficient"></a>

#### p\_monomial\_coefficient

```python
@cache
def p_monomial_coefficient(lam: tuple[int, ...], mu: tuple[int, ...]) -> int
```

Coefficient of ``x_1^{mu_1} x_2^{mu_2} ...`` in ``P_lambda`` (``mu`` a weakly decreasing tuple).

<a id="schubmult.mult.schur_q.q_monomial_coefficient"></a>

#### q\_monomial\_coefficient

```python
def q_monomial_coefficient(lam: tuple[int, ...], mu: tuple[int, ...]) -> int
```

Coefficient of ``x^mu`` in ``Q_lambda = 2^{len(lambda)} P_lambda``.

<a id="schubmult.mult.schur_q.to_q_basis"></a>

#### to\_q\_basis

```python
def to_q_basis(monomial_coefficient: Callable[[tuple[int, ...]], int],
               degree: int,
               basis: str = "Q") -> dict[tuple[int, ...], int]
```

Expand a homogeneous element of ``Gamma`` in the ``Q`` (or ``P``) basis.

``monomial_coefficient(mu)`` must return the coefficient of ``x^mu`` for strict partitions ``mu``
of ``degree``. Raises ``ValueError`` if the coefficients are not those of an integral element.

<a id="schubmult.mult.schur_q.q_product"></a>

#### q\_product

```python
@cache
def q_product(lam: tuple[int, ...],
              mu: tuple[int, ...]) -> dict[tuple[int, ...], int]
```

``Q_lambda Q_mu`` in the ``Q`` basis (shifted Littlewood–Richardson coefficients).

<a id="schubmult.mult.schur_q.p_product"></a>

#### p\_product

```python
@cache
def p_product(lam: tuple[int, ...],
              mu: tuple[int, ...]) -> dict[tuple[int, ...], int]
```

Shifted LR coefficients for ``P_lam P_mu``, using ``Q_lam = 2^len(lam) P_lam``.

<a id="schubmult.mult.schur_q.q_evaluate"></a>

#### q\_evaluate

```python
def q_evaluate(lam: tuple[int, ...], values: Sequence) -> object
```

``Q_lambda(values[0], ..., values[k-1])``, the specialization to finitely many variables.

<a id="schubmult.mult.schur_q.p_evaluate"></a>

#### p\_evaluate

```python
def p_evaluate(lam: tuple[int, ...], values: Sequence) -> object
```

Finite-alphabet specialization of ``P_lambda`` (unmarked diagonal).

