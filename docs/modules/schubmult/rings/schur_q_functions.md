<a id="schubmult.rings.schur_q_functions"></a>

# schubmult.rings.schur\_q\_functions

`SchurQFunctionRing`: Schur ``Q``- or ``P``-functions with symbolic coefficients, without Sage.

``Gamma`` has bases ``Q_lambda`` and ``P_lambda = 2^{-len(lambda)} Q_lambda`` indexed by strict
partitions ``lambda``. These functions are not algebraically independent (``Q_1^2 = 2 Q_2``), so they
are basis keys rather than polynomial variables. Products use the shifted Littlewood--Richardson
coefficients of `schubmult.mult.schur_q`. Coefficients may be any symbolic expressions, for example
polynomials in the alphabets of the type B/C/D Schubert rings, whose ``expand()`` returns elements
of this ring. ``specialize`` evaluates the Schur functions at finitely many values.

<a id="schubmult.rings.schur_q_functions.SchurQFunctionElement"></a>

## SchurQFunctionElement Objects

```python
class SchurQFunctionElement(BaseRingElement)
```

A dict ``{strict partition: coefficient}`` in the ``Q`` or ``P`` basis.

<a id="schubmult.rings.schur_q_functions.SchurQFunctionElement.expand"></a>

#### expand

```python
def expand(deep=True, *args, **kwargs)
```

Expand each coefficient and drop vanishing terms; the Schur functions remain basis elements.

<a id="schubmult.rings.schur_q_functions.SchurQFunctionElement.specialize"></a>

#### specialize

```python
def specialize(values)
```

``sum c_lambda F_lambda(values)``, substituting the finite sequence ``values`` for the variables of ``F``.

<a id="schubmult.rings.schur_q_functions.SchurQFunctionRing"></a>

## SchurQFunctionRing Objects

```python
class SchurQFunctionRing(BaseRing)
```

Schur ``Q``-functions (``basis="Q"``) or ``P``-functions (``basis="P"``) over symbolic coefficients.

``ring[2, 1]`` or ``ring((2, 1))`` is ``F_(2,1)``; other arguments are coefficients. The ``Q`` and
``P`` rings are separate parents, so their elements cannot be added or multiplied together.

<a id="schubmult.rings.schur_q_functions.SchurQFunctionRing.new"></a>

#### new

```python
def new(value)
```

A strict partition (tuple or list) gives its basis element; anything else is a coefficient.

<a id="schubmult.rings.schur_q_functions.schur_q_function_ring"></a>

#### schur\_q\_function\_ring

```python
@cache
def schur_q_function_ring(basis="Q")
```

The shared `SchurQFunctionRing` for ``basis``.

