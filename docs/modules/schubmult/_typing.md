<a id="schubmult._typing"></a>

# schubmult.\_typing

Type aliases for the vocabulary shared by the kernels and rings.

The aliases record the *intent* of the polymorphic entry points -- what counts as "a permutation",
"an alphabet", "a coefficient" -- since the runtime coercions (``Permutation(...)``, ``_genset``)
accept several representations.  Symbolic coefficients are SymEngine/SymPy expressions mixed
freely with Python numbers; SymEngine ships no stubs, so ``Expr`` is ``Any`` for the checker and
documentation for the reader.

The aliases are quoted and their targets imported only under ``TYPE_CHECKING``: ``from __future__
import annotations`` defers annotations, not the right-hand side of an alias assignment, and a real
import here would make this module unusable inside `schubmult.combinatorics.permutation` and
`schubmult.symbolic.poly.variables` (its own dependencies).  Modules that *use* the aliases import
them under ``TYPE_CHECKING`` too and write signatures unquoted.

<a id="schubmult._typing.Expr"></a>

#### Expr

A SymEngine or SymPy expression.

<a id="schubmult._typing.Coeff"></a>

#### Coeff

A structure constant: an ``Expr`` or a Python ``int``/``Fraction``.

<a id="schubmult._typing.PermLike"></a>

#### PermLike

Anything ``Permutation(...)`` accepts: a `Permutation` or its one-line array form.

<a id="schubmult._typing.CoeffDict"></a>

#### CoeffDict

``{key: coeff}``, the expansion ``sum coeff * (basis element indexed by key)``; the key type is the
basis index of the ring in question (``Permutation``, a tuple of them, an ``RCGraph``, a word, ...).

<a id="schubmult._typing.PermCoeffDict"></a>

#### PermCoeffDict

``{w: coeff_w}`` indexed by permutations: the currency of the ``schubmult.mult`` kernels.

<a id="schubmult._typing.Alphabet"></a>

#### Alphabet

A coefficient alphabet ``y_1, y_2, ...``: a generating set or a plain sequence of symbols.

