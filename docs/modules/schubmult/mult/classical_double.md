<a id="schubmult.mult.classical_double"></a>

# schubmult.mult.classical\_double

Equivariant Schubert calculus of types B, C and D from Ikeda–Mihalcea–Naruse double Schubert polynomials.

Ikeda, Mihalcea and Naruse ("Double Schubert polynomials for the classical groups", Adv. Math. 226
(2011), arXiv:0810.1348) construct double Schubert polynomials ``C_w(z, t; x)`` for ``w`` a signed
permutation, in the ring ``R_infinity = Z[t] (x) Gamma (x) Z[z]`` with ``Gamma`` spanned by the Schur
``Q``-functions ``Q_lambda(x)``. They form a ``Z[t]``-basis whose structure constants are the
equivariant Schubert structure constants of the type C flag varieties ``Sp_{2n}/B`` (for every ``n``
large enough), and ``B_w = 2^{-s(w)} C_w``, with ``s(w)`` the number of negative entries, does the same
for type B (``SO_{2n+1}/B``).

In the *mixed basis* ``Q_lambda(x) S_b(z)`` (``b`` an ordinary permutation, ``S_b`` its type A
Schubert polynomial), IMN give the explicit expansion (Cor. 8.10 and Lemma 8.11)

    C_w(z, t; x) = sum_{w = a v b} S_{a^{-1}}(-t) F_v(x) S_b(z),

over length-additive factorizations with ``a, b`` in ``S_infinity``, where ``F_v = C_v(0, 0; x)`` is the
type C Stanley symmetric function. Equivalently ``C_w(z, t; x) = sum_{w = a v} S_{a^{-1}}(-t) C_v(z, 0; x)``,
a unitriangular change of basis to the single (Billey–Haiman) polynomials. Single products use the
integer Pieri kernel in `classical_single`. In the independent reference calculation, the mixed
expansions are multiplied with the shifted Littlewood–Richardson rule of
`schur_q` and the type A kernel `schubmult_py`, and the result is converted back to the ``C_w`` basis by
peeling leading terms: writing ``w = w_lambda b`` with ``w_lambda`` Grassmannian, ``Q_lambda S_b`` is the
unique term of ``C_w`` maximizing ``(l(b), |lambda|)``, with coefficient ``1``. For double and mixed-alphabet
products, `_classical_double_pieri` splits just the right factor into type A double Schuberts and factorial
Pieri rows and applies them directly to the left double basis.

For type D (``SO_{2n}/B``) the same factorization uses even signed permutations, the type D
Stanley function ``E_v`` and the Schur ``P_lambda`` basis. The fork generator exchanges the
first two entries and negates both; it is not the type B/C sign change.

Variables: ``z`` is the ring generating set (``x`` in schubmult conventions), ``t`` is ``coeff_genset``.

<a id="schubmult.mult.classical_double.stanley_q_expansion"></a>

#### stanley\_q\_expansion

```python
@cache
def stanley_q_expansion(v: SignedPermutation) -> dict[tuple[int, ...], int]
```

The type C Stanley symmetric function ``F_v = C_v(0, 0; x)`` in the ``Q_lambda`` basis.

Its monomial coefficients are read off ``A(x_1) A(x_2) ...`` (Fomin–Kirillov, Billey–Haiman), which
generates the type B Stanley function ``2^{-s(v)} F_v``.

<a id="schubmult.mult.classical_double.stanley_d_expansion"></a>

#### stanley\_d\_expansion

```python
@cache
def stanley_d_expansion(v: SignedPermutation) -> dict[tuple[int, ...], int]
```

Type D Stanley symmetric function ``E_v`` in Schur P-functions (Billey–Haiman).

<a id="schubmult.mult.classical_double.classical_mixed_expansion"></a>

#### classical\_mixed\_expansion

```python
def classical_mixed_expansion(
        w: SignedPermutation,
        coeff_genset=None,
        typ: str = "C") -> dict[tuple[tuple[int, ...], Permutation], object]
```

``X_w(z, t; x)`` in the mixed basis ``F_lambda(x) S_b(z)`` (Q in C, P in B/D).

With ``coeff_genset=None`` this is the single polynomial ``C_w(z, 0; x)`` (Billey–Haiman).

<a id="schubmult.mult.classical_double.mixed_to_classical"></a>

#### mixed\_to\_classical

```python
def mixed_to_classical(f: Mapping,
                       coeff_genset=None,
                       typ: str = "C") -> dict[SignedPermutation, object]
```

Inverse of the mixed-basis expansion (Q in C, P in B/D).

<a id="schubmult.mult.classical_double.schubmult_classical_double"></a>

#### schubmult\_classical\_double

```python
def schubmult_classical_double(
        perm_dict: Mapping,
        v: SignedPermutation,
        coeff_genset=None,
        typ: str = "C",
        *,
        coeff_genset2=None) -> dict[SignedPermutation, object]
```

Multiply ``sum_u perm_dict[u] X_u`` by ``X_v``, where ``X`` is ``B``, ``C`` or ``D``.

``perm_dict`` and the result use ``coeff_genset``; the right factor uses ``coeff_genset2``,
which defaults to ``coeff_genset``. Both factors share the primary and auxiliary alphabets.
``coeff_genset=None`` selects a single (Billey–Haiman) basis; use ``ZeroGeneratingSet()`` for
an explicitly single right factor. Coefficients remain unexpanded polynomials in both
coefficient alphabets, or integers when both are single. Type B uses ``B_w = 2^{-s(w)} C_w``.

<a id="schubmult.mult.classical_double.classical_localization"></a>

#### classical\_localization

```python
def classical_localization(w: SignedPermutation,
                           v: SignedPermutation,
                           coeff_genset,
                           typ: str = "C") -> object
```

The restriction ``Phi_v(X_w)`` of the B/C/D class to the torus-fixed point ``v`` (IMN §6).

``Phi_v`` sends ``z_i -> t_{v(i)}`` and ``Q_lambda(x) -> Q_lambda(t_{|v(i)|} : v(i) < 0)``, where
``t_{-i} = -t_i``. The result is ``0`` unless ``w <= v`` in Bruhat order.

