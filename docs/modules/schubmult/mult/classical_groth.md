<a id="schubmult.mult.classical_groth"></a>

# schubmult.mult.classical\_groth

K-theoretic Schubert calculus of types B, C and D: Grothendieck polynomials from type A ingredients.

Kirillov and Naruse ("Construction of double Grothendieck polynomials of classical types using
IdCoxeter algebras", arXiv:1504.08089, Def. 9 and Prop. 2) build the Grothendieck classes
``G_w^X(a, b; x)`` of the flag varieties ``X = B, C, D`` as the K-theoretic version of the
Ikeda–Mihalcea–Naruse construction used in `classical_double`. With ``x (+) y = x + y + beta*x*y``
and the 0-Hecke relations ``u_i^2 = beta*u_i`` (the ``s_0`` generator included),

    G_w(a, b; x) = sum_{v1 * u * v2 = w} beta^{l(v1) + l(u) + l(v2) - l(w)} G_{v1^{-1}}(b) F_u(x) G_{v2}(a),

summed over *Demazure products* ``v1 * u * v2 = w`` with ``v1, v2`` in ``S_infinity`` and ``u`` a signed
permutation, where ``G`` is the type A Grothendieck polynomial and ``F_u`` is the K-theoretic Stanley
function, the coefficient of ``u`` in ``prod_i F_n(x_i)`` for the 0-Hecke row

    F_n(x) = h_{n-1}(x) ... h_1(x) h_0(x) h_1(x) ... h_{n-1}(x),    h_i(x) = 1 + x u_i

(``h_0`` squared in type C, that is ``h_0(x (+) x)``; the fork generator in place of ``h_0`` and no ``h_1`` on
the right in type D). For Grassmannian ``w_lambda`` the Stanley function ``F_{w_lambda}`` is the
K-theoretic Schur function ``GP_lambda`` (types B and D) or ``GQ_lambda`` (type C) of Ikeda–Naruse.

Everything is computed at ``beta = 1`` with integer arithmetic and homogeneity (``deg beta = -1``, every
other variable of degree 1) restores the powers of ``beta``: a term ``GQ_nu(x) G_b(z)`` in ``G_w`` carries
``beta^{|nu| + l(b) - l(w)}``. The mixed basis ``GQ_nu(x) G_b(z)`` mirrors that of `classical_double`:
single products multiply the ``GQ`` (or ``GP``) factor with a shifted-tableau-free convolution of monomial
coefficients and the ``G`` factor with the type A kernel `grothmult_py`, then peel leading terms. The
leading term of ``G_w`` in the order (lowest degree, then largest ``l(b)``) is ``GQ_lambda G_b`` with
``w = w_lambda b``, exactly as in cohomology.

Single products (no coefficient alphabet) have integer structure constants times powers of ``beta``; at
``beta = 0`` they are those of ``schubmult_classical_double(..., coeff_genset=None)``.

Equivariant products (a coefficient alphabet ``y``, the ``b`` of the formula above) have coefficients rational
in ``y``. They come from the single products by a change of basis: with the 0-Hecke algebra of ``S_infinity``,

    sum_w G_w(y; x) T_w = Psi(y) * sum_w G_w(0; x) T_w,    Psi(y) = prod_{i = n-1, ..., 1} h_i(y_i) ... h_{n-1}(y_i),

so ``G_w(y) = sum_s M_{ws} G_s(0)`` for the matrix ``M`` of left multiplication by ``Psi(y)``. Both factors
are sent to the single basis, multiplied there, and sent back by ``Psi(y)^{-1}`` (``h_i(y)^{-1} = h_i(ybar)``,
``ybar = -y / (1 + beta*y)``). The coefficients are kept as exact Laurent polynomials in ``beta`` and
``1 + beta*y_i``, so there is no gcd, zero test or symbolic expansion. At ``beta = 0`` the result is
``schubmult_classical_double`` with ``t_i = -y_i``, just as ``grothmult_double`` relates to ``schubmult_double``
in type A.

<a id="schubmult.mult.classical_groth.k_stanley_expansion"></a>

#### k\_stanley\_expansion

```python
@cache
def k_stanley_expansion(v: SignedPermutation,
                        typ: str = "C") -> dict[tuple[int, ...], int]
```

The K-theoretic Stanley function ``F_v`` at ``beta = 1`` in the ``GP_nu`` (B, D) or ``GQ_nu`` (C) basis.

The coefficient of ``GQ_nu`` carries ``beta^{|nu| - l(v)}``.

<a id="schubmult.mult.classical_groth.grothmult_classical"></a>

#### grothmult\_classical

```python
def grothmult_classical(perm_dict: Mapping,
                        v: SignedPermutation,
                        coeff_genset=None,
                        typ: str = "C",
                        beta=None,
                        *,
                        coeff_genset2=None) -> dict[SignedPermutation, object]
```

Multiply ``sum_u perm_dict[u] G_u`` by ``G_v``, where ``G`` is the K-theoretic class of type ``B``, ``C`` or ``D``.

The K-theoretic counterpart of `schubmult_classical_double`, with the same arguments: ``perm_dict`` and the
result use ``coeff_genset``, the right factor uses ``coeff_genset2`` (default ``coeff_genset``), and
``coeff_genset=None`` (or ``ZeroGeneratingSet()`` for the right factor alone) selects the single class.

* Single products have integer structure constants times powers of ``beta`` (default `schubmult.abc.beta`);
  at ``beta = 0`` they equal ``schubmult_classical_double(..., coeff_genset=None)``.
* With a coefficient alphabet ``y`` the coefficients are rational in ``y``: a polynomial in ``y`` and
  ``beta`` over a product of powers of ``1 + beta*y_i``, the form of `grothmult_double`. The alphabet is
  the ``b`` of Kirillov–Naruse, so the type A part of ``G_w`` is the double Grothendieck polynomial of
  `grothmult_double` in the same ``y``. At ``beta = 0`` the product is ``schubmult_classical_double``
  with ``t_i = -y_i``, as ``grothmult_double`` is to ``schubmult_double``.

