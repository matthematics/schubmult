<a id="schubmult.mult.classical_single"></a>

# schubmult.mult.classical\_single

Single type B/C/D Schubert multiplication from Pieri vehicles.

The mixed expansion ``C_v = sum_{lambda, b} c_{lambda b} Q_lambda S_b(x)`` of `classical_double` (``Q_lambda`` in
the auxiliary alphabet, ``S_b`` the type A Schubert polynomial in the ring variables) gives

    C_u C_v = sum_lambda Q_lambda * sum_b c_{lambda b} (C_u S_b(x)).

``C_u S_b(x)`` is computed with the v-path recursion of `schubmult_py`, which writes ``S_b`` through the
elementary symmetric polynomials ``e_p(x_1, ..., x_k)``, and ``Q_lambda`` is applied as the Pfaffian in the
rows ``Q_p``. Both reduce to the vehicles ``theta^{(k)}_p = [t^p] Q(t) prod_{i <= k} (1 + x_i t)``, where
``Q(t) = sum_p Q_p t^p``. With ``A_k(v) = {-v(i) : i > k}``, ``theta^{(k)}_p C_v`` is the sum of ``C_w`` over
chains of Bruhat covers ``v = v_0 < v_1 < ... < v_p = w`` with incoming letters
``b_j in A_k(v_j) - A_k(v_{j-1})`` and ``b_1 < ... < b_p``. ``Q_p = theta^{(0)}_p``, and ``Q(t) Q(-t) = 1`` gives
``e_p(x_1, ..., x_k) = sum_j (-1)^j Q_j theta^{(k)}_{p-j}``.

The decomposition is signed, so the products are not manifestly positive, but all arithmetic is integer
Pieri arithmetic in the stable group: a cover changing ``A_k(v)`` moves no position past
``max(rank(v), k) + 1``, so no truncation rank is needed. Type B uses ``B_w = 2^{-s(w)} C_w``.

Type D expands ``D_v = sum c_{lambda b} P_lambda S_b(x)`` in Schur ``P``-functions and applies
``P_lambda = 2^{-l(lambda)} Q_lambda`` by the same Pfaffian, dividing exactly. There is no incoming-letter rule
in type D, so the vehicles come from the Chevalley formula over type D covers,

    x_a D_w = sum_{w < w t_ij} ([a = i] - [a = j]) D_{w t_ij} - sum_{w < w r_ij} [a in {i, j}] D_{w r_ij},

where ``t_ij`` exchanges the entries in positions ``i < j`` and ``r_ij`` replaces them by ``(-w(j), -w(i))``.
A cover involving position ``a`` moves no position past ``max(rank(w), a) + 1``, and iterating gives
``e_p(x_1, ..., x_k)``. The rows are truncated columns: ``Q_p D_w`` is the part of ``(-1)^p e_p(x_1, ..., x_m) D_w``
of rank at most ``m = max(rank(w), 1) + p``. Indeed, the projection to ``D_m/B`` is a ring map sending
``Q(t)`` to ``prod_{i <= m} (1 - x_i t)`` and ``D_y`` to zero exactly when ``rank(y) > m``, so the two sides
agree in rank at most ``m``, and ``Q_p D_w`` has no terms of larger rank: they would occur in ``P_1^p D_w``,
whose Chevalley moves are the signed exchanges ``r_ij``, and each of these raises the rank by at most one
(two from the identity). Since ``W_{D_m}`` is a Bruhat order ideal, terms of larger rank are dropped at every
step of the column.

The integer coefficients are pruned at every step, but nonzero intermediate terms that cancel later are the
real cost, so cancellation is brought forward. The rows commute, so ``sum_lambda Q_lambda acc_lambda`` is
regrouped as ``sum_R Q_R (sum_lambda d_{lambda R} acc_lambda)`` over row products ``Q_R = Q_{r_1} ... Q_{r_l}``
(``r_1 >= ... >= r_l``), where ``d_{lambda R}`` are the Pfaffian coefficients. The products are evaluated in
Horner form, innermost row first, merging the states that share an outer row before it is applied. Each row
acts on a whole state: type C merges chains from all terms by ``(permutation, last letter)``, and type D merges
the columns of terms sharing ``m``. In type D every term is scaled to a common power of two and divided once.

<a id="schubmult.mult.classical_single.classical_theta_pieri"></a>

#### classical\_theta\_pieri

```python
def classical_theta_pieri(v: SignedPermutation, k: int,
                          p: int) -> dict[SignedPermutation, int]
```

``theta^{(k)}_p C_v`` in the single type C basis, ``theta^{(k)}_p = [t^p] Q(t) prod_{i <= k} (1 + x_i t)``.

The coefficient of ``C_w`` counts chains of Bruhat covers from ``v`` to ``w`` with strictly increasing
incoming letters in ``A_k = {-w(i) : i > k}``. ``k`` must be nonnegative; ``k = 0`` gives ``Q_p C_v``.

<a id="schubmult.mult.classical_single.classical_elem_sym_pieri"></a>

#### classical\_elem\_sym\_pieri

```python
def classical_elem_sym_pieri(v: SignedPermutation,
                             k: int,
                             p: int,
                             typ: str = "C") -> dict[SignedPermutation, int]
```

``e_p(x_1, ..., x_k) X_v`` in the single type ``typ`` basis.

In types B and C this is a signed sum of `classical_theta_pieri` moves; in type D it iterates the
Chevalley formula. ``k`` must be nonnegative.

<a id="schubmult.mult.classical_single.schubmult_classical_py"></a>

#### schubmult\_classical\_py

```python
def schubmult_classical_py(perm_dict: Mapping,
                           v: SignedPermutation,
                           typ: str = "C") -> dict[SignedPermutation, object]
```

Multiply ``sum_u perm_dict[u] X_u`` by ``X_v`` for single (Billey–Haiman) ``X = B``, ``C`` or ``D``.

Uses the same Pieri structure constants as the single specialization of ``schubmult_classical_double``.

