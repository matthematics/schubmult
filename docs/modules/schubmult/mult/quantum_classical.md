<a id="schubmult.mult.quantum_classical"></a>

# schubmult.mult.quantum\_classical

Sage-free, non-equivariant quantum products for flags of types B/C/D.

Peterson's isomorphism (Lam--Shimozono, arXiv:0705.1386) turns a product into
affine Grassmannian homology. Billey's subword localization formula and a
triangular solve express homology classes in the fixed-point basis, where
Pontryagin multiplication adds translations. For a divisor factor, the quantum
Chevalley formula gives the product directly from finite positive roots.

Only coefficients of homological degree zero are retained. They are constants,
so evaluating the torus at the regular point epsilon_i = i is exact, not random
interpolation. Intermediate coefficients use rational arithmetic. This reference
algorithm is intended for small ranks; its Bruhat intervals can grow rapidly.

<a id="schubmult.mult.quantum_classical._PetersonLocalization"></a>

## \_PetersonLocalization Objects

```python
class _PetersonLocalization()
```

<a id="schubmult.mult.quantum_classical._PetersonLocalization.row"></a>

#### row

```python
@lru_cache(maxsize=256)
def row(y: AffineSignedPermutation) -> dict[AffineSignedPermutation, int]
```

Billey localizations for Grassmannian indices only (including vanishing evaluations).

<a id="schubmult.mult.quantum_classical.quantum_classical_structure_constants"></a>

#### quantum\_classical\_structure\_constants

```python
def quantum_classical_structure_constants(
    u,
    v,
    rank: int,
    typ: str = "C",
    *,
    parabolic=()) -> dict[tuple[SignedPermutation, Vector], int]
```

Return ``{(w, d): c}`` for ``sigma_u * sigma_v = sum c q^d sigma_w`` in ``QH*(G/P)``.

Inputs use signed one-line notation in finite rank ``rank``. The exponent
tuple ``d`` is ordered by the package's finite nodes ``0, ..., rank-1`` outside ``parabolic``;
entry ``i`` is the exponent of ``q[i+1]`` in :func:`schubmult_classical_q`.
In D the fork nodes 0 and 1 are ``[-2, -1]`` and ``[2, 1]``.

<a id="schubmult.mult.quantum_classical.schubmult_classical_q"></a>

#### schubmult\_classical\_q

```python
def schubmult_classical_q(perm_dict: Mapping,
                          v,
                          rank: int,
                          typ: str = "C",
                          q_var=None,
                          *,
                          parabolic=()) -> dict[SignedPermutation, object]
```

Multiply a coefficient dict by one Schubert class in finite-rank B/C/D quantum cohomology.

