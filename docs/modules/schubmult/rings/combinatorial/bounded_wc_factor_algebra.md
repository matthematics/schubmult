<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra"></a>

# schubmult.rings.combinatorial.bounded\_wc\_factor\_algebra

`BoundedWCFactorAlgebra`: the `WCGraph` (K-theoretic) analogue of `BoundedRCFactorAlgebra`,
factoring Grothendieck classes into tuples of full Grassmannian WC graphs.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorPrintingTerm"></a>

## BoundedWCFactorPrintingTerm Objects

```python
class BoundedWCFactorPrintingTerm(PrintingTerm)
```

Display symbol for a `BoundedWCFactorAlgebra` basis key.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebraElement"></a>

## BoundedWCFactorAlgebraElement Objects

```python
class BoundedWCFactorAlgebraElement(CrystalGraphRingElement)
```

Element of BoundedWCFactorAlgebra: finite linear combinations of Grass tensors.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebra"></a>

## BoundedWCFactorAlgebra Objects

```python
class BoundedWCFactorAlgebra(CrystalGraphRing)
```

Tensor-like algebra on tuples of full Grassmannian WC graphs.

Basis keys are tuples (g1, ..., gk) where each gi is a full Grassmannian
WC graph. Simplification rules

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebra.from_wc_graph"></a>

#### from\_wc\_graph

```python
def from_wc_graph(rc, size)
```

The K-theoretic lift of ``rc`` (reduced or set-valued) as a basis element; see ``_elem_factor_from_rc``.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebra.groth_elem_factor"></a>

#### groth\_elem\_factor

```python
def groth_elem_factor(p, k, size, beta=1)
```

The Grothendieck v-path layer factor ``Etilde_{p,k}(x; 0)`` as elementary Grothendieck WC graphs.

``Etilde_{p,k}(x; 0) = sum_{|I|=p} x_I prod_{j<=k, j not in I} (1 + beta*x_j)
= G_{1^p}(x_1..x_k) + beta * G_{1^{p+1}}(x_1..x_k)``, a two-term sum of elementary
Grothendieck polynomials (compare ``elem_sym``, which expands ``e_p`` over *all*
``G_{1^{p'}}``, ``p' >= p``).  Each ``G_{1^{p'}}`` is the sum of its WC graphs weighted
``beta**(crossings - p')``, so every graph here carries ``beta**(crossings - p)``.
Variables beyond ``size`` are zero, which truncates ``k`` to ``size``.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebra.full_groth_elem"></a>

#### full\_groth\_elem

```python
@cache
def full_groth_elem(perm, length, beta=1)
```

``G_perm(x_1..x_length)`` as a sum of tensors of elementary Grothendieck WC graphs.

Uses the Grothendieck v-path (``schubmult.mult.groth_double``) directly instead of
passing through Schubert polynomials: with ``lambda = theta(perm^{-1})``,

    G_perm(x) = sum_sigma c_sigma(beta) sum_{v-paths of sigma} prod_c s_c (-1)^{p_c} Etilde_{p_c, k_c}(x; 0),

where ``dgroth_phantom_expansion`` (at ``z = 0``) supplies the handful of tops ``sigma``
with their coefficients, the v-paths are those of ``compute_vpathdicts`` over ``lambda``
with layer factor ``E_{k - vdiff, k}`` and sign ``s`` exactly as for Schubert polynomials,
and ``Etilde = prod_{j<=k}(1 + beta*x_j) E_{p,k}((-)x; 0)`` is ``groth_elem_factor``.  The
layers are folded top-down (increasing ``k``, the multiplication order of
``full_schub_elem``) so the tops merge as soon as their paths meet.

<a id="schubmult.rings.combinatorial.bounded_wc_factor_algebra.BoundedWCFactorAlgebra.key_to_wc_graph"></a>

#### key\_to\_wc\_graph

```python
def key_to_wc_graph(key) -> WCGraph
```

Evaluate a tensor key to an WCGraph using left-to-right squash_product.

