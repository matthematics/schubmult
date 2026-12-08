"""Finite parabolic comparisons for non-equivariant quantum Schubert products."""

from functools import lru_cache
from operator import index
from typing import SupportsInt, cast

from schubmult.combinatorics.affine_signed_permutation import AffineSignedPermutation, _dot, _positive
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.mult.classical_double import schubmult_classical_double


def parabolic_nodes(rank, nodes):
    """Canonical finite simple nodes generating the Levi Weyl group."""
    nodes = tuple(sorted(index(i) for i in nodes))
    if len(set(nodes)) != len(nodes) or any(not 0 <= i < rank for i in nodes):
        raise ValueError(f"parabolic nodes must be distinct and in 0..{rank - 1}, got {nodes}")
    return nodes


@lru_cache(maxsize=256)
def _longest(typ, rank, nodes):
    w = AffineSignedPermutation(typ, rank)
    while (i := next((i for i in nodes if not w.has_descent(i)), None)) is not None:
        w = w.mul_simple(i)
    return w


@lru_cache(maxsize=512)
def _comparison_factor(typ, rank, nodes, degrees):
    # Woodward (arXiv:math/0206073): the unique lift pairs to 0 or -1 with
    # *every* positive Levi root, not merely the simple roots.
    longest = _longest(typ, rank, nodes)
    simple = [a for a, _ in longest._roots.simple[:rank]]
    coroot = tuple(sum(d * (2 * a[j] // _dot(a, a)) for d, a in zip(degrees, simple)) for j in range(rank))
    if any(_dot(a, coroot) not in (0, -1) for a in longest._roots.positive if not _positive(longest.action((a, 0))[0])):
        return None
    zero_nodes = tuple(i for i in nodes if _dot(simple[i], coroot) == 0)
    return _longest(typ, rank, zero_nodes) * longest


def peterson_woodward(terms, typ, rank, nodes):
    """Select the full-flag coefficients with Woodward's lifted degree and output index."""
    result = {}
    for w, degrees, c in terms:
        factor = _comparison_factor(typ, rank, nodes, degrees)
        if factor is not None:
            target = AffineSignedPermutation(typ, rank, w) * factor
            if target.is_minimal(nodes):
                key = target.finite, tuple(d for i, d in enumerate(degrees) if i not in nodes)
                result[key] = result.get(key, 0) + c
    return result


def _spin_index(w):
    parts = [-v for v in w if v < 0]
    return SignedPermutation.type_d_grassmannian(parts)


def maximal_isotropic_product(u, v, nodes):
    """Buch--Kresch--Tamvakis (arXiv:math/0306388, symplectic and orthogonal kernel theorems).

    Degree d counts a classical triple intersection on the Grassmannian of
    kernels: isotropic (r-d)-planes in C, (r-2d)-planes on a D spinor variety.
    The odd orthogonal maximal Grassmannian is the spinor variety of type D_{r+1}.
    """
    typ, rank = u.typ, u.rank
    if typ == "B":
        def spin(w):
            return AffineSignedPermutation("D", rank + 1, _spin_index(w.finite))

        terms = maximal_isotropic_product(spin(u), spin(v), tuple(range(1, rank + 1)))
        return {(SignedPermutation.grassmannian([-x - 1 for x in w if x < -1]), d): c for (w, d), c in terms.items()}

    result = {}
    wp = _longest(typ, rank, nodes)
    for d in range(1 + (rank if typ == "C" else rank // 2)):
        removed = d if typ == "C" else 2 * d
        kernel_nodes = nodes if not d else tuple(i for i in range(rank) if i != removed)
        common = tuple(i for i in nodes if i in kernel_nodes)
        wi = _longest(typ, rank, common)
        fiber_dim = _longest(typ, rank, kernel_nodes).length - wi.length
        if fiber_dim > min(u.length, v.length):
            break
        a, b = u.parabolic_reduce(kernel_nodes), v.parabolic_reduce(kernel_nodes)
        if u.length - a.length != fiber_dim or v.length - b.length != fiber_dim:
            continue  # Pushforward from the incidence variety is zero in this codimension.
        # Pullback embeds ordinary H*(G/Q) into H*(G/B) with the same indices.
        # For a classical output t, its dual is w0 t w_Q; lift that dual by
        # w_Q w_I, then dualize in G/P. The two w0 and w_Q factors cancel.
        for t, c in schubmult_classical_double({a.finite: 1}, b.finite, typ=typ).items():
            if t.rank <= rank:
                w = AffineSignedPermutation(typ, rank, t) * wi * wp
                if w.is_minimal(nodes):
                    result[w.finite, (d,)] = int(cast(SupportsInt, c))
    return result
