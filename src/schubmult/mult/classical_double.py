"""Equivariant Schubert calculus of types B, C and D from Ikeda–Mihalcea–Naruse double Schubert polynomials.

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
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import cache

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.symbolic import Add, S, sympify
from schubmult.symbolic.poly.variables import ZeroGeneratingSet

from .schur_q import p_evaluate, p_product, q_evaluate, q_product, to_q_basis

__all__ = [
    "classical_localization",
    "classical_mixed_expansion",
    "mixed_to_classical",
    "schubmult_classical_double",
    "stanley_d_expansion",
    "stanley_q_expansion",
]

_ZERO = ZeroGeneratingSet()


def _check_type(typ: str) -> str:
    typ = typ.upper()
    if typ not in ("B", "C", "D"):
        raise ValueError(f"type must be 'B', 'C' or 'D', not {typ!r}")
    return typ


def _index(w, typ: str) -> SignedPermutation:
    w = w if isinstance(w, SignedPermutation) else SignedPermutation(w)
    if typ == "D" and w.sign_changes % 2:
        raise ValueError(f"type D requires an even number of negative entries, got {w}")
    return w


def _trim(values: tuple[int, ...]) -> tuple[int, ...]:
    n = len(values)
    while n and values[n - 1] == n:
        n -= 1
    return values[:n]


@cache
def _unimodal_suffixes(v: tuple[int, ...], m: int, type_d: bool) -> tuple[tuple[tuple[int, ...], int], ...]:
    # v is trimmed signed one-line notation. Pairs (w, a) with v = w y length-additively, l(y) = m, and a the
    # coefficient of u_y x^m in A(x) = (1 + x u_{n-1}) ... (1 + x u_1)(1 + x u_0)(1 + x u_1) ... (1 + x u_{n-1}).
    n = len(v)
    if not n:
        return ()
    # In the D nilCoxeter row the two commuting fork letters each occur once.
    row = [*range(n - 1, 0, -1), 0, *range(2 if type_d else 1, n)]
    states = {(v, 0): 1}
    for letter in reversed(row):
        nxt = dict(states)
        for (w, k), c in states.items():
            if k == m:
                continue
            if letter == 0 and type_d:
                if w[0] + w[1] > 0:
                    continue
                w2 = (-w[1], -w[0], *w[2:])
            elif letter == 0:
                if w[0] > 0:
                    continue
                w2 = (-w[0], *w[1:])
            else:
                if w[letter - 1] < w[letter]:
                    continue
                w2 = (*w[: letter - 1], w[letter], w[letter - 1], *w[letter + 1 :])
            key = (w2, k + 1)
            nxt[key] = nxt.get(key, 0) + c
        states = nxt
    return tuple((_trim(w), c) for (w, k), c in states.items() if k == m)


@cache
def _stanley_coefficient(v: tuple[int, ...], mu: tuple[int, ...], type_d: bool) -> int:
    if not mu:
        return int(not v)
    return sum(c * _stanley_coefficient(w, mu[:-1], type_d) for w, c in _unimodal_suffixes(v, mu[-1], type_d))


@cache
def stanley_q_expansion(v: SignedPermutation) -> dict[tuple[int, ...], int]:
    """The type C Stanley symmetric function ``F_v = C_v(0, 0; x)`` in the ``Q_lambda`` basis.

    Its monomial coefficients are read off ``A(x_1) A(x_2) ...`` (Fomin–Kirillov, Billey–Haiman), which
    generates the type B Stanley function ``2^{-s(v)} F_v``.
    """
    shift = v.sign_changes
    oneline = tuple(v)
    return to_q_basis(lambda mu: _stanley_coefficient(oneline, mu, False) << shift, v.inv)


@cache
def stanley_d_expansion(v: SignedPermutation) -> dict[tuple[int, ...], int]:
    """Type D Stanley symmetric function ``E_v`` in Schur P-functions (Billey–Haiman)."""
    v = _index(v, "D")
    oneline = tuple(v)
    return to_q_basis(lambda mu: _stanley_coefficient(oneline, mu, True), v.inv - v.sign_changes, basis="P")


@cache
def _type_a_suffixes(w: SignedPermutation) -> dict[Permutation, SignedPermutation]:
    # {b: v} over length-additive w = v b with b in S_infinity
    found = {Permutation([]): w}
    frontier = [(SignedPermutation([]), w)]
    while frontier:
        nxt = []
        for b, v in frontier:
            for i in v.descents():
                if i:
                    b2 = b.mul_simple(i, left=True)
                    key = b2.to_permutation()
                    if key not in found:
                        found[key] = v.mul_simple(i)
                        nxt.append((b2, found[key]))
        frontier = nxt
    return found


@cache
def _single_mixed(w: SignedPermutation, type_d: bool) -> dict[tuple[tuple[int, ...], Permutation], int]:
    # C_w(z, 0; x) = sum_{w = v b} F_v(x) S_b(z)  (IMN Lemma 8.11, with the factors in this order)
    out: dict[tuple[tuple[int, ...], Permutation], int] = {}
    stanley = stanley_d_expansion if type_d else stanley_q_expansion
    for b, v in _type_a_suffixes(w).items():
        for lam, c in stanley(v).items():
            out[(lam, b)] = out.get((lam, b), 0) + c
    return out


@cache
def _type_a_schubert(perm: Permutation, genset) -> object:
    from schubmult.symbolic.poly.schub_poly import elem_sym_poly, schubpoly_classical_from_elems

    return schubpoly_classical_from_elems(perm, genset, _ZERO, elem_func=elem_sym_poly)


@cache
def _double_mixed(w: SignedPermutation, coeff_genset, type_d: bool) -> dict[tuple[tuple[int, ...], Permutation], object]:
    out: dict[tuple[tuple[int, ...], Permutation], object] = {}
    for rest, coeff in _double_in_single(w, coeff_genset):
        for key, c in _single_mixed(rest, type_d).items():
            out[key] = out.get(key, S.Zero) + c * coeff
    return {key: c for key, c in out.items() if c != S.Zero}


def classical_mixed_expansion(w: SignedPermutation, coeff_genset=None, typ: str = "C") -> dict[tuple[tuple[int, ...], Permutation], object]:
    """``X_w(z, t; x)`` in the mixed basis ``F_lambda(x) S_b(z)`` (Q in C, P in B/D).

    With ``coeff_genset=None`` this is the single polynomial ``C_w(z, 0; x)`` (Billey–Haiman).
    """
    typ = _check_type(typ)
    w = _index(w, typ)
    mixed = _single_mixed(w, typ == "D") if coeff_genset is None else _double_mixed(w, coeff_genset, typ == "D")
    if typ == "B":
        return {(lam, b): c * sympify(2) ** (len(lam) - w.sign_changes) for (lam, b), c in mixed.items()}
    return dict(mixed)


@cache
def _type_a_product(b: Permutation, c: Permutation) -> dict[Permutation, int]:
    from .single import schubmult_py

    return {k: int(v) for k, v in schubmult_py({b: 1}, c).items() if v}


def _mixed_product(f: Mapping, g: Mapping, type_d: bool) -> dict:
    out: dict = {}
    product = p_product if type_d else q_product
    for (lam, b), c1 in f.items():
        for (mu, d), c2 in g.items():
            c12 = c1 * c2
            for nu, q in product(lam, mu).items():
                for e, k in _type_a_product(b, d).items():
                    key = (nu, e)
                    out[key] = out.get(key, 0) + q * k * c12
    return out


def _level(key: tuple[tuple[int, ...], Permutation]) -> tuple[int, int]:
    return key[1].inv, sum(key[0])


def _peel_single(f: Mapping, type_d: bool) -> dict[SignedPermutation, object]:
    # Expand a mixed-basis element in the single basis C_w(z, 0; x), whose mixed expansions have integer coefficients.
    remaining = dict(f)
    result: dict[SignedPermutation, object] = {}
    while remaining:
        level = max(_level(key) for key in remaining)
        for key in [key for key in remaining if _level(key) == level]:
            c = remaining.pop(key)
            if c == 0:
                continue
            lam, b = key
            # D Grassmannian length is sum(|negative entry| - 1). A final -1
            # enforces even parity without changing the partition or its size.
            grassmannian = SignedPermutation.type_d_grassmannian(lam) if type_d else SignedPermutation.grassmannian(lam)
            w = grassmannian * SignedPermutation.from_permutation(b)
            result[w] = c
            for key2, d in _single_mixed(w, type_d).items():
                if key2 != key:
                    remaining[key2] = remaining.get(key2, 0) - d * c
    return result


@cache
def _double_in_single(w: SignedPermutation, coeff_genset) -> tuple[tuple[SignedPermutation, object], ...]:
    # C_w(z, t; x) = sum_{w = a^{-1} v} S_a(-t) C_v(z, 0; x) over length-additive factorizations, a in S_infinity
    if coeff_genset is None:
        return ((w, 1),)
    terms = []
    for a, rest in _type_a_suffixes(~w).items():
        coeff = _type_a_schubert(a, coeff_genset)
        terms.append((~rest, -coeff if a.inv % 2 else coeff))
    return tuple(terms)


def _single_to_double(g: Mapping, coeff_genset) -> dict[SignedPermutation, object]:
    # Unitriangular change of basis from C_v(z, 0; x) to C_w(z, t; x), peeling the longest terms first.
    # Type A prefixes preserve sign count, so B-length also orders these terms in type D.
    remaining = dict(g)
    result: dict[SignedPermutation, object] = {}
    while remaining:
        length = max(w.inv for w in remaining)
        for w in [w for w in remaining if w.inv == length]:
            c = remaining.pop(w)
            if c == 0:
                continue
            result[w] = c
            for v, d in _double_in_single(w, coeff_genset):
                if v != w:
                    remaining[v] = remaining.get(v, 0) - c * d
    return result


def mixed_to_classical(f: Mapping, coeff_genset=None, typ: str = "C") -> dict[SignedPermutation, object]:
    """Inverse of the mixed-basis expansion (Q in C, P in B/D)."""
    typ = _check_type(typ)
    if typ == "B":
        f = {(lam, b): sympify(c) / 2 ** len(lam) for (lam, b), c in f.items()}
    single = _peel_single(f, typ == "D")
    coeffs = single if coeff_genset is None else _single_to_double(single, coeff_genset)
    return {w: c * 2**w.sign_changes for w, c in coeffs.items()} if typ == "B" else coeffs


@cache
def _single_product(u: SignedPermutation, v: SignedPermutation, typ: str) -> dict[SignedPermutation, int]:
    if u.inv < v.inv:
        return _single_product(v, u, typ)
    if typ == "B":
        # B_w = 2^{-s(w)} C_w. Type A prefixes preserve sign count, so normalize
        # the integer structure constants here, before either coefficient alphabet enters.
        input_signs = u.sign_changes + v.sign_changes
        result = {}
        for w, c in _single_product(u, v, "C").items():
            shift = w.sign_changes - input_signs
            if shift >= 0:
                result[w] = c << shift
            else:
                result[w], remainder = divmod(c, 1 << -shift)
                if remainder:
                    raise ArithmeticError(f"nonintegral type B structure constant for {u} * {v} at {w}")
        return result
    type_d = typ == "D"
    return _peel_single(_mixed_product(_single_mixed(u, type_d), _single_mixed(v, type_d), type_d), type_d)


@cache
def _classical_product(u: SignedPermutation, v: SignedPermutation, coeff_genset, coeff_genset2, typ: str) -> dict[SignedPermutation, object]:
    """Mixed-basis reference, independent of the factorial Pieri operators."""
    if coeff_genset is None and coeff_genset2 is None:
        return _single_product(u, v, typ)
    if coeff_genset == coeff_genset2 and u.inv < v.inv:
        return _classical_product(v, u, coeff_genset, coeff_genset2, typ)
    # Multiply in the single basis, where the structure constants are integers, then return to the double basis.
    terms: dict[SignedPermutation, list] = {}
    for u1, p in _double_in_single(u, coeff_genset):
        for v1, q in _double_in_single(v, coeff_genset2):
            pq = p * q
            for w, k in _single_product(u1, v1, typ).items():
                terms.setdefault(w, []).append(k * pq)
    single = {w: Add(*ts) for w, ts in terms.items()}
    return _single_to_double(single, coeff_genset) if coeff_genset is not None else single


def schubmult_classical_double(perm_dict: Mapping, v: SignedPermutation, coeff_genset=None, typ: str = "C", *, coeff_genset2=None) -> dict[SignedPermutation, object]:
    """Multiply ``sum_u perm_dict[u] X_u`` by ``X_v``, where ``X`` is ``B``, ``C`` or ``D``.

    ``perm_dict`` and the result use ``coeff_genset``; the right factor uses ``coeff_genset2``,
    which defaults to ``coeff_genset``. Both factors share the primary and auxiliary alphabets.
    ``coeff_genset=None`` selects a single (Billey–Haiman) basis; use ``ZeroGeneratingSet()`` for
    an explicitly single right factor. Coefficients remain unexpanded polynomials in both
    coefficient alphabets, or integers when both are single. Type B uses ``B_w = 2^{-s(w)} C_w``.
    """
    from ._classical_double_pieri import pieri_product
    from .classical_single import _structure_constants

    typ = _check_type(typ)
    if coeff_genset2 is None:
        coeff_genset2 = coeff_genset
    y = _ZERO if coeff_genset is None or isinstance(coeff_genset, ZeroGeneratingSet) else coeff_genset
    z = _ZERO if coeff_genset2 is None or isinstance(coeff_genset2, ZeroGeneratingSet) else coeff_genset2
    single = y is _ZERO and z is _ZERO
    v = _index(v, typ)
    out: dict[SignedPermutation, object] = {}
    for u, cu in perm_dict.items():
        u = _index(u, typ)
        terms = _structure_constants(u, v, typ) if single else pieri_product(u, v, y, z, typ)
        for w, c in terms.items():
            out[w] = out.get(w, S.Zero) + cu * c
    return {w: c for w, c in out.items() if c != S.Zero}


def classical_localization(w: SignedPermutation, v: SignedPermutation, coeff_genset, typ: str = "C") -> object:
    """The restriction ``Phi_v(X_w)`` of the B/C/D class to the torus-fixed point ``v`` (IMN §6).

    ``Phi_v`` sends ``z_i -> t_{v(i)}`` and ``Q_lambda(x) -> Q_lambda(t_{|v(i)|} : v(i) < 0)``, where
    ``t_{-i} = -t_i``. The result is ``0`` unless ``w <= v`` in Bruhat order.
    """
    from schubmult.symbolic.poly.schub_poly import schubpoly

    typ = _check_type(typ)
    w, v = _index(w, typ), _index(v, typ)
    n = max(w.rank, v.rank)
    z_values = [S.Zero] + [coeff_genset[abs(v(i))] * (1 if v(i) > 0 else -1) for i in range(1, n + 1)]
    x_values = [coeff_genset[-v(i)] for i in range(1, n + 1) if v(i) < 0]
    total = S.Zero
    evaluate = q_evaluate if typ == "C" else p_evaluate
    for (lam, b), c in classical_mixed_expansion(w, coeff_genset, typ).items():
        if len(lam) > len(x_values):
            continue
        z_list = z_values + [coeff_genset[i] for i in range(len(z_values), len(b) + 1)]
        total += c * evaluate(lam, x_values) * schubpoly(b, z_list, _ZERO)
    return total
