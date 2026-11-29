"""K-theoretic Schubert calculus of types B, C and D: Grothendieck polynomials from type A ingredients.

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
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import cache, lru_cache
from itertools import product
from math import comb

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation
from schubmult.symbolic import Add, Mul, S, sympify
from schubmult.symbolic.poly.variables import ZeroGeneratingSet

from .schur_q import strict_partitions

# The monomial-coefficient tables run to tens of millions of entries for rank 3 and up, so they are bounded.
_COEFFICIENT_CACHE = 1 << 19

__all__ = [
    "grothmult_classical",
    "k_stanley_expansion",
]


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


def _length(w: SignedPermutation, typ: str) -> int:
    return w.inv - w.sign_changes if typ == "D" else w.inv


def _row(n: int, typ: str) -> list[int]:
    left = list(range(n - 1, 0, -1))
    if typ == "D":
        # fork generator once, commuting with the s_1 on its left
        return [*left, 0, *range(2, n)]
    if typ == "C":
        return [*left, 0, 0, *range(1, n)]
    return [*left, 0, *range(1, n)]


def _descent_step(w: tuple[int, ...], letter: int, typ: str) -> tuple[int, ...] | None:
    # w * s_letter if that shortens w, else None
    if letter == 0:
        if typ == "D":
            if w[0] + w[1] > 0:
                return None
            return (-w[1], -w[0], *w[2:])
        if w[0] > 0:
            return None
        return (-w[0], *w[1:])
    if w[letter - 1] < w[letter]:
        return None
    return (*w[: letter - 1], w[letter], w[letter - 1], *w[letter + 1 :])


@cache
def _hecke_suffixes(v: tuple[int, ...], m: int, typ: str) -> tuple[tuple[tuple[int, ...], int], ...]:
    # Pairs (w, a): a counts the m-letter subwords y of the row F_n(x) with w * y = v as a Demazure product.
    # A letter that is a right descent of the remaining target either shortens it or is absorbed (u_i^2 = u_i at beta = 1).
    n = len(v)
    if not n:
        return ()
    states = {(v, 0): 1}
    for letter in reversed(_row(n, typ)):
        nxt = dict(states)
        for (w, k), c in states.items():
            if k == m:
                continue
            shorter = _descent_step(w, letter, typ)
            if shorter is None:
                continue
            for target in (shorter, w):
                key = (target, k + 1)
                nxt[key] = nxt.get(key, 0) + c
        states = nxt
    return tuple((_trim(w), c) for (w, k), c in states.items() if k == m)


@lru_cache(maxsize=_COEFFICIENT_CACHE)
def _stanley_coefficient(v: tuple[int, ...], mu: tuple[int, ...], typ: str) -> int:
    # coefficient of x^mu in F_v(x) at beta = 1
    if not mu:
        return int(not v)
    return sum(c * _stanley_coefficient(w, mu[1:], typ) for w, c in _hecke_suffixes(v, mu[0], typ))


def _grassmannian(lam: tuple[int, ...], typ: str) -> SignedPermutation:
    # D Grassmannian parts are p + 1, with a final -1 enforcing even parity (see `classical_double._peel_single`)
    parts = [p + 1 for p in lam] + [1] * (len(lam) % 2) if typ == "D" else lam
    return SignedPermutation.grassmannian(parts)


@cache
def _grassmannian_oneline(lam: tuple[int, ...], typ: str) -> tuple[int, ...]:
    return _trim(tuple(_grassmannian(lam, typ)))


@lru_cache(maxsize=_COEFFICIENT_CACHE)
def _g_monomial(lam: tuple[int, ...], mu: tuple[int, ...], typ: str) -> int:
    """Coefficient of ``x^mu`` in ``GP_lambda`` (B, D) or ``GQ_lambda`` (C) at ``beta = 1``."""
    if not mu:
        return int(not lam)
    if sum(mu) < sum(lam):
        return 0
    return _stanley_coefficient(_grassmannian_oneline(lam, typ), mu, typ)


def _lead(mu: tuple[int, ...], typ: str) -> int:
    # coefficient of x^lambda in the lowest-degree part of G_lambda: 2^len for GQ, 1 for GP
    return 1 << len(mu) if typ == "C" else 1


@cache
def _box_partitions(start: int, stop: int, max_part: int | None, max_len: int | None) -> tuple[tuple[int, ...], ...]:
    # strict partitions of degree start..stop inside the box, by degree and then decreasing lexicographic order
    return tuple(mu for d in range(start, stop + 1) for mu in strict_partitions(d) if (max_part is None or not mu or mu[0] <= max_part) and (max_len is None or len(mu) <= max_len))


@cache
def _g_sparse(lam: tuple[int, ...], typ: str, stop: int, max_part: int | None, max_len: int | None) -> tuple[tuple[tuple[int, ...], int], ...]:
    # nonzero monomial coefficients of G_lambda on the strict partitions of the box
    return tuple((mu, c) for mu in _box_partitions(sum(lam), stop, max_part, max_len) if (c := _g_monomial(lam, mu, typ)))


def _to_g_basis(monomial_coefficient, start: int, stop: int, typ: str, max_part: int | None = None, max_len: int | None = None) -> dict[tuple[int, ...], int]:
    # Expand a symmetric series in the GP/GQ basis from its monomial coefficients on strict partitions of
    # degree start..stop (optionally inside a box). G_lambda is P_lambda (or Q_lambda) plus higher degree
    # terms, so peel by degree, then lexicographically, pushing each found G_lambda into a residual.
    result: dict[tuple[int, ...], int] = {}
    residual: dict[tuple[int, ...], int] = {}
    for mu in _box_partitions(start, stop, max_part, max_len):
        c = monomial_coefficient(mu) - residual.get(mu, 0)
        if c:
            quotient, remainder = divmod(c, _lead(mu, typ))
            if remainder:
                raise ValueError(f"not an integral combination of G-functions: coefficient {c} at {mu}")
            result[mu] = quotient
            for nu, g in _g_sparse(mu, typ, stop, max_part, max_len):
                residual[nu] = residual.get(nu, 0) + quotient * g
    return result


def _stanley_box(v: SignedPermutation, typ: str) -> tuple[int, int, int]:
    # Support of F_v in the G_nu basis, observed exhaustively for rank <= 4 (see tests): nu lies in the
    # staircase of rank 2r (2r - 2 for D) with at most r rows, so |nu| <= r^2 (D: r(r - 1)).
    r = v.rank
    return (2 * r - 2, r, r * (r - 1)) if typ == "D" else (2 * r, r, r * r)


@cache
def k_stanley_expansion(v: SignedPermutation, typ: str = "C") -> dict[tuple[int, ...], int]:
    """The K-theoretic Stanley function ``F_v`` at ``beta = 1`` in the ``GP_nu`` (B, D) or ``GQ_nu`` (C) basis.

    The coefficient of ``GQ_nu`` carries ``beta^{|nu| - l(v)}``.
    """
    typ = _check_type(typ)
    v = _index(v, typ)
    oneline = _trim(tuple(v))
    max_part, max_len, stop = _stanley_box(v, typ)
    return _to_g_basis(lambda mu: _stanley_coefficient(oneline, mu, typ), _length(v, typ), stop, typ, max_part, max_len)


def _monomial(alpha) -> tuple[int, ...]:
    return tuple(sorted((a for a in alpha if a), reverse=True))


@cache
def _g_product(lam: tuple[int, ...], mu: tuple[int, ...], typ: str, slack: int = 0) -> dict[tuple[int, ...], int]:
    """``G_lambda G_mu`` in the ``GP`` (B, D) or ``GQ`` (C) basis at ``beta = 1``."""
    if not lam:
        return {mu: 1}
    if not mu:
        return {lam: 1}
    if lam < mu:
        return _g_product(mu, lam, typ, slack)
    low, high = sum(lam), sum(mu)
    max_part = lam[0] + mu[0] + 1 + slack
    max_len = len(lam) + len(mu) + slack
    stop = sum(max_part - i for i in range(max_len))

    def coefficient(nu):
        total = 0
        for alpha in product(*(range(part + 1) for part in nu)):
            a = sum(alpha)
            if a < low or sum(nu) - a < high:
                continue
            c = _g_monomial(lam, _monomial(alpha), typ)
            if c:
                total += c * _g_monomial(mu, _monomial([part - x for part, x in zip(nu, alpha)]), typ)
        return total

    return _to_g_basis(coefficient, low + high, stop, typ, max_part, max_len)


@cache
def _demazure_suffixes(w: SignedPermutation) -> dict[Permutation, frozenset[SignedPermutation]]:
    # {b: {u}} over b in S_infinity and signed u with u * b = w as a Demazure product. If b = s_i b' length-additively
    # then u * b = (u * s_i) * b', and u * s_i = y exactly when y s_i < y and u is y or y s_i.
    start = frozenset({w})
    found = {Permutation([]): start}
    frontier = [(SignedPermutation([]), start)]
    while frontier:
        nxt = []
        for b, us in frontier:
            letters = {i for u in us for i in u.descents() if i}
            for i in letters:
                b2 = b.mul_simple(i, left=True)
                if b2.inv < b.inv:
                    continue
                key = b2.to_permutation()
                if key in found:
                    continue
                found[key] = frozenset(t for u in us if u.has_descent(i) for t in (u, u.mul_simple(i)))
                nxt.append((b2, found[key]))
        frontier = nxt
    return found


@cache
def _single_mixed(w: SignedPermutation, typ: str) -> dict[tuple[tuple[int, ...], Permutation], int]:
    # G_w(z; x) = sum_{u * b = w} F_u(x) G_b(z) at beta = 1, in the mixed basis G_nu(x) G_b(z)
    out: dict[tuple[tuple[int, ...], Permutation], int] = {}
    for b, us in _demazure_suffixes(w).items():
        for u in us:
            for nu, c in k_stanley_expansion(u, typ).items():
                out[(nu, b)] = out.get((nu, b), 0) + c
    return out


@cache
def _type_a_product(b: Permutation, c: Permutation) -> dict[Permutation, int]:
    from .groth import grothmult_py

    return {k: int(v) for k, v in grothmult_py({b: 1}, c, S.One).items() if v}


def _mixed_product(f: Mapping, g: Mapping, typ: str) -> dict:
    out: dict = {}
    for (lam, b), c1 in f.items():
        for (mu, d), c2 in g.items():
            c12 = c1 * c2
            for nu, q in _g_product(lam, mu, typ).items():
                for e, k in _type_a_product(b, d).items():
                    key = (nu, e)
                    out[key] = out.get(key, 0) + q * k * c12
    return out


def _level(key: tuple[tuple[int, ...], Permutation]) -> tuple[int, int]:
    # Lowest degree first, then the longest type A factor: the leading term of G_w is G_lambda G_b with w = w_lambda b
    return -(sum(key[0]) + key[1].inv), key[1].inv


def _peel_single(f: Mapping, typ: str, max_degree: int) -> dict[SignedPermutation, int]:
    # Expand a mixed-basis element in the single basis G_w(z; x), whose mixed expansions have integer coefficients at beta = 1.
    remaining = {key: c for key, c in f.items() if c}
    result: dict[SignedPermutation, int] = {}
    while remaining:
        remaining = {key: c for key, c in remaining.items() if c}
        if not remaining:
            break
        level = max(_level(key) for key in remaining)
        if -level[0] > max_degree:
            raise ArithmeticError(f"product has terms above degree {max_degree}")
        for key in [key for key in remaining if _level(key) == level]:
            c = remaining.pop(key)
            lam, b = key
            w = _grassmannian(lam, typ) * SignedPermutation.from_permutation(b)
            result[w] = c
            for key2, d in _single_mixed(w, typ).items():
                if key2 != key:
                    remaining[key2] = remaining.get(key2, 0) - d * c
    return result


@cache
def _single_product(u: SignedPermutation, v: SignedPermutation, typ: str) -> dict[SignedPermutation, int]:
    """Structure constants of ``G_u G_v = sum_w c_w beta^{l(w) - l(u) - l(v)} G_w`` at ``beta = 1``."""
    if u.inv < v.inv:
        return _single_product(v, u, typ)
    rank = u.rank + v.rank
    return _peel_single(_mixed_product(_single_mixed(u, typ), _single_mixed(v, typ), typ), typ, rank * rank)


# Equivariant products. A coefficient is a Laurent polynomial over Z in beta and the multiplicative variables
# u_i = 1 + beta*y_i, stored as {monomial: integer} with a monomial the sorted tuple of (atom, exponent) pairs:
# atom 0 is beta, atom i > 0 is u_i of the left alphabet and atom -i is u_i of the right one. In these variables
# y_i = (u_i - 1)/beta and its formal inverse -y_i/(1 + beta*y_i) = (1/u_i - 1)/beta are Laurent, so the arithmetic
# is exact, canonical and needs neither gcds nor zero tests.
_Laurent = dict[tuple[tuple[int, int], ...], int]
_ONE: _Laurent = {(): 1}


@lru_cache(maxsize=_COEFFICIENT_CACHE)
def _mono_mul(a: tuple[tuple[int, int], ...], b: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
    merged = dict(a)
    for atom, e in b:
        merged[atom] = merged.get(atom, 0) + e
    return tuple(sorted((atom, e) for atom, e in merged.items() if e))


def _add_into(acc: _Laurent, f: _Laurent, shift: tuple[tuple[int, int], ...] = (), scale: int = 1) -> None:
    for m, c in f.items():
        key = _mono_mul(m, shift) if shift else m
        n = acc.get(key, 0) + scale * c
        if n:
            acc[key] = n
        else:
            acc.pop(key, None)


def _mul(f: _Laurent, g: _Laurent) -> _Laurent:
    out: _Laurent = {}
    for m, c in f.items():
        for n, d in g.items():
            key = _mono_mul(m, n)
            out[key] = out.get(key, 0) + c * d
    return {m: c for m, c in out.items() if c}


def _root(atom: int, bar: bool) -> _Laurent:
    # y_i = (u_i - 1)/beta, or the formal inverse (1/u_i - 1)/beta
    return {tuple(sorted(((0, -1), (atom, -1 if bar else 1)))): 1, ((0, -1),): -1}


@cache
def _left_lower(w: SignedPermutation, k: int) -> SignedPermutation | None:
    return w.mul_simple(k, left=True) if w.has_descent(k, left=True) else None


def _hecke_step(row: dict[SignedPermutation, _Laurent], k: int, atom: int, bar: bool) -> dict[SignedPermutation, _Laurent]:
    # Row vector times left multiplication by 1 + x T_k in the 0-Hecke algebra (T_k T_w = T_{s_k w} if that is longer,
    # beta T_w if not) with x = y or its inverse: the entry of w moves to s_k w with weight x and keeps 1 + beta x.
    x = _root(atom, bar)
    keep = ((atom, -1 if bar else 1),)
    out: dict[SignedPermutation, _Laurent] = {}
    for w, f in row.items():
        lower = _left_lower(w, k)
        if lower is None:
            _add_into(out.setdefault(w, {}), f)
        else:
            _add_into(out.setdefault(w, {}), f, keep)
            _add_into(out.setdefault(lower, {}), _mul(f, x))
    return {w: f for w, f in out.items() if f}


def _apply_psi(row: dict[SignedPermutation, _Laurent], side: int, inverse: bool) -> dict[SignedPermutation, _Laurent]:
    # Psi(y) = prod_{i = n-1..1} h_i(y_i) h_{i+1}(y_i) ... h_{n-1}(y_i), h_k(y) = 1 + y T_k, is sum_v G_{v^{-1}}(y) T_v over
    # S_n; its inverse is the reversed product of the 1 + (formal inverse of y_i) T_k. Letters at or above the rank of an
    # entry fix it, so n only has to reach the largest rank.
    n = max((w.rank for w in row), default=0)
    factors = [(k, i) for i in range(n - 1, 0, -1) for k in range(i, n)]
    for k, i in reversed(factors) if inverse else factors:
        row = _hecke_step(row, k, side * i, inverse)
    return row


@cache
def _equivariant_product(u: SignedPermutation, v: SignedPermutation, left: bool, right: bool, shared: bool, typ: str) -> dict[SignedPermutation, _Laurent]:
    # G_w(z, y; x) = sum_{v1 * w' = w} beta^{l(v1) + l(w') - l(w)} G_{v1^{-1}}(y) G_{w'}(z, 0; x), that is the matrix M of left
    # multiplication by Psi(y) on the single classes. Both factors are expanded in the single basis, multiplied there, and
    # the product is sent back by the transpose of M^{-1}.
    row_u = _apply_psi({u: _ONE}, 1, False) if left else {u: _ONE}
    row_v = _apply_psi({v: _ONE}, 1 if shared else -1, False) if right else {v: _ONE}
    single: dict[SignedPermutation, _Laurent] = {}
    for y, p in row_u.items():
        for y2, q in row_v.items():
            pq = _mul(p, q)
            for s, k in _single_product(y, y2, typ).items():
                shift = _length(s, typ) - _length(y, typ) - _length(y2, typ)
                _add_into(single.setdefault(s, {}), pq, ((0, shift),) if shift else (), k)
    single = {s: f for s, f in single.items() if f}
    return _apply_psi(single, 1, True) if left else single


@cache
def _binomial(atom: int, n: int) -> _Laurent:
    # (1 + beta*y)^n over the atom's variable y
    return {tuple(sorted(((0, j), (atom, j)))) if j else (): comb(n, j) for j in range(n + 1)}


def _coefficient_expression(f: _Laurent, genset, genset2, beta) -> object:
    # numer(y, beta) / prod (1 + beta*y_i)^e_i with the least denominator: substitute u_i = 1 + beta*y_i in the monomials.
    # This is a change of variables, not a simplification; the powers of beta in the Laurent form cancel exactly.
    least: dict[int, int] = {}
    for m in f:
        for atom, e in m:
            if atom and e < least.get(atom, 0):
                least[atom] = e
    clear = tuple(sorted((atom, -e) for atom, e in least.items()))
    numer: _Laurent = {}
    for m, c in f.items():
        poly: _Laurent = {(): c}
        for atom, e in _mono_mul(m, clear):
            if atom:
                poly = _mul(poly, _binomial(atom, e))
            else:
                poly = {_mono_mul(key, ((0, e),)): d for key, d in poly.items()}
        _add_into(numer, poly)

    def symbol(atom: int):
        return genset[atom] if atom > 0 else genset2[-atom]

    terms = []
    for m, c in numer.items():
        e_beta = dict(m).get(0, 0)
        if e_beta < 0:
            raise ArithmeticError("equivariant coefficient is not a polynomial in beta")
        terms.append(Mul(c, beta**e_beta, *(symbol(atom) ** e for atom, e in m if atom)))
    denominator = Mul(*(Add(S.One, beta * symbol(atom)) ** -e for atom, e in least.items()))
    return Mul(Add(*terms), denominator ** -1) if least else Add(*terms)


def grothmult_classical(perm_dict: Mapping, v: SignedPermutation, coeff_genset=None, typ: str = "C", beta=None, *, coeff_genset2=None) -> dict[SignedPermutation, object]:
    """Multiply ``sum_u perm_dict[u] G_u`` by ``G_v``, where ``G`` is the K-theoretic class of type ``B``, ``C`` or ``D``.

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
    """
    from schubmult.abc import beta as default_beta

    typ = _check_type(typ)
    beta = default_beta if beta is None else sympify(beta)
    if coeff_genset2 is None:
        coeff_genset2 = coeff_genset
    if isinstance(coeff_genset, ZeroGeneratingSet):
        coeff_genset = None
    if isinstance(coeff_genset2, ZeroGeneratingSet):
        coeff_genset2 = None
    v = _index(v, typ)
    out: dict[SignedPermutation, object] = {}
    for u, cu in perm_dict.items():
        u = _index(u, typ)
        if coeff_genset is None and coeff_genset2 is None:
            terms = {w: c * beta ** (_length(w, typ) - _length(u, typ) - _length(v, typ)) for w, c in _single_product(u, v, typ).items()}
        else:
            shared = coeff_genset == coeff_genset2
            a, b = (v, u) if shared and u.inv < v.inv else (u, v)
            terms = {
                w: _coefficient_expression(f, coeff_genset, coeff_genset2, beta)
                for w, f in _equivariant_product(a, b, coeff_genset is not None, coeff_genset2 is not None, shared, typ).items()
            }
        for w, c in terms.items():
            out[w] = out.get(w, S.Zero) + cu * c
    return {w: c for w, c in out.items() if c != S.Zero}
