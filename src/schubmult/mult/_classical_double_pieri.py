"""Double B/C/D multiplication by factorial Pieri operators.

Write x for the flag variables. Type A Cauchy splitting on the right of
the IMN factorization gives, over length-additive v = a b with b unsigned,

    X_v(x;z) = sum X_a(z;z) S_b(x;z).

Only the flag variables are specialized in X_a(z;z); its auxiliary P/Q
alphabet remains free. Its P/Q coefficients are scalars in z. On S_b
use the Leibniz v-paths: an edge of length j from a column of height k
acts by the factorial elementary E_{k-j}(x_1,...,x_k | call_zvars(...)).
The z coefficients of X_a(z;z) are outside that action.

For the auxiliary part let R_p denote an ordinary Q row in C or P row
in B/D, and F_p the corresponding factorial row. Newton interpolation
inverts F_s = sum_{j=0}^{s-1} (-1)^j e_j(z_1,...,z_{s-1+delta}) R_{s-j}:

    R_p = sum_{s=1}^p h_{p-s}(z_1,...,z_{s+delta}) F_s,

where delta=1 at the D spinor node and 0 in B/C. Substitution in the
ordinary P/Q Pfaffian is a representation in products of factorial Pieri
vehicles. Explicitly, in a finite flag containing the term, the C row
is E_s(-x_1,...,-x_n,-z_1,...,-z_{s-1} | -y_1,...,-y_n), and the B row
is half of it. For twice the D row append -z_s to the variables and 0
to the shifts, and subtract e_s(-z_1,...,-z_s). This follows from
Q(t) = prod(1-x_i t)/prod(1-y_i t) on the flag. The row action evaluates
these lifts stably by triple Pieri, without choosing n. The full
decomposition is signed.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.signed_permutation import SignedPermutation as SP
from schubmult.mult._classical_pieri_rows import factorial_row
from schubmult.mult.classical_double import _ZERO, _double_in_single, _single_mixed, _type_a_schubert, _type_a_suffixes
from schubmult.mult.classical_single import _add, _d_chevalley, _pfaffian_apply, _theta, _vpath_data
from schubmult.symbolic import sympify
from schubmult.symbolic.poly.schub_poly import call_zvars, complete_sym_poly, schubpoly
from schubmult.symbolic.poly.variables import GeneratingSet


@lru_cache(maxsize=2048)
def _x_covers(u, k, typ):
    """Off-diagonal part of x_k; the equivariant diagonal is y_{u(k)}."""
    window = tuple(u)
    if typ == "D":
        return tuple((SP(w), c) for w, c in _d_chevalley(window, k - 1))
    # x_k = theta^{(k)}_1 - theta^{(k-1)}_1.
    covers = dict(_theta(window, k, 1))
    for w, c in _theta(window, k - 1, 1):
        covers[w] = covers.get(w, 0) - c
    return tuple((SP(w), c << (SP(w).sign_changes - u.sign_changes) if typ == "B" else c) for w, c in covers.items() if c)


@lru_cache(maxsize=2048)
def _factorial_elem(u, p, k, y, zs, typ):
    """E_p on the first k flag variables, with the k-p+1 selected shifts."""
    if p == 0:
        return {u: 1}
    out = dict(_factorial_elem(u, p, k - 1, y, zs[:-1], typ)) if p < k else {}
    for w, c in _factorial_elem(u, p - 1, k - 1, y, zs, typ).items():
        a = w[k - 1]
        diag = (y[a] if a > 0 else -y[-a]) - zs[-1]
        out[w] = out.get(w, 0) + c * diag
        for w2, m in _x_covers(w, k, typ):
            out[w2] = out.get(w2, 0) + c * m
    return {w: c for w, c in out.items() if c != 0}


def _times_schubert(u, b, y, z, typ):
    data = _vpath_data(b)
    if data is None:
        return {u: 1}
    th, vmu, levels = data
    paths = {Permutation([]): {u: 1}}
    for i, (k, level) in enumerate(zip(th, levels), 1):
        nxt = defaultdict(dict)
        for vp, state in paths.items():
            for v2, j, sign in level[vp]:
                if j > k:
                    continue
                if j == k:
                    _add(nxt[v2], state, sign)
                    continue
                zs = tuple(z[a] for a in call_zvars(vp, v2, k, i)[: j + 1])
                for w, c in state.items():
                    if c != 0:
                        _add(nxt[v2], _factorial_elem(w, k - j, k, y, zs, typ), sign * c)
        paths = nxt
    return paths.get(vmu, {})


@lru_cache(maxsize=512)
def _diagonal_stanley(a, z, typ):
    """X_a(z;z) in ordinary P/Q functions, from IMN on the diagonal."""
    out = defaultdict(int)
    for rest, left in _double_in_single(a, None if z is _ZERO else z):
        for (lam, b), n in _single_mixed(rest, typ == "D").items():
            if (not lam and a.rank) or (z is _ZERO and b.inv):
                continue  # Constant auxiliary component is S_a(z;z) or zero.
            if typ == "B":
                n, remainder = divmod(n << len(lam), 1 << a.sign_changes)
                if remainder:
                    raise ArithmeticError(f"nonintegral type B Stanley coefficient at {lam}")
            out[lam] += n * left * (_type_a_schubert(b, z) if b.inv else 1)
    return {lam: c for lam, c in out.items() if c != 0}


@lru_cache(maxsize=512)
def _newton_row(p, z, type_d):
    if z is _ZERO:
        return ((p, 1),)
    return tuple((s, complete_sym_poly(p - s, s + type_d, z[1 : s + type_d + 1], (0,) * (p + type_d - 1))) for s in range(1, p + 1))


@lru_cache(maxsize=512)
def _factorial_pfaffian(lam, z, typ):
    def row(terms, p):
        if not p:
            return dict(terms)
        out = defaultdict(int)
        for s, h in _newton_row(p, z, typ == "D"):
            for rows, c in terms.items():
                out[tuple(sorted((*rows, s)))] += h * c
        return out

    return _pfaffian_apply({(): 1}, lam, row, p_basis=typ != "C")


@lru_cache(maxsize=256)
def _right_factor(v, z, typ):
    """For each unsigned suffix b, coefficients of its factorial row products."""
    out = {}
    for b, a in _type_a_suffixes(v).items():
        terms = {}
        for lam, c in _diagonal_stanley(a, z, typ).items():
            _add(terms, _factorial_pfaffian(lam, z, typ), c)
        if rows := {r: c for r, c in terms.items() if c != 0}:
            out[b] = rows
    return out


def _row_degree(w, typ):
    if w.sign_changes != (2 if typ == "D" else 1) or (typ == "D" and w[1] != -1) or any(w[i - 1] > w[i] for i in range(1, w.rank)):
        return 0
    return -w[0] - (typ == "D")


class _UnsupportedPointEvaluation(Exception):
    pass


def _evaluate_at_point(expr, point, memo):
    """Evaluate an integer/rational polynomial exactly, sharing work across expression trees."""
    try:
        return memo[expr]
    except KeyError:
        pass

    if expr.is_Integer:
        value = int(expr)
    elif expr.is_Rational:
        value = Fraction(int(expr.p), int(expr.q))
    elif expr.is_Symbol:
        try:
            value = point[expr]
        except KeyError:
            raise _UnsupportedPointEvaluation(f"no value assigned to {expr}") from None
    elif expr.is_Add:
        value = sum((_evaluate_at_point(arg, point, memo) for arg in expr.args), 0)
    elif expr.is_Mul:
        value = 1
        for arg in expr.args:
            value *= _evaluate_at_point(arg, point, memo)
    elif expr.is_Pow:
        base, exponent = expr.args
        if not exponent.is_Integer:
            raise _UnsupportedPointEvaluation(f"nonintegral exponent in {expr}")
        value = _evaluate_at_point(base, point, memo) ** int(exponent)
    else:
        raise _UnsupportedPointEvaluation(f"unsupported expression {expr}")

    memo[expr] = value
    return value


@lru_cache(maxsize=256)
def _transfer(v, y, z):
    """X_v(x;z) = sum_{v=a b} S_a(y;z) X_b(x;y), a unsigned."""
    out = {}
    for inv, rest_inv in _type_a_suffixes(~v).items():
        if inv.inv == 1:
            k = len(inv) - 1
            c = sum(y[1 : k + 1]) - sum(z[1 : k + 1])
        else:
            c = schubpoly(~inv, y, z)
        if c != 0:
            out[~rest_inv] = c
    return out


def _nonzero_coefficients(out, y, z):
    """Exact support at a positive point, for *finished basis-pair* coefficients only.

    With y_i=i the equivariant simple roots are strictly positive. Graham
    positivity detects zero for equal alphabets. For independent alphabets
    use z_j=-j: every pipe-dream weight in the type A transfer S_a(y;z)
    is positive, so transfer to the same-alphabet product detects zero too.
    This still works when either alphabet is zero (ordinary positivity if
    y=0). Neither the triple positivity conjecture nor a random test is needed.
    """
    out = {w: c for w, c in out.items() if c != 0}
    if not all(isinstance(a, GeneratingSet) or a is _ZERO for a in (y, z)):
        return out  # A user specialization need not be in the positive chamber.
    point = {}
    memo = {}
    result = {}
    for w, c in out.items():
        c = sympify(c)
        if not c.is_Integer:
            supported_symbols = True
            for s in c.free_symbols:
                if s in point:
                    continue
                i = y.index(s)
                if i != -1:
                    point[s] = i
                    continue
                i = z.index(s)
                if i != -1:
                    point[s] = -i
                    continue
                supported_symbols = False
                break
            if not supported_symbols:
                result[w] = c
                continue
            try:
                is_zero = _evaluate_at_point(c, point, memo)
            except (_UnsupportedPointEvaluation, ZeroDivisionError):
                result[w] = c
                continue
            if is_zero == 0:
                continue
        result[w] = c
    return result


@lru_cache(maxsize=128)
def pieri_product(u, v, y, z, typ):
    """X_u(x;y) X_v(x;z), in the y basis; y and z are explicit alphabets."""
    if not v.rank:
        return {u: 1}
    if y == z and not u.rank:
        return {v: 1}
    p = _row_degree(v, typ)
    if p:
        out = factorial_row(u, p, y, tuple(z[1 : p + (typ == "D")]), typ)
        return _nonzero_coefficients(out, y, z) if y == z else out
    left_row = _row_degree(u, typ)
    if y != z and (not u.rank or left_row):
        transfer = _transfer(v, y, z)
        if not u.rank:
            return transfer
        out = {}
        shifts = tuple(y[1 : left_row + (typ == "D")])
        for w, c in transfer.items():
            _add(out, factorial_row(w, left_row, y, shifts, typ), c)
        return _nonzero_coefficients(out, y, z)
    length_diff = u.inv - v.inv
    if typ == "D":
        length_diff -= u.sign_changes - v.sign_changes
    if y == z and (left_row or length_diff < 0):
        return pieri_product(v, u, y, z, typ)

    pending = defaultdict(dict)
    for b, terms in _right_factor(v, z, typ).items():
        column_product = _times_schubert(u, b, y, z, typ)
        for rows, c in terms.items():
            _add(pending[rows], column_product, c)
    # Combine terms with a common remaining row product before applying it.
    for depth in range(max(map(len, pending), default=0), 0, -1):
        for rows in [r for r in pending if len(r) == depth]:
            p = rows[-1]
            zs = tuple(z[1 : p + (typ == "D")])
            out = pending[rows[:-1]]
            for w, c in pending.pop(rows).items():
                if c != 0:
                    _add(out, factorial_row(w, p, y, zs, typ), c)
    return _nonzero_coefficients(pending[()], y, z)
