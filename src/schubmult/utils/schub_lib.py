"""Combinatorial kernels behind the Schubert multiplication algorithms.

The central objects are the *v-path dictionaries* (`compute_vpathdicts`): for a theta code
``th`` and target permutation ``vmu`` they record, level by level, the Bruhat-descent moves
(`kdown_perms`) along which the Schubert product is accumulated in `schubmult.mult.single` and
its double/quantum relatives. Also here: the ``elem_sym_perms*``/``complete_sym_perms*`` families
(Pieri-type moves for multiplying by elementary/complete symmetric polynomials, including quantum
and Grothendieck variants), `pull_out_var` (the recursion behind `schubpoly`), coefficient
reductions (`reduce_coeff`, `reduce_descents`, ``try_reduce_*``) that shrink a triple ``(u, v, w)``
before computing an LR coefficient, and the parabolic ``q``-vector checks.
"""

from collections.abc import Sequence
from functools import cache, lru_cache

from schubmult.combinatorics.permutation import (
    Permutation,
    uncode,
)
from schubmult.symbolic import S, prod
from schubmult.symbolic.poly.variables import GeneratingSet
from schubmult.utils.perm_utils import count_bruhat as count_bruhat
from schubmult.utils.perm_utils import (
    get_cycles,
    has_bruhat_ascent,
    has_bruhat_descent,
    mu_A,
    omega,
    p_trans,
    sg,
)

q_var = GeneratingSet("q")

def double_elem_sym_q(u, p1, p2, k, q_var=q_var):
    """Pairs of consecutive quantum Pieri moves ``u -> perm1 -> perm2`` (degrees ``p1`` then ``p2`` in ``k``
    variables) whose cycles are compatible; returned as ``{(perm1, udiff1, q1): [(perm2, udiff2, q2), ...]}``.
    """
    ret_list = {}
    perms1 = elem_sym_perms_q(u, p1, k, q_var)
    iu = ~u
    for perm1, udiff1, mul_val1 in perms1:
        perms2 = elem_sym_perms_q(perm1, p2, k, q_var)
        cycles1 = get_cycles(iu * perm1)
        cycles1_dict = {}
        for c in cycles1:
            if c[-1] not in cycles1_dict:
                cycles1_dict[c[-1]] = []
            cycles1_dict[c[-1]] += [set(c)]
        ip1 = ~perm1
        for perm2, udiff2, mul_val2 in perms2:
            cycles2 = get_cycles(ip1 * perm2)
            good = True
            for i in range(len(cycles2)):
                c2 = cycles2[i]
                if c2[-1] not in cycles1_dict:
                    continue
                for c1_s in cycles1_dict[c2[-1]]:
                    for a in range(len(c2) - 2, -1, -1):
                        if c2[a] in c1_s:
                            good = False
                            break
                    if not good:
                        break
                if not good:
                    break

            if good:
                if (perm1, udiff1, mul_val1) not in ret_list:
                    ret_list[(perm1, udiff1, mul_val1)] = []
                ret_list[(perm1, udiff1, mul_val1)] += [(perm2, udiff2, mul_val2)]
    return ret_list


def will_formula_work(u, v):
    """Whether the fast dominant-descent formula applies to the pair ``(u, v)``: ``v^{-1} * mu_v`` must
    already be the identity (no descents to reduce).
    """
    u, v = Permutation(u), Permutation(v)
    muv = uncode(v.theta())
    vn1muv = (~v) * muv
    while vn1muv.inv > 0:
        found_one = False
        for i in range(len(vn1muv) - 1):
            if vn1muv[i] > vn1muv[i + 1]:
                found_one = True
                if i < len(u) - 1 and u[i] > u[i + 1]:
                    return False
                # vn1muv[i], vn1muv[i + 1] = vn1muv[i + 1], vn1muv[i]
                vn1muv = vn1muv.swap(i, i + 1)
                break
        if found_one:
            return False
    return True


def try_reduce_u(u, v, w):
    """Move a zero in the code of ``u`` past a nonzero entry by swapping adjacent positions in ``(u, w)``
    or ``(u, v)`` where the LR coefficient is unchanged, aiming for ``u`` to one-dominate ``w``.
    """
    if u.one_dominates(w):
        return u, v, w
    u2 = u
    v2 = v
    w2 = w
    cu = u.code
    for i in range(len(u2) - 2, -1, -1):
        if cu[i] == 0 and i < len(cu) - 1 and cu[i + 1] != 0:
            if i >= len(v2) - 1 or v2[i] < v2[i + 1]:
                # u2[i], u2[i + 1] = u2[i + 1], u2[i]
                # if i > len(w2) - 1:
                #     w2 += list(range(len(w2) + 1, i + 3))
                # w2[i + 1], w2[i] = w2[i], w2[i + 1]
                u2 = u2.swap(i, i + 1)
                w2 = w2.swap(i, i + 1)
                if u2.one_dominates(w):
                    # return Permutation(u2), Permutation(v2), Permutation(w2)
                    return u2, v2, w2
                return try_reduce_u(u2, v2, w2)
            if i < len(w2) - 1 and w2[i] > w2[i + 1]:
                # ERROR?
                # u2[i], u2[i + 1] = u2[i + 1], u2[i]
                # v2[i], v2[i + 1] = v2[i + 1], v2[i]
                u2 = u2.swap(i, i + 1)
                v2 = v2.swap(i, i + 1)
                return try_reduce_u(u2, v2, w2)
            # return Permutation(u2), Permutation(v2), Permutation(w2)
            return u2, v2, w2
    # return Permutation(u2), Permutation(v2), Permutation(w2)
    return u2, v2, w2


def reduce_descents(u, v, w):
    """Cancel common descents of ``w`` with ``v`` (or ``u``) by simultaneous adjacent swaps, stopping once
    one of the fast-path conditions holds.
    """
    found_one = True
    u2 = Permutation(u)
    v2 = Permutation(v)
    w2 = Permutation(w)
    while found_one:
        found_one = False
        if will_formula_work(u2, v2) or will_formula_work(v2, u2) or u2.one_dominates(w2) or is_reducible(v2) or w2.inv - u2.inv == 1:
            break
        for i in range(len(w2) - 2, -1, -1):
            if w2[i] > w2[i + 1] and i < len(v2) - 1 and v2[i] > v2[i + 1] and (i >= len(u2) - 1 or u2[i] < u2[i + 1]):
                w2 = w2.swap(i, i + 1)
                v2 = v2.swap(i, i + 1)
                found_one = True
            elif w2[i] > w2[i + 1] and i < len(u2) - 1 and u2[i] > u2[i + 1] and (i >= len(v2) - 1 or v2[i] < v2[i + 1]):
                w2 = w2.swap(i, i + 1)
                u2 = u2.swap(i, i + 1)
                found_one = True
            if found_one:
                break
    # return Permutation(u2), Permutation(v2), Permutation(w2)
    return u2, v2, w2


def is_reducible(v):
    """Whether the code of ``v`` has no nonzero entry after a zero (so ``v`` is a shifted dominant-like shape)."""
    c03 = v.code
    found0 = False
    good = True
    for i in range(len(c03)):
        if c03[i] == 0:
            found0 = True
        elif c03[i] != 0 and found0:
            good = False
            break
    return good


#
def try_reduce_v(u, v, w):
    """`try_reduce_u` with the roles of ``u`` and ``v`` exchanged, aiming for `is_reducible`."""
    if is_reducible(v):
        return u, v, w
    u2 = u
    v2 = v
    w2 = w
    cv = v2.code
    for i in range(len(v2) - 2, -1, -1):
        if cv[i] == 0 and i < len(cv) - 1 and cv[i + 1] != 0:
            if i >= len(u2) - 1 or u2[i] < u2[i + 1]:
                # v2[i], v2[i + 1] = v2[i + 1], v2[i]
                v2 = v2.swap(i, i + 1)
                # if i >= len(w2) - 1:
                #     w2 += list(range(len(w2) + 1, i + 3))
                # w2[i + 1], w2[i] = w2[i], w2[i + 1]
                w2 = w2.swap(i, i + 1)
                if is_reducible(v2):
                    return Permutation(u2), Permutation(v2), Permutation(w2)
                return try_reduce_v(u2, v2, w2)
            if i < len(w2) - 1 and w2[i] > w2[i + 1]:
                # u2[i], u2[i + 1] = u2[i + 1], u2[i]
                # v2[i], v2[i + 1] = v2[i + 1], v2[i]
                u2 = u2.swap(i, i + 1)
                v2 = v2.swap(i, i + 1)
                return try_reduce_v(u2, v2, w2)
            # return Permutation(u2), Permutation(v2), Permutation(w2)
            return u2, v2, w2
    return u2, v2, w2


def reduce_coeff(u, v, w):
    """Reduce the LR triple ``(u, v, w)`` by dividing out the dominant permutations of the theta codes of
    ``u^{-1}`` and ``v^{-1}``: if ``w`` decomposes compatibly, return the smaller triple
    ``(u mu_A, v mu_B, w')`` with the same coefficient; otherwise return the input.
    """
    t_mu_u_t = (~u).theta()
    t_mu_v_t = (~v).theta()

    mu_u_inv = uncode(t_mu_u_t)
    mu_v_inv = uncode(t_mu_v_t)

    t_mu_u = p_trans(t_mu_u_t)
    t_mu_v = p_trans(t_mu_v_t)

    t_mu_u += [0 for i in range(len(t_mu_u), max(len(t_mu_u), len(t_mu_v)))]
    t_mu_v += [0 for i in range(len(t_mu_v), max(len(t_mu_u), len(t_mu_v)))]

    t_mu_uv = [t_mu_u[i] + t_mu_v[i] for i in range(len(t_mu_u))]
    t_mu_uv_t = p_trans(t_mu_uv)

    mu_uv_inv = uncode(t_mu_uv_t)

    if (w * mu_uv_inv).inv != mu_uv_inv.inv - w.inv:
        return u, v, w

    # umu = mulperm(list(u), mu_u_inv)
    # vmu = mulperm(list(v), mu_v_inv)
    # wmu = mulperm(list(w), mu_uv_inv)
    umu = u * mu_u_inv
    vmu = v * mu_v_inv
    wmu = w * mu_uv_inv

    t_mu_w = (~wmu).theta()

    mu_w = uncode(t_mu_w)

    w_prime = wmu * mu_w

    if w == w_prime:
        return u, v, w
    # if permtrim(list(w)) == permtrim(w_prime):
    #     return (permtrim(list(u)), permtrim(list(v)), permtrim(list(w)))

    A = []
    B = []
    indexA = 0

    while len(t_mu_u_t) > 0 and t_mu_u_t[-1] == 0:
        t_mu_u_t.pop()

    while len(t_mu_v_t) > 0 and t_mu_v_t[-1] == 0:
        t_mu_v_t.pop()

    while len(t_mu_uv_t) > 0 and t_mu_uv_t[-1] == 0:
        t_mu_uv_t.pop()

    for index in range(len(t_mu_uv_t)):
        if indexA < len(t_mu_u_t) and t_mu_uv_t[index] == t_mu_u_t[indexA]:
            A += [index]
            indexA += 1
        else:
            B += [index]

    mu_w_A = uncode(mu_A(mu_w.code, A))
    mu_w_B = uncode(mu_A(mu_w.code, B))

    return (umu * mu_w_A, vmu * mu_w_B, w_prime)


def pull_out_var(vnum, v):
    """All ways to factor the variable ``x_vnum`` out of ``S_v``: returns pairs ``(indices, v')`` such that
    ``S_v = sum prod_{p in indices} (x_vnum - y_p) * S_{v'}`` with ``x_vnum`` absent from ``S_{v'}``.
    """
    v = Permutation(v)
    vup = v
    if vnum >= len(v):
        return {((), v)}
    vpm_list = [(vup, 0)]
    ret_list = set()
    for p in range(len(v) + 1 - vnum):
        vpm_list2 = []
        for vpm, b in vpm_list:
            if vpm[vnum - 1] == len(v) + 1:
                vpm2 = [*vpm]
                vpm2.pop(vnum - 1)
                vp = Permutation(vpm2)
                ret_list.add(
                    (
                        tuple([v[i] for i in range(vnum, len(v)) if ((i > len(vp) and v[i] == i) or (i <= len(vp) and v[i] == vp[i - 1]))]),
                        vp,
                    ),
                )
            for j in range(vnum, len(vup) + 2):
                if vpm[j] <= b:
                    continue
                for i in range(vnum):
                    if has_bruhat_ascent(vpm, i, j):
                        vpm_list2 += [(vpm.swap(i, j), vpm[j])]
        vpm_list = vpm_list2
    for vpm, b in vpm_list:
        if vpm[vnum - 1] == len(v) + 1:
            vpm2 = [*vpm]
            vpm2.pop(vnum - 1)
            vp = Permutation(vpm2)
            ret_list.add(
                (
                    tuple([v[i] for i in range(vnum, len(v)) if ((i > len(vp) and v[i] == i) or (i <= len(vp) and v[i] == vp[i - 1]))]),
                    vp,
                ),
            )

    return ret_list


def divdiffable(v, u):
    """``v u^{-1}`` if ``u <= v`` with lengths adding (so ``partial_{u}`` can be applied), else ``[]``."""
    inv_v = v.inv
    inv_u = u.inv
    perm2 = v * (~u)
    if perm2.inv != inv_v - inv_u:
        return []
    return perm2


# perms and inversion diff
# def kdown_perms(perm, monoperm, p, k):
#     perm = Permutation(perm)
#     monoperm = Permutation(monoperm)
#     imonoperm = ~monoperm
#     inv_m = inv(monoperm)
#     inv_p = inv(perm)
#     full_perm_list = []
#     # perm = Permutation(perm)
#     # print(f"{perm=} {monoperm=} {inv_m=} {inv_p=} {perm*monoperm=}")
#     if inv(perm * monoperm) == inv_m - inv_p:
#         full_perm_list += [(perm, 0, 1)]
#     down_perm_list = [(perm, 1, perm * monoperm)]
#     if len(perm) < k:
#         return full_perm_list
#     a2 = k - 1
#     for pp in range(1, p + 1):
#         down_perm_list2 = []
#         for perm2, s, test_perm in down_perm_list:
#             L = len(perm2)
#             inv_test_perm = inv(test_perm)
#             if k > L:
#                 continue
#             s2 = -s
#             for b in chain(range(k - 1), range(k, L)):
#                 if perm2[b] != perm[b]:
#                     continue
#                 if b < a2:
#                     i, j = b, a2
#                 else:
#                     i, j, s2 = a2, b, s
#                 # print(f"{perm2=} {i=} {j=}")
#                 if has_bruhat_descent(perm2, i, j):
#                     new_perm = perm2.swap(i, j)
#                     down_perm_list2 += [(new_perm, s2, test_perm.swap(imonoperm[i] - 1,imonoperm[j] - 1))]
#                     add_inv = 1 if test_perm[imonoperm[i] - 1] < test_perm[imonoperm[j] - 1] else -1
#                     if inv_test_perm + add_inv == inv_m - inv_p + pp:
#                         full_perm_list += [(new_perm, pp, s2)]
#         down_perm_list = down_perm_list2
#     return full_perm_list


@lru_cache(maxsize=1 << 12)
def _freeze_bounds(monoperm: Permutation, n: int) -> tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]:
    """``mu = monoperm^{-1}`` on positions ``0..n-1``, with ``lo[b] = #{q < b : mu[q] < mu[b]}`` and
    ``hi[b] = b + mu[b] - lo[b]`` (see `_can_freeze`).
    """
    mu_perm = ~monoperm
    mu = tuple(mu_perm[q] for q in range(n))
    lo = tuple(sum(1 for q in range(b) if mu[q] < mu[b]) for b in range(n))
    return mu, lo, tuple(b + mu[b] - lo[b] for b in range(n))


def _can_freeze(b: int, c: int, frozen: tuple[tuple[int, int], ...], mu: tuple[int, ...], lo: tuple[int, ...], hi: tuple[int, ...]) -> bool:
    """Necessary condition for some ``y`` with ``Inv(y) ⊆ Inv(mu)`` (position inversions) to have
    ``y[b] = c`` and ``y[q] = x`` for the pairs ``(q, x)`` in ``frozen``, given that it holds without ``b``.

    ``c - 1`` counts the ``q`` with ``y[q] < c``. Such ``q < b`` include every ``q < b`` with
    ``mu[q] < mu[b]`` (``lo[b]`` of them), and such ``q > b`` must have ``mu[q] < mu[b]``
    (``mu[b] - 1 - lo[b]`` of them), so ``lo[b] < c <= hi[b]``. An inversion of ``y`` between ``b``
    and a frozen position must also be an inversion of ``mu``.
    """
    if not lo[b] < c <= hi[b]:
        return False
    mb = mu[b]
    for q, x in frozen:
        y_inv = x > c
        if y_inv != (mu[q] > mb) and y_inv == (q < b):
            return False
    return True


def kdown_perms(perm: Permutation, monoperm: Permutation, p: int, k: int) -> list[tuple[Permutation, int, int]]:
    """One level of the v-path recursion: all ``(new_perm, pp, sign)`` obtained from ``perm`` by up to ``p``
    Bruhat descents through position ``k`` (swapping position ``k-1`` with an untouched position on
    either side) such that ``new_perm * monoperm`` has the expected length.

    The length condition says ``Inv(new_perm) ⊆ Inv(monoperm^{-1})``. A swapped non-pivot position never
    moves again, so a swap is skipped when no such permutation can agree with the result on the swapped
    positions (`_can_freeze`). Only nodes that could never be recorded are dropped, so the result is
    unchanged.
    """
    perm = Permutation(perm)
    monoperm = Permutation(monoperm)
    inv_m = monoperm.inv
    inv_p = perm.inv
    full_perm_list = []
    if (perm * monoperm).inv == inv_m - inv_p:
        full_perm_list += [(perm, 0, 1)]

    # entries (perm2, sign, frozen): frozen holds (position, value) for each swapped non-pivot position
    down_perm_list = [(perm, S.One, ())]
    if len(perm) < k:
        return full_perm_list
    a2 = k - 1
    mu, lo, hi = _freeze_bounds(monoperm, len(perm))
    for pp in range(1, p + 1):
        down_perm_list2 = []
        g_inv = inv_m - inv_p + pp
        for perm2, s, frozen in down_perm_list:
            L = len(perm2)
            if k > L:
                continue
            s2 = -s
            c = perm2[a2]
            rg = [i for i in range(k - 1) if perm2[i] == perm[i]]
            for b in rg:
                if _can_freeze(b, c, frozen, mu, lo, hi) and has_bruhat_descent(perm2, b, a2):
                    new_perm = perm2.swap(b, a2)
                    down_perm_list2 += [(new_perm, s2, (*frozen, (b, c)))]
                    if (new_perm * monoperm).inv == g_inv:
                        full_perm_list += [(new_perm, pp, s2)]
            rg = [i for i in range(k, L) if perm2[i] == perm[i]]
            for b in rg:
                if _can_freeze(b, c, frozen, mu, lo, hi) and has_bruhat_descent(perm2, a2, b):
                    new_perm = perm2.swap(a2, b)
                    down_perm_list2 += [(new_perm, s, (*frozen, (b, c)))]
                    if (new_perm * monoperm).inv == g_inv:
                        full_perm_list += [(new_perm, pp, s)]
        down_perm_list = down_perm_list2
    return full_perm_list


def rc_graph_set(perm):
    """All RC graphs of ``perm`` as ``(row_labels, reduced_word)`` pairs, built recursively with `pull_out_var`."""
    if perm.inv == 0:
        return {((), ())}
    ret = set()
    L = pull_out_var(1, perm)
    for index_list, new_perm in L:
        rc_set = rc_graph_set(new_perm)
        lsort = sorted(index_list, reverse=True)
        for labels, word in rc_set:
            new_labels = tuple(([1] * len(index_list)) + [label + 1 for label in labels])
            new_word = tuple(lsort + [word_s + 1 for word_s in word])
            ret.add((new_labels, new_word))
    return ret


@cache
def compute_vpathdicts_cached(th, vmu):
    """Build the v-path dictionaries for theta code ``th`` and target ``vmu``.

    Working from the top level down, each level ``i`` maps a permutation to the `kdown_perms`
    moves available at that level; the result is re-indexed as
    ``vpathdicts[i][source] = {(target, degree, sign), ...}`` for forward accumulation.
    """
    vpathdicts = [{} for index in range(len(th))]
    vpathdicts[-1][vmu] = None
    thL = len(th)

    top = (~Permutation(uncode(th))).code
    for i in range(thL - 1, -1, -1):
        top2 = (~Permutation(uncode(top))).code
        while top2[-1] == 0:
            top2.pop()
        top2.pop()
        top = (~Permutation(uncode(top2))).code
        # print(f"{top=}")
        monoperm = Permutation(uncode(top))
        # print(f"{monoperm=}")
        k = i + 1
        for last_perm in vpathdicts[i]:
            newperms = kdown_perms(last_perm, monoperm, th[i], k)
            vpathdicts[i][last_perm] = newperms
            if i > 0:
                for trip in newperms:
                    vpathdicts[i - 1][trip[0]] = None
    vpathdicts2 = [{} for i in range(len(th))]
    for i in range(len(th)):
        for key, valueset in vpathdicts[i].items():
            for value in valueset:
                key2 = value[0]
                if key2 not in vpathdicts2[i]:
                    vpathdicts2[i][key2] = set()
                v2 = value[2]
                vpathdicts2[i][key2].add((key, value[1], v2))
    return vpathdicts2


def compute_vpathdicts(th, vmu):
    """Cached `compute_vpathdicts_cached` accepting a list ``th``."""
    return compute_vpathdicts_cached(tuple(th), vmu)


def check_blocks(qv, parabolic_index):
    """Parabolic admissibility of a ``q``-exponent vector: over every interval within each block of
    consecutive parabolic indices, the sum of `omega` values must be 0 or -1.
    """
    blocks = []
    cur_block = []
    last_val = -1
    for i in range(len(parabolic_index)):
        if last_val + 1 != parabolic_index[i] and i != 0:
            blocks += [cur_block]
            cur_block = []
        last_val = parabolic_index[i]
        cur_block += [last_val]
    if len(cur_block) != 0:
        blocks += [cur_block]
    # print(f"{parabolic_index=}")
    # print(f"{blocks=}")
    for block in blocks:
        for i in range(len(block)):
            for j in range(i, len(block)):
                val = 0
                for k in range(i, j + 1):
                    val += omega(block[k], qv)
                if val != 0 and val != -1:
                    return False
    return True


def reduce_q_coeff(u, v, w, qv):
    """One quantum reduction step: find a position where swapping adjacent entries of ``v`` (or ``u``)
    together with ``w`` -- adjusting the ``q``-vector when ``w`` had no descent there -- leaves the
    quantum LR coefficient unchanged. Returns ``(u, v, w, qv, changed)``.
    """
    for i in range(len(qv)):
        if sg(i, v) == 1 and sg(i, u) == 0 and sg(i, w) + omega(i + 1, qv) == 1:
            ret_v = v.swap(i, i + 1)
            ret_w = w.swap(i, i + 1)
            qv_ret = [*qv]
            if sg(i, w) == 0:
                qv_ret[i] -= 1
            return u, ret_v, ret_w, qv_ret, True
        if (sg(i, u) == 1 and sg(i, v) == 0 and sg(i, w) + omega(i + 1, qv) == 1) or (sg(i, u) == 1 and sg(i, v) == 1 and sg(i, w) + omega(i + 1, qv) == 2):
            ret_u = u.swap(i, i + 1)
            ret_w = w.swap(i, i + 1)
            qv_ret = [*qv]
            if sg(i, w) == 0:
                qv_ret[i] -= 1
            return ret_u, v, ret_w, qv_ret, True
    return u, v, w, qv, False


def reduce_q_coeff_u_only(u, v, w, qv):
    """`reduce_q_coeff` restricted to swaps on ``u``."""
    for i in range(len(qv)):
        if (sg(i, u) == 1 and sg(i, v) == 0 and sg(i, w) + omega(i + 1, qv) == 1) or (sg(i, u) == 1 and sg(i, v) == 1 and sg(i, w) + omega(i + 1, qv) == 2):
            # ret_u = [*u]
            # ret_u[i], ret_u[i + 1] = ret_u[i + 1], ret_u[i]
            ret_u = u.swap(i, i + 1)
            # ret_w = [*w] + [j + 1 for j in range(len(w), i + 2)]
            # ret_w[i], ret_w[i + 1] = ret_w[i + 1], ret_w[i]
            ret_w = w.swap(i, i + 1)
            qv_ret = [*qv]
            if sg(i, w) == 0:
                qv_ret[i] -= 1
            return ret_u, v, ret_w, qv_ret, True
    return u, v, w, qv, False


def _quantum_bruhat_step(perm: Permutation | Sequence[int], i: int, j: int, *, reverse: bool = False) -> int:
    """Classify a swap at i < j: 1 for an ordinary edge, -1 for a q-weighted edge, 0 for neither.

    An ordinary edge skips no value between its endpoints; a quantum edge skips only such
    values. For the reverse graph, read the endpoints as they would be after the swap.
    """
    a, b = perm[i], perm[j]
    if reverse:
        a, b = b, a
    if a < b:
        for k in range(i + 1, j):
            if a < perm[k] < b:
                return 0
        return 1
    for k in range(i + 1, j):
        if not b < perm[k] < a:
            return 0
    return -1


def elem_sym_perms_q(orig_perm, p, k, q_var=q_var):
    """Quantum Pieri moves for ``E_p^q(x_1..x_k)``: all ``(perm, degree, q_monomial)`` reachable from
    ``orig_perm`` by up to ``p`` transpositions ``(i, j)`` with ``i < k <= j`` on still-untouched positions
    ``i``; a Bruhat *descent* (cyclic quantum move) contributes ``q_{i+1} ... q_j``.
    """
    total_list = [(orig_perm, 0, 1)]
    up_perm_list = [(orig_perm, 1, 1000)]
    for pp in range(p):
        perm_list = []
        for up_perm, val, last_j in up_perm_list:
            pos_list = [i for i in range(k) if up_perm[i] == orig_perm[i]]
            for j in range(min(max(k + 1, len(up_perm)), last_j), k - 1, -1):
                for i in pos_list:
                    step = _quantum_bruhat_step(up_perm, i, j)
                    if step:
                        new_perm_add = up_perm.swap(i, j)
                        # print(f"{new_perm_add=}")
                        new_val = val
                        if step < 0:
                            new_val *= prod([q_var[index] for index in range(i + 1, j + 1)])
                        perm_list += [(new_perm_add, new_val, j)]
                        total_list += [(new_perm_add, pp + 1, new_val)]
        up_perm_list = perm_list
    return total_list


def elem_sym_perms_q_op(orig_perm, p, k, n, q_var=q_var):
    """Adjoint (downward) version of `elem_sym_perms_q` on permutations padded to length ``n``."""
    if n < max(k, len(orig_perm)):
        raise ValueError(f"Nil-Hecke rank N={n} must be at least {max(k, len(orig_perm))}")
    total_list = [(orig_perm, 0, 1)]
    up_perm_list = [(orig_perm, 1, k)]
    for pp in range(p):
        perm_list = []
        for up_perm, val, last_j in up_perm_list:
            up_perm2 = [*up_perm]
            if len(up_perm2) < n:
                up_perm2 += [i + 1 for i in range(len(up_perm2), n)]
            pos_list = [i for i in range(k) if (i >= len(orig_perm) and up_perm2[i] == i + 1) or (i < len(orig_perm) and up_perm2[i] == orig_perm[i])]
            for j in range(last_j, n):
                for i in pos_list:
                    step = _quantum_bruhat_step(up_perm2, i, j, reverse=True)
                    if step:
                        new_perm = [*up_perm2]
                        new_perm[i], new_perm[j] = new_perm[j], new_perm[i]
                        new_perm_add = Permutation(new_perm)
                        new_val = val
                        if step < 0:
                            new_val *= prod([q_var[index] for index in range(i + 1, j + 1)])
                        perm_list += [(new_perm_add, new_val, j)]
                        total_list += [(new_perm_add, pp + 1, new_val)]
        up_perm_list = perm_list
    return total_list


def elem_sym_perms(orig_perm, p, k):
    """Pieri moves for ``e_p(x_1..x_k)``: all ``(perm, degree)`` reachable from ``orig_perm`` by up to ``p``
    Bruhat ascents ``(i, j)`` with ``i < k <= j``, each position ``i`` used at most once (values
    swapped in strictly decreasing order to avoid double counting).
    """
    orig_perm = Permutation(orig_perm)
    total_list = [(orig_perm, 0)]
    up_perm_list = [(orig_perm, 1000000000)]
    for pp in range(p):
        perm_list = []
        for up_perm, last in up_perm_list:
            pos_list = [i for i in range(k) if up_perm[i] < last]
            for j in range(k, max(k + 2, len(up_perm) + 1)):
                if up_perm[j] >= last:
                    continue
                for i in pos_list:
                    if has_bruhat_ascent(up_perm, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        perm_list += [(new_perm_add, up_perm[j])]
                        total_list += [(new_perm_add, pp + 1)]
        up_perm_list = perm_list
    return total_list


def elem_sym_perms_groth(orig_perm, p, k):
    """Grothendieck variant of `elem_sym_perms`: positions in ``i < k`` may be reused, with ``j``
    weakly decreasing along the chain.
    """
    orig_perm = Permutation(orig_perm)
    total_list = [(orig_perm, 0)]
    up_perm_list = [(orig_perm, [], len(orig_perm) + k)]
    for pp in range(p):
        perm_list = []
        for up_perm, a_list, last_b in up_perm_list:
            for j in range(last_b, k - 1, -1):
                for i in range(k):
                    if has_bruhat_ascent(up_perm, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        new_a_list = [*a_list, i]
                        perm_list += [(new_perm_add, new_a_list, j)]
                        total_list += [(new_perm_add, pp + 1)]
        up_perm_list = perm_list
    return total_list


def elem_sym_chains_groth(orig_perm, p, k):  # noqa: ARG001
    """Marked Bruhat chains for the Grothendieck Pieri rule: chains of ascents through position ``k``
    together with a marking vector (1 force mark, -1 force unmark, 0 free) enforcing the ordering
    conditions on consecutive covers.
    """
    orig_perm = Permutation(orig_perm)
    total_list = {((orig_perm,), ())}
    up_perm_list = [(((orig_perm,), ()), (), len(orig_perm) + k, True)]
    # if p == -1:
    old_len = -1
    new_len = len(total_list)
    # for pp in range(p):
    while old_len != new_len:
        perm_list = set()
        old_len = new_len
        for (up_chain, markings), a_list, last_b, dec_from_start in up_perm_list:
            up_perm = up_chain[-1]
            for j in range(last_b, k - 1, -1):
                for i in range(k):
                    if has_bruhat_ascent(up_perm, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        updated_markings = markings
                        new_markings = 0

                        # P3: if the previous cover is unmarked, the next cover must be ordered.
                        # If not ordered, force the previous cover to be marked.
                        if len(a_list) > 0:
                            prev_i = a_list[-1]
                            prev_b = last_b
                            ordered = (j < prev_b) or (j == prev_b and i > prev_i)
                            if not ordered:
                                if len(updated_markings) > 0 and updated_markings[-1] == -1:
                                    continue
                                if len(updated_markings) > 0 and updated_markings[-1] == 0:
                                    updated_markings = (*updated_markings[:-1], 1)

                        # P4 applies only along the initial block with equal b and strictly decreasing a.
                        if len(a_list) == 0:
                            p4_prefix_holds = True
                        else:
                            p4_prefix_holds = dec_from_start and j == last_b and i < a_list[-1]
                        dec_from_start2 = p4_prefix_holds

                        if i in a_list:
                            # cannot be marked
                            new_markings = -1
                            dec_from_start2 = False
                        elif p4_prefix_holds:
                            new_markings = 1
                        new_a_list = (*a_list, i)
                        perm_list.add((((*up_chain, new_perm_add), (*updated_markings, new_markings)), new_a_list, j, dec_from_start2))
                        total_list.add(((*up_chain, new_perm_add), (*updated_markings, new_markings)))
        up_perm_list = list(perm_list)
        new_len = len(total_list)
    return list(total_list)


def elem_sym_positional_perms(orig_perm, p, *k):
    """Pieri moves for ``e_p`` in an arbitrary set of variable positions ``k`` (1-indexed): Bruhat ascents
    swapping an untouched position in ``k`` with a position outside ``k``, returned as
    ``(perm, degree, sign)`` with sign ``-1`` when the outside position is to the left.
    """
    k = {i - 1 for i in k}
    orig_perm = Permutation(orig_perm)
    total_list = {(orig_perm, 0, 1)}
    up_perm_list = {(orig_perm, 1)}
    for pp in range(p):
        perm_list = set()
        for up_perm, sign in up_perm_list:
            # pos_list = [i for i in range(k) if up_perm[i] < last]
            rg = [q for q in range(len(up_perm) + max(k) + 1) if q not in k]
            pos_list = [i for i in k if up_perm[i] == orig_perm[i]]
            for i in pos_list:
                for j in rg:
                    a, b = (i, j) if i < j else (j, i)
                    if has_bruhat_ascent(up_perm, a, b):
                        new_perm_add = up_perm.swap(a, b)
                        new_sign = sign if i < j else -sign
                        perm_list.add((new_perm_add, new_sign))
                        total_list.add((new_perm_add, pp + 1, new_sign))
        up_perm_list = perm_list
    return total_list


# def elem_sym_perms_q(orig_perm, p, k, q_var=q_var):
#     total_list = [(orig_perm, 0, 1)]
#     up_perm_list = [(orig_perm, 1, 1000)]
#     for pp in range(p):
#         perm_list = []
#         for up_perm, val, last_j in up_perm_list:
#             pos_list = [i for i in range(k) if up_perm[i] == orig_perm[i]]
#             for j in range(min(max(k + 1, len(up_perm)), last_j), k - 1, -1):
#                 for i in pos_list:
#                     ct = count_bruhat(up_perm, i, j)
#                     if ct == 1 or ct == 2 * (i - j) + 1:
#                         new_perm_add = up_perm.swap(i, j)
#                         # print(f"{new_perm_add=}")
#                         new_val = val
#                         if ct < 0:
#                             new_val *= prod([q_var[index] for index in range(i + 1, j + 1)])
#                         perm_list += [(new_perm_add, new_val, j)]
#                         total_list += [(new_perm_add, pp + 1, new_val)]
#         up_perm_list = perm_list
#     return total_list


# def elem_sym_positional_perms_q(orig_perm, p, *k, q_var=q_var):
#     k = {i - 1 for i in k}
#     orig_perm = Permutation(orig_perm)
#     total_list = {(orig_perm, 0, S.One, S.One)}
#     up_perm_list = {(orig_perm, S.One, S.One, 1000)}
#     for pp in range(p):
#         perm_list = set()
#         for up_perm, sign, val, last_j in up_perm_list:
#             pos_list = [i for i in k if up_perm[i] == orig_perm[i]]
#             rg = [q for q in range(min(len(up_perm) + max(k), last_j + 1)) if q not in k]
#             for j in rg:
#                 for i in pos_list:
#                     a, b = (i, j) if i < j else (j, i)
#                     ct = count_bruhat(up_perm, a, b)
#                     if ct == 1 or ct == 2 * (a - b) + 1:
#                         new_perm_add = up_perm.swap(i, j)
#                         # print(f"{new_perm_add=} {i=} {j=} {p=} {last_j=} {pos_list=}")
#                         new_sign = sign if i < j else -sign
#                         new_val = val
#                         if ct < 0:
#                             new_val *= prod([q_var[index] for index in range(a + 1, b + 1)])
#                         # print(f"{val=} {new_val=}")
#                         perm_list.add((new_perm_add, new_sign, new_val, j))
#                         total_list.add((new_perm_add, pp + 1, new_sign, new_val))
#         up_perm_list = perm_list
#     return total_list


# this is a quantization
def elem_sym_positional_perms_q(orig_perm, p, *k, q_var=q_var):
    """Quantum version of `elem_sym_positional_perms`: returns ``(perm, degree, sign, q_monomial)``."""
    k = {i - 1 for i in k}
    # print(f"{k=}")
    # sorting perm
    # lookup_mask = Permutation.sorting_perm(k)
    orig_perm = Permutation(orig_perm)
    total_list = {(orig_perm, 0, S.One, S.One)}
    up_perm_list = {(orig_perm, S.One, S.One, 1000)}
    for pp in range(p):
        perm_list = set()
        for up_perm, sign, val, last_j in up_perm_list:
            # print(f"{up_perm=}")
            pos_list = [i for i in k if up_perm[i] == orig_perm[i]]
            rg = [q for q in range(min(last_j, len(up_perm) + max(k)), -1, -1) if q not in k]
            # print(f"{rg=}")
            # print(f"{pos_list=}")
            for i in pos_list:
                for j in rg:
                    a, b = (i, j) if i < j else (j, i)
                    step = _quantum_bruhat_step(up_perm, a, b)
                    if step:
                        new_perm_add = up_perm.swap(i, j)
                        # print(f"{new_perm_add=} {i=} {j=} {p=} {pos_list=}")
                        new_sign = sign if i < j else -sign
                        new_val = val
                        if step < 0:
                            new_val *= prod([q_var[index] for index in range(a + 1, b + 1)])
                        # print(f"{val=} {new_val=}")
                        perm_list.add((new_perm_add, new_sign, new_val, j))
                        total_list.add((new_perm_add, pp + 1, new_sign, new_val))
        up_perm_list = perm_list
    return total_list


def complete_sym_perms_op(orig_perm, p, k):
    """Downward Pieri moves for ``h_p(x_1..x_k)``: ``{perm: [(i, j), ...]}`` recording the chain of Bruhat
    descents (position ``i < k`` with an untouched position ``j``).
    """
    from schubmult.utils.perm_utils import has_bruhat_descent

    orig_perm = Permutation(orig_perm)
    total_dict = {orig_perm: []}
    up_perm_list = [(orig_perm, 1000000000)]
    for pp in range(p):
        perm_list = []
        new_total_dict = {}
        for up_perm, last in up_perm_list:
            pos_list = [j for j in range(len(orig_perm)) if up_perm[j] == orig_perm[j]]
            for i in range(k):
                for j in pos_list:
                    if has_bruhat_descent(up_perm, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        perm_list += [(new_perm_add, up_perm[j])]
                        new_total_dict[new_perm_add] = [(i + 1, j + 1)] + total_dict[up_perm]
        up_perm_list = perm_list
        total_dict = new_total_dict
    return total_dict


def complete_sym_perms(orig_perm, p, k):
    """Pieri moves for ``h_p(x_1..x_k)``: ``{perm: [(i, j), ...]}`` recording the chain of Bruhat ascents
    (position ``i < k`` may repeat; ``j`` untouched).
    """
    from schubmult.utils.perm_utils import has_bruhat_ascent

    orig_perm = Permutation(orig_perm)
    total_dict = {orig_perm: []}
    up_perm_list = [(orig_perm, 1000000000)]
    for pp in range(p):
        perm_list = []
        new_total_dict = {}
        for up_perm, last in up_perm_list:
            pos_list = [j for j in range(len(orig_perm) + 10) if up_perm[j] == orig_perm[j]]
            for i in range(k):
                for j in pos_list:
                    if has_bruhat_ascent(up_perm, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        perm_list += [(new_perm_add, up_perm[j])]
                        new_total_dict[new_perm_add] = total_dict[up_perm] + [(i + 1, j + 1)]
        up_perm_list = perm_list
        total_dict = new_total_dict
    return total_dict


def complete_sym_positional_perms(orig_perm, p, *k):
    """`complete_sym_perms` for an arbitrary set of positions ``k`` (1-indexed), with signs as in
    `elem_sym_positional_perms`; returns ``(perm, degree, sign)`` triples.
    """
    k = {i - 1 for i in k}
    orig_perm = Permutation(orig_perm)
    total_list = {(orig_perm, 0, 1)}
    up_perm_list = {(orig_perm, 1)}
    # print(f"{orig_perm=}")
    for pp in range(p):
        perm_list = set()
        for up_perm, sign in up_perm_list:
            # pos_list = [i for i in range(k) if up_perm[i] < last]
            rg = [q for q in range(len(up_perm) + max(k) + 1) if q not in k and up_perm[q] == orig_perm[q]]
            for j in rg:
                for i in k:
                    a, b = (i, j) if i < j else (j, i)
                    if has_bruhat_ascent(up_perm, a, b):
                        # print(f"bruhat ascent on {up_perm=} at {(a,b)=}")
                        new_perm_add = up_perm.swap(a, b)
                        # print(f"{up_perm.inv - orig_perm.inv=}")
                        # print(f"{new_perm_add.inv - orig_perm.inv=}")
                        new_sign = sign if i < j else -sign
                        perm_list.add((new_perm_add, new_sign))
                        total_list.add((new_perm_add, pp + 1, new_sign))
        up_perm_list = perm_list
    return total_list


def complete_sym_positional_perms_down(orig_perm, p, *k, hack_off=None):
    k = {i - 1 for i in k}
    orig_perm = Permutation(orig_perm)
    total_list = {(orig_perm, 0, 1)}
    up_perm_list = {(orig_perm, 1)}
    # print(f"{orig_perm=}")
    for pp in range(p):
        perm_list = set()
        for up_perm, sign in up_perm_list:
            # pos_list = [i for i in range(k) if up_perm[i] < last]
            rg = [q for q in range(len(up_perm) if hack_off is None else min(len(up_perm), hack_off)) if q not in k and up_perm[q] == orig_perm[q]]
            for j in rg:
                for i in k:
                    a, b = (i, j) if i < j else (j, i)
                    if has_bruhat_descent(up_perm, a, b):
                        # print(f"bruhat ascent on {up_perm=} at {(a,b)=}")
                        new_perm_add = up_perm.swap(a, b)
                        # print(f"{up_perm.inv - orig_perm.inv=}")
                        # print(f"{new_perm_add.inv - orig_perm.inv=}")
                        new_sign = sign if i < j else -sign
                        perm_list.add((new_perm_add, new_sign))
                        total_list.add((new_perm_add, pp + 1, new_sign))
        up_perm_list = perm_list
    return total_list


def elem_sym_perms_op(orig_perm, p, k):
    """Downward (Bruhat descent) version of `elem_sym_perms`."""
    total_list = [(orig_perm, 0)]
    up_perm_list = [(orig_perm, k)]
    for pp in range(p):
        perm_list = []
        for up_perm, last in up_perm_list:
            up_perm2 = [*up_perm]
            if len(up_perm2) < k + 1:
                up_perm2 += [i + 1 for i in range(len(up_perm2), k + 2)]
            pos_list = [i for i in range(k) if up_perm2[i] == orig_perm[i]]
            for j in range(last, len(up_perm2)):
                for i in pos_list:
                    if has_bruhat_descent(up_perm2, i, j):
                        new_perm_add = up_perm.swap(i, j)
                        perm_list += [(new_perm_add, j)]
                        total_list += [(new_perm_add, pp + 1)]
        up_perm_list = perm_list
    return total_list


def is_split_two(u, v, w):
    """For ``inv(w) - inv(u) == 2``: whether ``v^{-1} w`` is a product of two disjoint cycles; returns
    ``(True, cycles)`` or ``(False, [])``.
    """
    if w.inv - u.inv != 2:
        return False, []
    diff_perm = (~v) * w
    identity = [i + 1 for i in range(len(diff_perm))]
    cycles = []
    for i in range(len(identity)):
        if diff_perm[i] != identity[i]:
            cycle0 = set()
            cycle = {i + 1}
            last = i
            while len(cycle0) != len(cycle):
                cycle0 = cycle
                last = diff_perm[last] - 1
                cycle.add(last + 1)
            if len(cycle) > 1 and cycle not in cycles:
                cycles += [cycle]
            if len(cycles) > 2:
                break
    if len(cycles) == 2:
        return True, cycles
    return False, []


def is_coeff_irreducible(u, v, w):
    """Whether none of the fast paths / reductions applies to the LR triple ``(u, v, w)``."""
    return (
        not will_formula_work(u, v)
        and not will_formula_work(v, u)
        and not u.one_dominates(w)
        and not is_reducible(v)
        and w.inv - u.inv > 1
        and not is_split_two(u, v, w)[0]
        and len([i for i in v.code if i != 0]) > 1
    )


def is_hook(cd):
    """Whether the code ``cd`` is a hook shape: a run of 1's optionally followed by a single larger entry, then zeros."""
    started = False
    done = False
    found_zero_after = False
    for i in range(len(cd)):
        if (done or found_zero_after) and cd[i] != 0:
            return False
        if cd[i] == 1 and not started:
            started = True
        if cd[i] > 1:
            done = True
        if started and cd[i] == 0:
            found_zero_after = True
    if started or done:
        return True
    return False


def all_grassmannian_rc_graphs(n: int, max_inv: int):
    """All RC graphs for Grassmannian permutations generated from partitions."""
    from schubmult.combinatorics.rc_graph import RCGraph

    graph_set = set()
    for perm in grassmannian_perms_from_partitions(n, max_inv):
        graph_set.update(rc for rc in RCGraph.all_rc_graphs(perm, n))
    return sorted(graph_set, key=lambda rc: (rc.perm.inv, rc.length_vector, tuple(rc)))


def grassmannian_perms_from_partitions(n: int, max_inv: int) -> list[Permutation]:
    """Build Grassmannian permutations from partitions: pad to length n, reverse, then uncode."""
    perms = []
    seen = set()
    for part in partitions_with_sum_at_most(max_inv, n):
        padded = (*part, *([0] * (n - len(part))))
        weakly_increasing_code = tuple(reversed(padded))
        perm = uncode(list(weakly_increasing_code))
        if perm not in seen:
            assert perm.inv == 0 or perm.descents() == {n - 1}
            seen.add(perm)
            perms.append(perm)
    return perms


def partitions_with_sum_at_most(max_sum: int, max_parts: int) -> list[tuple[int, ...]]:
    """All partitions (weakly decreasing tuples) with at most max_parts parts and total <= max_sum."""

    def rec(remaining_sum: int, max_next: int, parts_left: int):
        yield ()
        if parts_left == 0:
            return
        for first in range(1, min(remaining_sum, max_next) + 1):
            for tail in rec(remaining_sum - first, first, parts_left - 1):
                yield (first, *tail)

    seen = set()
    for part in rec(max_sum, max_sum, max_parts):
        seen.add(part)
    return sorted(seen, key=lambda p: (sum(p), len(p), p), reverse=False)


def hw_elementary_tensors(c, bounds=None):
    """Enumerate all sequences (A_1, ..., A_n) with A_i subset of [a_i] and |A_i| = c[i-1],
    such that for every j the column sum d_j = #{i : j in A_i} is weakly decreasing in j.

    Parameters
    ----------
    c : sequence of nonnegative ints of length n
        A weak composition. Each c[i-1] must satisfy c[i-1] <= a_i.
    bounds : sequence of positive ints of length n, optional
        A weakly increasing sequence a_1 <= a_2 <= ... <= a_n of positive integers.
        Defaults to (1, 2, ..., n).

    Yields
    ------
    tuple of tuples
        One tuple (A_1, ..., A_n) per valid family; each A_i is a sorted tuple of
        ints in [1, a_i] of length c[i-1].
    """
    from itertools import combinations

    c = tuple(c)
    n = len(c)
    if bounds is None:
        bounds = tuple(range(1, n + 1))
    else:
        bounds = tuple(bounds)
        if len(bounds) != n:
            raise ValueError("bounds must have the same length as c")
        if any(bounds[i] <= 0 for i in range(n)):
            raise ValueError("bounds must be positive integers")
        if any(bounds[i] > bounds[i + 1] for i in range(n - 1)):
            raise ValueError("bounds must be weakly increasing")
    if any(c[i] > bounds[i] for i in range(n)):
        return

    m = bounds[-1] if n > 0 else 0  # maximum column index

    A = [None] * n
    d = [0] * (m + 2)  # 1-indexed; d[0] and d[m+1] sentinels

    def cap(j, i_done):
        # Max extra 1's column j can still receive from rows i_done+1..n.
        # Row i' (1-indexed) contributes to column j iff j <= bounds[i'-1].
        return sum(1 for ip in range(i_done, n) if j <= bounds[ip])

    def feasible(i_done):
        for j in range(1, m + 1):
            if d[j] + cap(j, i_done) < d[j + 1]:
                return False
        return True

    def recurse(i):
        if i == n:
            for j in range(1, m + 1):
                if d[j] < d[j + 1]:
                    return
            yield tuple(A)
            return
        for subset in combinations(range(1, bounds[i] + 1), c[i]):
            for j in subset:
                d[j] += 1
            A[i] = subset
            if feasible(i + 1):
                yield from recurse(i + 1)
            for j in subset:
                d[j] -= 1

    yield from recurse(0)


def fff(chain):
    """Number of forced marks (``1``) in a marked chain from `elem_sym_chains_groth`."""
    return len([c for c in chain[1] if c == 1])


def ppp(chain):
    """Number of forced unmarks (``-1``) in a marked chain from `elem_sym_chains_groth`."""
    return len([c for c in chain[1] if c == -1])


def groth_pieri_mul(perm_dict, p, kk, beta):
    """Grothendieck Pieri rule: multiply the Grothendieck expansion ``perm_dict`` by ``G`` of the
    Grassmannian permutation of ``e_p(x_1..x_kk)``. Sums over marked chains from
    `elem_sym_chains_groth` with weight ``beta^(length - p) * C(n, k)`` where the free marks are
    chosen binomially.
    """
    import math
    ret = {}
    p2 = uncode([0] * (kk - p) + [1] * p)
    for p1, coeff in perm_dict.items():
        spinach = elem_sym_chains_groth(p1, 25, kk)
        for chain in spinach:
            k = p2.inv - fff(chain)
            n = len(chain[0]) - 1 - fff(chain) - ppp(chain)
            if k > n or k < 0 or n < 0:
                continue
            # assert chain[0][-1].inv - chain[0][0].inv == len(chain[0]) - 1
            ret[chain[0][-1]] = ret.get(chain[0][-1], S.Zero) + coeff * (beta ** (len(chain[0]) - 1 - p2.inv)) * math.comb(n, k)
    return ret




if __name__ == "__main__":

    from sympy import Symbol

    from schubmult import Permutation
    from schubmult.abc import x
    from schubmult.symbolic import S, expand
    from schubmult.symbolic.common_polys import groth_dict_to_poly, groth_mul_full, grothendieck_poly, to_groth
    from schubmult.symbolic.poly.variables import ZeroGeneratingSet

    zz = ZeroGeneratingSet()

    p1 = uncode([0,3,1])
    beta = Symbol("\u03B2")
    pp = 3
    kk = 3
    p2 = uncode([0,2,0,1])
    val_res = grothendieck_poly(p1, x, zz, beta) * grothendieck_poly(p2, x, zz, beta)
    ret = groth_mul_full({p1: S.One}, p2, x, zz, beta)
    try_val = groth_dict_to_poly(ret, x, zz, beta)

    #try_val = groth_dict_to_poly(groth_pieri_mul({p1: S.One}, pp, kk), x, zz, S.NegativeOne)
    # spinach = elem_sym_chains_groth(p1, 25, 5)
    # for chain in spinach:
    #     k = p2.inv - fff(chain)
    #     n = len(chain[0]) - 1 - fff(chain) - ppp(chain)
    #     if k > n or k < 0 or n < 0:
    #         continue
    #     # assert chain[0][-1].inv - chain[0][0].inv == len(chain[0]) - 1
    #     try_val += (S.NegativeOne ** (len(chain[0]) - 1 - p2.inv)) * math.comb(n, k) * grothendieck_poly(chain[0][-1], x, zz, S.NegativeOne)
    resid = expand(val_res - try_val)
    assert resid == S.Zero, f"residual {resid} not zero but {to_groth(val_res - try_val, x, zz, S.NegativeOne)}"  # - {to_groth(try_val, x, zz, S.NegativeOne)}"
    for perm, coeff in ret.items():
        if coeff != 0:
            print(f"{coeff}  {perm}")
