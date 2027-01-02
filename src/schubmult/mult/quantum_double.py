"""Quantum double Schubert polynomial multiplication.

Implements ``schubmult_q_double``/``schubmult_q_double_fast``: the product of a
linear combination of quantum double Schubert polynomials ``S_u(x, var2)`` with
a single ``S_v(x, var3)``, returned as a coefficient dict ``{w: coeff}``
polynomial in ``var2``, ``var3``, and the quantum parameters ``q_1, q_2, ...``.
Uses the same ``theta``/v-path recursion as ``schubmult.mult.double``, with the
elementary-symmetric step generalized to the quantum moves of
``elem_sym_perms_q`` and the coefficient function to ``elem_sym_func_q``.

Also provides: ``mult_poly_q_double`` (multiply by an arbitrary polynomial),
``apply_peterson_woodward`` (parabolic quantum via the Peterson-Woodward
comparison theorem), ``q_posify``/``q_partial_posify_generic`` (manifestly
positive display of quantum structure constants), ``schubpoly_quantum``
(the quantum Schubert polynomial itself), ``nil_hecke`` (quantum nilHecke
action), and ``factor_out_q`` (split a polynomial by its ``q``-monomials).
"""

from functools import cache
from typing import TYPE_CHECKING

import numpy as np

import schubmult.mult.positivity as pos
from schubmult.combinatorics.permutation import Permutation, phi1, uncode
from schubmult.mult import _accel
from schubmult.symbolic import Add, Mul, Pow, S, expand, prod, sympify
from schubmult.symbolic.common_polys import _vars, call_zvars, elem_sym_func_q, elem_sym_poly_q, q_vector
from schubmult.symbolic.poly.variables import CustomGeneratingSet, GeneratingSet_base
from schubmult.utils.logging import get_logger
from schubmult.utils.perm_utils import (
    add_perm_dict,
    count_less_than,
    is_parabolic,
    omega,
)
from schubmult.utils.schub_lib import check_blocks, compute_vpathdicts, double_elem_sym_q, elem_sym_perms_q, elem_sym_perms_q_op, elem_sym_positional_perms_q, pull_out_var, reduce_q_coeff

if TYPE_CHECKING:
    from schubmult._typing import Alphabet

logger = get_logger(__name__)


# def E(p, k, varl=None, var_x=None):
#     return elem_sym_poly_q(p, k, var_x[1:], varl)


def single_variable(coeff_dict, varnum, var_y=None, q_var=_vars.q_var):
    """Multiply ``sum_u coeff_u S_u(x, var_y)`` by the single variable ``x_varnum`` (quantum equivariant Monk rule).

    The diagonal term contributes ``var_y[u(varnum)]``; the off-diagonal terms come from
    ``elem_sym_positional_perms_q``, each carrying its ``q``-monomial and sign.
    """
    ret = {}
    for u in coeff_dict:
        ret[u] = ret.get(u, S.Zero) + var_y[u[varnum - 1]] * coeff_dict[u]
        # else:
        #     ret[u] = ret.get(u, 0) + var_y[varnum] * coeff_dict[u]
        new_perms_k = elem_sym_positional_perms_q(u, 1, varnum, q_var=q_var)
        # new_perms_km1 = []
        # if varnum > 1:
        #     new_perms_km1 = elem_sym_perms_q(u, 1, varnum - 1, q_var)
        for perm, udiff, sign, mul_val in new_perms_k:
            if udiff == 1:
                ret[perm] = ret.get(perm, S.Zero) + coeff_dict[u] * mul_val * sign
        # for perm, udiff, mul_val in new_perms_km1:
        #     if udiff == 1:
        #         ret[perm] = ret.get(perm, 0) - coeff_dict[u] * mul_val
    return ret


def mult_poly_q_double(coeff_dict, poly, var_x=None, var_y=None, q_var=_vars.q_var):
    """Multiply ``sum_u coeff_u S_u(x, var_y)`` by an arbitrary polynomial ``poly`` in ``var_x``.

    Recurses over the ``Add``/``Mul``/``Pow`` structure of ``poly``, dispatching
    single-variable leaves to ``single_variable``; mirrors ``mult_poly_double``.
    """
    if not isinstance(var_x, GeneratingSet_base):
        var_x = CustomGeneratingSet(var_x)
    # logger.debug(f"{poly=} {list(var_x)=}")
    if var_x.index(poly) != -1:
        # logger.debug(f"yay {var_x.index(poly)=}")
        return single_variable(coeff_dict, var_x.index(poly), var_y, q_var)
    if isinstance(poly, Mul):
        ret = coeff_dict
        for a in poly.args:
            ret = mult_poly_q_double(ret, a, var_x, var_y, q_var)
        return ret
    if isinstance(poly, Pow) and var_x.involves(poly):
        base = poly.args[0]
        exponent = int(poly.args[1])
        ret = coeff_dict
        for i in range(int(exponent)):
            ret = mult_poly_q_double(ret, base, var_x, var_y, q_var)
        return ret
    if isinstance(poly, Add):
        ret = {}
        for a in poly.args:
            ret = add_perm_dict(ret, mult_poly_q_double(coeff_dict, a, var_x, var_y, q_var))
        return ret
    ret = {}
    for perm in coeff_dict:
        ret[perm] = poly * coeff_dict[perm]
    return ret


def mult_poly_q_double_alt(coeff_dict, poly, var_x=None, var_y=None, q_var=_vars.q_var):
    """Variant of ``mult_poly_q_double`` that folds each factor via ``schubmult_q_double_dict_fast``
    instead of ``single_variable``.
    """
    if not isinstance(var_x, GeneratingSet_base):
        var_x = CustomGeneratingSet(var_x)
    if var_x.index(poly) != -1:
        return single_variable(coeff_dict, var_x.index(poly), var_y)
    if isinstance(poly, Mul):
        ret = coeff_dict
        for a in poly.args:
            s_d = mult_poly_q_double_alt({Permutation([]): S.One}, a, var_x, var_y, q_var)
            ret = schubmult_q_double_dict_fast(ret, s_d, var_y, var_y, q_var)
        return ret
    if isinstance(poly, Pow) and var_x.involves(poly):
        base = poly.args[0]
        exponent = int(poly.args[1])
        ret = coeff_dict
        s_d = mult_poly_q_double_alt({Permutation([]): S.One}, base, var_x, var_y, q_var)
        for i in range(int(exponent)):
            ret = schubmult_q_double_dict_fast(ret, s_d, var_y, var_y, q_var)
        return ret
    if isinstance(poly, Add):
        ret = {}
        for a in poly.args:
            ret = add_perm_dict(ret, mult_poly_q_double_alt(coeff_dict, a, var_x, var_y, q_var))
        return ret
    ret = {}
    for perm in coeff_dict:
        ret[perm] = poly * coeff_dict[perm]
    return ret


def nil_hecke(perm_dict, v, n, var2=None, var3=None):
    """Quantum nilHecke action: like ``schubmult_q_double`` but using the descent-side
    ``elem_sym_perms_q_op`` moves (bounded by ``n``) with ``up`` and ``up2`` swapped in the
    coefficient function.
    """
    if n < len(v):
        raise ValueError(f"Nil-Hecke rank N={n} must be at least {len(v)} for permutation {v}")
    if v == Permutation([1, 2]):
        return perm_dict
    th = (~v).strict_theta()
    mu = uncode(th)
    vmu = v * mu

    ret_dict = {}
    while th[-1] == 0:
        th.pop()
    thL = len(th)
    vpathdicts = compute_vpathdicts(th, vmu)
    for u, val in perm_dict.items():
        vpathsums = {u: {Permutation([1, 2]): val}}
        for index in range(thL):
            mx_th = 0
            for vp in vpathdicts[index]:
                for v2, vdiff, s in vpathdicts[index][vp]:
                    mx_th = max(mx_th, th[index] - vdiff)
            newpathsums = {}
            for up in vpathsums:
                newperms = elem_sym_perms_q_op(up, mx_th, th[index], n)
                for up2, udiff, mul_val in newperms:
                    if up2 not in newpathsums:
                        newpathsums[up2] = {}
                    for v in vpathdicts[index]:
                        sumval = vpathsums[up].get(v, 0) * mul_val
                        if sumval == 0:
                            continue
                        for v2, vdiff, s in vpathdicts[index][v]:
                            newpathsums[up2][v2] = newpathsums[up2].get(
                                v2,
                                0,
                            ) + s * sumval * elem_sym_func_q(
                                th[index],
                                index + 1,
                                up2,
                                up,
                                v,
                                v2,
                                udiff,
                                vdiff,
                                var2,
                                var3,
                            )
            vpathsums = newpathsums
        toget = vmu
        ret_dict = add_perm_dict({ep: vpathsums[ep].get(toget, 0) for ep in vpathsums}, ret_dict)
    return ret_dict


@cache
def schubmult_q_double_pair(perm1, perm2, var2=None, var3=None, q_var=None):
    """``schubmult_q_double_fast`` specialized to a single ``perm1`` with coefficient 1, cached."""
    if q_var is None:
        q_var = _vars.q_var
    return schubmult_q_double_fast({perm1: 1}, perm2, var2, var3, q_var)


@cache
def schubmult_q_double_pair_generic(perm1, perm2):
    """``schubmult_q_double_pair`` with the fixed generic alphabets ``_vars.var_g1``/``_vars.var_g2``/``_vars.q_var``."""
    return schubmult_q_double_fast({perm1: 1}, perm2, _vars.var_g1, _vars.var_g2, _vars.q_var)


@cache
def schubmult_q_generic_partial_posify(u2, v2):
    """Manifestly positive (where possible) expansion of ``S_{u2} * S_{v2}`` over the generic alphabets,
    applying ``q_partial_posify_generic`` to each coefficient.
    """
    # logger.debug("Line number")
    return {w2: q_partial_posify_generic(val, u2, v2, w2) for w2, val in schubmult_q_double_pair_generic(u2, v2).items()}


def _q_one_domination_peel(u, v, w, qv, var2, var3, q_var, msg):
    """Peel one y-variable at fixed positive degree; None means the theorem does not apply."""
    a, b = (~u)[0], (~w)[0]  # one-based positions of 1
    # qv[i-1] = d_i; d_0 and trailing omitted coordinates are zero.
    if a > b or any(qv[max(0, a - 2) : b]) or not u.one_dominates(w):
        return None
    for i in range(b - 1, a - 1, -1):
        if v[i - 1] < v[i]:
            return S.Zero
        v = v.swap(i - 1, i)

    u_small, w_small = phi1(u), phi1(w)
    degree = qv[: a - 1] + qv[a:]
    monomial = prod(q_var[i] ** d for i, d in enumerate(degree, 1) if d)
    result = S.Zero
    for indices, v_small in pull_out_var(a, v):
        shifted_y = tuple(var2[1 : max(len(u_small) + len(v_small), len(w_small)) + 2])
        raw = schubmult_q_double_pair(u_small, v_small, shifted_y, var3, q_var).get(w_small, S.Zero)
        coeff = factor_out_q(raw, q_var).get(monomial, S.Zero)
        if coeff != 0:
            weight = prod(var2[1] - var3[j] for j in indices)
            result += weight * _q_posify_degree(u_small, v_small, w_small, coeff, degree, shifted_y, var3, q_var, msg)
    return result


def _q_posify_degree(u, v, w, coeff, qv, var2, var3, q_var, msg):
    """Posify just [q^qv] c^w_{u,v}; the caller keeps the original q-monomial."""
    if sympify(coeff).is_Integer or (~v).code == (~v).medium_theta():
        return coeff
    while any(qv):
        peeled = _q_one_domination_peel(u, v, w, qv, var2, var3, q_var, msg)
        if peeled is not None:
            return peeled
        u, v, w, qv, changed = reduce_q_coeff(u, v, w, qv)
        if not changed:
            return pos.compute_positive_rep(coeff, var2, var3, msg)
    return pos.posify(coeff, u, v, w, var2, var3, msg)


def _posify_alphabets(var2, var3, q_var):
    # Explicit alphabets also serve as cache keys in the smaller products.
    if isinstance(var2, list):
        var2 = tuple(var2)
    if isinstance(var3, list):
        var3 = tuple(var3)
    if not isinstance(q_var, GeneratingSet_base):
        q_var = CustomGeneratingSet(q_var)
    return var2, var3, q_var


def q_posify_monomial(u, v, w, monomial, coeff, var2, var3, q_var, msg):
    """Manifestly positive form of ``coeff``, the coefficient of the ``q``-monomial ``monomial`` in ``c^w_{u,v}``.

    The per-degree step of ``q_posify``, checked against ``coeff``. Also used as the ``coeff_map``
    of ``apply_peterson_woodward``, whose output is no longer indexed by the full-flag ``w``.
    """
    expanded = expand(coeff)
    if expanded.is_Integer:
        return int(expanded)
    var2, var3, q_var = _posify_alphabets(var2, var3, q_var)
    result = _q_posify_degree(u, v, w, coeff, q_vector(monomial, q_var), var2, var3, q_var, msg)
    if expand(coeff - result) != 0:
        raise ValueError(f"Quantum positivity reconstruction failed for {u=}, {v=}, {w=}, q-monomial {monomial}")
    return result


def q_posify(u, v, w, val, var2, var3, q_var, msg):
    """Manifestly positive representation of the quantum double structure constant ``c^w_{u,v}``.

    Split by q-monomial, keeping integers and medium-theta coefficients as-is. At positive
    degree, recursively peel by quantum 1-domination when its strip has degree zero; otherwise
    try a Huang--Li step and retest. Delegate degree zero to classical ``posify`` and use the
    LP only if neither quantum reduction applies. Check each piece's reconstruction.

    ``w`` must index the full-flag product: for parabolic output, posify before projecting via
    the ``coeff_map`` of ``apply_peterson_woodward``.
    """
    expanded = expand(val)
    if expanded.is_Integer:
        return int(expanded)
    var2, var3, q_var = _posify_alphabets(var2, var3, q_var)
    result = S.Zero
    for monomial, coeff in factor_out_q(val, q_var).items():
        result += monomial * q_posify_monomial(u, v, w, monomial, coeff, var2, var3, q_var, msg)
    return result


def q_partial_posify_generic(val, u, v, w):
    """Like ``q_posify`` over the generic alphabets, but only attempts positivity when ``v`` contains
    a ``1432`` or ``312`` pattern (otherwise the raw value is already manifestly positive), and
    leaves non-reducible ``q``-pieces unchanged rather than running the LP.
    """
    if not v.has_pattern([1, 4, 3, 2]) and not v.has_pattern([3, 1, 2]):
        return val
    try:
        val2 = int(expand(val))
    except Exception:
        val2 = 0
        # logger.debug(f"{val=}")
        q_dict = factor_out_q(val)
        # logger.debug(f"{q_dict=}")
        for q_part in q_dict:
            try:
                val2 += q_part * int(q_dict[q_part])
            except Exception:
                try:
                    if (~v).code == (~v).medium_theta():
                        val2 += q_part * q_dict[q_part]
                    else:
                        q_part2 = q_part
                        qv = q_vector(q_part)
                        u2, v2, w2 = u, v, w
                        u2, v2, w2, qv, did_one = reduce_q_coeff(u2, v2, w2, qv)
                        while did_one:
                            u2, v2, w2, qv, did_one = reduce_q_coeff(u2, v2, w2, qv)
                        q_part2 = np.prod(
                            [_vars.q_var[i + 1] ** qv[i] for i in range(len(qv))],
                        )
                        if q_part2 == 1:
                            # reduced to classical coefficient
                            # logger.debug(f"{u=} {v=} {w=} {u2=} {v2=} {w2=} {q_part=} {q_dict[q_part]=}")
                            val2 += q_part * pos.posify_generic_partial(
                                q_dict[q_part],
                                u2,
                                v2,
                                w2,
                            )
                        else:
                            val2 += q_part * q_dict[q_part]
                except Exception as e:
                    logger.debug(f"Exception: {e}")

                    # import traceback

                    # traceback.print_exc()
        if expand(val - val2) != 0:
            raise Exception
    return val2


def apply_peterson_woodward(coeff_dict, parabolic_index, q_var=_vars.q_var, n=None, coeff_map=None):
    """Project a full-flag quantum product onto the parabolic quantum cohomology for ``parabolic_index``.

    Implements the Peterson-Woodward comparison: for each ``q``-monomial of each coefficient,
    checks the ``omega``/``check_blocks`` compatibility conditions on the exponent vector,
    multiplies the indexing permutation by the appropriate parabolic longest elements, keeps
    only the ``parabolic``-minimal results, and reindexes the surviving ``q`` variables.

    Args:
        coeff_dict: Full-flag quantum coefficient dict ``{Permutation: coeff}``.
        parabolic_index: Sorted list of 1-indexed positions generating the parabolic subgroup.
        q_var: Quantum parameter generating set for both the input and the projected output.
        n: Ambient flag size ``S_n``; results indexed by longer permutations are dropped. Defaults to
            ``parabolic_index[-1] + 1``, which undercounts when the last block has size 1 (it
            contributes no reflection), so callers that know the block sizes should pass their sum.
        coeff_map: Optional ``(w_1, q_part, coeff) -> coeff`` applied to each surviving full-flag
            piece ``q_part * coeff`` of ``coeff_dict[w_1]`` before it is reindexed. Use it for anything
            that needs the full-flag index, such as ``q_posify_monomial``.

    Returns:
        dict: Parabolic quantum coefficient dict ``{Permutation: coeff}``.
    """
    max_len = parabolic_index[-1] + 1 if n is None else n
    w_P = Permutation.longest_element(*parabolic_index)
    w_P_prime = Permutation([1, 2])
    coeff_dict_update = {}
    for w_1 in coeff_dict.keys():
        val = coeff_dict[w_1]
        q_dict = factor_out_q(val, q_var)
        for q_part in q_dict:
            qv = q_vector(q_part, q_var)
            if not parabolic_index and len(qv) >= max_len:
                continue  # Fl_n has only q_1, ..., q_{n-1}.
            w = w_1
            good = True
            parabolic_index2 = []
            for i in range(len(parabolic_index)):
                if omega(parabolic_index[i], qv) == 0:
                    parabolic_index2 += [parabolic_index[i]]
                elif omega(parabolic_index[i], qv) != -1:
                    good = False
                    break
            if not good:
                continue
            w_P_prime = Permutation.longest_element(*parabolic_index2)
            if not check_blocks(qv, parabolic_index):
                continue
            w = (w * w_P_prime) * w_P
            if not is_parabolic(w, parabolic_index):
                continue

            if len(w) > max_len and w != Permutation([]):
                continue
            new_q_part = np.prod(
                [q_var[index + 1 - count_less_than(parabolic_index, index + 1)] ** qv[index] for index in range(len(qv)) if index + 1 not in parabolic_index],
            )
            try:
                new_q_part = int(new_q_part)
            except Exception:
                pass
            q_val_part = q_dict[q_part]
            if coeff_map is not None:
                q_val_part = coeff_map(w_1, q_part, q_val_part)
            coeff_dict_update[w] = coeff_dict_update.get(w, 0) + new_q_part * q_val_part
    return coeff_dict_update


def elem_sym_func_q_q(k, i, u1, u2, v1, v2, udiff, vdiff, varl1, varl2, q_var=_vars.q_var):
    """Fully-quantum coefficient function for the v-path recursion (used by ``schubpoly_quantum``):
    the quantum elementary symmetric polynomial ``elem_sym_poly_q`` in the fixed-window ``y``
    variables and the ``call_zvars`` ``z`` variables.
    """
    newk = k - udiff
    if newk < vdiff:
        return 0
    if newk == vdiff:
        return 1
    yvars = []
    # mlen = max(len(u1), len(u2))
    # u1 = [*u1] + [a + 1 for a in range(len(u1), mlen)]
    # u2 = [*u2] + [a + 1 for a in range(len(u2), mlen)]
    for j in range(k):
        if u1[j] == u2[j]:
            yvars += [varl1[u2[j]]]
    # for j in range(len(u1), min(k, len(u2))):
    #     if u2[j] == j + 1:
    #         yvars += [varl1[u2[j]]]
    # for j in range(len(u2), k):
    #     yvars += [varl1[j + 1]]
    zvars = [varl2[a] for a in call_zvars(v1, v2, k, i)]
    return elem_sym_poly_q(newk - vdiff, newk, yvars, zvars, q_var)


def schubpoly_quantum(v, var_x=None, var_y=None, q_var=_vars.q_var, coeff=1):
    """The quantum double Schubert polynomial ``S_v(var_x, var_y)`` itself, as a symbolic expression.

    Runs the v-path recursion starting from the identity with ``elem_sym_func_q_q`` and reads off
    the coefficient of the identity permutation.
    """
    th = (~v).strict_theta()
    mu = uncode(th)
    vmu = v * mu
    if len(th) == 0:
        return coeff
    while len(th) > 0 and th[-1] == 0:
        th.pop()
    vpathdicts = compute_vpathdicts(th, vmu)
    vpathsums = {Permutation([1, 2]): {Permutation([1, 2]): coeff}}
    inv_mu = mu.inv
    inv_vmu = vmu.inv
    inv_u = 0
    ret_dict = {}
    for index in range(len(th)):
        mx_th = 0
        for vp in vpathdicts[index]:
            for v2, vdiff, s in vpathdicts[index][vp]:
                mx_th = max(mx_th, th[index] - vdiff)
        newpathsums = {}
        for up in vpathsums:
            inv_up = up.inv
            newperms = elem_sym_perms_q(
                up,
                min(mx_th, (inv_mu - (inv_up - inv_u)) - inv_vmu),
                th[index],
                q_var,
            )
            for up2, udiff, mul_val in newperms:
                if up2 not in newpathsums:
                    newpathsums[up2] = {}
                for v in vpathdicts[index]:
                    sumval = vpathsums[up].get(v, 0) * mul_val
                    if sumval == 0:
                        continue
                    for v2, vdiff, s in vpathdicts[index][v]:
                        newpathsums[up2][v2] = newpathsums[up2].get(
                            v2,
                            0,
                        ) + s * sumval * elem_sym_func_q_q(
                            th[index],
                            index + 1,
                            up,
                            up2,
                            v,
                            v2,
                            udiff,
                            vdiff,
                            var_x,
                            var_y,
                            q_var,
                        )
        vpathsums = newpathsums
    toget = vmu
    ret_dict = add_perm_dict({ep: vpathsums[ep].get(toget, 0) for ep in vpathsums}, ret_dict)
    return ret_dict[Permutation([1, 2])]


def schubmult_q_double(perm_dict, v, var2=None, var3=None, q_var=_vars.q_var):
    """Multiply ``sum_u coeff_u S_u(x, var2)`` by the quantum double Schubert polynomial ``S_v(x, var3)``.

    Reference (non-"fast") implementation: uses ``strict_theta`` and processes every layer
    individually. Results agree with ``schubmult_q_double_fast``.

    Args:
        perm_dict: Mapping ``{Permutation: coeff}``.
        v: Permutation (or array-form list) to multiply by.
        var2: Secondary alphabet attached to ``perm_dict``'s permutations (default ``y``).
        var3: Secondary alphabet attached to ``v`` (default ``z``).
        q_var: Quantum parameter generating set.

    Returns:
        dict: Coefficient dict ``{Permutation: coeff}``.
    """
    var2 = _vars.var2 if var2 is None else var2
    var3 = _vars.var3 if var3 is None else var3
    v = Permutation(v)
    if v == Permutation([1, 2]):
        return perm_dict
    th = (~v).strict_theta()
    mu = uncode(th)
    vmu = v * mu
    inv_vmu = vmu.inv
    inv_mu = mu.inv
    ret_dict = {}
    if len(th) == 0:
        return perm_dict
    while th[-1] == 0:
        th.pop()
    thL = len(th)
    vpathdicts = compute_vpathdicts(th, vmu)
    for u, val in perm_dict.items():
        inv_u = u.inv
        vpathsums = {u: {Permutation([1, 2]): val}}
        for index in range(thL):
            mx_th = 0
            for vp in vpathdicts[index]:
                for v2, vdiff, s in vpathdicts[index][vp]:
                    mx_th = max(mx_th, th[index] - vdiff)
            newpathsums = {}
            for up in vpathsums:
                inv_up = up.inv
                newperms = elem_sym_perms_q(
                    up,
                    min(mx_th, (inv_mu - (inv_up - inv_u)) - inv_vmu),
                    th[index],
                    q_var,
                )
                for up2, udiff, mul_val in newperms:
                    if up2 not in newpathsums:
                        newpathsums[up2] = {}
                    for v in vpathdicts[index]:
                        sumval = vpathsums[up].get(v, 0) * mul_val
                        if sumval == 0:
                            continue
                        for v2, vdiff, s in vpathdicts[index][v]:
                            newpathsums[up2][v2] = newpathsums[up2].get(
                                v2,
                                0,
                            ) + s * sumval * elem_sym_func_q(
                                th[index],
                                index + 1,
                                up,
                                up2,
                                v,
                                v2,
                                udiff,
                                vdiff,
                                var2,
                                var3,
                            )
            vpathsums = newpathsums
        toget = vmu
        ret_dict = add_perm_dict({ep: vpathsums[ep].get(toget, 0) for ep in vpathsums}, ret_dict)
    return ret_dict


def schubmult_q_double_dict_fast(perm_dict1, perm_dict2, var2=None, var3=None, q_var=_vars.q_var):
    """Multiply two coefficient dicts of quantum double Schubert polynomials together.

    Sums ``schubmult_q_double_fast(perm_dict1, v, ...)`` scaled by ``coeff2_v`` over ``v`` in ``perm_dict2``.
    """
    ret = {}
    for k, v in perm_dict2.items():
        ret = add_perm_dict(ret, {k2: v2 * v for k2, v2 in schubmult_q_double_fast(perm_dict1, k, var2, var3, q_var).items()})
    return ret


def schubmult_q_double_fast(perm_dict, v, var2=None, var3=None, q_var=_vars.q_var, probabilistic=False):
    """Multiply ``sum_u coeff_u S_u(x, var2)`` by the quantum double Schubert polynomial ``S_v(x, var3)``.

    Dispatches to the compiled ``schubmult_cpp`` kernel when available,
    falling back to ``_schubmult_q_double_fast_python`` (the
    ``medium_theta``-based recursion with merged equal-length layers) otherwise.

    Args:
        perm_dict: Mapping ``{Permutation: coeff}``.
        v: Permutation (or array-form list) to multiply by.
        var2: Secondary alphabet attached to ``perm_dict``'s permutations (default ``y``).
        var3: Secondary alphabet attached to ``v`` (default ``z``).
        q_var: Quantum parameter generating set.
        probabilistic: Drop intermediate states (and output terms) whose coefficient
            vanishes at two random points of a prime field -- zero as a polynomial up to a
            probability of error around ``1e-26`` (see :mod:`schubmult.mult._shadow`), as for
            :func:`schubmult.mult.double.schubmult_double`.

    Returns:
        dict: Coefficient dict ``{Permutation: coeff}``.
    """
    var2 = _vars.var2 if var2 is None else var2
    var3 = _vars.var3 if var3 is None else var3
    if _accel.available:
        ret = _accel.schubmult_q_double_fast(perm_dict, v, var2, var3, q_var, probabilistic)
        if ret is not None:
            return ret
    return _schubmult_q_double_fast_python(perm_dict, v, var2, var3, q_var, probabilistic)


def _schubmult_q_double_fast_python(perm_dict, v, var2=None, var3=None, q_var=_vars.q_var, probabilistic=False):
    """Pure-Python implementation of ``schubmult_q_double_fast``; see there for the contract."""
    v = Permutation(v)
    if v == Permutation([1, 2]):
        return perm_dict
    th = (~v).medium_theta()
    if len(th) == 0:
        return perm_dict
    while th[-1] == 0:
        th.pop()
    mu = uncode(th)
    vmu = v * mu
    inv_vmu = vmu.inv
    inv_mu = mu.inv
    ret_dict = {}

    shadow = None
    if probabilistic:
        from schubmult.mult._shadow import ShadowEvaluator

        shadow = ShadowEvaluator()

    def prune(pathsums):
        # the evaluator is memoized by node and the partial sums share their subtrees, so this is
        # linear in the work already done to build them
        if shadow is None:
            return pathsums
        return {up: {v2: s for v2, s in d.items() if s != 0 and any(shadow(sympify(s)))} for up, d in pathsums.items()}

    thL = len(th)
    vpathdicts = compute_vpathdicts(th, vmu)
    for u, val in perm_dict.items():
        if shadow is not None and not any(shadow(sympify(val))):
            continue
        inv_u = u.inv
        vpathsums = {u: {Permutation([]): val}}
        for index in range(thL):
            if index > 0 and th[index - 1] == th[index]:
                continue
            mx_th = 0
            for vp in vpathdicts[index]:
                for v2, vdiff, s in vpathdicts[index][vp]:
                    mx_th = max(mx_th, th[index] - vdiff)
            if index < len(th) - 1 and th[index] == th[index + 1]:
                mx_th1 = 0
                for vp in vpathdicts[index + 1]:
                    for v2, vdiff, s in vpathdicts[index + 1][vp]:
                        mx_th1 = max(mx_th1, th[index + 1] - vdiff)
                newpathsums = {}
                for up in vpathsums:
                    newpathsums0 = {}
                    inv_up = up.inv
                    newperms = double_elem_sym_q(up, mx_th, mx_th1, th[index], q_var)
                    for v in vpathdicts[index]:
                        sumval = vpathsums[up].get(v, 0)
                        if sumval == 0:
                            continue
                        for v2, vdiff2, s2 in vpathdicts[index][v]:
                            for up1, udiff1, mul_val1 in newperms:
                                esim1 = (
                                    elem_sym_func_q(
                                        th[index],
                                        index + 1,
                                        up,
                                        up1,
                                        v,
                                        v2,
                                        udiff1,
                                        vdiff2,
                                        var2,
                                        var3,
                                    )
                                    * mul_val1
                                    * s2
                                )
                                mulfac = sumval * esim1
                                if (up1, udiff1, mul_val1) not in newpathsums0:
                                    newpathsums0[(up1, udiff1, mul_val1)] = {}
                                # newpathsums0[(up1, udiff1, mul_val1
                                newpathsums0[(up1, udiff1, mul_val1)][v2] = newpathsums0[(up1, udiff1, mul_val1)].get(v2, 0) + mulfac

                    for up1, udiff1, mul_val1 in newpathsums0:
                        for v in vpathdicts[index + 1]:
                            sumval = newpathsums0[(up1, udiff1, mul_val1)].get(v, 0)
                            if sumval == 0:
                                continue
                            for v2, vdiff2, s2 in vpathdicts[index + 1][v]:
                                for up2, udiff2, mul_val2 in newperms[(up1, udiff1, mul_val1)]:
                                    esim1 = (
                                        elem_sym_func_q(
                                            th[index + 1],
                                            index + 2,
                                            up1,
                                            up2,
                                            v,
                                            v2,
                                            udiff2,
                                            vdiff2,
                                            var2,
                                            var3,
                                        )
                                        * mul_val2
                                        * s2
                                    )
                                    mulfac = sumval * esim1
                                    if up2 not in newpathsums:
                                        newpathsums[up2] = {}
                                    newpathsums[up2][v2] = newpathsums[up2].get(v2, 0) + mulfac
            else:
                newpathsums = {}
                for up in vpathsums:
                    inv_up = up.inv
                    newperms = elem_sym_perms_q(
                        up,
                        min(mx_th, (inv_mu - (inv_up - inv_u)) - inv_vmu),
                        th[index],
                        q_var,
                    )
                    for up2, udiff, mul_val in newperms:
                        if up2 not in newpathsums:
                            newpathsums[up2] = {}
                        for v in vpathdicts[index]:
                            sumval = vpathsums[up].get(v, 0) * mul_val
                            if sumval == 0:
                                continue
                            for v2, vdiff, s in vpathdicts[index][v]:
                                newpathsums[up2][v2] = newpathsums[up2].get(
                                    v2,
                                    0,
                                ) + s * sumval * elem_sym_func_q(
                                    th[index],
                                    index + 1,
                                    up,
                                    up2,
                                    v,
                                    v2,
                                    udiff,
                                    vdiff,
                                    var2,
                                    var3,
                                )
            vpathsums = prune(newpathsums)
        toget = vmu
        ret_dict = add_perm_dict({ep: vpathsums[ep].get(toget, 0) for ep in vpathsums}, ret_dict)
    if shadow is not None:
        ret_dict = {ep: c for ep, c in ret_dict.items() if c != 0 and any(shadow(sympify(c)))}
    return ret_dict


def sum_q_dict(q_dict1, q_dict2):
    """Add two ``{q_monomial: coeff}`` dicts."""
    ret = {**q_dict1}
    for key in q_dict2:
        ret[key] = ret.get(key, 0) + q_dict2[key]
    return ret


def mul_q_dict(q_dict1, q_dict2):
    """Multiply two ``{q_monomial: coeff}`` dicts (convolution over monomials)."""
    ret = {}
    for key1 in q_dict1:
        for key2 in q_dict2:
            key3 = key1 * key2
            ret[key3] = ret.get(key3, 0) + q_dict1[key1] * q_dict2[key2]
    return ret


def factor_out_q(poly, q_var: "Alphabet" = _vars.q_var):
    """Split ``poly`` by its ``q``-monomials: return ``{q_monomial: coefficient}`` with coefficients
    free of ``q_var`` variables. Recurses over the ``Add``/``Mul``/``Pow`` structure; a polynomial
    with no ``q`` variables maps to ``{1: poly}``.
    """
    ret = {}
    # if str(poly).find("q") == -1:
    #     ret[1] = poly
    #     return ret
    if not isinstance(q_var, GeneratingSet_base):
        q_var = CustomGeneratingSet(q_var)
    # logger.debug(f"{poly=}")
    found_one = False
    for s in sympify(poly).free_symbols:
        if q_var.index(s) != -1:
            found_one = True
            # logger.debug("frobble bagel")

    if not found_one:
        ret[1] = poly
        return ret
    if q_var.index(poly) != -1:
        # logger.debug("it might be poke")
        # logger.debug(f"{poly=}")
        ret[poly] = 1
        return ret
    if isinstance(poly, Add):
        ag = poly.args
        ret = factor_out_q(ag[0], q_var)
        for i in range(1, len(ag)):
            ret = sum_q_dict(ret, factor_out_q(ag[i], q_var))
        return ret
    if isinstance(poly, Mul):
        ag = poly.args
        ret = factor_out_q(ag[0], q_var)
        for i in range(1, len(ag)):
            ret = mul_q_dict(ret, factor_out_q(ag[i], q_var))
        return ret
    if isinstance(poly, Pow):
        base = poly.args[0]
        if q_var.index(base) != -1:
            ret[poly] = 1
            return ret
        exponent = int(poly.args[1])

        ret = factor_out_q(base, q_var)
        ret0 = dict(ret)
        for _ in range(exponent - 1):
            ret = mul_q_dict(ret, ret0)
        return ret
    raise ValueError
