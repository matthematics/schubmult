"""``schubmult_q_double`` console script: products of quantum double Schubert polynomials.

Proved type A multiplication rule; see `schubmult.mult.quantum_double`.

Example:
    schubmult_q_double 3 1 2 - 2 1 3 --display-positive
    schubmult_q_double 2 1 - 2 1 --parabolic 1 1
"""

import sys
from functools import cached_property

from schubmult.symbolic import expand, simplify, sympify
from schubmult.utils.argparse import parabolic_blocks, schub_argparse

from schubmult.combinatorics.permutation import Permutation, permtrim, uncode
from schubmult.mult.quantum_double import (
    apply_peterson_woodward,
    nil_hecke,
    q_posify,
    q_posify_monomial,
    schubmult_q_double,
    schubmult_q_double_fast,
)
from schubmult.symbolic.functions import efficient_subs
from schubmult.symbolic.poly.variables import GeneratingSet
from schubmult.utils.perm_utils import add_perm_dict


class _gvars:
    @cached_property
    def n(self):
        return 100

    # @cached_property
    # def fvar(self):
    #     return 100

    @cached_property
    def var1(self):
        return GeneratingSet("x")

    @cached_property
    def var2(self):
        return GeneratingSet("y")

    @cached_property
    def var3(self):
        return GeneratingSet("z")

    @cached_property
    def var_r(self):
        return GeneratingSet("r")

    @cached_property
    def var_g1(self):
        return GeneratingSet("y")

    @cached_property
    def var_g2(self):
        return GeneratingSet("z")

    @cached_property
    def q_var(self):
        return GeneratingSet("q")


_vars = _gvars()

q_var = _vars.q_var

zero = 0

subs_dict2 = {}
for i in range(1, 100):
    sm = _vars.var2[1]
    for j in range(1, i):
        sm += _vars.var_r[j]
    subs_dict2[_vars.var2[i]] = sm


def _display_full(coeff_dict, args, formatter, var2=_vars.var2, var3=_vars.var3):  # noqa: ARG001
    ascode = args.ascode
    Permutation.print_as_code = ascode
    coeff_perms = list(coeff_dict.keys())
    coeff_perms.sort(key=lambda x: (x.inv, *x))

    raw_result_dict = {}

    for perm in coeff_perms:
        val = coeff_dict[perm]
        if val != 0:
            raw_result_dict[perm] = val
            if formatter:
                print(f"{str(perm)!s}  {formatter(val)}")
    return raw_result_dict


def sv_posify(val):
    # this has just y's, we want to rearrange
    # can we do this without an optimization
    val = sympify(simplify(efficient_subs(val, subs_dict2)))
    bingle_dict = {}
    for i in range(1, len(_vars.var_r) - 1):
        bingle_dict[_vars.var_r[i]] = _vars.var2[i + 1] - _vars.var2[i]  # sympy.Add(*[_vars.var2[i+1], - _vars.var2[i]],evaluate=False)
        # oh bay does that bar bangled banber bet bave space buckets of cheese
    # val = sympy.simplify(val)
    # return efficient_subs(val, bingle_dict)
    return val.xreplace(bingle_dict)


def main(argv=None):
    """Entry point for the ``schubmult_q_double`` console script.

    Parses permutations (or, with ``--code``, Lehmer codes) from ``argv``, multiplies
    their quantum double Schubert polynomials via
    `schubmult.mult.quantum_double.schubmult_q_double_fast` (or the unoptimized
    `schubmult.mult.quantum_double.schubmult_q_double` with ``--basic-pieri``), and
    prints the resulting coefficient dictionary ``{Permutation: coefficient}`` in the
    ``y``/``z`` coefficient variables and quantum parameters ``q_i``. With
    ``--parabolic``, the result is projected via the Peterson-Woodward theorem
    (`apply_peterson_woodward`) into ``S_n`` for ``n`` the sum of the block sizes. With
    ``--display-positive``, coefficients are rewritten positively via
    `schubmult.mult.quantum_double.q_posify`; multi-factor products are posified at each
    multiplication step. With ``--parabolic``, two-factor pieces are posified as full-flag
    coefficients before projection (`schubmult.mult.quantum_double.q_posify_monomial`).
    ``--nil-hecke N`` substitutes
    up to ``N`` Fomin-Gelfand-Postnikov commuting difference operators
    (`schubmult.mult.quantum_double.nil_hecke`) instead of multiplying permutations.
    Returns the raw result dict when the caller passes a ``None`` formatter (e.g. from
    tests); otherwise prints and returns ``None``.
    """
    if argv is None:
        argv = sys.argv
    var2 = _vars.var2
    var3 = _vars.var3
    try:
        sys.setrecursionlimit(1000000)

        args, formatter = schub_argparse(
            "schubmult_q_double",
            "Compute coefficients of products of quantum double Schubert polynomials in the same or different sets of coefficient variables",
            yz=True,
            quantum=True,
            argv=argv[1:],
        )
        subs_dict2 = {}
        for i in range(1, 100):
            sm = var2[1]
            for j in range(1, i):
                sm += _vars.var_r[j]
            subs_dict2[var2[i]] = sm


        perms = args.perms

        ascode = args.ascode
        msg = args.msg
        display_positive = args.display_positive
        pr = args.pr
        slow = args.slow
        nil_N = 0
        nilhecke = False
        nilhecke_apply = False
        same = args.same
        if same:
            var3 = var2

        if args.nilhecke is not None:
            nilhecke = True
            nil_N = args.nilhecke
        if args.nilhecke_apply is not None:
            nil_N = args.nilhecke_apply
            nilhecke_apply = True

        if ascode:
            for i in range(len(perms)):
                perms[i] = uncode(perms[i])
        else:
            for i in range(len(perms)):
                if len(perms[i]) < 2 and (len(perms[i]) == 0 or perms[i][0] == 1):
                    perms[i] = Permutation([1, 2])
                perms[i] = permtrim(perms[i])

        # q_posify reconstructs two-factor coefficients, so longer products need stepwise posification.
        q_display_positive = display_positive and not same and not nilhecke and not nilhecke_apply
        iterative_q_posified = q_display_positive and len(perms) > 2

        if nilhecke:
            coeff_dict = nil_hecke({Permutation([1, 2]): 1}, perms[0], nil_N, var2, var3)
        elif nilhecke_apply:
            coeff_dict0 = nil_hecke({Permutation([1, 2]): 1}, perms[0], nil_N, var2, var2)
            from schubmult.rings.schubert.double_schubert_ring import DSx
            from schubmult.rings.schubert.nil_hecke import NilHeckeRing

            operator = NilHeckeRing(var2).from_dict(coeff_dict0)
            coeff_dict = dict(operator.apply(DSx(perms[1], genset=var3)))
        else:
            coeff_dict = {perms[0]: 1}
            for perm in perms[1:]:
                if iterative_q_posified:
                    next_coeff_dict = {}
                    for u, coeff in coeff_dict.items():
                        pair_product = {u: 1}
                        if not slow:
                            pair_product = schubmult_q_double_fast(
                                pair_product, perm, var2, var3, probabilistic=args.probabilistic
                            )
                        else:
                            pair_product = schubmult_q_double(pair_product, perm, var2, var3)
                        for w, pair_coeff in pair_product.items():
                            positive_coeff = q_posify(
                                u, perm, w, pair_coeff, var2, var3, _vars.q_var, msg
                            )
                            next_coeff_dict = add_perm_dict(next_coeff_dict, {w: coeff * positive_coeff})
                    coeff_dict = next_coeff_dict
                elif not slow:
                    coeff_dict = schubmult_q_double_fast(coeff_dict, perm, var2, var3, probabilistic=args.probabilistic)
                else:
                    coeff_dict = schubmult_q_double(coeff_dict, perm, var2, var3)

        if args.parabolic:
            parabolic_index, parabolic_n = parabolic_blocks(args.parabolic)
            coeff_map = None
            if q_display_positive and not iterative_q_posified:
                # Projection moves each piece [q^d] c^{w_1}_{u,v} to a new index, so posify it first.
                def coeff_map(w, monomial, coeff):
                    return q_posify_monomial(perms[0], perms[1], w, monomial, coeff, var2, var3, _vars.q_var, msg)

            coeff_dict = apply_peterson_woodward(coeff_dict, parabolic_index, n=parabolic_n, coeff_map=coeff_map)
            # Pieces from different full-flag indices can cancel without being structurally zero.
            coeff_dict = {perm: val for perm, val in coeff_dict.items() if expand(val) != 0}

        if display_positive and not nilhecke and not nilhecke_apply:
            if same:
                coeff_dict = {perm: sv_posify(val) for perm, val in coeff_dict.items()}
            elif not args.parabolic and not iterative_q_posified:
                coeff_dict = {perm: q_posify(perms[0], perms[1], perm, val, var2, var3, _vars.q_var, msg) for perm, val in coeff_dict.items()}

        raw_result_dict = {}

        if pr or formatter is None:
            raw_result_dict = _display_full(coeff_dict, args, formatter)
        if formatter is None:
            return raw_result_dict
    except BrokenPipeError:
        pass


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv))
