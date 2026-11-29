"""``schubmult_double`` console script: products of double Schubert polynomials.

Example:
    schubmult_double 3 1 2 - 2 1 3 --display-positive
    schubmult_double --code 2 0 - 1 0 --mixed-var
    schubmult_double --type C -1 - 2 1 --mixed-var
"""

import math
import sys
from functools import cached_property

from schubmult.combinatorics.permutation import Permutation, split_perms, uncode
from schubmult.mult.double import mult_poly_double, schub_coprod_double, schubmult_double, schubmult_double_alt_from_elems
from schubmult.mult.positivity import compute_positive_rep, posify
from schubmult.symbolic import Add, Mul, S, expand, expand_func, sympify
from schubmult.symbolic.functions import efficient_subs
from schubmult.symbolic.poly.variables import GeneratingSet
from schubmult.utils.argparse import schub_argparse
from schubmult.utils.logging import get_logger
from schubmult.utils.perm_utils import add_perm_dict, mu_A
from schubmult.utils.schub_lib import will_formula_work

logger = get_logger(__name__)


class _gvars:
    @cached_property
    def n(self):
        return 100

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


_vars = _gvars()


def _display(val):
    print(val)


def _root_expand(expr, typ, memo):
    """``expr`` expanded as a polynomial in the roots ``r_i`` of `sv_posify`.

    Coefficients from the kernels can share subexpressions heavily (a few thousand distinct nodes can print as
    millions of characters), so each distinct node is substituted and expanded once, bottom-up, via ``memo``.
    """
    res = memo.get(expr)
    if res is not None:
        return res
    if expr.is_Number:
        res = expr
    elif expr.is_Symbol:
        y, r = _vars.var2, _vars.var_r
        i = y.index(expr)
        c = {"A": y[1], "B": r[0], "C": r[0] / 2, "D": (r[0] - r[1]) / 2}[typ]
        # expanded, so D's (r_0 - r_1)/2 is not kept as a nested sum when Add nodes combine terms
        res = expand(c + Add(*[r[j] for j in range(1, i)])) if i > 0 else expr
    elif expr.is_Add:
        res = Add(*[_root_expand(a, typ, memo) for a in expr.args])
    elif expr.is_Mul:
        res = expand(Mul(*[_root_expand(a, typ, memo) for a in expr.args]))
    elif expr.is_Pow:
        base, exp = expr.args
        res = expand(_root_expand(base, typ, memo) ** exp)
    else:
        res = expand(expr.xreplace({s: _root_expand(s, typ, memo) for s in expr.free_symbols}))
    memo[expr] = res
    return res


def sv_posify(val, typ="A", memo=None):
    """A same-variable coefficient as a polynomial in the negative simple roots ``r_i`` (Graham positivity).

    The roots are ``r_i = y_{i+1} - y_i`` for ``i >= 1`` and, in types B/C/D, ``r_0 = y_1``, ``2 y_1`` or ``y_1 + y_2``,
    so ``y_i = c + r_1 + ... + r_{i-1}`` with ``c = y_1`` (A, where it cancels), ``r_0``, ``r_0/2`` or ``(r_0 - r_1)/2``.
    The result is expanded in the roots and the halves from C/D are cleared; a denominator survives (as an overall
    factor) only if the coefficient is not in the integer span of the roots.  Share ``memo`` across the coefficients
    of one product (same ``typ``).
    """
    num = _root_expand(sympify(val), typ, {} if memo is None else memo)
    den = math.lcm(*(int(sympify(coeff).get_num_den()[1]) for coeff in num.as_coefficients_dict().values()))
    return num if den == 1 else expand(den * num) / den


def pre_posify(perms, perm, val, check, check_val, same, down, var2, var3, msg, elem_dict, memo=None):
    try:
        return int(val)
    except Exception:
        if same:
            val = sv_posify(val, memo=memo)
        else:
            if elem_dict:
                val2 = expand(elem_dict.get(perm, S.Zero))
                if str(val2).find("-") == -1:
                    logger.debug("Already positive")
                    return expand_func(val2)
            if not down:
                val = posify(
                    val,
                    perms[0],
                    perms[1],
                    perm,
                    var2,
                    var3,
                    msg,
                )
            else:
                val = posify(
                    val,
                    perm,
                    perms[1],
                    perms[0],
                    var2,
                    var3,
                    msg,
                )
            # except Exception:
            #     _display(
            #         f"error; write to schubmult@gmail.com with the case {perms=} {perm=} {val=} {check_val=}",
            #     )
            #     exit(1)
            # if check and expand(val - check_coeff_dict.get(perm, 0)) != 0:
            if check and expand(val - check_val) != 0:
                _display(
                    f"error; write to schubmult@gmail.com with the case {perms=} {perm=} {val=} {check_val=}",
                )
                # logger.debug("Yep it's here")
                exit(1)
    return val


def flip_symbol_signs(val):
    subs_dict = {}
    for s in val.free_symbols:
        if _vars.var2.index(s) != -1 or _vars.var3.index(s) != -1:
            subs_dict[s] = -s
    return efficient_subs(val, subs_dict)


def _classical_product(args, var2, var3):
    from schubmult.rings.schubert.classical_schubert_ring import DSBx, DSCx, DSDx

    basis = {"B": DSBx, "C": DSCx, "D": DSDx}[args.schubert_type]
    product = basis(args.perms[0], var2)
    for perm in args.perms[1:]:
        product *= basis(perm, var3)
    if args.mult:
        product *= sympify(args.mulstring)
    return product.expand(deep=False) if args.expa else product


def _format_positive_terms(terms, formatter):
    """Render ``{prod_b: [(count, y_factors)]}`` as ``sum_b F_b * prod_b`` without flattening the sums of ``y``'s."""
    a, b = sympify("A"), sympify("B")
    sep = formatter(a * b)[1:-1] or " "

    def paren(e):
        text = formatter(e)
        return f"({text})" if e.is_Add else text

    def scaled(c, e):
        if e == S.One:
            return str(c)
        return paren(e) if c == 1 else f"{c}{sep}{paren(e)}"

    pieces = []
    for d, entries in terms.items():
        parts = [scaled(c, Mul(*ys)) for c, ys in entries]
        if d == S.One:
            pieces.extend(parts)
        elif len(parts) == 1:
            pieces.append(scaled(entries[0][0], Mul(*entries[0][1], d)) if not entries[0][1] else f"{parts[0]}{sep}{paren(d)}")
        else:
            pieces.append(f"({' + '.join(parts)}){sep}{paren(d)}")
    if len(terms) == 1 and len(entries) == 1:
        c, ys = entries[0]
        e = Mul(*ys, d)
        return str(c) if e == S.One else formatter(e) if c == 1 else f"{c}{sep}{paren(e)}"
    return " + ".join(pieces) or "0"


def _display_classical_positive(coeff_dict, formatter, typ, var2, var3, msg=False):
    """Display each coefficient in its conjectured positive form (see `compute_positive_rep`).

    Types B/C: an element of ``Z_{>=0}[y_i][y_i - z_j]``; type D: of ``Z_{>=0}[y_i + y_j][y_i - z_j]``.  A coefficient
    with no such form is shown expanded after ``NOT POSITIVE:``, and one too large to decide after ``UNDECIDED:``.
    Returns ``{w: positive form}`` (``None`` when there is none), or 0 after printing.
    """
    result = {}
    width = max((len(str(w)) for w in coeff_dict), default=0) if formatter else 0
    for w in sorted(coeff_dict, key=lambda w: (w.inv - w.sign_changes if typ == "D" else w.inv, *w)):
        val = coeff_dict[w]
        if val == 0:
            continue
        try:
            rep = compute_positive_rep(val, var2, var3, msg, schubert_type=typ, as_terms=True)
        except (ValueError, RuntimeError) as e:
            result[w] = None
            if formatter:
                label = "NOT POSITIVE" if isinstance(e, ValueError) else "UNDECIDED"
                _display(f"{str(w):>{width}}  {label}: {formatter(expand(val))}")
            continue
        result[w] = Add(*[Mul(c, *ys, d) for d, entries in rep.items() for c, ys in entries])
        if formatter:
            _display(f"{str(w):>{width}}  {_format_positive_terms(rep, formatter)}")
    return result if formatter is None else 0


def _display_product(coeff_dict, formatter, typ="A"):
    width = max((len(str(w)) for w in coeff_dict), default=0) if formatter else 0
    result = {}
    for w in sorted(coeff_dict, key=lambda w: (w.inv - w.sign_changes if typ == "D" else w.inv, *w)):
        val = coeff_dict[w]
        if val != 0:
            result[w] = val
            if formatter:
                _display(f"{str(w):>{width}}  {formatter(val)}")
    return result


def _display_full(
    coeff_dict,
    args,
    formatter,
    var2,
    var3,
    check=True,
):
    raw_result_dict = {}
    perms = args.perms
    ascode = args.ascode
    Permutation.print_as_code = ascode
    coprod = args.coprod
    msg = args.msg
    same = args.same
    display_positive = args.display_positive
    perms[0] = Permutation(perms[0])
    pos = list(perms[1])
    pos2 = []
    last_descent = -1
    poso = []
    for i in range(len(perms[0]) - 1):
        if perms[0][i] > perms[0][i + 1]:
            last_descent = i + 1
    for i in range(1, last_descent + 1):
        if i not in pos:
            pos2 += [i - 1]
        else:
            poso += [i - 1]

    mu_W = (~perms[0]).minimal_dominant_above()

    the_top_perm = perms[0] * mu_W

    muA = uncode(mu_A(mu_W.code, poso))
    muB = uncode(mu_A(mu_W.code, pos2))

    coeff_perms = list(coeff_dict.keys())
    if coprod:
        perm_pairs = coeff_perms
        width = max([len(str(perm[0]) + " " + str(perm[1])) for perm in perm_pairs])
        memo = {}

        for firstperm, secondperm in perm_pairs:
            val = coeff_dict[(firstperm, secondperm)]
            if same and display_positive:
                val = sv_posify(val, memo=memo)
            if val != 0:
                if display_positive and not same:
                    if val != 0:
                        try:
                            val = int(expand(val))
                        except Exception as e:  # noqa: F841
                            val2 = posify(
                                flip_symbol_signs(val),
                                firstperm * muA,
                                secondperm * muB,
                                the_top_perm,
                                var2,
                                var3,
                                msg,
                            )
                            val2 = flip_symbol_signs(val2)
                            if check and expand(val - val2) != 0:
                                _display(
                                    f"error; write to schubmult@gmail.com with the case {perms=}\n{str(firstperm)=} {str(secondperm)=}\n{val2=}\n{val=}",
                                )
                                _display(f"{firstperm*muA=} {secondperm*muB=} {the_top_perm=}")
                                exit(1)
                            val = val2
                    else:
                        val = 0
                if val != 0:
                    width2 = width - len(str(Permutation(firstperm))) - len(str(Permutation(secondperm)))
                    raw_result_dict[(Permutation(firstperm), Permutation(secondperm))] = val
                    if formatter:
                        _display(
                            f"{str(Permutation(firstperm))}{' ':>{width2}}{str(Permutation(secondperm))}  {formatter(val)}",
                        )
        return raw_result_dict
    return _display_product(coeff_dict, formatter)


def main(argv=None):
    """Entry point for the ``schubmult_double`` console script.

    Type A (default) accepts permutations or ``--code``; types B/C/D accept signed
    permutations. All factors use coefficient variables ``y`` unless ``--mixed-var``
    selects ``z`` for every factor after the first. The output basis always uses ``y``.
    With ``--display-positive``, same-variable coefficients are written as polynomials in the
    negative simple roots ``r_i = y_{i+1} - y_i`` and, in types B/C/D, ``r_0 = y_1`` (B), ``2 y_1`` (C)
    or ``y_1 + y_2`` (D). Mixed-variable type A coefficients are written positively in ``y_i - z_j``;
    types B/C/D display each in ``Z_{>=0}[y][y_i - z_j]`` (type D: ``Z_{>=0}[y_i + y_j][y_i - z_j]``).
    In raw display mode return the coefficient dict (or positive forms); otherwise
    print the formatted result unless ``--no-print``.
    """
    if argv is None:
        argv = sys.argv

    try:
        var2 = GeneratingSet("y")
        var3 = GeneratingSet("z")
        sys.setrecursionlimit(1000000)

        args, formatter = schub_argparse(
            "schubmult_double",
            "Compute coefficients of products of double Schubert polynomials in the same or different sets of coefficient variables",
            argv=argv[1:],
            yz=True,
        )

        mult = args.mult
        mulstring = args.mulstring

        perms = args.perms

        ascode = args.ascode
        coprod = args.coprod
        same = args.same
        msg = args.msg
        down = args.down
        check = args.check
        display_positive = args.display_positive
        pr = args.pr
        # debug = args.debug

        # logger.log(logging.DEBUG, f"main boing 1 {var2=}{var3=}{same=}")
        if same:
            var3 = var2
        if args.schubert_type != "A":
            product = _classical_product(args, var2, var3)
            if display_positive and not same:
                return _display_classical_positive(product, formatter, args.schubert_type, var2, var3, msg)
            if pr or formatter is None:
                if display_positive:
                    memo = {}
                    product = {w: sv_posify(v, args.schubert_type, memo) for w, v in product.items()}
                result = _display_product(product, formatter, args.schubert_type)
                if formatter is None:
                    return result
            return 0
        # logger.log(logging.DEBUG, f"main boing 2 {var2=}{var3=}{same=}")
        posified = False
        if coprod:
            if ascode:
                perms[0] = uncode(perms[0])
            pos = [*perms[1]]
            pos.sort()
            mperm = Permutation(perms[0])

            coeff_dict = schub_coprod_double(mperm, pos, var2, var3)

            if pr or formatter is None:
                # logger.log(logging.DEBUG, f"main {var2=}{var3=}{same=}")
                raw_result_dict = _display_full(
                    coeff_dict,
                    args,
                    formatter,
                    var2=var2,
                    var3=var3,
                )
            if formatter is None:
                return raw_result_dict
        else:
            if ascode:
                for i in range(len(perms)):
                    perms[i] = uncode(perms[i])
            else:
                for i in range(len(perms)):
                    if len(perms[i]) < 2 and (len(perms[i]) == 0 or perms[i][0] == 1):
                        perms[i] = Permutation([])
                    perms[i] = Permutation(perms[i])

            size = 0
            orig_perms = [*perms]
            while len(perms) != size:
                size = len(perms)
                perms = split_perms(perms)

            coeff_dict = {perms[0]: 1}
            check_coeff_dict = {perms[0]: 1}

            # if mult:
            #     for v in var2:
            #         ()[str(v)] = v
            #     for v in var3:
            #         globals()[str(v)] = v
            #     for v in _vars.var1:
            #         globals()[str(v)] = v

            # if down:
            #     for perm in orig_perms[1:]:
            #         check_coeff_dict = schubmult_down(check_coeff_dict, perm, var2, var3)
            #     if mult:
            #         mul_exp = eval(mulstring)
            #         check_coeff_dict = mult_poly_down(check_coeff_dict, mul_exp)
            # else:
            use_alt = display_positive
            elem_dict = None
            if use_alt:
                from schubmult.symbolic.symmetric_polynomials.elem_sym import FactorialElemSym

                if not same:
                    elem_dict = check_coeff_dict
                for perm in orig_perms[1:]:
                    if not same:
                        elem_dict = schubmult_double_alt_from_elems(elem_dict, perm, var2, var3, elem_func=FactorialElemSym)
                    else:
                        check_coeff_dict = schubmult_double(check_coeff_dict, perm, var2, var3)
                if not same:
                    check_coeff_dict = {k: expand_func(v) for k, v in elem_dict.items()}
                if args.secret:
                    check_coeff_dict = {k: expand(v) for k, v in elem_dict.items() if expand(v, func=True) != S.Zero}
            else:
                for perm in orig_perms[1:]:
                    check_coeff_dict = schubmult_double(check_coeff_dict, perm, var2, var3, probabilistic=args.probabilistic)
            # coeff_dict = check_coeff_dict
            if mult:
                mul_exp = eval(mulstring)
                check_coeff_dict = mult_poly_double(check_coeff_dict, mul_exp)
            # preprocess positivity
            if display_positive and len(perms) == 2 and will_formula_work(perms[0], perms[1]) and not mult and not down and not same:
                coeff_dict = {}
                th = perms[1].theta()
                muv = uncode(th)
                muvn1v = (~muv) * perms[1]
                coeff_dict2 = {perms[0]: 1}
                coeff_dict2 = schubmult_double(coeff_dict2, muv, var2, var3)
                for perm, val in coeff_dict2.items():
                    w = perm * muvn1v
                    if w.inv + muvn1v.inv == perm.inv:
                        coeff_dict[Permutation(w)] = val
                posified = True

            if display_positive and len(perms) > 2 and not mult and not same:
                coeff_dict2 = dict(coeff_dict)
                for perm in perms[1:]:
                    coeff_dict3 = {}
                    for u in coeff_dict2:
                        coeff_dict4 = {u: 1}
                        coeff_dict4 = schubmult_double(coeff_dict4, perm, var2, var3)
                        for w in coeff_dict4:
                            coeff_dict4[w] = coeff_dict2[u] * posify(
                                coeff_dict4[w],
                                u,
                                perm,
                                w,
                                var2,
                                var3,
                                msg,
                            )
                        coeff_dict3 = add_perm_dict(coeff_dict4, coeff_dict3)
                    coeff_dict2 = coeff_dict3
                coeff_dict = coeff_dict2
                posified = True
            elif not posified:
                coeff_dict = check_coeff_dict
            if not posified and display_positive:
                memo = {}
                coeff_dict = {k: pre_posify(perms, k, v, check, check_coeff_dict.get(k, 0), same, down, var2, var3, msg, elem_dict, memo) for k, v in coeff_dict.items()}

            if pr or formatter is None:
                raw_result_dict = _display_full(
                    coeff_dict,
                    args,
                    formatter,
                    var2,
                    var3,
                )

            if formatter is None:
                return raw_result_dict
    except BrokenPipeError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
