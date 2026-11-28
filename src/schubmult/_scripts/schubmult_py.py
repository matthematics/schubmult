"""``schubmult_py`` console script: products of ordinary Schubert polynomials.

Examples:
    schubmult_py 3 1 2 - 2 1 3
    schubmult_py --code 2 0 - 1 0
    schubmult_py --type B 3 -1 -2 - 2 3 -4 1
    schubmult_py --coprod --code 2 0 3 0 1 - 2 4
"""

import sys

from schubmult.combinatorics.permutation import Permutation, uncode
from schubmult.mult.single import mult_poly_py, schub_coprod_py, schubmult_py
from schubmult.utils.argparse import schub_argparse


def main(argv=None):
    """Entry point for the ``schubmult_py`` console script.

    Parses permutations (or, for type A with ``--code``, Lehmer codes) from ``argv``.
    The default type A path uses `schubmult.mult.single.schubmult_py`; types B/C/D use
    the corresponding single classical Schubert ring. With ``--coprod``, computes a
    type A coproduct instead (see `schub_coprod_py`). Returns the raw coefficient dict
    when the caller passes a ``None`` formatter; otherwise prints and returns ``None``.
    """
    if argv is None:
        argv = sys.argv
    try:
        args, formatter = schub_argparse(
            "schubmult_py",
            "Compute products of ordinary Schubert polynomials",
            argv=argv[1:],
        )

        mult = args.mult
        mulstring = args.mulstring

        perms = args.perms

        for perm in perms:
            try:
                for i in range(len(perm)):
                    perm[i] = int(perm[i])
            except Exception as e:
                print("Permutations must have integer values")
                raise e

        ascode = args.ascode
        schubert_type = args.schubert_type
        if schubert_type == "A":
            Permutation.print_as_code = ascode
        pr = args.pr
        coprod = args.coprod
        raw_result_dict = {}
        if coprod:
            pos = [*perms[1]]
            pos.sort()
            mperm = Permutation(uncode(perms[0])) if ascode else Permutation(perms[0])

            coeff_dict = schub_coprod_py(mperm, pos)

            if pr or formatter is None:
                for firstperm, secondperm in coeff_dict:
                    val = coeff_dict[(firstperm, secondperm)]
                    if val != 0:
                        if formatter is None:
                            raw_result_dict[(firstperm, secondperm)] = val
                        else:
                            print(f"{val} {firstperm} {secondperm}")
        elif schubert_type == "A":
            if ascode:
                for i in range(len(perms)):
                    perms[i] = Permutation(uncode(perms[i]))
            else:
                perms = [Permutation(perm) for perm in perms]
            perms.sort(reverse=True, key=lambda x: sum((~x).theta()) - x.inv)

            coeff_dict = {Permutation([*perms[0]]): 1}

            for perm in perms[1:]:
                coeff_dict = schubmult_py(coeff_dict, Permutation(perm))
            if mult:
                from schubmult.symbolic import sympify

                mul_exp = sympify(mulstring)
                coeff_dict = mult_poly_py(coeff_dict, mul_exp)

        else:
            from schubmult.combinatorics.signed_permutation import SignedPermutation
            from schubmult.rings.schubert.classical_schubert_ring import SBx, SCx, SDx

            ring = {"B": SBx, "C": SCx, "D": SDx}[schubert_type]
            signed_perms = [SignedPermutation(perm) for perm in perms]
            signed_perms.sort(reverse=True, key=lambda perm: perm.inv)
            product = ring(signed_perms[0])
            for perm in signed_perms[1:]:
                product *= ring(perm)
            if mult:
                from schubmult.symbolic import sympify

                product *= sympify(mulstring)
            coeff_dict = product

        if not coprod and (pr or formatter is None):
            for perm, val in coeff_dict.items():
                if val != 0:
                    raw_result_dict[perm] = val
                    if formatter:
                        print(f"{val}  {perm}")
        if formatter is None:
            return raw_result_dict
    except BrokenPipeError:
        pass


if __name__ == "__main__":
    sys.exit(main(sys.argv))
