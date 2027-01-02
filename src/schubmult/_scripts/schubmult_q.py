"""``schubmult_q`` console script: products of quantum Schubert polynomials.

Example:
    schubmult_q 3 1 2 - 2 1 3
    schubmult_q 2 1 - 2 1 --parabolic 1 1
    schubmult_q --type C --rank 2 -1 - -1
"""

import sys

from schubmult.symbolic import sympify
from schubmult.utils.argparse import parabolic_blocks, schub_argparse

from schubmult.combinatorics.permutation import Permutation, uncode
from schubmult.mult.quantum import schubmult_q, schubmult_q_fast
from schubmult.mult.quantum_double import apply_peterson_woodward
from schubmult.symbolic.poly.variables import GeneratingSet

q_var = GeneratingSet("q")


def _display_full(coeff_dict, args, formatter, *, expand=True):
    raw_result_dict = {}
    ascode = args.ascode
    Permutation.print_as_code = ascode

    coeff_perms = list(coeff_dict.keys())
    coeff_perms.sort(key=lambda x: (x.inv, *x))

    for perm in coeff_perms:
        val = sympify(coeff_dict[perm])
        if expand:
            val = val.expand()
        if val != 0:
            raw_result_dict[perm] = val
            if formatter:
                print(f"{str(perm)!s}  {formatter(val)}")
    return raw_result_dict


def main(argv=None):
    """Entry point for the ``schubmult_q`` console script.

    Parses permutations (or, with ``--code``, Lehmer codes) from ``argv``, multiplies
    their quantum Schubert polynomials via `schubmult.mult.quantum.schubmult_q_fast`
    (or the unoptimized `schubmult.mult.quantum.schubmult_q` with ``--basic-pieri``),
    and prints the resulting coefficient dictionary ``{Permutation: coefficient}``
    (coefficients are polynomials in the quantum parameters ``q_i``). Types B/C/D
    use signed one-line notation and the fixed-rank `schubmult_classical_q` kernel;
    ``--rank`` specifies the ambient rank unless supplied by ``--parabolic``. With
    ``--parabolic g1 g2 ...`` (generator block sizes of a parabolic subgroup, exactly
    two input permutations required), type A is projected via the Peterson-Woodward
    theorem (`schubmult.mult.quantum_double.apply_peterson_woodward`), while the
    classical kernel handles B/C/D directly. Returns the raw
    result dict when the caller passes a ``None`` formatter (e.g. from tests); otherwise
    prints and returns ``None``.
    """
    if argv is None:
        argv = sys.argv
    try:
        args, formatter = schub_argparse(
            "schubmult_q",
            "Compute products of quantum Schubert polynomials",
            argv=argv[1:],
            quantum=True,
        )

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
        pr = args.pr
        slow = args.slow

        if args.parabolic and len(perms) != 2:
            print("Only two permutations supported for parabolic.")
            exit(1)

        if schubert_type == "A":
            if ascode:
                for i in range(len(perms)):
                    perms[i] = uncode(perms[i])
            else:
                perms = [Permutation(perm) for perm in perms]

            coeff_dict = {perms[0]: 1}

            if not slow:
                for perm in perms[1:]:
                    coeff_dict = schubmult_q_fast(coeff_dict, perm)
            else:
                for perm in perms[1:]:
                    coeff_dict = schubmult_q(coeff_dict, perm)

            if args.parabolic:
                generators, n = parabolic_blocks(args.parabolic)
                coeff_dict = apply_peterson_woodward(coeff_dict, generators, n=n)
        else:
            from schubmult.combinatorics.signed_permutation import SignedPermutation
            from schubmult.mult.quantum_classical import schubmult_classical_q

            perms = [SignedPermutation(perm) for perm in perms]
            generators, _ = parabolic_blocks(args.parabolic)
            coeff_dict = {perms[0]: 1}
            for perm in perms[1:]:
                coeff_dict = schubmult_classical_q(coeff_dict, perm, args.rank, typ=schubert_type, q_var=q_var, parabolic=generators)

        if pr or formatter is None:
            raw_result_dict = _display_full(coeff_dict, args, formatter, expand=schubert_type == "A")
        if formatter is None:
            return raw_result_dict
    except BrokenPipeError:
        pass


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv))
