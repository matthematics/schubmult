"""Shared signed-permutation product for the two non-quantum Grothendieck CLIs."""

from schubmult.rings.schubert.classical_grothendieck_ring import DGBx, DGCx, DGDx
from schubmult.symbolic import sympify


def classical_product(args, left=None, right=None):
    basis = {"B": DGBx, "C": DGCx, "D": DGDx}[args.schubert_type]
    product = basis(args.perms[0], left, beta=args.beta)
    for perm in args.perms[1:]:
        product *= basis(perm, right, beta=args.beta)
    if args.mult:
        product *= sympify(args.mulstring)
    return product
