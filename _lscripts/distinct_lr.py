from schubmult import *

if __name__ == "__main__":
    import sys
    import itertools
    n = int(sys.argv[1])

    perms = Permutation.all_permutations(n)
    distinct_values = set()
    for u, v in itertools.product(perms, repeat=2):
        prd = Sx(u) * Sx(v)
        distinct_values.update(prd.values())
    print(len(distinct_values))