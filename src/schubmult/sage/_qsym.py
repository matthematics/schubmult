"""Native monomial quasisymmetric functions and Sage's QSym realizations."""

from sage.combinat.ncsf_qsym.qsym import QuasiSymmetricFunctions

from ._convert import coefficient_from_sage, polynomial_coefficient, polynomial_scalars


def to_sage(ring, elem):  # noqa: ARG001
    R, named = polynomial_scalars(() if elem is None else elem.values())
    M = QuasiSymmetricFunctions(R).M()
    if elem is None:
        return M
    if any(any(i <= 0 for i in key) for key in elem):
        raise ValueError("QSym indices must be compositions with positive parts")
    return M.sum(polynomial_coefficient(c, R, named) * M[tuple(key)] for key, c in elem.items())


def from_sage(ring, elem):
    source = elem.parent() if hasattr(elem, "parent") else None
    if not hasattr(source, "realization_of") or not isinstance(source.realization_of(), QuasiSymmetricFunctions):
        raise TypeError("Expected a Sage quasisymmetric function")
    M = source.realization_of().M()
    return ring.from_dict({tuple(map(int, key)): coefficient_from_sage(c) for key, c in M(elem)})
