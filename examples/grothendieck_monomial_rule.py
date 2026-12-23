"""Compute an ordinary Grothendieck structure constant by the paper's rule.

Run from the repository root in a SageMath environment:

    sage -python examples/grothendieck_monomial_rule.py 132 213 321

Permutations are given in one-line notation, either compactly when all entries
are single digits (``132``), or comma-separated (``1,3,2``). The optional
``--verify`` flag compares the result with schubmult's multiplication kernel.
This is a direct, exact implementation of the geometric construction; its
Gröbner-basis computations can be expensive.
"""

from __future__ import annotations

import argparse
from itertools import combinations, product
from math import factorial

from sage.all import QQ, PolynomialRing, identity_matrix, matrix


def _parse_permutation(text: str) -> list[int]:
    if "," in text:
        values = [int(part) for part in text.split(",")]
    elif text.isdigit():
        values = [int(char) for char in text]
    else:
        raise ValueError(f"invalid one-line permutation: {text!r}")
    if sorted(values) != list(range(1, len(values) + 1)):
        raise ValueError(f"entries must be a permutation of 1,...,n: {text!r}")
    return values


def _length(permutation: list[int]) -> int:
    return sum(
        permutation[i] > permutation[j]
        for i in range(len(permutation))
        for j in range(i + 1, len(permutation))
    )


def _gale_leq(left: tuple[int, ...], right: tuple[int, ...]) -> bool:
    return all(a <= b for a, b in zip(left, right))


def _gale_geq(left: tuple[int, ...], right: tuple[int, ...]) -> bool:
    return all(a >= b for a, b in zip(left, right))


def _covers_below(permutation: list[int]) -> list[list[int]]:
    length = _length(permutation)
    covers = []
    for i in range(len(permutation)):
        for j in range(i + 1, len(permutation)):
            candidate = permutation.copy()
            candidate[i], candidate[j] = candidate[j], candidate[i]
            if _length(candidate) == length - 1:
                covers.append(candidate)
    return covers


def _generic_inverse(n: int):
    """Put the two opposite reference flags for u and w in standard position.

    Generically gamma factors as lower times upper triangular. Undoing the
    lower factor preserves X^u and takes gamma X_w and its boundary to the
    standard pair. The remaining translate of X^v is generic modulo the
    lower Borel, so its inverse can be taken upper unitriangular. Diagonal
    conjugation preserves both reference flags and normalizes the nonzero
    first superdiagonal to ones, leaving all higher entries independent.
    """
    positions = [(i, j) for i in range(n) for j in range(i + 2, n)]
    names = [f"g_{i}_{j}" for i, j in positions]
    K = PolynomialRing(QQ, names=names).fraction_field() if names else QQ
    inverse = identity_matrix(K, n)
    for i in range(n - 1):
        inverse[i, i + 1] = 1
    for (i, j), parameter in zip(positions, K.gens()):
        inverse[i, j] = parameter
    return inverse


def _flag_intersection_ideals(u, v, w):
    """Return the Segre-coordinate ideals of Z and its w-boundary."""
    n = len(u)
    inverse = _generic_inverse(n)
    K = inverse.base_ring()

    subsets = {
        k: list(combinations(range(1, n + 1), k))
        for k in range(1, n)
    }
    p_labels = [(k, subset) for k in range(1, n) for subset in subsets[k]]
    q_labels = list(product(*(subsets[k] for k in range(1, n))))
    x_names = [f"x_{i}_{j}" for i in range(n) for j in range(n)]
    p_names = [
        "p_" + str(k) + "_" + "_".join(map(str, subset))
        for k, subset in p_labels
    ]
    q_names = [f"q_{i}" for i in range(len(q_labels))]
    ambient = PolynomialRing(K, names=x_names + p_names + q_names, order="lex")
    variables = ambient.gens()
    xvars = variables[: n * n]
    pvars = variables[n * n : n * n + len(p_names)]
    qvars = variables[n * n + len(p_names) :]
    p = dict(zip(p_labels, pvars))
    q = dict(zip(q_labels, qvars))

    matrix_vars = matrix(ambient, n, n, xvars)
    parametrization = []
    for k, subset in p_labels:
        minor = matrix(
            ambient,
            k,
            k,
            [
                matrix_vars[subset[i] - 1, j]
                for i in range(k)
                for j in range(k)
            ],
        ).det()
        parametrization.append(p[k, subset] - minor)
    flag_ideal = ambient.ideal(parametrization).elimination_ideal(xvars)

    def schubert_ideal(permutation, upper, inverse=None):
        generators = list(flag_ideal.gens())
        for k, subsets_k in subsets.items():
            prefix = tuple(sorted(permutation[:k]))
            for subset in subsets_k:
                allowed = (
                    _gale_leq(subset, prefix)
                    if upper
                    else _gale_geq(subset, prefix)
                )
                if allowed:
                    continue
                if inverse is None:
                    generators.append(p[k, subset])
                else:
                    transformed_coordinate = ambient.zero()
                    for other in subsets_k:
                        minor = inverse.matrix_from_rows_and_columns(
                            [i - 1 for i in subset],
                            [j - 1 for j in other],
                        ).det()
                        transformed_coordinate += minor * p[k, other]
                    generators.append(transformed_coordinate)
        return ambient.ideal(generators)

    I_u = schubert_ideal(u, upper=False)
    I_gv = schubert_ideal(v, upper=False, inverse=inverse)
    I_Z = I_u + I_gv + schubert_ideal(w, upper=True)

    covers = _covers_below(w)
    if covers:
        boundary_components = [schubert_ideal(r, upper=True) for r in covers]
        boundary = boundary_components[0]
        for component in boundary_components[1:]:
            boundary = boundary.intersection(component)
        J = I_u + I_gv + boundary
    else:
        J = ambient.ideal(1)

    segre_relations = []
    for label, qvar in q.items():
        segre_coordinate = ambient.one()
        for k, subset in enumerate(label, start=1):
            segre_coordinate *= p[k, subset]
        segre_relations.append(qvar - segre_coordinate)
    eliminated = list(xvars) + list(pvars)
    q_ring = PolynomialRing(K, names=q_names, order="degrevlex")
    q_irrelevant = q_ring.ideal(q_ring.gens())

    def segre_ideal(ideal):
        lifted = ideal + ambient.ideal(segre_relations)
        image = lifted.elimination_ideal(eliminated)
        in_q_ring = q_ring.ideal([q_ring(f) for f in image.gens()])
        return in_q_ring.saturation(q_irrelevant)[0]

    return q_ring, segre_ideal(I_Z), segre_ideal(J)


def _find_noether_forms(q_ring, ideal, d):
    """Cut the projective intersection down to the empty set, one form at a time.

    With N coordinates, a fixed projective point lies on at most N-1 of
    the hyperplanes sum(s^i q_i) = 0. Pick one point per top component:
    at most (N-1) * degree parameters can fail to lower the dimension.
    """
    variables = q_ring.gens()
    forms = []
    for dimension in range(d, -1, -1):
        degree = factorial(dimension) * ideal.hilbert_polynomial().leading_coefficient()
        for s in range((len(variables) - 1) * int(degree) + 1):
            form = sum(s**i * q for i, q in enumerate(variables))
            section = ideal + q_ring.ideal(form)
            if section.dimension() == dimension:  # affine cone drops from dimension + 1
                forms.append(form)
                ideal = section
                break
        else:
            raise ArithmeticError("no dimension drop within the hyperplane degree bound")
    return forms


def _module_generators(q_ring, I, J, forms):
    quotient_by_parameters = I + q_ring.ideal(forms)
    standard = quotient_by_parameters.normal_basis()
    generators = []
    seen = set()
    # A Groebner basis of J can contain many multiples of a single generator
    # modulo I. Discard them before multiplying by the entire normal basis.
    generated = I
    for boundary_generator in sorted(J.groebner_basis(), key=lambda f: f.total_degree()):
        if boundary_generator in generated:
            continue
        generated = generated + q_ring.ideal(boundary_generator)
        for monomial in standard:
            lift = I.reduce(boundary_generator * monomial)
            if lift == 0 or lift in seen:
                continue
            if not lift.is_homogeneous():
                raise ArithmeticError("a boundary-module generator is not homogeneous")
            seen.add(lift)
            generators.append((lift, lift.total_degree()))
    return generators


def _module_relations(q_ring, I, forms, generators):
    q_names = [str(variable) for variable in q_ring.gens()]
    t_names = [f"T_{i}" for i in range(len(forms))]
    relation_ring = PolynomialRing(
        q_ring.base_ring(), names=q_names + t_names, order="lex"
    )
    relation_variables = relation_ring.gens()
    q_count = len(q_names)
    t_rel = relation_variables[q_count:]
    I_rel = relation_ring.ideal([relation_ring(f) for f in I.gens()])
    parameter_rel = [relation_ring(f) for f in forms]
    module_lifts = [relation_ring(f) for f, _ in generators]
    relation_ideal_generators = list(module_lifts) + list(I_rel.gens())
    relation_ideal_generators.extend(
        t_rel[i] - parameter_rel[i] for i in range(len(forms))
    )
    relation_ideal = relation_ring.ideal(relation_ideal_generators)
    syzygies = relation_ideal.syzygy_module()
    generator_count = len(module_lifts)

    y_names = [f"Y_{i}" for i in range(generator_count)]
    elimination_ring = PolynomialRing(
        q_ring.base_ring(), names=q_names + t_names + y_names, order="lex"
    )
    elimination_variables = elimination_ring.gens()
    q_elim = elimination_variables[:q_count]
    y_elim = elimination_variables[q_count + len(forms) :]
    projected = []
    for row in syzygies.rows():
        linear_form = sum(
            (
                elimination_ring(row[i]) * y_elim[i]
                for i in range(generator_count)
            ),
            elimination_ring.zero(),
        )
        if linear_form != 0:
            projected.append(linear_form)

    relation_module_ideal = elimination_ring.ideal(projected)
    eliminated = relation_module_ideal.elimination_ideal(q_elim)
    coefficient_ring = PolynomialRing(
        q_ring.base_ring(), names=t_names, order="degrevlex"
    )
    t_coefficients = coefficient_ring.gens()
    generator_degrees = [degree for _, degree in generators]
    relations = []

    for polynomial in eliminated.groebner_basis():
        terms = polynomial.dict()
        if not terms:
            continue
        y_degrees = {sum(exponents[-generator_count:]) for exponents in terms}
        if y_degrees != {1}:
            continue

        by_degree = {}
        for exponents, coefficient in terms.items():
            if any(exponents[:q_count]):
                raise ArithmeticError("elimination left a projection variable")
            t_exponents = exponents[q_count : q_count + len(forms)]
            y_exponents = exponents[q_count + len(forms) :]
            i = tuple(y_exponents).index(1)
            degree = sum(t_exponents) + generator_degrees[i]
            vector = by_degree.setdefault(
                degree, [coefficient_ring.zero() for _ in generators]
            )
            monomial = coefficient_ring.one()
            for variable, exponent in zip(t_coefficients, t_exponents):
                monomial *= variable**exponent
            vector[i] += coefficient * monomial

        for degree, vector in sorted(by_degree.items()):
            if any(coefficient != 0 for coefficient in vector):
                relations.append((vector, degree))
    return coefficient_ring, relations


def _homogeneous_monomials(ring, degree):
    if degree < 0:
        return []
    return sorted(
        ring.monomials_of_degree(degree),
        key=lambda monomial: tuple(monomial.exponents()),
        reverse=True,
    )


def _cohomology_matrix(d, generators, coefficient_ring, relations):
    field = coefficient_ring.base_ring()
    generator_degrees = [degree for _, degree in generators]
    if d == 0:
        D = matrix(field, len(relations), len(generators), 0)
        parameter = coefficient_ring.gen()
        for row, (relation, _degree) in enumerate(relations):
            for column, coefficient in enumerate(relation):
                D[row, column] = coefficient.subs({parameter: 1})
        return D

    source = []
    for i, degree in enumerate(generator_degrees):
        source.extend(
            (i, monomial)
            for monomial in _homogeneous_monomials(
                coefficient_ring, degree - d - 1
            )
        )
    target = []
    for j, (_relation, degree) in enumerate(relations):
        target.extend(
            (j, monomial)
            for monomial in _homogeneous_monomials(
                coefficient_ring, degree - d - 1
            )
        )
    target_rows = {label: row for row, label in enumerate(target)}
    D = matrix(field, len(target), len(source), 0)

    for column, (i, input_monomial) in enumerate(source):
        for j, (relation, relation_degree) in enumerate(relations):
            image = relation[i] * input_monomial
            for output_monomial in _homogeneous_monomials(
                coefficient_ring, relation_degree - d - 1
            ):
                row = target_rows[j, output_monomial]
                D[row, column] = image.monomial_coefficient(output_monomial)
    return D


def _nonpivot_count(D):
    count_nonpivots = 0
    for column in range(D.ncols()):
        earlier = D.matrix_from_columns(list(range(column)))
        with_column = earlier.augment(D.matrix_from_columns([column]))
        if with_column.rank() == earlier.rank():
            count_nonpivots += 1
    return count_nonpivots


def coefficient(u, v, w):
    """Return ``(d, count)`` for ``c^w_uv(beta) = count * beta^d``."""
    n = max(len(u), len(v), len(w), 2)
    u = u + list(range(len(u) + 1, n + 1))
    v = v + list(range(len(v) + 1, n + 1))
    w = w + list(range(len(w) + 1, n + 1))
    d = _length(w) - _length(u) - _length(v)
    if d < 0:
        return d, 0

    q_ring, I, J = _flag_intersection_ideals(u, v, w)
    if I.is_one():
        return d, 0
    expected_cone_dimension = d + 1
    actual_cone_dimension = I.dimension()
    if actual_cone_dimension != expected_cone_dimension:
        raise ArithmeticError(
            "the generic intersection has cone dimension "
            f"{actual_cone_dimension}; expected {expected_cone_dimension}"
        )

    forms = _find_noether_forms(q_ring, I, d)
    module_gens = _module_generators(q_ring, I, J, forms)
    # For d > 0 the source block of a generator of degree a is A_(a-d-1).
    if not module_gens or (d > 0 and all(a <= d for _, a in module_gens)):
        return d, 0
    coefficient_ring, relations = _module_relations(
        q_ring, I, forms, module_gens
    )
    D = _cohomology_matrix(d, module_gens, coefficient_ring, relations)
    return d, _nonpivot_count(D)


def _verify_with_schubmult(u, v, w, d, number):
    from schubmult import Gx, Permutation

    expected = Gx.beta**d * number if d >= 0 else 0
    product_result = Gx(Permutation(u)) * Gx(Permutation(v))
    actual = product_result.get(Permutation(w), 0)
    if actual != expected:
        raise AssertionError(f"monomial rule gives {expected}, schubmult gives {actual}")
    return actual


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("u", help="first permutation, e.g. 132 or 1,3,2")
    parser.add_argument("v", help="second permutation")
    parser.add_argument("w", help="target permutation")
    parser.add_argument(
        "--verify",
        action="store_true",
        help="compare the result with schubmult's Grothendieck multiplication",
    )
    args = parser.parse_args(argv)
    u, v, w = map(_parse_permutation, (args.u, args.v, args.w))
    d, number = coefficient(u, v, w)
    print(f"u={u}, v={v}, w={w}")
    print(f"d = ell(w)-ell(u)-ell(v) = {d}")
    print(f"module-monomial count = {number}")
    print(f"c^w_uv(beta) = {number} * beta^{d}" if d >= 0 else "c^w_uv(beta) = 0")
    if args.verify:
        print("schubmult verification:", _verify_with_schubmult(u, v, w, d, number))


if __name__ == "__main__":
    main()
