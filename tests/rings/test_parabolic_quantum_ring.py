import subprocess
import sys

import pytest

# Every ring submodule must be importable as the very first schubmult import.
# Regression guard: schubert_ring <-> quantum_schubert_ring <-> parabolic_quantum_double_schubert_ring
# formed an import cycle, so entering it at the parabolic module raised ImportError.
RING_MODULES = [
    "schubmult.rings.schubert.base_schubert_ring",
    "schubmult.rings.schubert.double_schubert_ring",
    "schubmult.rings.schubert.parabolic_quantum_double_schubert_ring",
    "schubmult.rings.schubert.parabolic_quantum_schubert_ring",
    "schubmult.rings.schubert.quantum_double_schubert_ring",
    "schubmult.rings.schubert.quantum_schubert_ring",
    "schubmult.rings.schubert.schubert_ring",
]


@pytest.mark.parametrize("module", RING_MODULES)
def test_module_imports_in_isolation(module):
    result = subprocess.run(
        [sys.executable, "-c", f"import {module}"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


PARABOLIC_NAMES = [
    "ParabolicQuantumDoubleSchubertElement",
    "ParabolicQuantumDoubleSchubertRing",
    "QPDSx",
    "QPSx",
    "make_parabolic_quantum_basis",
]


@pytest.mark.parametrize("name", PARABOLIC_NAMES)
def test_parabolic_name_exported(name):
    import schubmult.rings.schubert as rings

    assert getattr(rings, name) is not None


def test_quantum_cohomology_projective_space():
    """QH^*(P^3): h^4 = q_1 and h^5 = q_1 h."""
    from schubmult.combinatorics.permutation import Permutation
    from schubmult.rings.schubert import QPSx
    from schubmult.symbolic.poly.variables import GeneratingSet

    q_var = GeneratingSet("q")
    ring = QPSx(1, 3)
    h = ring([2, 1, 3, 4])

    assert dict((h**4).kill_ideal().items()) == {Permutation([]): q_var[1]}
    assert dict((h**5).kill_ideal().items()) == {Permutation([2, 1]): q_var[1]}


def test_quantum_cohomology_grassmannian_2_4():
    """QH^*(Gr(2,4)): sigma_1^2 = sigma_2 + sigma_11, sigma_1^4 = 2 sigma_22 + 2 q_1."""
    from schubmult.combinatorics.permutation import Permutation
    from schubmult.rings.schubert import QPSx
    from schubmult.symbolic.poly.variables import GeneratingSet

    q_var = GeneratingSet("q")
    ring = QPSx(2, 2)
    sigma1 = ring([1, 3, 2, 4])

    assert dict((sigma1**2).kill_ideal().items()) == {Permutation([1, 4, 2, 3]): 1, Permutation([2, 3, 1]): 1}
    assert dict((sigma1**4).kill_ideal().items()) == {Permutation([3, 4, 1, 2]): 2, Permutation([]): 2 * q_var[1]}


def test_single_and_double_parabolic_constructors():
    from schubmult.rings.schubert import make_parabolic_quantum_basis
    from schubmult.rings.schubert.parabolic_quantum_schubert_ring import make_single_parabolic_quantum_basis
    from schubmult.symbolic.poly.variables import GeneratingSet

    single = make_single_parabolic_quantum_basis((1, 3))
    double = make_parabolic_quantum_basis((1, 3), GeneratingSet("y"))

    assert single([2, 1, 3, 4]) is not None
    assert double([2, 1, 3, 4]) is not None


@pytest.mark.parametrize("name", ["QPSx", "QPDSx"])
def test_parent_ring_equality_includes_block_sizes(name):
    import schubmult.rings.schubert as rings

    make = getattr(rings, name)
    ring = make(1, 2)([]).ring
    same = make(1, 2)([]).ring
    full_flag = make(1, 1, 1)([]).ring

    assert ring == same
    assert hash(ring) == hash(same)
    assert same in {ring}
    assert ring != full_flag
    assert full_flag not in {ring}


def test_trailing_singleton_block_keeps_full_ambient():
    """Blocks (2, 3, 1): the size-1 block adds no reflection, so Peterson-Woodward used to infer the
    ambient as S_5 and drop sigma_42 = (3,6,1,2,4,5) from sigma_32 * sigma_1. The product must be an exact
    polynomial identity and agree with the implicit-last-block ring QPSx(2, 3)."""
    from schubmult import uncode
    from schubmult.rings.schubert import QPSx
    from schubmult.symbolic import S, expand

    reference = QPSx(2, 3)
    for blocks in [(2, 3, 1), (2, 3, 1, 1), (2, 3, 2)]:
        ring = QPSx(*blocks)
        u, v = ring(uncode([2, 3])), ring(uncode([0, 1]))
        prod = u * v
        assert expand(prod.as_polynomial() - u.as_polynomial() * v.as_polynomial()) == S.Zero, blocks
        assert {k: expand(c) for k, c in prod.items()} == {k: expand(c) for k, c in (reference(uncode([2, 3])) * reference(uncode([0, 1]))).items()}, blocks


def test_latex_renders_parabolic_quantum_elements():
    """LaTeX output works for QPSx/QPDSx (regression: AttributeError on _basis)."""
    from schubmult import QPSx, QPDSx
    from schubmult.symbolic import latex

    for expr in (QPSx(1, 2)([2, 1, 3]), QPDSx(1, 2)([2, 1, 3])):
        tex = latex(expr)
        assert r"\widetilde{\mathfrak{S}}" in tex
    qpds_tex = latex(QPDSx(1, 2)([2, 1, 3]))
    assert r"\left(x; y \right)" in qpds_tex
    qps_tex = latex(QPSx(1, 2)([2, 1, 3]))
    assert r"\left(x \right)" in qps_tex


@pytest.mark.parametrize("ring_name", ["QPSx", "QPDSx"])
def test_mult_poly_stays_in_partial_flag(ring_name):
    """mult_poly must agree with ``*`` and not inject full-flag q-terms (#200)."""
    import schubmult
    from schubmult.abc import x
    from schubmult.symbolic import S, expand

    make = getattr(schubmult, ring_name)
    one = make(1, 2)([])
    got = one.mult_poly(x[1] ** 2)
    assert got == one * x[1] ** 2
    assert expand(got.expand() - x[1] ** 2) == S.Zero

    elem = make(2, 1)([1, 3, 2])
    assert elem.mult_poly(x[1] + x[2]) == elem * (x[1] + x[2])
