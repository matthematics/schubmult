import pytest

from schubmult.abc import E, e, h
from schubmult.symbolic import S, expand, expand_func, sympify_sympy
from schubmult.symbolic.poly.schub_poly import complete_sym_poly, elem_sym_poly
from schubmult.symbolic.poly.variables import GeneratingSet
from schubmult.symbolic.symmetric_polynomials.qelem_sym import E_q

x, y = GeneratingSet("x"), GeneratingSet("y")


def test_complete_sym_expands_without_coefficient_variables():
    x1, x2 = sympify_sympy(x[1]), sympify_sympy(x[2])
    assert expand(expand_func(h(2, 2, x[1:3])) - (x1**2 + x1 * x2 + x2**2)) == 0
    assert expand(expand_func(h(3, 1, x[1:2])) - x1**3) == 0


@pytest.mark.parametrize(
    "build",
    [
        lambda: e(-1, 2, x[1:]),
        lambda: E(-1, 2, x[1:], y[1:]),
        lambda: E_q(-1, 2, x[1:], y[1:]),
        lambda: elem_sym_poly(-1, 2, x[1:], y[1:]),
        lambda: complete_sym_poly(-1, 1, x[1:], y[1:]),
    ],
)
def test_negative_degree_is_zero(build):
    assert build() == S.Zero
