from schubmult.symbolic import sympify
from schubmult.symbolic.poly.variables import GeneratingSet
from schubmult.utils.parsing import parse_coeff


def test_parse_coeff_maps_indexed_generators():
    assert parse_coeff("x_1 + y_2") == GeneratingSet("x")[1] + GeneratingSet("y")[2]


def test_parse_coeff_leaves_non_generator_symbol_names_unchanged():
    for text in ("x_1_2", "y_a", "x_name_1"):
        assert parse_coeff(text) == sympify(text)

