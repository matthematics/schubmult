"""Parsing of coefficient expressions from the command line."""

import re

from schubmult.symbolic import sympify
from schubmult.symbolic.poly.variables import GeneratingSet


def parse_coeff(coeff_str, latex=False):
    """Sympify ``coeff_str`` and map any symbol ``name_i`` to ``GeneratingSet(name)[i]`` so the result
    uses the package's interned variables. LaTeX input is not yet supported (returns ``None``).
    """
    if not latex:
        result = sympify(coeff_str)
        subs_dict = {}
        for s in result.free_symbols:
            match = re.fullmatch(r"([A-Za-z]+)_(\d+)", s.name)
            if match is not None:
                base, index = match.groups()
                subs_dict[s] = GeneratingSet(base)[int(index)]
        return result.subs(subs_dict)
    return None
