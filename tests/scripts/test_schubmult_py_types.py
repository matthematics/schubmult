import pytest

import importlib

from schubmult import Permutation, SBx, SCx, SDx
from schubmult._scripts.schubmult_py import main
from schubmult.mult.single import schubmult_py


@pytest.mark.parametrize(("typ", "ring"), [("B", SBx), ("C", SCx)])
def test_signed_type_cli_example(typ, ring):
    argv = ["schubmult_py", "--type", typ, "--display-mode", "raw", "3", "-1", "-2", "-", "2", "3", "-4", "1"]
    result = main(argv)
    expected = ring([3, -1, -2]) * ring([2, 3, -4, 1])
    assert result == dict(expected)


def test_type_d_cli_with_even_signed_permutations():
    argv = ["schubmult_py", "--type", "D", "--display-mode", "raw", "-1", "-2", "-", "2", "1"]
    assert main(argv) == dict(SDx([-1, -2]) * SDx([2, 1]))


@pytest.mark.parametrize(
    "prog",
    ["schubmult_py", "grothmult_py", "schubmult_double", "grothmult_double", "schubmult_q", "grothmult_q", "schubmult_q_double", "grothmult_q_double"],
)
@pytest.mark.parametrize("mult_args", [["--mult", "x_1"], ["--mult"], ["--mult=2"]])
def test_cli_rejects_removed_mult_option(capsys, prog, mult_args):
    script = importlib.import_module(f"schubmult._scripts.{prog}")
    with pytest.raises(SystemExit) as exc_info:
        script.main([prog, "2", "1", "-", "2", "1", *mult_args])
    assert exc_info.value.code == 2
    assert "--mult has been removed" in capsys.readouterr().err


def test_type_a_default_is_unchanged():
    assert main(["schubmult_py", "--display-mode", "raw", "2", "1", "-", "1", "2"]) == schubmult_py({Permutation([2, 1]): 1}, Permutation([1, 2]))


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--type", "D", "1", "-2", "-", "2", "1"], "even number of negative"),
        (["--type", "B", "--code", "1", "0", "-", "1", "0"], "--code is only supported"),
        (["--type", "C", "--coprod", "2", "1", "-", "1"], "--coprod is only supported"),
    ],
)
def test_type_cli_rejects_unsupported_input(capsys, args, message):
    with pytest.raises(SystemExit) as exc_info:
        main(["schubmult_py", *args])
    assert exc_info.value.code == 2
    assert message in capsys.readouterr().err
