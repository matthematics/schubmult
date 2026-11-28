import pytest

from schubmult import SBx, SCx, SDx
from schubmult.abc import x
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


def test_non_a_cli_accepts_polynomial_multiplier():
    argv = ["schubmult_py", "--type", "B", "--display-mode", "raw", "-1", "--mult", "x_1"]
    assert main(argv) == dict(SBx([-1]) * x[1])


def test_type_a_default_is_unchanged():
    assert main(["schubmult_py", "--display-mode", "raw", "2", "1", "-", "1", "2"]) == schubmult_py({(2, 1): 1}, (1, 2))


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
