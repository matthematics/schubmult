import pytest


def _parse(program, *options, perms=("2", "1", "-", "2", "1")):
    from schubmult.utils.argparse import schub_argparse

    return schub_argparse(
        program,
        "test",
        [*perms, *options],
        quantum=program in ("schubmult_q_double", "grothmult_q_double"),
        yz=True,
        coprod=program == "schubmult_double",
    )[0]


@pytest.mark.parametrize(
    ("program", "flag"),
    [
        ("schubmult_q_double", "--down"),
        ("schubmult_q_double", "--no-check"),
        ("schubmult_q_double", "--expand"),
        ("grothmult_double", "--down"),
        ("grothmult_double", "--no-check"),
        ("grothmult_double", "--probabilistic"),
        ("grothmult_q_double", "--down"),
        ("grothmult_q_double", "--no-check"),
        ("grothmult_q_double", "--expand"),
        ("grothmult_q_double", "--optimizer-message"),
        ("grothmult_q_double", "--probabilistic"),
    ],
)
def test_unsupported_shared_flags_are_rejected(program, flag, capsys):
    with pytest.raises(SystemExit) as exc_info:
        _parse(program, flag)
    assert exc_info.value.code == 2
    assert flag in capsys.readouterr().err


@pytest.mark.parametrize(
    ("program", "options", "perms"),
    [
        ("schubmult_double", ("--down",), ("2", "1", "-", "2", "1")),
        ("schubmult_double", ("--no-check",), ("2", "1", "-", "2", "1")),
        ("schubmult_double", ("--optimizer-message",), ("2", "1", "-", "2", "1")),
        (
            "schubmult_double",
            ("--down", "--display-positive", "--mixed-var"),
            ("2", "1", "-", "2", "1", "-", "1", "2"),
        ),
        ("schubmult_double", ("--probabilistic", "--display-positive"), ("2", "1", "-", "2", "1")),
        ("schubmult_q_double", ("--probabilistic", "--basic-pieri"), ("2", "1", "-", "2", "1")),
        ("schubmult_q_double", ("--optimizer-message", "--display-positive", "--mixed-var", "--nil-hecke", "1"), ("2", "1", "-", "2", "1")),
    ],
)
def test_contextually_ignored_flags_are_rejected(program, options, perms, capsys):
    with pytest.raises(SystemExit) as exc_info:
        _parse(program, *options, perms=perms)
    assert exc_info.value.code == 2
    assert capsys.readouterr().err


@pytest.mark.parametrize(
    ("program", "options"),
    [
        ("schubmult_double", ("--expand",)),
        ("schubmult_double", ("--probabilistic",)),
        ("schubmult_double", ("--down", "--display-positive", "--mixed-var")),
        ("schubmult_double", ("--no-check", "--display-positive", "--mixed-var")),
        ("schubmult_double", ("--optimizer-message", "--display-positive", "--mixed-var")),
        ("schubmult_q_double", ("--probabilistic",)),
        ("schubmult_q_double", ("--optimizer-message", "--display-positive", "--mixed-var")),
        ("grothmult_double", ("--expand",)),
        ("grothmult_double", ("--optimizer-message", "--display-positive", "--mixed-var")),
    ],
)
def test_supported_shared_flags_parse(program, options):
    _parse(program, *options)


@pytest.mark.parametrize(
    ("program", "perms"),
    [
        ("schubmult_double", ("1", "2", "3", "-", "2", "3", "1")),
        ("grothmult_double", ("1", "2", "3", "-", "1", "3", "2")),
    ],
)
def test_expand_expands_type_a_double_coefficients(program, perms):
    from schubmult import expand
    from schubmult._scripts.grothmult_double import main as groth_main
    from schubmult._scripts.schubmult_double import main as schub_main

    main = schub_main if program == "schubmult_double" else groth_main
    command = [program, *perms, "--mixed-var", "--display-mode", "raw"]
    original = main(command)
    expanded = main([*command, "--expand"])

    assert expanded == {w: expand(c) for w, c in original.items()}
    assert expanded != original
