from ast import literal_eval

import pytest

from schubmult.utils.test_utils import get_json, load_json_test_names


def assert_dict_good(v_tuple, input_dict, ret_dict, parabolic):
    from schubmult import schubmult_q, apply_peterson_woodward

    coeff_dict = schubmult_q(input_dict, v_tuple)

    if len(parabolic) > 0:
        parabolic_index = []
        start = 0
        # 1, 2 | 3
        for i in range(len(parabolic)):
            end = start + int(parabolic[i])
            parabolic_index += list(range(start + 1, end))
            # start += int(args.parabolic[i])
            start = end
        # [sum(int(args.parabolic[j]) for j in range(i+1)) for i in range(len(args.parabolic))]
        coeff_dict = apply_peterson_woodward(coeff_dict, parabolic_index, n=start)

    for k, v in coeff_dict.items():
        if v != 0:
            assert k in ret_dict
            assert coeff_dict[k] == ret_dict[k]
        else:
            assert k not in ret_dict
    for k in ret_dict.keys():
        assert coeff_dict[k] == ret_dict[k]


def parse_ret(lines, ascode,unformat):
    from schubmult import uncode

    ret_dict = {}
    for line in lines:
        try:
            k, v = line.split("  ")
        except ValueError:
            print(f"{line=}")
            continue
        try:
            v = unformat(v)
        except ValueError:
            continue
        ret_dict[((literal_eval(k)) if not ascode else (uncode(literal_eval(k))))] = (
            unformat(v)
        )
    return ret_dict


base_dir = "schubmult_q"

json_files_data_args = load_json_test_names(base_dir)


@pytest.mark.parametrize("json_file", json_files_data_args)
def test_with_same_args_exec(capsys, json_file):
    from schubmult.utils.test_utils import get_json, load_json_test_names
    from schubmult.utils.parsing import parse_coeff
    from schubmult import uncode

    args = get_json(f"{base_dir}/{json_file}")
    print(f"{json_file=} {args=} input_data")
    from schubmult._scripts.schubmult_q import main


    perms = args["perms"]

    ascode = args["ascode"]
    disp_mode = args["disp_mode"]
    parabolic = [int(bob) for bob in args["parabolic"]]
    pr = args["pr"]  # noqa: F841

    print(f"{args=}")
    print(f"{args['cmd_line']=}")

    from latex2sympy2_extended import latex2sympy
    from schubmult.symbolic import sympify

    unformat = {"basic": lambda v: parse_coeff(v), "latex": lambda v: parse_coeff(str(latex2sympy(v)))}

    ret_dict = main(args["cmd_line"])
    lines = capsys.readouterr()
    lines = str(lines.out).split("\n")

    if disp_mode != "raw":
        ret_dict = parse_ret(lines, ascode, unformat[disp_mode])
    elif ascode:
        ret_dict = {tuple(uncode(k)): v for k, v in ret_dict.items()}
    v_tuple = (perms[1]) if not ascode else uncode(perms[1])

    input_dict = {(perms[0]) if not ascode else uncode(perms[0]): 1}
    print(f"{v_tuple=} {input_dict=}")
    assert_dict_good(v_tuple, input_dict, ret_dict, parabolic)


def test_parabolic_projection_keeps_trailing_singleton_block():
    from schubmult import Permutation, schubmult_q
    from schubmult._scripts.schubmult_q import main
    from schubmult.mult.quantum_double import apply_peterson_woodward

    u = Permutation([1, 2, 4, 3])
    full_flag = schubmult_q({u: 1}, u)
    expected = {w: c for w, c in apply_peterson_woodward(full_flag, [1, 2], n=4).items() if c != 0}
    old_cutoff = apply_peterson_woodward(full_flag, [1, 2])
    actual = main(
        [
            "schubmult_q",
            "--parabolic",
            "3",
            "1",
            "--code",
            "0",
            "0",
            "1",
            "-",
            "0",
            "0",
            "1",
            "--display-mode",
            "raw",
        ]
    )

    assert any(len(w) == 4 for w in expected)
    assert not any(len(w) == 4 and c != 0 for w, c in old_cutoff.items())
    assert actual == expected


@pytest.mark.parametrize("script", ["schubmult_q", "schubmult_q_double", "grothmult_q", "grothmult_q_double"])
def test_explicit_full_flag_rank(script):
    from importlib import import_module

    from schubmult import Permutation
    from schubmult.abc import beta, q, y

    main = import_module(f"schubmult._scripts.{script}").main
    identity, s = Permutation([]), Permutation([2, 1])
    args = [script, "2", "1", "-", "2", "1", "--display-mode", "raw"]
    assert Permutation([3, 1, 2]) in main(args)

    expected = {identity: q[1]}
    if script == "schubmult_q_double":
        expected[s] = y[2] - y[1]
    elif script == "grothmult_q_double":
        expected = {identity: q[1] * (1 + beta * y[1]) / (1 + beta * y[2]), s: -(y[2] - y[1]) / (1 + beta * y[2])}
    assert main([*args, "--parabolic", "1", "1"]) == expected
    assert main([script, "1", "-", "1", "--parabolic", "1", "--display-mode", "raw"]) == {identity: 1}


@pytest.mark.parametrize(
    ("typ", "rank", "u", "v", "ring"),
    [
        ("B", 2, [2, 1], [2, 1], "QSBx"),
        ("C", 2, [-1], [-1], "QSCx"),
        ("D", 3, [2, 1], [2, 1], "QSDx"),
    ],
)
def test_quantum_classical_cli_matches_ring(typ, rank, u, v, ring):
    import schubmult
    from schubmult._scripts.schubmult_q import main

    argv = ["schubmult_q", "--type", typ, "--rank", str(rank), *map(str, u), "-", *map(str, v), "--display-mode", "raw"]
    quantum_ring = getattr(schubmult, ring)
    assert main(argv) == dict(quantum_ring(u, rank) * quantum_ring(v, rank))


def test_quantum_classical_parabolic_cli_matches_ring():
    from schubmult import QSCx
    from schubmult._scripts.schubmult_q import main

    argv = ["schubmult_q", "--type", "C", "-2", "-1", "-", "-2", "-1", "--parabolic", "2", "--display-mode", "raw"]
    expected = QSCx([-2, -1], 2, parabolic=(1,)) * QSCx([-2, -1], 2, parabolic=(1,))
    assert main(argv) == dict(expected)


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--type", "C", "-1", "-", "-1"], "--rank is required"),
        (["--rank", "2", "2", "1", "-", "2", "1"], "--rank is only supported"),
        (["--type", "C", "--rank", "3", "-2", "-1", "-", "-2", "-1", "--parabolic", "2"], "--rank must equal"),
        (["--type", "D", "--rank", "2", "-1", "-2", "-", "2", "1"], "type D requires rank at least 3"),
        (["--type", "C", "--rank", "1", "2", "1", "-", "2", "1"], "exceed the ambient rank"),
        (["--type", "B", "--rank", "2", "--basic-pieri", "2", "1", "-", "2", "1"], "--basic-pieri is only supported"),
    ],
)
def test_quantum_classical_cli_rejects_invalid_rank_options(capsys, args, message):
    from schubmult._scripts.schubmult_q import main

    with pytest.raises(SystemExit) as exc_info:
        main(["schubmult_q", *args])
    assert exc_info.value.code == 2
    assert message in capsys.readouterr().err


def test_full_flag_quantum_k_power_stays_in_rank_two():
    from schubmult import Permutation
    from schubmult._scripts.grothmult_q import main
    from schubmult.abc import q

    # In QK(Fl_2), G_21^2 = q_1, so the fourth power cannot contain q_2.
    args = ["grothmult_q", "2", "1", "-", "2", "1", "-", "2", "1", "-", "2", "1"]
    assert main([*args, "--parabolic", "1", "1", "--display-mode", "raw"]) == {Permutation([]): q[1]**2}


if __name__ == "__main__":
    test_with_same_args_exec()
