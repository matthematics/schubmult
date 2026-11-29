import re
from ast import literal_eval

import pytest

from schubmult.utils.test_utils import get_json, load_json_test_names
from schubmult.utils.parsing import parse_coeff
from schubmult import DSBx, DSCx, DSDx, GeneratingSet

def check_positive(v, coprod, same, var_r):
    # if same, should be no minus signs
    from schubmult.symbolic import expand, sympify

    from schubmult import compute_positive_rep
    var2 = GeneratingSet("y")
    var3 = GeneratingSet("z")
    import sys
    # print(f"{var2=} {var3=}",file=sys.stderr)

    if same:
        if coprod:
            subs_dict = {var_r[i]: -var_r[i] for i in range(1, 100)}
            v = expand(sympify(v).subs(subs_dict))
        return str(v).find("-") == -1
    try:
        if int(v) > 0:
            return True
    except Exception:
        pass
    work = str(v)
    work = re.sub(r"[)] [+] [(]|[)][*][(]", "|", work)
    work = re.sub(r"\s[(]|[)]", "", work)

    vals = [val for val in work.split("|")]

    for i in range(len(vals)):
        if vals[i].find("*(") == -1:
            vals[i] = re.sub(r"[)]|[(]", "", vals[i])

    #print(f"{vals=}", file=sys.stderr)
    for val in vals:
        if val.find("(") != -1:
            val += ")"
        try:
            if int(val) >= 0:
                continue
        except ValueError:
            pass
        sym_val = expand(parse_coeff(val))
        #print(f"{sym_val=} not an int", file=sys.stderr)
        if coprod:
            assert expand(sym_val) == expand(
                compute_positive_rep(sym_val, var3, var2),
            )
        else:
            assert expand(sym_val) == expand(
                compute_positive_rep(sym_val, var2, var3),
            )
    #print(f"Donebaby {coprod=}", file=sys.stderr)
    return True


def assert_dict_good(
    v_tuple,
    input_dict,
    ret_dict,
    coprod,
    indices,
    same=True,
    display_positive=False,
):
    # print(f"{input_dict=}")
    from schubmult import Permutation
    from schubmult.symbolic import expand, sympify
    import sys
    from schubmult import schub_coprod_double, schubmult_double

    var_a = GeneratingSet("y")
    var_b = GeneratingSet("z")

    if coprod:
        coeff_dict = schub_coprod_double(v_tuple, indices, var2=var_a, var3=var_a if same else var_b)
    else:
        coeff_dict = schubmult_double(input_dict, v_tuple, var2=var_a, var3=var_a if same else var_b)
    # for k in ret_dict.keys():
    #     # print(f"{k=} {type(k)=} {type(k[0])=} {type(k[1])=} {type(ret_dict[k])=}")
    #print(f"{coeff_dict=}",file=sys.stderr)
    # print(f"{ret_dict=}")
    var_r = GeneratingSet("r")
    if same and display_positive:
        assert all(check_positive(v, coprod, same, var_r) for v in ret_dict.values())
        roots = {var_r[i]: var_a[i + 1] - var_a[i] for i in range(1, 100)}
        ret_dict = {k: sympify(v).xreplace(roots) for k, v in ret_dict.items()}
    for k, v in coeff_dict.items():
        if expand(v) == 0:
            assert (k not in ret_dict) or (expand(v) == expand(ret_dict[k]))
        else:
            #print(f"{k=} {type(k[0])=} {type(k[1])=} {coeff_dict[k]=}")
            assert expand(v) == expand(ret_dict[k])
    for k in ret_dict.keys():
        if display_positive and not same:
            assert check_positive(ret_dict[k], coprod, same, var_r)
        v = coeff_dict[k]
        # v = sympify(v).xreplace(subs_dict2)
        assert expand(v) == expand(ret_dict[k])


def parse_ret(lines, ascode, coprod, unformat):
    import sys

    from schubmult import permtrim, uncode
    from schubmult import Permutation

    ret_dict = {}
    if not coprod:
        for line in lines:
            try:
                k, v = line.lstrip().split("  ")
            except Exception:
                continue
            try:
                v = unformat(v)
            except Exception:
                continue            
            ret_dict[(Permutation(literal_eval(k)) if not ascode else (uncode(literal_eval(k))))] = v
    else:
        for line in lines:
            line = str(line)
            charo = "[" if ascode else "("
            charc = "]" if ascode else ")"
            first_split = "\\) +\\(" if not ascode else "\\] +\\["
            second_split = ")  " if not ascode else "]  "
            jn = ")," if not ascode else "],"
            try:
                s, vf = re.split(first_split, line, maxsplit=1)
                f, v = vf.split(second_split, maxsplit=1)  # re.split(second_split, vf)
                evlaf = f"({charo}{f + jn + s}{charc})"
                k1, k2 = literal_eval(evlaf)
                if ascode:
                    k1 = uncode(k1)
                    k2 = uncode(k2)
                    # print("uncoded")
                # print(f"{k1=} {k2=}")
                k = (Permutation(k2), Permutation(k1))
            except Exception as e:
                # print(f"boingfish {line=} {e=}", file=sys.stderr)
                continue
            try:
                v = unformat(v)                
            except Exception as e:
                # print(f"bingfish {line=} {v=} {e=}", file=sys.stderr)
                continue            
            ret_dict[k] = v
            #print(f"ret_dict[{k=}] = {v} {type(k)=} {type(k[0])=} {type(ret_dict[k])=}")
    return ret_dict


#
base_dir = "schubmult_double"

json_files_data_args = load_json_test_names(base_dir)


@pytest.mark.parametrize("json_file", json_files_data_args)
def test_with_same_args_exec(capsys, json_file):
    from schubmult import permtrim, uncode

    args = get_json(f"{base_dir}/{json_file}")
    # print(f"{json_file=} {args=} input_data")
    from schubmult._scripts.schubmult_double import main
    from schubmult import Permutation

    mult = args["mult"]  # noqa: F841
    mulstring = args["mulstring"]  # noqa: F841

    perms = args["perms"]

    ascode = args["ascode"]
    coprod = args["coprod"]
    same = args["same"]
    msg = args["msg"]  # noqa: F841
    down = args["down"]  # noqa: F841
    display_positive = args["display_positive"]
    pr = args["pr"]  # noqa: F841
    disp_mode = args["disp_mode"]

    from latex2sympy2_extended import latex2sympy
    from schubmult.symbolic import sympify

    unformat = {"basic": lambda v: parse_coeff(v), "latex": lambda v: parse_coeff(str(latex2sympy(v)))}
    # print(f"{args=}")
    # print(f"{args['cmd_line']=}")
    ret_dict = main(args["cmd_line"])
    lines = capsys.readouterr()
    lines = str(lines.out).split("\n")

    if disp_mode != "raw":
        ret_dict = parse_ret(lines, ascode, coprod, unformat[disp_mode])
    elif coprod:
        if ascode:
            ret_dict = {((uncode(list(k[0]))), (uncode(list(k[1])))): v for k, v in ret_dict.items()}
        else:
            ret_dict = {((Permutation(k[0])), (Permutation(list(k[1])))): v for k, v in ret_dict.items()}
    elif ascode:
        ret_dict = {uncode(list(k)): v for k, v in ret_dict.items()}
    v_tuple = (Permutation(perms[1]) if not ascode else uncode(perms[1])) if not coprod else (Permutation(perms[0]) if not ascode else (uncode(perms[0])))
    input_dict = {(permtrim(perms[0])) if not ascode else (permtrim(uncode(perms[0]))): 1}
    indices = tuple(perms[1])    
    assert_dict_good(v_tuple, input_dict, ret_dict, coprod, indices, same, display_positive)


@pytest.mark.parametrize(("typ", "index", "basis"), [("B", [-1], DSBx), ("C", [-1], DSCx), ("D", [-2, -1], DSDx)])
def test_classical_double_cli(typ, index, basis):
    from schubmult._scripts.schubmult_double import main
    from schubmult.abc import y, z

    args = ["schubmult_double", "--type", typ, "--display-mode", "raw", *map(str, index)]
    assert main([*args, "-", *map(str, index)]) == dict(basis(index) * basis(index))

    assert main([*args, "-", "2", "1", "-", "2", "1", "--mixed-var"]) == dict(basis(index, y) * basis([2, 1], z) * basis([2, 1], z))


def test_classical_double_cli_mixed_display(capsys):
    from schubmult._scripts.schubmult_double import main

    assert main(["schubmult_double", "--type", "C", "-1", "-", "2", "1", "--mixed-var"]) == 0
    assert [line.strip() for line in capsys.readouterr().out.splitlines()] == ["(-1,)  y_1 - z_1", "(-2, 1)  1", "(2, -1)  1"]


@pytest.mark.parametrize("solver", ["default", "cbc"])
@pytest.mark.parametrize(
    ("typ", "perms", "expected"),
    [
        ("B", ["-1", "-", "-1"], ["(-1,)  y_1", "(-2, 1)  1"]),
        ("C", ["-1", "-", "-1"], ["(-1,)  2*y_1", "(-2, 1)  2"]),
        (
            "D",
            ["-2", "-1", "3", "-", "-3", "2", "-1"],
            [
                "(-2, 3, -1)  (y_1 + y_2)*(y_1 - z_2) + (y_1 + y_2)*(y_2 - z_1)",
                "(-3, 2, -1)  (y_1 - z_1) + (y_3 - z_2) + (y_1 + y_2)",
                "(-4, 2, -1, 3)  1",
                "(-3, 1, -2)  1",
            ],
        ),
    ],
)
def test_classical_double_cli_displays_mixed_positive_form(capsys, monkeypatch, solver, typ, perms, expected):
    import ast

    import pulp

    from schubmult._scripts.schubmult_double import main
    from schubmult.abc import y, z
    from schubmult.symbolic import expand

    if solver == "cbc":
        monkeypatch.setattr(pulp.HiGHS_CMD, "available", lambda self: False)

    generators = {y[i] - z[j] for i in range(1, 4) for j in range(1, 3)}
    if typ == "D":
        generators |= {y[i] + y[j] for i in range(1, 4) for j in range(i + 1, 4)}
    else:
        generators.update(y[i] for i in range(1, 4))

    # The AST retains parentheses that symbolic parsing flattens in sums of generators.
    def is_positive(node):
        if parse_coeff(ast.unparse(node)) in generators:
            return True
        if isinstance(node, ast.Constant):
            return isinstance(node.value, int) and node.value >= 0
        if not isinstance(node, ast.BinOp):
            return False
        if isinstance(node.op, (ast.Add, ast.Mult)):
            return is_positive(node.left) and is_positive(node.right)
        return (
            isinstance(node.op, ast.Pow)
            and isinstance(node.right, ast.Constant)
            and isinstance(node.right.value, int)
            and node.right.value >= 0
            and is_positive(node.left)
        )

    assert main(["schubmult_double", "--type", typ, "--mixed-var", "--display-positive", *perms]) == 0
    lines = [line.strip() for line in capsys.readouterr().out.splitlines()]
    assert len(lines) == len(expected)
    for line, expected_line in zip(lines, expected):
        index, coefficient = line.split("  ", 1)
        expected_index, expected_coefficient = expected_line.split("  ", 1)
        assert index == expected_index
        assert expand(parse_coeff(coefficient) - parse_coeff(expected_coefficient)) == 0
        assert is_positive(ast.parse(coefficient, mode="eval").body), coefficient


def test_classical_double_cli_expands_coefficients_only_on_request():
    from schubmult import SignedPermutation
    from schubmult._scripts.schubmult_double import main
    from schubmult.abc import y, z

    args = ["schubmult_double", "--type", "B", "--display-mode", "raw", "-1", "--mult", "(y_1-z_1)**2"]
    assert main(args) == {SignedPermutation([-1]): (y[1] - z[1]) ** 2}
    assert main([*args, "--expand"]) == {SignedPermutation([-1]): y[1] ** 2 - 2 * y[1] * z[1] + z[1] ** 2}


# r_0 = y_1 (B), 2 y_1 (C), y_1 + y_2 (D) and r_i = y_{i+1} - y_i; the C case (1, -2) cancels the half in y_2 = r_0/2 + r_1.
@pytest.mark.parametrize(
    ("typ", "perms", "index", "expected"),
    [
        ("B", ["-2", "1", "-", "1", "-2"], [1, -3, 2], "r_0 + 2*r_1 + r_2"),
        ("C", ["-2", "1", "-", "1", "-2"], [1, -3, 2], "r_0 + 4*r_1 + 2*r_2"),
        ("C", ["-2", "1", "-", "1", "-2"], [1, -2], "(r_0 + 2*r_1)*r_1"),
        ("D", ["-1", "-2", "-", "-1", "-2"], [-1, -2], "r_0*r_1"),
        ("D", ["-1", "-2", "-", "-1", "-2"], [-1, -3, 2], "r_0 + r_1 + r_2"),
    ],
)
def test_classical_double_cli_same_var_positive_in_roots(typ, perms, index, expected):
    from schubmult import SignedPermutation
    from schubmult._scripts.schubmult_double import main
    from schubmult.symbolic import expand

    result = main(["schubmult_double", "--type", typ, "--display-mode", "raw", "--display-positive", *perms])
    assert expand(result[SignedPermutation(index)] - parse_coeff(expected)) == 0
    assert all("-" not in str(v) for v in result.values())


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--type", "B", "-1", "--code"], "--code is only supported for type A"),
        (["--type", "D", "2", "1", "-", "-1"], "even number of negative entries"),
    ],
)
def test_classical_double_cli_errors(capsys, args, message):
    from schubmult._scripts.schubmult_double import main

    with pytest.raises(SystemExit) as exc_info:
        main(["schubmult_double", *args])
    assert exc_info.value.code == 2
    assert message in capsys.readouterr().err


if __name__ == "__main__":
    # test_coeff_equal_exec()
    class fope:
        pass
    spoingle = fope()
    st = ""
    with(open("floil","r")) as f:
        st = str(f.read())
    boing = fope()
    boing.out = st
    spoingle.readouterr = lambda: boing
    test_with_same_args_exec(spoingle,
                            "schubmult_double_mixed-var_display-positive_coprod_code_1_0_2_0_1T2_4_display-mode_latex")
