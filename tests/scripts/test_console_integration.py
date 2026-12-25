"""Integration tests for the installed console-script entry points."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


PRODUCT_OUTPUTS = [
    ("schubmult_py", ["1 (3, 1, 2)"]),
    ("grothmult_py", ["1 (3, 1, 2)"]),
    (
        "schubmult_double",
        [
            "(2, 1) -y_1 + y_2",
            "(3, 1, 2) 1",
        ],
    ),
    (
        "grothmult_double",
        [
            "(2, 1) -(-y_1 + y_2)/(1 + β*y_2)",
            "(3, 1, 2) (1 + β*y_1)/(1 + β*y_2)",
        ],
    ),
    (
        "schubmult_q",
        [
            "() q_1",
            "(3, 1, 2) 1",
        ],
    ),
    (
        "grothmult_q",
        [
            "() q_1",
            "(1, 3, 2) β*q_1",
            "(3, 1, 2) 1",
        ],
    ),
    (
        "schubmult_q_double",
        [
            "() q_1",
            "(2, 1) -y_1 + y_2",
            "(3, 1, 2) 1",
        ],
    ),
    (
        "grothmult_q_double",
        [
            "() q_1*(1 + β*y_1)/(1 + β*y_2)",
            "(1, 3, 2) β*q_1*(1 + β*y_1)/(1 + β*y_2)",
            "(2, 1) -(-y_1 + y_2)/(1 + β*y_2)",
            "(3, 1, 2) (1 + β*y_1)/(1 + β*y_2)",
        ],
    ),
]

SCRIPTS = [script for script, _ in PRODUCT_OUTPUTS]
PRODUCT_ARGS = ["2", "1", "-", "2", "1"]


def run_console_script(script, *args):
    """Run an installed script in a fresh process, including its generated launcher."""
    search_path = os.pathsep.join([str(Path(sys.executable).parent), os.environ.get("PATH", "")])
    executable = shutil.which(script, path=search_path)
    assert executable is not None, f"Console script {script!r} is not installed for {sys.executable}"
    return subprocess.run(
        [executable, *args],
        capture_output=True,
        encoding="utf-8",
        env={**os.environ, "PYTHONUTF8": "1"},
        check=False,
        timeout=60,
    )


@pytest.mark.parametrize(("script", "expected_lines"), PRODUCT_OUTPUTS)
def test_product_through_console_script(script, expected_lines):
    result = run_console_script(script, *PRODUCT_ARGS)

    assert result.returncode == 0, result.stderr
    assert [" ".join(line.split()) for line in result.stdout.splitlines()] == expected_lines


def test_quantum_classical_through_console_script():
    result = run_console_script("schubmult_q", "--type", "C", "--rank", "2", "-1", "-", "-1")

    assert result.returncode == 0, result.stderr
    assert [" ".join(line.split()) for line in result.stdout.splitlines()] == ["() q_1", "(-2, 1) 2"]


@pytest.mark.parametrize("script", SCRIPTS)
def test_no_print_through_console_script(script):
    result = run_console_script(script, *PRODUCT_ARGS, "--no-print")

    assert result.returncode == 0, result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize("script", SCRIPTS)
def test_invalid_option_exits_with_usage_error(script):
    result = run_console_script(script, *PRODUCT_ARGS, "--not-a-real-option")

    assert result.returncode == 2
    assert result.stdout == ""
    assert "usage:" in result.stderr
    assert "unrecognized arguments: --not-a-real-option" in result.stderr
