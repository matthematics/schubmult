"""Exercise the actual Sage launcher, which can run scripts as sage.all."""

import shutil
import subprocess
from pathlib import Path

import pytest


def test_quantum_rule_sage_cli():
    sage = shutil.which("sage")
    if not sage:
        pytest.skip("Sage CLI not installed")
    script = Path(__file__).resolve().parents[2] / "examples" / "quantum_schubert_double_rule.sage"
    result = subprocess.run([sage, str(script), "4132", "2143", "1432"], capture_output=True, text=True, check=True, timeout=60)
    assert "Degree d=(1, 0, 0); quantum monomial q1" in result.stdout
    assert "Mixed c^{t,d}(y;z): (y1 - z3) + (y3 - z2) + (y4 - z1)" in result.stdout
    assert "Equivariant c^{t,d}(y;y): (y3 - y2) + (y4 - y3)" in result.stdout
