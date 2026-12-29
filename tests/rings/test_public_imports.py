def test_star_import_works():
    namespace = {}
    exec("from schubmult import *", namespace, namespace)
    assert "Sx" in namespace
    assert "DSx" in namespace
    assert "Permutation" in namespace


def test_sage_conversion_is_optional(monkeypatch):
    import sys

    import pytest

    from schubmult import DGx, DSCx, DSx, FA, Gx, QDSx, QSym, Sx
    from schubmult.rings.base_ring import BaseRing, BaseRingElement
    from schubmult.rings.polynomial_algebra import Key

    monkeypatch.setitem(sys.modules, "sage", None)
    for R in (Sx, DSx([]).ring, Gx, DGx([]).ring, QDSx([]).ring, DSCx([]).ring, DSCx([]).ring.schur_ring, Key, FA, QSym()):
        with pytest.raises(ImportError, match="SageMath"):
            R.to_sage()
        with pytest.raises(ImportError, match="SageMath"):
            R.zero.to_sage()
        with pytest.raises(ImportError, match="SageMath"):
            R.from_sage(None)
    for R in (BaseRing(), DSx([], down=True).ring):
        with pytest.raises(NotImplementedError):
            R.to_sage()
        with pytest.raises(NotImplementedError):
            R.from_sage(None)
    with pytest.raises(NotImplementedError):
        BaseRingElement().to_sage()
    with pytest.raises(NotImplementedError):
        DSx([2, 1], down=True).to_sage()
