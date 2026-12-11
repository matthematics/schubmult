"""Basis-preserving conversions for native type A rings with a Sage counterpart."""

from sage.combinat.schubert_polynomial import SchubertPolynomialRing, SchubertPolynomialRing_xbasis
from sage.rings.rational_field import QQ

from schubmult.rings.schubert.double_grothendieck_ring import DoubleGrothendieckRing
from schubmult.rings.schubert.grothendieck_ring import GrothendieckRing
from schubmult.rings.schubert.parabolic_quantum_double_schubert_ring import ParabolicQuantumDoubleSchubertRing
from schubmult.rings.schubert.quantum_double_schubert_ring import QuantumDoubleSchubertRing
from schubmult.symbolic import Symbol, sympify
from schubmult.symbolic.poly.variables import GeneratingSet, ZeroGeneratingSet

from ._common import SchubmultBackedRing, to_sage_perm, to_schubmult_perm
from ._convert import _SCHUB_NAME, coefficient_from_sage, polynomial_coefficient, polynomial_scalars
from .double_schubert import DoubleSchubertPolynomialRing
from .grothendieck import BETA, BETA_VARIABLE, DoubleGrothendieckPolynomialRing, GrothendieckPolynomialRing
from .quantum_schubert import QuantumDoubleSchubertPolynomialRing, QuantumSchubertPolynomialRing


def _parent(ring, coeffs=()):
    alphabet = ring.coeff_genset
    if not isinstance(ring.genset, GeneratingSet) or not isinstance(alphabet, GeneratingSet | ZeroGeneratingSet | type(None)):
        raise NotImplementedError("Sage conversion requires ordinary indexed alphabets")
    letter = alphabet.label if alphabet is not None else None
    groth = isinstance(ring, GrothendieckRing | DoubleGrothendieckRing)
    if groth and ring.beta != Symbol(BETA):
        raise NotImplementedError("The Sage Grothendieck parent uses the formal parameter beta, not a specialization")
    if isinstance(ring, QuantumDoubleSchubertRing) and ring.q_var != GeneratingSet("q"):
        raise NotImplementedError("The Sage quantum Schubert parent uses the quantum alphabet q")
    parabolic = tuple(ring.index_comp) if isinstance(ring, ParabolicQuantumDoubleSchubertRing) else None
    quantum = parabolic is not None or isinstance(ring, QuantumDoubleSchubertRing)
    if letter is None:
        extra_symbols = {
            str(symbol)
            for coeff in coeffs
            for symbol in sympify(coeff).free_symbols
            if not (groth and str(symbol) == BETA)
            and not (quantum and _SCHUB_NAME.fullmatch(str(symbol)) and _SCHUB_NAME.fullmatch(str(symbol))[1] == "q")
        }
        R, named = polynomial_scalars(extra_symbols, shift=1)
        if groth:
            parent = GrothendieckPolynomialRing(R)
        elif quantum:
            parent = QuantumSchubertPolynomialRing(R, parabolic=parabolic)
        else:
            return SchubertPolynomialRing(R)
        parent._extra_sage_coeffs = {key: named[key] for key in extra_symbols}
        return parent

    if groth and letter == "beta":
        raise ValueError("The Sage double Grothendieck parent reserves the beta alphabet")
    letters = {"y", "z", letter}
    for c in coeffs:
        for symbol in sympify(c).free_symbols:
            match = _SCHUB_NAME.fullmatch(str(symbol))
            if groth and str(symbol) == BETA:
                continue
            if match is None or int(match[2]) == 0:
                raise ValueError(f"{symbol} is not a one-based coefficient variable of {ring}")
            if groth and match[1] == "beta":
                raise ValueError("The Sage double Grothendieck parent reserves the beta alphabet")
            letters.add(match[1])
    if groth:
        return DoubleGrothendieckPolynomialRing(QQ, letter, letters)
    if quantum:
        return QuantumDoubleSchubertPolynomialRing(QQ, letter, letters, parabolic=parabolic)
    return DoubleSchubertPolynomialRing(QQ, letter, letters)


def to_sage(ring, elem):
    """Keep the permutation basis, translating coefficients into the target parent's convention."""
    parent = _parent(ring, () if elem is None else elem.values())
    if elem is None:
        return parent
    if isinstance(parent, SchubmultBackedRing):
        if isinstance(ring, ParabolicQuantumDoubleSchubertRing):
            if tuple(elem.ring.index_comp) != tuple(ring.index_comp):
                raise TypeError("Parabolic block sizes do not match")
            for w in elem:
                parent._check_basis_perm(to_sage_perm(w))
        return parent._convert_dict(elem)
    R, named = polynomial_scalars(elem.values(), shift=1)
    return SchubertPolynomialRing(R).sum_of_terms((to_sage_perm(w), polynomial_coefficient(c, R, named)) for w, c in elem.items())


def from_sage(ring, elem):
    """Read coordinates only in the matching family, alphabet and parabolic; never relabel another basis."""
    target = _parent(ring)
    source = elem.parent() if hasattr(elem, "parent") else None
    if isinstance(target, SchubmultBackedRing):
        if not isinstance(source, SchubmultBackedRing) or not target._same_kind(source) or target._alphabet != source._alphabet:
            raise TypeError(f"Expected a Sage element in the basis of {target}")
    elif not isinstance(source, SchubertPolynomialRing_xbasis):
        raise TypeError("Expected a Sage Schubert polynomial")
    aliases = {"beta": BETA} if isinstance(ring, GrothendieckRing | DoubleGrothendieckRing) else {}
    if isinstance(ring, DoubleGrothendieckRing) and target._alphabet is not None:
        aliases[BETA_VARIABLE] = BETA
    return ring.from_dict({to_schubmult_perm(w): coefficient_from_sage(c, shift=1, aliases=aliases) for w, c in elem})
