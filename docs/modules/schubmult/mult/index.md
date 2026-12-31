<a id="schubmult.mult"></a>

# schubmult.mult

Multiplication algorithms for Schubert polynomials.

This module provides kernels for computing products of Schubert polynomials
in various settings:

- schubmult_py: Ordinary (single) Schubert polynomial multiplication
- schubmult_double: Double Schubert polynomial multiplication
- schubmult_q: Quantum Schubert polynomial multiplication
- schubmult_q_double: Quantum double Schubert polynomial multiplication
- grothmult_double: Double Grothendieck multiplication
- grothmult_q_double: Quantum double Grothendieck multiplication
- grothmult_q: Quantum (single) Grothendieck multiplication
- schubmult_classical_double: Type B/C/D (double) Schubert multiplication via Ikeda–Mihalcea–Naruse polynomials
- schubmult_classical_py: Single type B/C/D Schubert multiplication from Pieri vehicles
- schubmult_classical_q: Fixed-rank B/C/D quantum products via Sage-free Peterson localization
- grothmult_classical: Type B/C/D K-theoretic (single and double Grothendieck) multiplication via Kirillov–Naruse polynomials

Also includes positivity utilities (posify, compute_positive_rep, groth_posify, groth_posify_many) for root-based and FGL representations.
Exports resolve lazily (PEP 562) so that importing one kernel does not load all the others.

