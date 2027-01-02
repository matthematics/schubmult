# schubmult

**Fast Schubert calculus in Python: Littlewood-Richardson coefficients, Schubert/Grothendieck rings, and the combinatorics behind them.**

[![PyPI](https://img.shields.io/pypi/v/schubmult)](https://pypi.org/project/schubmult/)
[![Docs](https://img.shields.io/badge/docs-matthematics.github.io%2Fschubmult-blue)](https://matthematics.github.io/schubmult/)
[![License: GPL v3](https://img.shields.io/badge/license-GPLv3-blue.svg)](LICENSE)

`schubmult` multiplies single, double, quantum, and quantum double Schubert polynomials (with parabolic variants), expands products in the Schubert basis, and gives you the combinatorial objects that index them: permutations, RC graphs (pipe dreams), bumpless pipe dreams, tableaux, and their crystal structures. It is built on [SymEngine](https://github.com/symengine/symengine.py) for speed and [SymPy](https://www.sympy.org/) for display, so results drop straight into SymPy or Sage.

**Documentation:** <https://matthematics.github.io/schubmult/>

**Citation:** [How to cite](#how-to-cite)

---

## Installation

```bash
pip install schubmult
```

Development version:

```bash
pip install git+https://github.com/matthematics/schubmult.git
```

Requires Python 3.10+. To build the documentation locally, install the `docs` extra: `pip install -e ".[docs]"`.

## Quick start

### Python

```python
from schubmult import Sx, DSx, QSx, QDSx, Gx, DGx, QDGx, Permutation
from schubmult.abc import x, y, z

# Ordinary Schubert polynomials: S_312 * S_132 = S_321 + S_4123
Sx([3, 1, 2]) * Sx([1, 3, 2])
# 𝔖_(3, 2, 1)(x) + 𝔖_(4, 1, 2, 3)(x)

# Expand to a polynomial, or go the other way
Sx([3, 1, 2]).expand()                       # x_1**2
Sx.from_expr(x[1]**2 + x[1] * x[2])          # 𝔖_(2, 3, 1)(x) + 𝔖_(3, 1, 2)(x)

# Double Schubert polynomials S_w(x; y); coefficients are polynomials in y
DSx([1, 3, 2]) * DSx([1, 3, 2])
# (-y_2 + y_3)*𝔖_(1, 3, 2)(x; y) + 𝔖_(1, 4, 2, 3)(x; y) + 𝔖_(2, 3, 1)(x; y)

# Mixed variables: S_w(x; y) * S_v(x; z)
DSx([1, 3, 2]) * DSx([2, 1, 3], z)
# (y_1 - z_1)*𝔖_(1, 3, 2)(x; y) + 𝔖_(2, 3, 1)(x; y) + 𝔖_(3, 1, 2)(x; y)

# Quantum Schubert polynomials
QSx([2, 1, 3]) * QSx([2, 1, 3])              # q_1 + 𝕼𝔖_312(x)

# Quantum double Schubert polynomials
QDSx([2, 1, 3]) * QDSx([2, 1, 3])
# q_1 + (-y_1 + y_2)*𝕼𝔖_21(x; y) + 𝕼𝔖_312(x; y)

# Grothendieck polynomials (K-theory)
Gx([2, 1, 3]) * Gx([2, 1, 3])                # 𝔊_(3, 1, 2)(x)

# Double Grothendieck polynomials; .simplify() puts the rational coefficients in y, β in normal form
(DGx([1, 3, 2]) * DGx([2, 1, 3])).simplify()
# β*𝔊_(3, 2, 1)(x; y) + 𝔊_(2, 3, 1)(x; y) + 𝔊_(3, 1, 2)(x; y)
(DGx([2, 1, 3]) * DGx([2, 1, 3])).simplify()
# (y_1 - y_2)*𝔊_(2, 1)(x; y)   (y_1*β + 1)*𝔊_(3, 1, 2)(x; y)
# -------------------------- + -----------------------------
#         y_2*β + 1                      y_2*β + 1

# Quantum double Grothendieck polynomials (proved type A equivariant quantum K-Pieri rule)
g = QDGx([1, 3, 2], beta=-1)
h = QDGx([2, 1, 3], beta=-1)
product = (g * h).simplify()                 # multiplication uses the combinatorial kernel
product.expand()                           # explicit Lenart--Maeno quantum polynomials
g * QDGx([2, 1, 3], "z", beta=-1)           # mixed coefficient alphabets

# Permutations use one-line notation; Lehmer codes are available too
w = Permutation([3, 1, 4, 2])
w.code, w.inv, w.descents()                  # ([2, 0, 1], 3, {0, 2})
```

Ring objects: `Sx` (single), `DSx` (double), `QSx`/`QDSx` (quantum, quantum double), `QPSx`/`QPDSx` (parabolic quantum), `Gx`/`DGx` (single/double Grothendieck). Elements are dictionaries `{Permutation: coefficient}` with `*`, `+`, `.expand()`, `.coproduct()`, and change of basis between them. The underlying multiplication kernels live in `schubmult.mult` (`single`, `double`, `quantum`, `quantum_double`, `groth`, `groth_double`).

Scalar division preserves the ring and basis: `Sx([2, 1]) / 2` has the exact coefficient
`1/2`. Nonzero coefficient expressions, such as `y[1] + 1`, are also valid divisors;
ring elements and polynomials in the primary `x` variables are not. Division by zero
raises `ZeroDivisionError`.

For names outside `schubmult.__all__`, top-level discovery skips names defined in multiple modules.
Import the intended object directly, for example `from schubmult.mult import grothmult_double`
or `from schubmult.rings.polynomial_algebra import Monomial`.

`QDGx` constructs stable quantum double Grothendieck elements, with symbolic beta by default.
It supports linear combinations, kernel multiplication, coefficient simplification, and explicit
polynomial expansion; `QDGx(w, "0")` uses the zero coefficient alphabet. The ring class is
`QuantumDoubleGrothendieckRing(x_alphabet, y_alphabet, beta=None)`. Arbitrary x-polynomial
conversion and coproducts are not implemented. Products retain permutations outside any chosen
finite symmetric group; a finite-flag comparison must handle those separately.

The type A quantum double Grothendieck multiplication formula is proved, including its
non-equivariant, classical (`q = 0`), and cohomological (`beta = 0`) specializations.

### Types B, C and D

Products, expansion, localization and mixed-basis conversion are all Sage-free. With SageMath
installed, `.to_sage()` also converts expansions to Sage's symmetric functions.

`DSBx`, `DSCx` and `DSDx` are the type B, C and D double Schubert polynomials of Ikeda--Mihalcea--Naruse
([arXiv:0810.1348](https://arxiv.org/abs/0810.1348)). Their non-equivariant (Billey--Haiman)
versions are `SBx`, `SCx` and `SDx`. The `S` marks these as Schubert polynomials, with the type A
`A` omitted because `Sx` is the package's default Schubert basis. A leading `D` marks the double
equivariant versions. All use signed one-line notation. Type D requires an **even number
of negative entries** (not an even underlying permutation). Its two fork generators are `[-2, -1]`
and `[2, 1]`; `[-1]` is not a type D index. The index object is still a `SignedPermutation`:
`w.inv` is its B/C length, and its type D length is `w.inv - w.sign_changes`.

```python
from schubmult import DSCx, DSBx, DSDx, SCx, SBx, SDx
from schubmult.abc import x

DSCx([-1]) * DSCx([2, 1])          # DSCx((-2, 1), y) + DSCx((2, -1), y)
DSCx([-1]) * DSCx([2, 1], "z")    # mixed y/z coefficients; result uses the left (y) basis
DSBx([-1]) * DSBx([-1])            # y_1*DSBx((-1,), y) + DSBx((-2, 1), y)
SCx([-1]) ** 2, SBx([-1]) ** 2     # 2*SCx((-2, 1)), SBx((-2, 1))
SDx([-2, -1]) ** 2                 # SDx((-3, -1, 2))
DSDx([-2, -1]).localize([-2, -1])  # y_1 + y_2
DSCx([2, -1]) * x[1]               # multiply by the z-variables x_i
DSCx([-2, 1]).as_mixed()            # {((2,), ()): 1, ((1,), ()): -y_1}, i.e. Q_2(x) - y_1 Q_1(x)
DSCx([-2, 1]).localize([-2, -1])   # 2*y_2*y_1 + 2*y_2**2, restriction to a torus-fixed point
DSCx([2, 1]).expand()              # x_1 - y_1 + Q[1]
(SCx([-1]) ** 2).expand()          # 2*Q[2], i.e. Q[1]**2
```

The polynomials live in Z[y] ⊗ Γ ⊗ Z[x], where Γ is spanned by Schur Q-functions in an auxiliary
alphabet (Schur P-functions in types B and D). Double products split the right IMN polynomial
into type A double Schubert polynomials and factorial Q/P rows. The kernel applies the former
using factorial elementary v-paths and the latter using triple Pieri in the output basis.
As in type A, products may include signed permutations outside W_n; drop these to
compute in Sp(2n)/B (type C), SO(2n+1)/B (type B), or SO(2n)/B (type D).

Multiplication allows different `coeff_genset` alphabets (including single/double mixtures), with
the result expressed in the left operand's basis. Both factors must have the same classical type and
primary generating set; their auxiliary Schur Q/P variables are shared. Coefficients remain
factored where possible; use `.expand(deep=False)` to expand just the coefficients. The
`schubmult_double --type B|C|D` CLI uses the same kernel; `--mixed-var` selects `z` for
every factor after the first.

`as_mixed()` gives the expansion as a dict `{(λ, b): f}`, where `λ` is a tuple and `b` is a `Permutation`. `.expand()` returns
`sum c_λ F_λ` as an element of `SchurQFunctionRing("Q")` in type C or `SchurQFunctionRing("P")` in
types B and D. Here the `c_λ` are expanded polynomials in x, y and any other coefficient alphabets.
Q/P functions are basis elements, not variables. Products use shifted Littlewood–Richardson
coefficients, so `.expand()` respects products:
`(SCx(w)**2).expand() == (SCx(w).expand()**2).expand()`. The parent is `DSCx([]).ring.schur_ring`;
if `F` is that ring, `F[2, 1]` is `F_(2,1)`. `.specialize(values)` substitutes finitely many values
for the auxiliary alphabet and returns an ordinary polynomial. For example,
`DSCx([2, 1]).expand().specialize([a, b])` is `2*a + 2*b + x_1 - y_1`.

With SageMath installed, `.to_sage()` returns the same expansion in Sage's Hall--Littlewood Q/P
basis at t = -1 (printed `HLQ`/`HLP`) over QQ[x, y] and any extra coefficient alphabets.
Indices are not shifted: schubmult's x_1 is Sage's x_1. To multiply Sage elements with different
alphabets, coerce them into a common parent, for example
`F = (a*b).to_sage().parent()` followed by `F(a.to_sage()) * F(b.to_sage())`.

#### Quantum flags (Sage-free)

`QSBx(w, rank)`, `QSCx(w, rank)` and `QSDx(w, rank)` are the type B/C/D
quantum Schubert classes of a signed permutation `w` in the rank-`rank` flag
variety; elements print as e.g. `QSCx((-2, 1), 2)`. Their ring is
`QuantumClassicalSchubertRing(rank, typ)`. They compute non-equivariant quantum products
in **fixed rank**, without SageMath. For complete flags, a divisor factor uses the
quantum Chevalley formula. Other nontrivial products use Peterson's isomorphism
and affine Grassmannian localization with exact rational arithmetic
([Lam--Shimozono](https://arxiv.org/abs/0705.1386)).

```python
from schubmult import QSCx, SignedPermutation

w = SignedPermutation([-1])
q = QSCx(w, 2).ring.q_var
QSCx(w, 2) ** 2                    # q_1 + 2*QSCx((-2, 1), 2)
assert QSCx(SignedPermutation([-2, 1]), 2) * QSCx(SignedPermutation([2, -1]), 2) == QSCx(SignedPermutation([-1, -2]), 2) + q[1] * q[2]
```

As for `SCx`/`SBx`/`SDx`, indices are signed one-line permutations; type D requires
even sign parity. Indices outside the specified rank are rejected, not projected.
The quantum variables `q[1], ..., q[rank]` correspond to finite nodes
`0, ..., rank-1`: the first node negates entry 1 in B/C, or is the `[-2, -1]`
fork in D; node 1 is `[2, 1]`. In particular, this is the reverse of Sage's
usual finite B/C/D node numbering. A custom quantum alphabet can be supplied
with `q_var="z"` or a `GeneratingSet`; elements then print as `QSCx((-2, 1), 2, z)`.

`schubmult.mult.quantum_classical_structure_constants(u, v, rank, typ)` returns
the raw integer data `{(SignedPermutation, exponent_tuple): coefficient}`, where
tuple entry `i` is the exponent of `q[i+1]`. `schubmult_classical_q` provides the
usual coefficient-dictionary multiplication interface. Affine computations use
the Sage-free `AffineSignedPermutation`, with the extra affine node numbered
`rank`.

For a **partial flag** `G/P`, pass `parabolic=J` to either constructor or kernel.
`J` lists the simple nodes **in the Levi subgroup**, not the omitted nodes or block
sizes. Basis indices must have no right descent in `J`. The surviving nodes, in
increasing order, receive consecutive variables starting at `q[1]`.

```python
from schubmult import QuantumClassicalSchubertRing, SignedPermutation

LG = QuantumClassicalSchubertRing(2, "C", parabolic=(1,))  # LG(2,4): omit node 0
pt = LG(SignedPermutation([-2, -1]))
assert pt * pt == LG.q_var[1] ** 2 * LG.one
```

For Lagrangian and maximal orthogonal Grassmannians (omit node 0 in B/C or
either fork node in D), the [Buch–Kresch–Tamvakis kernel theorem](https://arxiv.org/abs/math/0306388)
reduces each contributing degree to a classical intersection. The existing classical
B/C/D multiplication kernel computes it in the ambient flag basis: pullback from
the classical Grassmannian preserves the Schubert index, and stable terms outside
the rank vanish. Other partial flags use [Peterson–Woodward comparison](https://arxiv.org/abs/math/0206073)
on full-flag quantum coefficients, **not** ordinary restriction.

Localization uses bounded caches shared across products and computes rows only
for affine Grassmannian indices; it is still best suited to small ranks. These
are non-equivariant Schubert classes, not polynomial
representatives; `.expand()` is not implemented, while `.expand(deep=False)`
expands coefficients. Existing classical B/C/D rings are unchanged.

### Example: positive double Schubert coefficients

[examples/schubert_double_rule.sage](examples/schubert_double_rule.sage) takes two
factor permutations and a target in one-line notation. It computes the mixed and
equivariant coefficients separately by the positive node rule and prints each as
a sum of products of differences. Only SageMath is required.

```bash
sage examples/schubert_double_rule.sage 1432 2413 3412
```

Use commas for entries of 10 or more. Shorter permutations are padded with fixed points.

### Example: positive quantum double Schubert coefficients

[examples/quantum_schubert_double_rule.sage](examples/quantum_schubert_double_rule.sage)
computes the positive mixed and equivariant quantum coefficients for three permutations.
By default it lists all degree-eligible nonzero terms; use `--degree` to calculate one
multidegree. It prints each coefficient separately together with its quantum monomial.
For `--degree`, use Python in your SageMath environment because some `sage` launchers
intercept command-line options.

```bash
sage examples/quantum_schubert_double_rule.sage 213 213 123
python examples/quantum_schubert_double_rule.sage 132 132 123 --degree 0,1
```

Degrees are comma-separated in `q_1, ..., q_{n-1}` order, where `n` is the largest
permutation size (after padding). As in the classical script, permutations accept
comma-separated entries and shorter inputs are padded with fixed points. Only SageMath
is required.

### Paper examples: equivariant quantum K-theory

[examples/duan_khlaif_zou_qk.py](examples/duan_khlaif_zou_qk.py) computes all 156 distinct
explicit equivariant Schubert-class products in [Duan--Khlaif--Zou, arXiv:2606.15261v2](https://arxiv.org/abs/2606.15261v2):
Table 3.2 (Fl(3)), Appendix A.1 (Fl(4)), Appendix A.2 (Fl(1,3;4)), and Appendix A.3 (Fl(1,2;4)).
The script records printed page references and notes the repeated product in A.2 and the
omitted equivariant square in A.3. It generates new answers, rather than automatically comparing
against the paper's printed right-hand sides.

```bash
PYTHONPATH=src python examples/duan_khlaif_zou_qk.py --list
PYTHONPATH=src python examples/duan_khlaif_zou_qk.py --example fl4-04
PYTHONPATH=src python examples/duan_khlaif_zou_qk.py --section fl134
PYTHONPATH=src python examples/duan_khlaif_zou_qk.py --tex --output products.tex
```

It uses `QuantumDoubleGrothendieckRing` at `beta=-1` with `ChangeOfVariables` implementing
`z_i -> 1-1/y_i`, the paper's multiplicative equivariant-character convention. Finite-flag
projection removes stable terms outside `S_n`; partial flags additionally use the existing
Kato projection, with consecutive quantum-parameter indices. TeX output is a standalone
document using `\widetilde{\mathfrak{G}}_w(x;y)`. Add `--non-equivariant` to specialize the
selected products at `y_i=1`. The underlying equivariant quantum K-Pieri multiplication
rule is proved for type A.

### Paper examples: layered matchings for quantum Schubert products

[examples/quantum_placements/](examples/quantum_placements/) holds the four verification
scripts for the paper *Layered matchings for quantum Schubert products and affine
Grassmannian homology* (M. J. Samuel). Keep them in one directory; the second imports the first.

- `quantum_layers.py` builds the two-colour matching graph and counts odd source words.
  It needs only the standard library; `--verify 3 4` compares every term in those ranks
  with `schubmult`.
- `check_layered_trace.py` checks the boundary orders and the exact interpolation identity
  of the worked example (SageMath).
- `check_cech_monk.py` is an independent implementation by Laurent elimination, compared
  with quantum Monk tables; `--intervals` tests the closed interval formulas. Standard library only.
- `check_many_marks.py` evaluates the rank-six determinants for two and fifteen factors
  over a field of sixteen elements (SageMath).

```bash
python examples/quantum_placements/quantum_layers.py
PYTHONPATH=src python examples/quantum_placements/quantum_layers.py --verify 3 4
python examples/quantum_placements/check_cech_monk.py
python examples/quantum_placements/check_cech_monk.py --intervals
python examples/quantum_placements/check_layered_trace.py
python examples/quantum_placements/check_many_marks.py
```

Use the Python of your SageMath environment for the last two.

### Example: maximal principal specialization

[examples/max_principal_specialization.c](examples/max_principal_specialization.c) is a
standalone C/OpenMP program, independent of the Python package. It computes
u(n) = max over w in S_n of S_w(1,...,1) ([OEIS A284661](https://oeis.org/A284661)) by
exhaustive search and lists every maximizer, labeling layered permutations by their block sizes.

```bash
mkdir -p build
gcc -O3 -march=native -fopenmp -o build/max_principal_specialization examples/max_principal_specialization.c
build/max_principal_specialization 13
build/max_principal_specialization 6 --all
```

Splitting off the first row of a reduced pipe dream writes S_w(1^n) as a sum of values for
S_(n-1). The program stores these values for smaller symmetric groups and streams S_n. It skips w
when w^-1 is lexicographically smaller, and it skips w when a child-count bound falls below the
current best, so n = 13 needs about 4 GB. `--mem-gb` caps table memory, `--all` prints every value
for n <= 10, and `OMP_NUM_THREADS` sets the thread count.

### Generating sets

`GeneratingSet("x")` supports any nonnegative index, including indices above 100.
It starts with 10 cached symbols and grows geometrically on demand. Bounded slices
such as `x[1:151]` also generate the requested variables. `len(x)`, iteration,
negative indexing, and open-ended slices describe only the currently cached prefix;
use explicit slice bounds when a computation needs a particular number of variables.
The native multiplication kernels can request indices through their compiled
`MAXN` on the first call, without preloading variables in Python.
`CustomGeneratingSet` remains a finite sequence.

```python
from schubmult import ChangeOfVariables, GeneratingSet

x, t = GeneratingSet("x"), GeneratingSet("t")
change = ChangeOfVariables(x, t, lambda i, target: 1 - 1 / target[i])
change[150]                     # 1 - 1/t_150
change.subs(x[150] + x[1]**2)   # simultaneous substitution of source variables
```

### Command line

Each ring has a CLI. Permutations are space-separated, factors are separated by `-`:

```bash
schubmult_py 3 1 2 - 2 1 3                         # 1  (4, 1, 2, 3)
schubmult_py --code 2 0 - 1 0                      # same product via Lehmer codes
schubmult_py --type B 3 -1 -2 - 2 3 -4 1           # signed one-line notation; standalone - separates factors
schubmult_py --type D -1 -2 - 2 1                 # type D: each factor must have even sign parity
schubmult_double 1 3 2 - 1 3 2 --display-positive  # double Schubert, coefficients displayed positively
schubmult_double --type C -1 - 2 1 --mixed-var      # first factor in y, second in z; result in the y basis
schubmult_q 2 1 3 - 2 1 3                          # quantum
schubmult_q --type C --rank 2 -1 - -1               # type C complete flag in rank 2
schubmult_q --type C -2 -1 - -2 -1 --parabolic 2    # Lagrangian Grassmannian LG(2,4)
schubmult_q_double 2 1 - 2 1 --parabolic 1 1       # full flag in rank 2; omit --parabolic for the stable product
grothmult_py 2 1 3 - 2 1 3                         # Grothendieck
grothmult_py --type B -1 - -1 --beta=-1             # single type B Grothendieck
grothmult_double 2 1 3 - 2 1 3                     # double Grothendieck (coefficients in y and β)
grothmult_double --type D -2 -1 - 2 1 --mixed-var   # type D, left in y and right in z
grothmult_q 2 1 - 2 1                              # quantum Grothendieck (quantum K-Pieri rule; coefficients in q and β)
grothmult_q_double 2 1 - 2 1 --mixed-var           # quantum double Grothendieck (coefficients in y, z, q and β)
grothmult_q_double 2 1 - 2 1 --multiplicative-variables --simplify  # beta=-1, coordinates 1-1/y_i
```

For `schubmult_py`, `schubmult_double`, `schubmult_q`, `grothmult_py`, and
`grothmult_double`, `--type` selects A (the default), B, C, or D. Types B/C/D
take signed one-line entries; the standalone `-` separates factors and does
not conflict with negative entries. `--code` and `--coprod` are currently
supported only for type A. In type D, each factor must have an even number of
negative entries.

Quantum B/C/D products use finite rank. Give `schubmult_q --rank N` for a
complete flag, or use `--parabolic` block sizes whose sum is `N` for a partial
flag. If both are given, they must agree. Type D requires rank at least 3.
Type A quantum behavior is unchanged: omit both options for the unrestricted
product, or use `--parabolic` for a finite flag.

For double products, all factors use the `y` coefficient variables by default.
With `--mixed-var`, the first factor and the output basis use `y`, and every
later factor uses `z`. In B/C/D, the auxiliary Schur P/Q variables are shared;
`--expand` expands only coefficients, not basis elements.
For B/C/D Grothendieck products, `--display-positive` and `--simplify` are
not available.

Both `grothmult_double` and `grothmult_q_double` support
`--multiplicative-variables`: this uses `ChangeOfVariables` to calculate with
`1-1/y_i` coefficient coordinates and fixes `beta=-1`. With `--mixed-var`, the
second coefficient alphabet is also changed to `1-1/z_i`. Explicit
`--beta=-1` is allowed; other beta values and `--display-positive` conflict
with this mode and are rejected. In type A, add `--simplify` to cancel the rational
coefficients. Without the flag, the existing conventions are unchanged.

`--display-positive` writes double and quantum double coefficients as manifestly positive expressions in the differences `y_i - z_j` (Graham positivity), using integer programming to find a positive representative. For `schubmult_double` with a single variable set, each coefficient is instead written as an expanded polynomial in the negative simple roots `r_i = y_{i+1} - y_i`, together with `r_0 = y_1` (B), `r_0 = 2*y_1` (C) or `r_0 = y_1 + y_2` (D) in the classical types. Types B/C/D also support `--mixed-var`, writing each coefficient in `Z_{>=0}[y_i][y_i - z_j]` (type D: `Z_{>=0}[y_i + y_j][y_i - z_j]`). Run any script with `--help` for the full option list.

For `grothmult_double --mixed-var --display-positive`, `--jobs N` (`-j N`) sets how many coefficient integer programs to solve concurrently. The default is 1; increase it to enable parallelism. The output does not depend on the number of jobs. Each solver runs as a separate process with its own memory, which is large for the hardest products, so lower `--jobs` if memory is tight. From Python, use `schubmult.mult.groth_posify_many` with `max_workers` (default 1).

All four `grothmult_*` scripts accept `--beta EXPR` to use a sympified expression as beta in the multiplication, for example `--beta=-1`, `--beta 0`, or `--beta "1/2"`. Without this option, beta remains symbolic.
For `--display-positive`, the positive expression is constructed with symbolic beta before specialization. With `--parabolic --beta 0`, specialization is deferred until after Kato projection so inverse powers of beta can cancel.

## Combinatorics

The `schubmult.combinatorics` package provides the objects that index Schubert calculus, with conversions between them:

- **`Permutation`** -- one-line notation, Lehmer codes (`uncode`), reduced words, Bruhat order, descents, dominant/Grassmannian tests.
- **`SignedPermutation`** -- signed permutations (the type B/C Weyl group), subclassing `Permutation`: type B length, descents including s_0, reduced words, Bruhat order, and the Grassmannian decomposition w = w_λ b.
- **`RCGraph`** -- reduced compatible sequences / pipe dreams, with enumeration (`RCGraph.all_rc_graphs(w, n)`), Kashiwara crystal operators (`raising_operator(i)`, `lowering_operator(i)`), Edelman-Greene insertion, and the crystal products used in the transition formulas.
- **`BPD`** -- bumpless pipe dreams with droop moves, the Gao-Huang bijection to RC graphs (`BPD.from_rc_graph`, `.to_rc_graph()`), and marked/unreduced variants for Grothendieck polynomials.
- **`WCGraph`**, **`PipeDream`** -- K-theoretic pipe dream models.
- **Tableaux** -- `Plactic` (semistandard, jeu de taquin), `NilPlactic` (Edelman-Greene), `IncreasingTableau`, and `SetValuedTableau`.
- **Forests** -- indexed forests and the Thompson monoid factorization behind the forest and grove bases.

```python
from schubmult import RCGraph, BPD, Permutation

w = Permutation([1, 4, 2, 3])
rcs = RCGraph.all_rc_graphs(w, 3)        # all RC graphs of w in 3 rows

rc = next(rc for rc in rcs if rc.lowering_operator(1) is not None)
rc.lowering_operator(1)                  # crystal operator f_1 (None when undefined)

bpd = BPD.from_rc_graph(rc)              # Gao-Huang bijection
assert bpd.to_rc_graph() == rc
```

### Experimental combinatorics

The `schubmult.combinatorics.experimental` namespace contains exploratory
implementations that may be incomplete or incorrect:

| Module | Main objects |
| --- | --- |
| `chute_move_element` | `ChuteMoveElement` |
| `hecke_plactic` | `HeckePlactic` |
| `hpd` | `HPD`, `HPDTile` |
| `inversions_tableau` | `InversionsTableau` |
| `quasi_crystal_graph` | `QuasiCrystalGraph`, `QuasiCrystalGraphTensor` |
| `root_tableau` | `RootTableau` |

These objects can be imported from the experimental namespace or their
individual modules:

```python
from schubmult.combinatorics.experimental import HPD
from schubmult.combinatorics.experimental.root_tableau import RootTableau
```

The former `schubmult.combinatorics.<module>` paths and top-level
`schubmult` exports for these objects are no longer provided.
Pickles referencing the former module paths will not load without migration.
`ChuteMoveRing` remains available, but its basis uses `ChuteMoveElement`.

## Rings and algebras

Beyond the Schubert rings, `schubmult.rings` includes:

- **`PolynomialAlgebra`** with interchangeable bases: monomials, Schubert, key (Demazure), Lascoux, fundamental/monomial slide, glide, forest, grove, Grothendieck, and elementary symmetric bases.
- **`FreeAlgebra`** -- the graded dual of the polynomial algebra (a word `(a_1, ..., a_n)` is dual to `x_1^a_1 ... x_n^a_n`), with a dual basis for each of the above; `ASx` is the dual Schubert basis.
- **Combinatorial rings** -- `RCGraphRing`, `WCGraphRing`, `CrystalGraphRing`, and related algebras whose basis elements are the combinatorial objects themselves.
- **Tensor and direct products**, `NSym`, `QSym`, and the nil-Hecke algebra.

```python
from schubmult import ASx, FA

ASx([2, 1, 3]) * ASx([1, 3, 2])   # dual Schubert basis of the free algebra
FA(1, 0) * FA(2)                  # word basis: concatenation, [102]
```

## Symbolic layer

`schubmult.symbolic` wraps SymEngine and SymPy behind one interface (`sympify`, `expand`, `Add`, `Mul`, `S`), provides indexed variable families (`GeneratingSet("x")` gives `x_1, x_2, ...`), and unevaluated elementary/complete symmetric polynomial atoms (`E`, `e`, `H`, `h`) so Schubert polynomials can be manipulated in the SEM basis. `schubmult.abc` exposes ready-made `x`, `y`, `z`, `q`, `beta` in the spirit of `sympy.abc`.

## Using with SageMath

Sage is **not** a dependency. To use the optional conversions, install schubmult into a Sage
environment (`sage -pip install schubmult`, or `pip install schubmult` inside a conda `sage` env).

From a native ring `R`, `R.to_sage()` returns its Sage parent over `QQ`; `f.to_sage()` (or
`R.to_sage(f)`) converts an element, and `R.from_sage(g)` reads a Sage element in a compatible
basis back into `R`. For example:

```python
sage: from schubmult import QSx
sage: f = QSx([2, 1])**2
sage: f.to_sage()
q_0*Xq[1] + Xq[3, 1, 2]
sage: QSx.from_sage(f.to_sage()) == f
True
```

The conversions cover ordinary, double, quantum and parabolic quantum type A Schubert rings,
single and double Grothendieck rings with formal `beta`, type B/C/D Schubert rings and their
Schur Q/P expansions, and monomial `QSym`. Type A translates `y_1, q_1` to Sage's `y_0, q_0`
(the quantum alphabet is `q`); Schur Q/P coefficients keep their native indices, with alphabet
`x` first if present and the other alphabets sorted by name. An element
with extra coefficient variables can have a larger Sage parent than `R.to_sage()`.

The polynomial-algebra bases listed below convert **one variable-count slice at a time**.
`f.to_sage()` infers the count from the native keys, including trailing zeros; `R.to_sage(n=3)`
selects the three-variable Sage parent. A sum mixing different counts is rejected, since
distinct slices multiply to zero on the native side. For the K-theoretic bases the conversion
preserves the polynomial despite the different signs of `beta`.

You can also construct the Sage parents directly:

```python
sage: from schubmult.sage import DoubleSchubertPolynomialRing, QuantumSchubertPolynomialRing
sage: X = DoubleSchubertPolynomialRing(QQ)
sage: X([3, 1, 2]) * X([2, 1])
(y_2-y_0)*X_y[3, 1, 2] + X_y[4, 1, 2, 3]
sage: X([3, 1, 2]).expand()
x0^2 - x0*y0 - x0*y1 + y0*y1
sage: X([2, 1]) / 2
1/2*X_y[2, 1]
sage: G = QuantumSchubertPolynomialRing(QQ, parabolic=(2, 3))   # QH^*(Gr(2, 5))
sage: G([3, 5, 1, 2, 4]) * G([1, 3, 2])
q_0*Xq[1, 3, 2] + Xq[3, 6, 1, 2, 4, 5] + Xq[4, 5, 1, 2, 3]
sage: from schubmult.sage import DoubleGrothendieckPolynomialRing
sage: GD = DoubleGrothendieckPolynomialRing(QQ)                  # K_T of the flag variety
sage: GD([2, 1]) * GD([2, 1])
-((y_1-y_0)/(beta*y_1+1))*G_y[2, 1] + ((beta*y_0+1)/(beta*y_1+1))*G_y[3, 1, 2]
sage: from schubmult.sage import PolynomialAlgebra
sage: A = PolynomialAlgebra(QQ); k = A.key(); F = A.fundamental_slide()   # bases of QQ[x0, x1, ...]
sage: F(k[1, 0, 2])
F[1, 0, 2] + F[2, 0, 1]
sage: k(A.schubert()[3, 1, 2])
k[2]
sage: from schubmult.sage import SchubertBialgebra
sage: B = SchubertBialgebra(QQ); W = B.word(); D = B.schubert()
sage: W[1] * W[0]
W[1, 0]
sage: W[1, 0].coproduct()
W[0, 0] # W[1, 0] + W[1, 0] # W[0, 0]
sage: W(D[[2, 1], 2])
-W[0, 1] + W[1, 0]
sage: D[[2, 1], 2].pairing(PolynomialAlgebra(QQ, 2).schubert()[2, 1])
1
```

`SchubertBialgebra(R)` is the Sage counterpart of schubmult's `FreeAlgebra`, distinct from
Sage's `FreeAlgebra`. Words multiply by concatenation. The coproduct splits each letter `a`
into `(i, a-i)` for every `0 <= i <= a`, keeping both words the original length. The empty
word `W[()]` is the unit; `W[0]` is a different, group-like element. The counit is 1 on
all-zero words and 0 on all other words.

Use `B.word()` for the basis dual to monomials, or the corresponding `PolynomialAlgebra`
basis name for its dual. Schubert and Grothendieck indices include the word length `n`
(`D[w, n]`, defaulting to the last descent of `w`); `B.composition_schubert()` uses the
Lehmer code padded to length `n`. Unlike polynomial slices, words of different lengths can
be converted together: `FA.to_sage()` and `ASx.to_sage()` give the word and dual Schubert
realizations over `QQ`, with `from_sage` converting back.

`DoubleSchubertPolynomialRing`, `QuantumSchubertPolynomialRing`, `QuantumDoubleSchubertPolynomialRing` (with `parabolic=` block sizes), `GrothendieckPolynomialRing`, and `DoubleGrothendieckPolynomialRing` accept permutations, Sage polynomials, and elements of `SchubertPolynomialRing` and `KeyPolynomials`; a ring in another alphabet (`DoubleSchubertPolynomialRing(QQ, 'z')`) coerces in for mixed products, and `from_symmetric_function(f, n)` / `to_symmetric_function()` go back and forth with `SymmetricFunctions`. `PolynomialAlgebra(R)` (or `PolynomialAlgebra(R, n)` in `n` variables) is the polynomial ring with its combinatorial bases as mutually coercing realizations: Schubert and Grothendieck indexed by permutations, monomial/key/slide/forest/glide/Lascoux/grove by weak compositions, and in `n` variables the elementary symmetric basis; its K-theoretic bases are at `beta = -1`, whereas the Grothendieck rings keep `beta` as a variable. Variables are 0-indexed as in Sage (`x0, y0, q0`).

## Documentation

Full API documentation, generated from the source docstrings, is at **<https://matthematics.github.io/schubmult/>**. To build it locally:

```bash
pip install -e ".[docs]"
python docs/generate_docs.py
zensical serve
```

## Development

```bash
git clone https://github.com/matthematics/schubmult.git
cd schubmult
pip install -e ".[test]"
pytest
```

Tests live in `tests/`; the script tests compare CLI output against stored JSON cases in `tests/scripts/data`. `ruff check src/schubmult` should pass.

## How to cite

If you use `schubmult` in your research, please cite the software and the
accompanying preprint. Include the version number (or Git commit hash for a
development checkout) used for your computations.

On GitHub, the **Cite this repository** button in the repository sidebar gives
APA and BibTeX citations generated from [CITATION.cff](CITATION.cff).

### Software

Use this BibTeX template, replacing `<YEAR>` with the year of the cited release or
commit and `<VERSION_OR_COMMIT>` with the version number or commit hash you used:

```bibtex
@misc{schubmult,
  author = {Samuel, Matthew J.},
  title  = {{schubmult}},
  year   = {<YEAR>},
  url    = {https://github.com/matthematics/schubmult},
  note   = {Version <VERSION_OR_COMMIT>}
}
```

### Preprint

[Complexity bounds for classical and quantum Schubert multiplication](https://arxiv.org/abs/2611.14743v2)
(arXiv:2611.14743v2) is the preferred citation in [CITATION.cff](CITATION.cff).

The paper bounds the cost of computing all coefficients of a Schubert product,
including products of double and quantum double Schubert polynomials with
independent sets of coefficient variables.

```bibtex
@misc{schubmult_paper,
  author        = {Samuel, Matthew J.},
  title         = {Complexity bounds for classical and quantum {Schubert} multiplication},
  year          = {2026},
  eprint        = {2611.14743v2},
  archivePrefix = {arXiv},
  primaryClass  = {math.CO},
  doi           = {10.48550/arXiv.2611.14743},
  url           = {https://arxiv.org/abs/2611.14743v2}
}
```

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).
