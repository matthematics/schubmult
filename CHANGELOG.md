# Changelog

## 6.2.0

The CLI and web calculator now compute quantum Schubert products in types B, C and D.
The Sage bridge adds `SchubertBialgebra`, divided differences and polynomial coercion.
This release also fixes arithmetic across polynomial bases and speeds up grove and
double-forest computations.

See **Breaking** under **Changed** if you use `monomial_schub`, subclass rings, work with
`SetLetter` or `letterpair`, or send requests directly to the web API.

### Added

- **`schubmult.sage.SchubertBialgebra`** brings schubmult's `FreeAlgebra` to Sage without
  shadowing Sage's `FreeAlgebra`. It supports concatenation, the letter-splitting coproduct,
  dual polynomial bases and pairings, and native `to_sage()` / `from_sage()` conversions.

- **Quantum B/C/D products on the CLI and web calculator** (#155). Use `schubmult_q` with
  `--type B`, `--type C` or `--type D` and `--rank N` for a complete flag. For a partial
  flag, the `--parabolic` block sizes supply the rank by their sum. Type D requires rank
  at least 3. The web API accepts `rank` or `parabolic` with `"flavor": "q"`.

- **Operators and polynomial coercion in the Sage bridge** (#130). Schubert, quantum and
  Grothendieck elements support divided differences (including permutation composition) and
  multiplication by `x_i`; Grothendieck elements also support both isobaric variants. Compatible
  finite and infinite polynomial rings coerce into every full-flag bridge ring, including raw
  coefficient mode. Parabolic operators check block symmetry and reject results outside the basis.

### Changed

- **Breaking: `monomial_schub` moved to `SingleSchubertRing`.** `Sx.monomial_schub`
  now returns permutation keys and handles unsorted exponents such as `(0, 1)` (#127).
  For a double Schubert ring `R`, pass the monomial directly, e.g. `R(x[2])`.
- **Breaking: ring subclasses with a non-default `_ring_key()` must use it for equality
  and hashing.** Do not override `__eq__` or `__hash__`. If you override `__init__`,
  define or explicitly restate `_ring_key()` in the subclass.
- **Breaking: `SetLetter` no longer assumes rank 100.** The rank defaults to the largest
  label, or zero for an empty set. Pass `length=n` to preserve unused weight coordinates.
  Labels outside `1..n` raise `ValueError` (#210).
- **Breaking: ordering a `letterpair` against an integer raises `TypeError`.** Use
  `letterpair(a, 0)` for the bare letter `a` (#211).
- **Breaking: `/api/compute` rejects malformed field types with HTTP 400.** Send a JSON
  object with strings for `flavor` and `perms`, a string or `null` for `parabolic`, and
  JSON booleans such as `false` rather than `"false"` or `0`, even for options the
  selected flavor ignores (#225).
- **Schubert-family rings are interned.** Constructing a ring equal to an existing one returns
  that instance, so `DSx([]) == DSx([])` (and likewise for `QDSx`, `DGx`) is now `True`. Tensor
  and product rings are interned when all their factors are. Ring equality and hashing now
  account for the coefficient domain, parabolic block sizes (#203) and the ring wrapped by
  `SeparatedDescentsRing`.
- Equivalent polynomial bases with hashable parameters now share an instance and its caches.
  Multiplying elements of independently constructed algebras in the same basis skips a
  redundant conversion (#227).
- The default `PolynomialBasis.product` now combines monomial products before converting
  back to the original basis, reducing conversions to one per ambient length (#229).
- Tensor products reuse each distinct factor-basis product within a multiplication, avoiding
  repeated factor-ring multiplications for multi-term operands (#189).
- Double-forest straightening now updates only the residual coefficients touched by each
  pivot row, normalizing each at most once per update, instead of copying and re-expanding
  the entire residual after every pivot. Rows that cannot eliminate their pivot now fail
  immediately instead of after 10,000 iterations (#231).
- Grove polynomial evaluation now groups label sets by their maximum at each node,
  keeping optional labels factored instead of enumerating every subset (#230).
- Double-forest vine subword searches now prune candidates by target letter multiplicities
  before building canonical forests (#232).
- The documentation sidebar is now resizable and easier to read on small screens.

### Fixed

- For a common primary alphabet, `PolynomialAlgebra` now converts the right operand to
  the left basis before adding, subtracting or multiplying. This includes double forests
  with different coefficient alphabets. Sums and differences with incompatible primary
  alphabets raise `TypeError` (#226, #238).
- Conversion to the double-forest basis preserves each term's number of variables, so
  mixed-alphabet products distribute over sums of different key lengths (#236).
- `CompositionSchubertPolyBasis` now treats two-part compositions such as `(0, 1)` as
  Lehmer codes rather than mistaking them for `(permutation, length)` keys (#242).
- Grove polynomial products now use the configured `beta` for each extra output node,
  and conversion to monomials uses it for each extra label. Both previously used
  `beta=1` (#233, #249).
- Native fundamental slide, glide, grove, and Lascoux products now give zero for
  nonempty keys of different lengths. The standalone `slide_product` and `glide_product`
  helpers still pad the shorter key (#237).
- Editing a returned double-forest expansion no longer changes later basis conversions
  (#234). Glide, grove, and Lascoux products and polynomial coproducts also return independent
  results. Each coproduct belongs to the requesting algebra's tensor square.
- Double and quantum double Schubert products now default missing secondary alphabets to `y`
  and `z`. Quantum products accept list-form permutations with or without the C++ extension,
  and `schubmult_q` omits zero coefficients produced by the recursion, like `schubmult_q_fast`.
  Both classical Pieri kernels raise `ValueError` for negative `k` (#118).
- `Sx`/`DSx` `isobaric_perm(w, beta)` now applies $\pi_w$ rather than $\pi_{w^{-1}}$, matching
  `divdiff_perm(w)` at `beta=0` (#198).
- `QPSx`/`QPDSx` `mult_poly` now multiplies in the partial flag ring, matching `*`. It no longer
  reads full-flag quantum products as parabolic coefficients and adds spurious `q` terms (#200).
- Symmetric-function atoms `e`, `E`, and `E_q`, and `elem_sym_poly`, now evaluate to 0 in negative
  degree, and `expand_func` on `h` no longer fails for lack of coefficient variables (#132).
- `mult_poly` now preserves coefficient denominators in Schubert and Grothendieck rings.
  Quantum Schubert products such as `QSx([]) * (x[1] / y[1])` also retain the denominator (#202).
- In double Grothendieck rings, `mult_poly` now uses the ring's `beta` and supports the
  zero coefficient alphabet. At `beta=0`, `simplify()` no longer divides by zero (#205, #212).
- `Sx` elements with native Python integer coefficients now support `subs()` (#206).
- `QSym` now uses the empty composition as its multiplicative identity. In `expand(n)`,
  terms with more than `n` parts vanish and the unit expands to `1` even at `n=0` (#208).
- Experimental inversion tableaux now round-trip with RC and WC graphs. Set-valued
  enumeration no longer overcounts Grothendieck polynomial terms (#190).
- Ring element powers use iterative exponentiation by squaring, avoiding recursion errors and
  requiring logarithmically many multiplications (#188).

## 6.1.0

Quantum cohomology in types B, C and D, Sage conversions for native rings, faster classical
products that no longer need SageMath, and many correctness fixes.

This release has incompatible changes, each marked **Breaking** under **Changed** and
**Removed**. Some of them change results without raising an error, so check code that compares,
sorts or slices permutations, and commands that pass an all-ones `--parabolic`.

### Added

- **Quantum Schubert products in types B, C and D.** `QSBx`, `QSCx` and `QSDx` construct classes
  in the finite-rank quantum cohomology of $G/B$ or, with `parabolic=`, of $G/P$, without
  SageMath. For example, `QSCx([2, 1], 2) ** 2` is `q_2 + QSCx((2, -1), 2)`. The underlying ring
  and kernels are `QuantumClassicalSchubertRing`, `schubmult_classical_q` and
  `quantum_classical_structure_constants`, with `AffineSignedPermutation` for the Peterson
  localization. Products are non-equivariant, polynomial expansion is not implemented, and the
  algorithm is intended for small ranks. Type D needs rank at least 3.

- Native rings and elements with Sage counterparts now support `R.to_sage()`, `f.to_sage()`,
  and `R.from_sage(g)`. Conversions preserve the type A permutation basis and its parameters,
  invert the type B/C/D Schur Q/P expansion, and support QSym and fixed-variable slices of the
  polynomial algebra. None of these bridges imports Sage during native arithmetic.

- **Pieri-vehicle kernel for single type B/C/D products** (`schubmult.mult.schubmult_classical_py`).
  It writes the shorter factor as $\mathfrak C_v=\sum c_{\lambda b}Q_\lambda\mathfrak S_b(x)$ and
  multiplies by $\mathfrak S_b(x)$ with the type A v-path recursion. Each step is an
  $e_p(x_1,\dots,x_k)$ move, and $Q_\lambda$ is applied as a Pfaffian in the rows $Q_p$. Both steps
  reduce to the vehicles $\vartheta^{(k)}_p=[t^p]\,Q(t)\prod_{i\le k}(1+x_it)$. Their Pieri rule
  counts Bruhat chains with increasing incoming letters (`classical_theta_pieri`), and
  $e_p(x_1,\dots,x_k)=\sum_j(-1)^jQ_j\vartheta^{(k)}_{p-j}$ (`classical_elem_sym_pieri`). The
  expansion is signed, but it works in the stable group with integer arithmetic and needs no
  truncation rank. `SBx`, `SCx`, `SDx` and `schubmult_py --type B/C/D` use this kernel, which has
  C++ implementations with Python fallbacks. It agrees with `schubmult_classical_double` on all
  pairs in $W_3$. On random pairs in $W_5$ and $W_6$ it was at least 8× faster from a cold cache
  than the 6.0.0 mixed-basis algorithm; for example, a product with 2649 terms took 1.6 s instead
  of 241 s.
  Type D uses the Billey–Haiman expansion $\mathfrak D_v=\sum c_{\lambda b}P_\lambda\mathfrak S_b(x)$
  and applies $P_\lambda=2^{-\ell(\lambda)}Q_\lambda$ by the same Pfaffian. Its
  $e_p(x_1,\dots,x_k)$ moves iterate the type D Chevalley formula. Its rows are truncated
  columns: $Q_p\mathfrak D_w$ is the part of $(-1)^pe_p(x_1,\dots,x_m)\mathfrak D_w$ of rank at most
  $m=\max(\operatorname{rank}w,1)+p$. `classical_elem_sym_pieri` now takes the type. Type D agrees
  with `schubmult_classical_double` on all pairs in $W_{D_3}$. On random pairs in $W_{D_5}$ and
  $W_{D_6}$ it was at least 5× faster from a cold cache than the 6.0.0 algorithm; for example, a
  product with 1757 terms took 1.1 s instead of 132 s.
  In all three types cancellation happens early: the Pfaffians are regrouped by row product and
  evaluated in Horner form, and cancelled terms are pruned after every step.

- **Scalar division.** `f / c` divides a ring element by a nonzero coefficient scalar.

- **More top-level exports:** `QSx`, `QDSx`, `QPSx`, `QPDSx`, `QPDSx_index`, `QSBx`, `QSCx`,
  `QSDx`, `SchurQFunctionRing` and `SchurQFunctionElement`.

- **Examples.** Sage scripts for the positive Schubert, quantum Schubert and Grothendieck rules,
  and, in `examples/quantum_placements/`, the verification scripts for *Layered matchings for
  quantum Schubert products and affine Grassmannian homology*.

- A `web` extra (Flask) for the web calculator, a contributing guide and a code of conduct.

### Changed

- **Breaking: permutations never equal lists or tuples.** For `Permutation` and
  `SignedPermutation`, `w == [2, 1]` is now `False`, `[2, 1] in [w]` no longer matches, and a
  tuple no longer finds a permutation key in a dict. Compare with `Permutation(seq)` or
  `SignedPermutation(seq)` instead.

- **Breaking: `<=` and `>=` no longer test Bruhat order.** All four comparisons are now
  lexicographic in one-line notation, a total order for sorting; `<` and `>` already were. For
  example, `Permutation([1, 3, 2]) <= Permutation([2, 1])` was `False` and is now `True`. Use
  `bruhat_leq` for Bruhat order.

- **Breaking: positions past the window are fixed points.** For `w = Permutation([2, 1])`,
  `w[:4]` is `(2, 1, 3, 4)` (was `(2, 1)`) and `w(5)` is `5` (was an `IndexError`). `w(0)` and
  `w(-1)` raise `ValueError` instead of indexing from the end.

- **Breaking: type B/C/D `expand()` returns a native element.**
  `ClassicalSchubertElement.expand()` no longer needs SageMath. It returns an element of the new
  `SchurQFunctionRing`: Schur $Q$-functions in type C and $P$-functions in types B/D, with
  expanded polynomial coefficients. Code that uses the result as a Sage element should call
  `.to_sage()`, which gives the 6.0.0 output. Products use the shifted Littlewood–Richardson
  coefficients `q_product`/`p_product`, so expansion is multiplicative.
  `SchurQFunctionElement.specialize(values)` evaluates the $Q$/$P$ functions at finitely many
  values. `q_product` and `p_product` match Sage's Hall–Littlewood $t=-1$ products whenever
  $|\lambda|+|\mu|\le 8$.

- **Breaking: free algebra elements in different bases do not mix.** `==` now compares the basis.
  Sums and differences across bases raise `ValueError` and products raise `TypeError`; convert
  with `change_basis` first. This also applies to mixing them with `ADSx`, which has no
  `change_basis`. 6.0.0 converted some combinations correctly (such as `ASx` with `AGx`) and
  returned wrong or corrupt results for others (such as with the word basis `FA`).

- **Breaking: ambiguous names are no longer top-level exports.** `from schubmult import name` now
  fails for names defined in more than one module: `BoundedRCFactorAlgebraElement`,
  `BoundedRCFactorPrintingTerm`, `ElemSym`, `FactorialElemSym`, `GrothendieckPoly`, `GroveDual`,
  `Monomial`, `call_zvars`, `complete_sym_positional_perms_down`, `df`, `elem_sym_perms_groth`,
  `grothmult_double`, `is_fact_elem_sym`, `logger`, `q_var`, `q_vector`, `single_variable`,
  `single_variable_groth`, `splugSx` and `zero`. Import them from their modules, for example
  `ElemSym` and `FactorialElemSym` from `schubmult.symbolic.symmetric_polynomials` and
  `grothmult_double` from `schubmult.mult` (the old top-level name was the separated-descents
  function in `schubmult.mult.separated_descents`). Use `schubmult.abc.q` for `q_var`.

- **Breaking: `--parabolic` always sets the ambient rank.** The quantum CLIs take positive block
  sizes whose sum is $n$, so all ones now means the full flag variety $\mathrm{Fl}_n$. 6.0.0
  ignored an all-ones value and returned the unrestricted product: `schubmult_q 2 1 - 2 1
  --parabolic 1 1` printed two terms and now prints only `q_1`. Omit the option for the
  unrestricted product. For inputs outside $S_n$, `schubmult_q` and `schubmult_q_double` print
  nothing, and the Grothendieck scripts print an explanation.

- **Breaking: unsupported double CLI flags are errors** instead of being ignored.
  `--down` and `--no-check` need a two-factor `schubmult_double` product with
  `--display-positive --mixed-var`. `--optimizer-message` needs the same two options and works in
  `schubmult_double`, `schubmult_q_double` and `grothmult_double`. `--probabilistic` works in
  `schubmult_double` (without `--display-positive` or `--coprod`) and `schubmult_q_double`
  (without `--basic-pieri` or the nil-Hecke options). `--expand` works in `schubmult_double` and
  `grothmult_double`, where type A now honors it.

- `schubmult_classical_double` and the `schubmult_double` CLI now use factorial Pieri
  multiplication for double and mixed-alphabet B/C/D products. The type A v-paths select
  the right-hand shifts; factorial Q/P rows act directly on the left Schubert basis.

- **Dead-prefix pruning in the v-path search** (`kdown_perms`, Python and C++). The backward label
  search behind `compute_vpathdicts` expanded every chain of Bruhat descents through the pivot.
  A swapped non-pivot position never moves again, and a recorded label $y$ satisfies
  $\mathrm{Inv}(y) \subseteq \mathrm{Inv}(\tau^{-1})$ for the column's $\tau$. A swap is now skipped
  when no such $y$ can agree with the swapped positions. The label graph is unchanged (checked against
  the old search for every $v \in S_9$ in C++ and $v \in S_7$ in Python), so every kernel built on it returns identical results. For
  $v = s_k$ the search made $(k-1)2^{k-2}$ Bruhat checks to find a single label edge; it now makes
  $k-1$, and `schubmult_double` of $s_1 \cdot s_{22}$ drops from 0.8 s to under 0.1 ms. Building the C++
  v-paths for all $v \in S_9$ takes 86 s instead of 149 s, and the `benchmark_schubmult.py`
  products run 1.6x faster. Typical double products, dominated by the forward accumulation, are
  unchanged.

- **Other speedups.** Quantum Pieri cover checks stop early (the forward enumerator is 1.20x
  faster in Python and 2.71x in C++), vexillarity is tested in linear time, and `RCGraph.perm`
  is cached.

- The documentation is built with Zensical, which the `docs` extra now installs.

### Removed

- **Breaking: runtime dependencies `joblib`, `latex2sympy2_extended` and `setuptools`** are no
  longer installed with schubmult. `latex2sympy2_extended` moved to the `test` extra.

- **Breaking: `--mult` CLI option.** The `schubmult_*` and `grothmult_*` scripts now reject `--mult` with an error,
  and the web calculator no longer has the extra-polynomial field or the `SCHUBMULT_ENABLE_MULT`
  setting (an API `mult` field is ignored). The quantum CLIs ignored the option. To multiply by a
  polynomial, use the ring API, e.g. `DSx(w) * x[1]`; the `mult_poly_*` kernels are unchanged.

### Fixed

- **Products with the default alphabets stay in C++.** The extension measured a generating set by
  the variables already created, so a product needing a later variable ran on the pure-Python
  kernel, for example a large double product early in a process. The quantum double product for
  codes $(6,0,1)$ and $(0,6,1)$ now takes 21 ms instead of 1.07 s, and for $(8,0,1)$ and
  $(0,8,1)$ 0.14 s instead of 6.1 s. Nonzero coefficients are unchanged; the zero-valued entries
  in the returned dict can differ.
- **Sums of double Schubert elements over different alphabets.** The right operand is now
  converted to the left basis. Before, coefficients were merged by permutation, so
  `DSx(w) - DSx(w, "z")` was `0`. Operands over different primary alphabets raise `TypeError`.
- `!=` on ring elements is now the negation of `==`.
- Non-integral exponents raise `TypeError`; `Sx(w) ** 1.5` used to return `Sx(w)`.
- `element * scalar` works for double Grothendieck, tensor and direct-product elements, and
  `simplify()` returns an element of the same ring.
- `Permutation.has_pattern` gave wrong answers in many cases; for example, it reported that
  `[1, 3, 2]` contains `[1, 2, 3]`.
- `schubmult_q_double --nil-hecke` and `--nil-hecke-apply` no longer crash, and too small a rank
  raises `ValueError`.
- `schubmult_q_double --display-positive --mixed-var` with three or more factors.
- `apply_peterson_woodward` honors a custom `q_var`.
- The native pipe dream count checks for integer overflow and falls back to Python.
- The pure-Python `schubmult_py` and quantum kernels no longer return zero-coefficient entries.
- `parse_coeff` leaves symbol names it cannot parse unchanged instead of raising.
- **LaTeX output for parabolic quantum rings.** `latex()` on `QPSx`/`QPDSx` elements no longer
  raises `AttributeError: 'PQDSchubPoly' object has no attribute '_basis'`, and the Sage bridge
  uses single-subscript LaTeX prefixes for double and quantum rings.

## 6.0.0

Schubert and Grothendieck calculus for the classical types B, C and D: single and double
(equivariant) Schubert polynomials, K-theoretic products, signed-permutation input on the
ordinary and double CLIs, and the web calculator. Type A quantum double Grothendieck
multiplication and its specializations are now documented as proved.

This is a major release because of incompatible changes: `--display-positive` output without
`--mixed-var` now uses root variables, `groth_posify` moved, and `posify` dropped its
`sign_only` argument. See **Changed** and **Removed**.

### Added

- **Type D Schubert polynomials.** `SDx` (single) and `DSDx` (double) implement the even orthogonal
  case, indexed by signed permutations with an even number of negative entries. They support
  mixed coefficient alphabets, Schur P mixed-basis conversion, and fixed-point localization for
  double classes. Full polynomial expansion requires optional SageMath; multiplication does not.
- **Type B and C double Schubert polynomials.** `DSCx`/`DSBx` (equivariant) and `SCx`/`SBx`
  (Billey--Haiman) are built on `ClassicalSchubertRing`. They implement the Ikeda--Mihalcea--Naruse
  polynomials indexed by the new `SignedPermutation` class. Structure constants are the
  torus-equivariant ones for $Sp_{2n}/B$ and $SO_{2n+1}/B$. Elements support multiplication by
  the $x$ variables, expansion in the mixed basis $Q_\lambda\,\mathfrak S_b(x)$ (`as_mixed`) and
  torus-fixed-point localization (`localize`). Products allow mixed coefficient alphabets and
  single/double factors of the same type, with shared primary and auxiliary variables and output
  in the left operand's basis. The full type B/C polynomial API depends on optional SageMath:
  `.expand()` and arithmetic with its Schur P/Q output require SageMath, which is not a general
  schubmult dependency. Multiplication and `as_mixed()` remain available without it. `.expand()` returns an element
  of Sage's Schur $Q$-/$P$-functions (Hall--Littlewood at $t=-1$) over $\mathbb Q[x,y]$, so expansion
  respects products. The kernel is `schubmult.mult.schubmult_classical_double`,
  with Schur $Q$-function arithmetic in `schubmult.mult.schur_q`. Products were checked against
  GKM localization on $W_3$ (all pairs) and $W_4$ (127 random pairs in type C, 47 in type B, each at
  all 384 fixed points).
- **K-theoretic types B, C and D.** `schubmult.mult.grothmult_classical` multiplies the Grothendieck
  classes of $Sp_{2n}/B$, $SO_{2n+1}/B$ and $SO_{2n}/B$, built on the Kirillov--Naruse construction
  (arXiv:1504.08089, Def. 9) and indexed by `SignedPermutation`. Single products have integer
  structure constants times powers of $\beta$; with a coefficient alphabet $y$ the equivariant constants are
  rational in $y$ with denominators powers of $1+\beta y_i$, as in `grothmult_double`. At $\beta=0$ the
  result is `schubmult_classical_double` (with $t_i=-y_i$ in the equivariant case). The type A
  ingredients are the 0-Hecke algebra change of basis $\Psi(y)$ and the K-theoretic Stanley functions
  `schubmult.mult.k_stanley_expansion`, so no symbolic expansion is used. The K-theoretic Stanley
  expansion is truncated to a box of monomials that was checked against the unboxed expansion only for
  ranks $\le 4$. Products were checked against an independent fixed-point localization of Def. 9 on all
  rank 2 pairs (types B, C, D, several $\beta$), all 276 rank 3 pairs in type D and sampled rank 3 pairs
  in types B and C. Rank $\ge 4$ products are not checked.
- **Classical Grothendieck rings.** `ClassicalGrothendieckRing` exposes the B/C/D K-theoretic
  multiplication kernel through `GBx`/`GCx`/`GDx` (single) and `DGBx`/`DGCx`/`DGDx` (double).
  Double constructors accept a coefficient alphabet and `beta`, e.g.
  `DGCx([-1], "y", beta=-1) * DGCx([2, 1], "z", beta=-1)`. Products, including single/double
  combinations, stay in the left operand's basis and require the same classical type, primary
  alphabet and beta. Use `ring.one * element` to change coefficient alphabets before addition.
  This is the multiplication API: constructors, arithmetic and printing are available without
  SageMath or symbolic expansion; full expansion, localization, mixed-basis conversion and
  primary-variable polynomial conversion are not implemented. `expand(deep=False)` expands
  coefficients only.
- **Types B, C and D on the CLIs** (`--type {A,B,C,D}`). `schubmult_py`, `schubmult_double`,
  `grothmult_py` and `grothmult_double` accept permutations in signed one-line notation, e.g.
  `schubmult_double --type C -1 - 2 1 --mixed-var`. Type D inputs must have an even number of
  negative entries. `--mixed-var` is supported. `--code`, `--coprod`, `--simplify`, `--down`,
  `--probabilistic` and `--no-check` are type A only, as are `--display-positive` and `--jobs`
  for `grothmult_double`. The Grothendieck CLIs accept only scalar `--mult` coefficients in these types.
  The quantum CLIs remain type A only.
- **`--display-positive` for types B, C and D** (`schubmult_double`). Without `--mixed-var`,
  coefficients are written in the negative simple roots (see **Changed**). With
  `--mixed-var`, the search looks for nonnegative integer combinations of $y_i$ and
  $y_i - z_j$ (types B, C), or of $y_i + y_j$ ($i<j$) and $y_i - z_j$ (type D). It uses
  `compute_positive_rep(..., schubert_type=...)`. That a representation always exists is
  conjectural.
- **Classical types in the web calculator.** A type selector adds B, C and D to the
  `py`, `double`, `groth` and `groth_double` flavors (`"type"` in the JSON API). It accepts
  signed permutations, checks type D parity and greys out inapplicable options: Lehmer code
  input, coproducts, and `--display-positive` for Grothendieck flavors. Quantum flavors
  remain type A only.
- **Parallel Grothendieck positivity.** `grothmult_double --mixed-var --display-positive -j N`
  (`--jobs`) solves up to `N` integer programs at once (default 1). In the library,
  `schubmult.mult.groth_posify` and `groth_posify_many(..., max_workers=...)` are exported from
  `schubmult.mult.positivity`.
- **Bounded RC factor algebra helpers.** `BoundedRCFactorAlgebra.full_schub_elem` accepts an
  optional `dominant` envelope and then uses its v-path expansion. New divided-difference
  helpers: `div_diff_desc_key` and `div_diff_perm_key`.
- **Experimental Schubert-times-Schur counts.**
  `schubmult.combinatorics.experimental.schubert_schur` computes the unsigned marginal counts
  of a Schubert polynomial times a Schur polynomial from Pawlowski's positroid diagram theorem
  (arXiv:1612.00097). It is not a fast multiplication kernel.
- **Maximal principal specialization example.** `examples/max_principal_specialization.c` is a
  standalone C/OpenMP program. It computes $u(n)=\max_{w\in S_n}\mathfrak S_w(1^n)$
  ([OEIS A284661](https://oeis.org/A284661)) by exhaustive search and lists all maximizers. It uses
  the first-row pipe dream recursion on Lehmer codes, and pruning makes $n=13$ take about 4 GB.

### Changed

- **Type A multiplication proof status.** Quantum double Grothendieck multiplication and
  its non-equivariant, classical (`q = 0`), and cohomological (`beta = 0`) specializations
  are documented as proved across the ring API, CLI, examples, and reference documentation.
  Multiplication algorithms and supported options are unchanged; this does not change
  the status of types B/C/D or unrelated positivity conjectures. The `grothmult_q` and
  `grothmult_q_double` docstrings now say that `--parabolic` is supported.
- **Breaking: `schubmult_double --display-positive` without `--mixed-var` uses root
  variables.** Coefficients are expanded polynomials in the negative simple roots
  $r_i = y_{i+1} - y_i$, plus $r_0 = y_1$ (B), $2y_1$ (C) or $y_1 + y_2$ (D) in the
  classical types. In type A they used to be converted back to $y$ and simplified by
  SymPy. For example, `schubmult_double 1 3 2 - 1 3 2 --display-positive` now prints `r_2`
  for $\sigma_{1324}$ instead of `-y_2 + y_3`. Repeated subexpressions are expanded only once,
  so large classical products finish where they used to hang.
- **Breaking: `groth_posify` moved** from the `grothmult_double` script into
  `schubmult.mult.positivity` (also exported lazily from `schubmult.mult`). Its solver was
  rewritten and now minimizes the total variable multiplicity, which is faster. The positive
  forms it finds can differ from 5.4.
- **`q_posify` peels quantum 1-dominated pieces.** Positive-degree coefficients that qualify
  are peeled recursively, keeping their $q$-monomials. The Huang--Li reduction and the LP
  remain as fallbacks. Custom quantum alphabets and the empty permutation are handled. The
  positive forms found can differ from earlier releases.
- **Web calculator timeouts.** The default `SCHUBMULT_COMPUTE_TIMEOUT` rises from 8 to 30
  seconds. If compute workers are disabled or fail to start, the request process runs the
  computation inline, and a `SIGALRM` deadline stops it at the same limit. The widget page loads
  without starting a worker or computing sample products.
- **Type checking.** Each lazy top-level export in `schubmult/__init__.py` has a matching
  `TYPE_CHECKING` import, and `schubmult.symbolic` declares its facade names. Pylance and other
  type checkers now resolve `from schubmult import X` correctly.

### Removed

- **Breaking:** the `sign_only` argument of `schubmult.mult.positivity.posify`. It was not used
  anywhere in the package. It is also no longer part of the cache key.

### Fixed

- **Web timeout errors.** The widget names the time limit or the worker failure in its
  messages instead of failing generically. A request can no longer run without a time limit
  when compute workers are unavailable.

## 5.4.1

Hotfix release: parabolic quantum products from `schubmult_q` and `schubmult_q_double`, and
therefore from the web calculator, could silently drop terms or fail with `--display-positive`.

### Fixed

- **`--parabolic` dropped terms when the composition ended in blocks of size 1**
  (`schubmult_q`, `schubmult_q_double`). The Peterson--Woodward projection kept only
  permutations in $S_n$, with $n$ inferred as one more than the last parabolic generator. A
  block of size 1 contributes no generator, so trailing size-1 blocks made $n$ too small and
  valid terms were discarded without warning. For example, the following returned no terms
  instead of $\sigma_{1342}$:
  `schubmult_q --parabolic 3 1 --code 0 0 1 - 0 0 1`. This command returned only 3 of its
  116 terms:
  `schubmult_q_double --mixed-var 1 2 4 7 5 3 6 - 1 3 5 6 2 7 4 --parabolic 2 2 1 1 1`.
  Both commands now project into $S_n$ with $n$ the sum of the block sizes.
- **`schubmult_q_double --mixed-var --parabolic --display-positive` failed.** Positivity was
  applied after projection, so `q_posify` received a projected coefficient indexed by its
  projected permutation, while it requires the full-flag structure constant $c^w_{u,v}$.
  Projection changes both the permutation and the $q$-monomial, so the reduction targeted the
  wrong coefficient and the reconstruction check failed with a bare `Exception`, for instance on
  `schubmult_q_double --mixed-var 1 3 2 - 2 4 1 3 --parabolic 1 1 2 --display-positive`.
  Each full-flag piece $[q^d]\,c^w_{u,v}$ is now made positive before projection, using its
  original indices, and projected coefficients that cancel to zero are omitted. The output
  agrees with the command without `--display-positive` and with `QPDSx`. The `QPDSx` /
  `ParabolicQuantumDoubleSchubertRing` API was not affected by either bug.

### Changed

- **`q_posify` errors are no longer swallowed.** It previously printed a traceback for each
  $q$-piece it could not process and then raised a bare `Exception`. Errors from the positivity
  routines now propagate, and a failed reconstruction raises `ValueError` naming $u$, $v$, $w$,
  and the $q$-monomial.

### Added

- `schubmult.mult.quantum_double.apply_peterson_woodward` accepts
  `coeff_map(w, q_monomial, coeff)`, applied to each surviving full-flag piece before it is
  reindexed. `schubmult.mult.quantum_double.q_posify_monomial` makes the coefficient of a single
  $q$-monomial positive and checks the result; `q_posify` now applies it to each $q$-monomial.

## 5.4.0

New quantum double Grothendieck and change-of-variables APIs, custom quantum alphabets,
multiplicative equivariant variables, on-demand generating-set growth, and Python 3.15 wheel support.

### Added

- **Change of variables** (#45). `ChangeOfVariables(source, target, rule)` provides lazy indexed
  images of a generating set, with labels inherited from the target alphabet.
  For example, `ChangeOfVariables(x, t, lambda i, target: 1 - 1 / target[i])` represents
  $x_i \mapsto 1 - 1/t_i$. Indexing computes individual images on demand, and `.subs(expr)`
  substitutes source variables in an expression. Exported from `schubmult`.
- **Quantum double Grothendieck ring** (#44). `QDGx` and `QuantumDoubleGrothendieckRing`
  provide stable elements supporting linear combinations, multiplication through the
  equivariant quantum K-Pieri kernel, coefficient simplification, and explicit Lenart--Maeno
  quantum polynomial expansion. Beta is symbolic by default; `QDGx(w, beta=-1)` specializes it,
  mixed coefficient alphabets are supported, and `QDGx(w, "0")` uses the zero alphabet.
  Arbitrary x-polynomial conversion and coproducts are not implemented. Products retain
  permutations outside any chosen finite symmetric group; finite-flag comparisons must handle
  those separately.
- **`--beta EXPR` on all four `grothmult_*` commands** (#44). Accepts a sympified expression,
  such as `--beta=-1`, `--beta 0`, or `--beta "1/2"`; omitting it keeps beta symbolic.
  `grothmult_double --mixed-var --display-positive` constructs the positive representation with
  symbolic beta before specialization. For the quantum commands, `--parabolic --beta 0` defers
  specialization until after Kato projection so inverse powers of beta can cancel.
- **Custom quantum alphabets** (#52). `QuantumDoubleSchubertRing`, `QuantumSingleSchubertRing`,
  and `QDSx(w, genset, q_var=...)` accept a `q_var` generating set in place of the default
  `GeneratingSet("q")`, including a finite `CustomGeneratingSet` with entries such as `t[i]**2`.
  Products, positive products, quantum elementary and factorial elementary symmetric functions, and
  polynomial expansion use the ring's quantum alphabet. Rings with different quantum alphabets
  compare and hash as distinct, so their products are cached separately.
- **`--multiplicative-variables` for `grothmult_double` and `grothmult_q_double`** (#51).
  Calculates at `beta=-1` with coefficient coordinates `1-1/y_i` (also `1-1/z_i` with
  `--mixed-var`) through `ChangeOfVariables`, matching the multiplicative equivariant-character
  convention. An explicit `--beta=-1` is allowed; other beta values and `--display-positive`
  are rejected. Combine with `--simplify` to cancel the resulting rational coefficients. Quantum
  parameters are unchanged, and the quantum command supports `--parabolic`.
- **Multiplicative variables in the web widget** (#51). A *Multiplicative variables* checkbox
  (`"multiplicative_variables"` in the JSON API) is available for the double Grothendieck
  flavors, including mixed variables, simplification, parabolic projection, and downloads.
  Non-boolean values are rejected, and the option is ignored for other flavors.
- **Duan--Khlaif--Zou equivariant quantum K-theory examples** (#51).
  `examples/duan_khlaif_zou_qk.py` computes 156 distinct explicit products listed in
  [arXiv:2606.15261v2](https://arxiv.org/abs/2606.15261v2), with page references, `--list`,
  `--example`, and `--section` selection, and optional standalone TeX output (`--tex`). It
  computes new answers rather than automatically checking the paper's right-hand sides. Regression
  tests cover the inventory, finite-flag projections, and selected coefficient identities.
- **Citation metadata** (#53). `CITATION.cff` enables GitHub's *Cite this repository*, and the
  README and documentation explain how to cite `schubmult`, including the version or commit used.

### Changed

- **Generating sets grow on demand** (#46). `GeneratingSet` starts with 10 cached symbols and
  grows geometrically for nonnegative indexing and explicitly bounded slices, removing the
  previous fixed index limit. `len()`, iteration, negative indexing, and open-ended slices
  describe only the currently cached prefix; use explicit slice bounds when a computation needs
  a particular number of variables. Masked sets and polynomial consumers follow the growing
  alphabet. `CustomGeneratingSet` remains finite.
- **Experimental combinatorics modules moved** (#54). The `chute_move_element`, `hecke_plactic`,
  `hpd`, `inversions_tableau`, `quasi_crystal_graph`, and `root_tableau` modules now live in
  `schubmult.combinatorics.experimental`. Their former module paths and top-level `schubmult`
  exports are no longer available. Pickles referencing the former module paths will not load
  without migration.
- **CPython 3.15 wheels** (#49). The release workflow upgrades cibuildwheel to v4.3.4 and targets
  CPython 3.10-3.15 on Linux (x86_64 and aarch64), macOS (Intel and Apple Silicon), and Windows
  (x86_64). Package metadata also lists Python 3.15. Pull requests changing the wheel workflow
  build and smoke-test wheels; publishing remains restricted to release tags.

## 5.3.0

The `5.3.0` and `5.2.0` tags have identical source trees. Their published source distributions
contain the same code, with only generated version and commit metadata differing. Features
previously listed as 5.3.0 are included in 5.4.0 above.

## 5.2.0

Final release of 5.2.0, including the changes in 5.2.0b2 and 5.2.0b3.

### Added

- **Skew divided differences and the block lift**, after Byung-Hak Hwang, *Coefficient lifting for skew
  divided differences and triple Schubert coefficients* (arXiv:2610.21053). `DoubleSchubertElement.skew_divdiff(w, v)`
  applies Macdonald's skew divided difference $\partial_{w/v}$ (Gao--Xiong normalization, characterized by
  $\partial_w(fg)=\sum_v(\partial_{w/v}f)(\partial_v g)$) to a `DSx`/`Sx` element, using Samuel's identity
  $\partial_{w/v}\mathfrak S_u(x;y)=c^w_{u,v}(y,x)$ so that each basis term is one `schubmult_double` call;
  `schubmult.symbolic.poly.schub_poly.skew_div_diff` applies $\partial_{w/v}$ to an arbitrary polynomial by
  the recurrence $\partial_{s_iw'/v}=\partial_i\partial_{w'/v}+s_i\partial_{w'/s_iv}$.
  `schubmult.utils.perm_utils.block_lift(u, v, w, alpha)` builds the triple
  $(\widetilde u_\alpha,\widetilde v_\alpha,\widetilde w_\alpha)\in S_{n+|\alpha|}$ for which the coefficient
  of $t^\alpha$ in the triple Schubert coefficient $c^w_{u,v}(y,t)$ (`schubmult_double({v: 1}, u, t, y)[w]`)
  is the single coefficient $c^{\widetilde w_\alpha}_{\widetilde u_\alpha,\widetilde v_\alpha}(y,0)$; at
  $y=0$ this realizes every coefficient of $\partial_{w/v}\mathfrak S_u(x)$ (Kirillov's conjecture), and in
  particular every coefficient of $\mathfrak S_u(x)$, as an ordinary structure constant. The identity is
  verified against `schubmult_double` on all of $S_3$ and the paper's running example in the test suite,
  giving the double kernel a rank-mixing consistency check it did not have before.

### Changed

- CI tests Python 3.15. The wheel workflow builds CPython 3.10-3.14 wheels; cibuildwheel does not
  yet recognize the CPython 3.15 build selector.

### Fixed

- **`posify` / `q_posify` crashed or returned a wrong expression in the one-dominates recursion**
  (`schubmult_q_double --mixed-var --display-positive`, `schubmult.mult.positivity.posify`). When
  $u$ one-dominates $w$, `posify` strips the first row and recurses on $(\phi_1 u, v', \phi_1 w)$
  over the shifted alphabet $y_2, y_3, \ldots$, passed as a plain tuple. Two bugs met there: the
  reduced coefficient was still computed in the unshifted alphabet, so any recursion that bottomed
  out in the integer program returned $c(y_1, y_2, \ldots)$ instead of $c(y_2, y_3, \ldots)$; and
  `compute_positive_rep` used `tuple.index`, which raises on the $z$ variables where
  `GeneratingSet.index` returns `-1`. Hit for instance by $u=2431$, $v=1432$, $w=34512$, where
  `schubmult_q_double 2 4 3 1 - 1 4 3 2 --mixed-var --display-positive` died with a bare
  `Exception`. The reduced coefficient is now computed in the shifted alphabet and
  `compute_positive_rep` accepts plain sequences. `posify` and `q_posify` now reconstruct every
  structure constant on all of $S_4$ (5,558 classical and 11,422 quantum coefficients), and both
  are covered by direct unit tests.

## 5.2.0b2

Pre-release of 5.2.0: SageMath integration (`schubmult.sage`), a correctness fix for parabolic
quantum products with trailing size-1 blocks, and much faster `ElementaryBasis` transitions. Since
5.2.0b1: parabolic quantum Grothendieck products, a manifestly positive expansion of double
Grothendieck polynomials in double Schubert polynomials, a transition + Monk kernel (lrcalc's
algorithm) with a cost-model hybrid, probabilistic zero testing for the double and quantum double
kernels, and fast normalization of double Grothendieck coefficients. Pre-releases install with
`pip install --pre schubmult`; `pip install schubmult` keeps giving 5.1.1 until 5.2.0 is final.

### Added

- **Positive expansion of double Grothendieck polynomials in double Schubert polynomials**
  (`schubmult.mult.groth_double.dgroth_to_dschub_positive`). Writes
  $\mathfrak G_v(x;z)=\sum_w a_{v,w}(\beta,z)\,\mathfrak S_w(x;z)$ with every $a_{v,w}$ in
  $\mathbb N[\beta,z]$, as a sum over triples of pipe dreams with no sign and no change of variables:
  the Fomin--Kirillov Cauchy factorization over Demazure products
  $\mathfrak G_v(x;z)=\sum_{u\,\star\,v'=v}\beta^{\ell(u)+\ell(v')-\ell(v)}\mathfrak G_{u^{-1}}(z)\mathfrak G_{v'}(x)$,
  then Lenart's integer expansion of $\mathfrak G_{v'}(x)$ in Schubert polynomials
  (`WCGraph.groth_to_schub`), then $\mathfrak S_{u'}(x)=\sum_{u'=aw}\mathfrak S_a(z)\mathfrak S_w(x;z)$.
  Agrees with the exact divided-difference expansion `dgroth_to_dschub` on all of $S_4$ and samples
  in $S_5$. Also new, and conjectural: `dgroth_positive_phantom_expansion` (the sign-normalized
  staircase phantom expansion in the formal-inverse alphabet, with positivity checked at every step
  and a `ValueError` on failure) and `dgroth_copipe_expansion`, an unsigned reduced-pipe-dream /
  co-pipe-dream formula for the same coefficients, verified against the recurrence for every
  permutation in $S_6$. These are small-rank research routines, not multiplication kernels.
- **Parabolic quantum Grothendieck products.** `grothmult_q` and `grothmult_q_double` accept
  `--parabolic g1 g2 ...` (block sizes) and return the product in $QK(G/P)$ resp. $QK_T(G/P)$ for the
  partial flag variety $Fl(g_1, g_1+g_2, \ldots; n)$; inputs must be minimal coset representatives.
  Uses Kato's ring homomorphism $QK_T(G/B)\twoheadrightarrow QK_T(G/P)$,
  $\mathcal O^w\mapsto\mathcal O^{[w]_P}$, $Q_j\mapsto 1$ for $j\in P$ (arXiv:1906.09343, Thm 2.19),
  so unlike `schubmult_q --parabolic` there is no Peterson--Woodward comparison term by term. Exposed
  on the web app too.
- **Transition + Monk kernel and a cost-model hybrid for single Schubert products**
  (`schubmult.mult.transition`). `schubmult_py_transition` multiplies by expanding one factor into
  monomials with the Lascoux--Schützenberger transition recursion (`transition_monomials`) and
  folding them into the other factor one variable at a time by Monk's rule, as a Horner scheme over
  the Schubert basis -- lrcalc's algorithm. Its cost is driven by the number of pipe dreams
  (`pipe_dream_count`), the v-path kernel's by the number of v-paths, and an exhaustive comparison
  over $S_7$ (all 12.7M unordered pairs) and scaling families to $S_{12}$ showed each is faster by
  large factors where the other is slow; `schubmult_py_hybrid` picks between them with a cost model
  fitted on that data. Both have C++ implementations in the extension. `schubmult_py` and `Sx` are
  unchanged; the hybrid is opt-in.
- **Probabilistic zero testing in the double and quantum double kernels**
  (`schubmult_double --probabilistic`, `schubmult_q_double --probabilistic`;
  `DoubleSchubertPolynomialRing(R, probabilistic=True)` in Sage). The layered DP of
  `schubmult_double` has signed terms that cancel: a state whose partial sum is zero as a polynomial
  but not structurally keeps fanning out, and its leaves are output terms with coefficient zero
  (4187 terms returned for a 246-term answer). Partial sums are now shadowed by exact evaluations
  at random integer points (Schwartz--Zippel; `schubmult.mult._shadow`) and dead states are pruned
  as they arise. `X([4,1,6,5,2,3]) * X([8,1,7,6,2,3,5,4])` in Sage went from 11 s to 0.5 s. The
  quantum double kernel keys its states by $q$-monomial, which alone makes the exact path ~18%
  faster; with `--probabilistic` the benchmark `--code 2 0 5 5 0 5 - 3 0 5 0 3 3` halves again
  (33 s / 2.65 GB -> 14.5 s / 0.84 GB). Exposed on the web app as a checkbox.
- **Unexpanded coefficients in the Sage rings** (`raw_coefficients=True` on
  `DoubleSchubertPolynomialRing`, `GrothendieckPolynomialRing`, ...). Every native Sage polynomial
  ring stores expanded normal forms, and converting the kernels' factored coefficients through
  libsingular dominated the time of large products. With `raw_coefficients=True` the base ring is
  `schubmult.sage.symengine_ring.SymEngineRing`, whose elements are the kernel's SymEngine
  expressions as is; zero testing is probabilistic (`nonzero_mask`, `is_identically_zero`) and
  printing normalizes all coefficients at once with shared subtrees.
- **`--simplify` on `grothmult_double`, `grothmult_q_double`** (and `schubmult_double`,
  `schubmult_q_double`): normalize the output coefficients. Slower, but the printed result shrinks
  from tens of thousands of characters per coefficient to something readable.
- **Web app: download results as a file.** A checkbox emits the full result as a file download
  instead of the text box, with its own limit (`SCHUBMULT_MAX_DOWNLOAD_BYTES`, default 100 MB)
  separate from the display limit (`SCHUBMULT_MAX_OUTPUT_BYTES`, default 1 MB), for users who
  actually want a large product rather than a truncated one.
- **Baseline type hints** (`schubmult._typing`: `PermLike`, `PermCoeffDict`, `Alphabet`, `Expr`,
  `Coeff`) on `Permutation`, `RCGraph`, `WCGraph`, the Grothendieck kernels and the variable
  machinery, checked with mypy on that subset.
- **`schubmult.sage`: SageMath integration.** Sage parents built on `CombinatorialFreeModule`
  whose arithmetic is delegated to the schubmult kernels, alongside Sage's own
  `SchubertPolynomialRing`:
  - `DoubleSchubertPolynomialRing(R, alphabet='y')` -- double Schubert polynomials
    $\mathfrak S_w(x; y)$ over `R[y, z]`; a ring in another alphabet
    (`DoubleSchubertPolynomialRing(R, 'z')`) coerces in, so `X(u) * Z(v)` is the mixed product
    $\mathfrak S_u(x;y)\,\mathfrak S_v(x;z)$ expanded in the `y`-basis.
  - `QuantumSchubertPolynomialRing(R, parabolic=None)` and
    `QuantumDoubleSchubertPolynomialRing(R, alphabet='y', parabolic=None)` -- quantum and
    quantum double Schubert polynomials over `R[q]` resp. `R[q, y, z]`; `parabolic=(n_1, ..., n_k)`
    gives the partial flag variety with those block sizes, with an implicit unbounded last block
    (basis permutations may have descents exactly at the recorded boundaries and be increasing
    beyond them; products extend by one new block as needed, never by enlarging a recorded one).
  - `GrothendieckPolynomialRing(R)` and `DoubleGrothendieckPolynomialRing(R, alphabet='y')` --
    $\beta$-Grothendieck polynomials $\mathfrak G^\beta_w(x)$ over `R[beta]` and their double
    versions $\mathfrak G^\beta_w(x; y)$ (with $x \oplus y = x + y + \beta x y$) over the fraction
    field of `R[beta, y, z]`, where the equivariant K-theoretic structure constants live (denominators
    are products of $1 + \beta y_i$). `beta()` returns the deformation parameter; $\beta = 0$
    recovers the (double) Schubert polynomials. Coefficients of the double ring are reduced
    rational functions computed without any symbolic expansion on the schubmult side (a flat
    numerator / atom-power denominator evaluation in the libsingular ring underneath, one gcd per
    coefficient); a triple product of `S_4` elements with 24 terms and numerators of ~10^4 terms
    takes a few seconds.
  - `PolynomialAlgebra(R)` and `PolynomialAlgebra(R, n)` -- the polynomial ring `R[x0, x1, ...]`
    (resp. in `n` variables) as a Sage parent with realizations (like `SymmetricFunctions`), each
    indexed as in the literature: `schubert()` and `grothendieck()` by permutations (`S[3, 1, 2]`);
    `monomial()`, `key()`, `fundamental_slide()`, `monomial_slide()`, `forest()` and the K-theoretic
    `glide()`, `lascoux()`, `grove()` by weak compositions (`k[2, 0, 1]`); and, in `n` variables only,
    `elementary()` -- products of elementary symmetric polynomials `e_a(x0..x_{j-1})`, whose indexing
    depends on `n`. The K-theoretic bases are at `beta = -1`, the classical convention
    (`G[1, 3, 2].expand()` is `x0 + x1 - x0*x1`); `GrothendieckPolynomialRing` and
    `DoubleGrothendieckPolynomialRing` are unaffected and keep `beta` as a variable of their base ring.
    schubmult's own bases work at `beta = 1` and the
    layer converts through the grading (`P^{-1}_a(x) = (-1)^|a| P^{1}_a(-x)`). All bases coerce into one another through the
    monomial basis, products come from the schubmult bases and Schubert kernels, Sage's
    `SchubertPolynomialRing` and `KeyPolynomials` coerce in, and the elements coerce into the (double,
    quantum, Grothendieck) Schubert rings above. schubmult's own `PolynomialAlgebra` is graded by the
    number of variables (keys of different lengths multiply to zero, the structure dual to the free
    algebra); the Sage parents are the plain polynomial ring and pad keys to a common number of
    variables before calling schubmult.
  - All accept lists/`Permutation`s, Sage polynomials (finite or `InfinitePolynomialRing`), and
    elements of `SchubertPolynomialRing`, `KeyPolynomials` and `AtomPolynomials` (whose variables are
    read as `x`, as Sage's Schubert ring does; these also coerce, so `X(w) + k([1])` works).
    `project(n)` drops the classes that vanish in the flag variety of `C^n` (the rings are stable, so
    a product carries every class of the infinite flag variety; e.g. Buch's equivariant quantum
    `Gr(2, 5)` example is `(QD(u) * QD(v)).project(5)` with `parabolic=(2, 3)`).
    `from_symmetric_function(f, n)` expands a symmetric function in `x0..x{n-1}` (a Schur function
    gives the Grassmannian Schubert polynomial with descent at `n`) and `to_symmetric_function(n=None)`
    reads a symmetric element back as a Schur expansion over the coefficient variables (Grassmannian
    double Schubert polynomials are factorial Schur functions). `expand()` lands in
    `R[x0.., y0.., q0..]`, 0-indexed like Sage; `divided_difference(i)` on the double ring.
    Coefficients are converted at the boundary, so nothing SymEngine-flavoured leaks into the Sage API.
  - Sage is **not** a dependency: the subpackage is inert unless imported, and
    `tests/test_api_surface.py::test_package_is_fully_usable_without_sage` runs the whole package
    with Sage imports blocked. Install schubmult into a Sage environment
    (`sage -pip install schubmult`) to use it; CI runs the Sage doctests in a separate job against
    conda-forge Sage.
- **`strip_zeros(exact=True)` on every ring element.** The kernels leave coefficients as products of
  factors, and in large products a sizeable fraction of them cancel to zero without looking like it
  (7868 -> 3845 terms for a quantum double product in $S_8$). `strip_zeros()` (now on
  `BaseRingElement`, so available in every ring) still only drops literal zeros; `exact=True` also drops
  coefficients that are zero as polynomials, detected by evaluating them at random integer points in
  exact arithmetic with memoized shared subtrees (`schubmult.symbolic.functions.vanish_at_random_points`)
  -- about 0.7x the cost of the product itself, versus ~10x for expanding the coefficients. Products
  are unchanged: stripping stays opt-in.

### Fixed

- **Parabolic quantum products with a trailing size-1 block** (`QPSx(2, 3, 1)`,
  `QPSx(2, 3, 1, 1)`, ...). `apply_peterson_woodward` inferred the ambient flag size from the last
  parabolic generator, and a size-1 block contributes none, so the ambient was taken one block
  short: result permutations of length exactly `sum(blocks)` were dropped (for
  $\sigma_{32}\sigma_1$ with blocks `(2,3,1)` the class $\sigma_{42}$ vanished) and the product no
  longer matched the basis polynomials. `apply_peterson_woodward(..., n=)` now takes the ambient
  size explicitly and the parabolic rings pass `sum(blocks)`. `QPSx(2, 3)`, `(2, 3, 1)`,
  `(2, 3, 2)` and `(2, 3, 1, 1)` now all agree, as they should. The CLI (`--parabolic`), which only
  knows generator indices, is unchanged.
- **`CompositionSchubertPolyBasis` received `(perm, length)` keys.** Transitions landing in a
  Schubert-type basis (from `MonomialBasis`, `GrothendieckPolyBasis`, and `SchubertPolyBasis` itself)
  handed the target the keys of `SchubertPolyBasis` without normalizing them, so
  `PolynomialAlgebra(CompositionSchubertPolyBasis(x)).from_expr(...)` and every `change_basis` into
  that basis produced elements keyed by permutations instead of Lehmer codes, and any transition out
  of the ring then failed. Keys now go through the target basis's `attach_key`.

### Changed

- **Double Grothendieck coefficients are normalized in the multiplicative variables.**
  `DoubleGrothendieckElement.simplify()` ran `sympy.cancel` on the raw kernel output; coefficients
  of one product in $K_T(Fl_5)$ reach ~65k characters unexpanded and took 8--58 s each (274 s for
  `DGx([5,1,3,2,4]) * DGx([2,1,5,4,3])`, 56 terms; a 10-product run was 332 s against 0.2 s for
  Buch's EquivCalc). Cancellation is now done in $t_i = 1+\beta y_i$: every coefficient is a Laurent
  polynomial in the $t_i$, the denominator atoms become monomials, a single expansion collects
  everything and the denominator is read off as the monomial of negative exponents. No gcd is
  computed and nothing is expanded in $y$.
- **`grothmult_double` keeps its result factored as Grothendieck factorial elementary symmetric
  functions.** The kernel now parallels `schubmult_double` directly -- the v-path's layer factors are
  the $K$-theoretic factorial elementaries `groth_elem_sym_poly` / `groth_elem_sym_func`, with the
  Pieri coefficients in closed form (`_tilde_elem_sym_frac`) -- instead of transitioning
  $\mathfrak G_v$ to the double Schubert basis first and applying the Schubert Pieri rule. The
  quantum double kernel iterates its v-paths top-down for the same reason. `BoundedWCFactorAlgebra`'s
  `full_groth_elem` likewise runs the Grothendieck v-path directly, with each layer factor
  $\tilde E_{p,k}(x;0)=G_{1^p}(x_1..x_k)+\beta\,G_{1^{p+1}}(x_1..x_k)$ as a sum of elementary
  Grothendieck WC graphs (`groth_elem_factor`), rather than approximating with Schubert elementaries.
- **`positivity.py`** lost years-old, misleading comments and picked up a few small optimizations;
  behaviour of `--display-positive` is unchanged.
- **`ElementaryBasis` <-> `SchubertBasis` transitions are computed blockwise.** Both directions
  go through the finite `(numvars, degree)` block: every elementary product of that degree is
  expanded in the Schubert basis by the Pieri rule (`ElementaryBasis.schubert_block`, cached), which
  is the Schubert -> Elem matrix, and its inverse is Elem -> Schubert. This replaces
  `Sx.from_expr` on staircase-padded monomial-symmetric polynomials and RC-graph enumeration of
  `S_{perm w0}`; e.g. `FA(2) * FA(2, 1)` in the elementary basis went from 25 s to 0.04 s. Results
  are identical on every key checked ($n \le 3$, degree $\le 4$). `ElementaryBasis.degree_keys`
  and `transition_from_schubert` are new; `ElementaryBasis.staircase` is gone.
- **Test suite runs in ~1 min instead of ~8.** Slow tests were made cheaper without losing
  coverage: exact zero tests of rational-function identities now evaluate at random rational
  points (`schubmult.utils.test_utils.vanishes`) instead of `sympy.cancel` on huge unsimplified
  differences (90 s -> 0.2 s for the double Grothendieck round trip); the heaviest
  `--display-positive` script fixtures were replaced by same-flag, smaller permutations; a few
  ring examples dropped one degree. CI runs `pytest -n auto` (`pytest-xdist`; `pip install -e
  .[test]` locally) and triggers on pull requests into `develop` as well as `main`.
- **Integration branch renamed `redevelop` -> `develop`.** Feature branches PR into `develop`;
  `main` only receives final releases from `develop` or a `hotfix/*` branch.
- **Docs deploy only from final release tags.** The docs workflow no longer runs on pushes to
  `main`; it runs on release tags and refuses `.dev`, local (`+...`), and pre-release
  (`a`/`b`/`rc`) versions, so a pre-release tag publishes wheels but leaves the documentation site
  at the last final release.

## 5.1.1

Patch release: compatibility with PuLP 4.0.0, a correctness fix for the elementary basis of
the free algebra, and a much lighter import footprint (SymPy loads only when needed).

### Fixed

- **`--display-positive` under PuLP 4.0.0.** PuLP 4.0.0 (released after 5.1.0) broke
  `compute_positive_rep` and `grothmult_double --display-positive` in several ways:
  `expr == <symengine Integer>` now yields a bare `False` instead of a constraint
  (`TypeError: A False object cannot be passed as a constraint`), `pulp.LpStatus` was removed
  and `LpProblem.solve` returns an `LpSolveStats` object, `LpAffineExpression(dict)` can no
  longer form constraints, and variables become unusable once their `LpProblem` is garbage
  collected. Constraints are now built with `int(...)` right-hand sides and `lpSum`, status is
  read via a helper that accepts both APIs, and variable values are read while the problem is
  alive. The code runs on both PuLP 3.3.x and 4.0; the requirement is
  `PuLP[cbc]>=3.3.2, <4` for now so that a resolver does not pull in 4.x untested.
- **`ElementaryBasis` / `ElemSymPolyBasis` were not dual.** Keys are `(tup, numvars)` with
  `tup[:numvars-1]` the flag part ($e_{a_i}(x_1..x_i)$) and `tup[numvars-1:]` the symmetric
  tail (a sorted product of $e_k(x_1..x_n)$). `ElementaryBasis.transition_schubert` built its
  staircase from the key's own tail length, so `Elem(key)` only annihilated the `E(key')`
  whose tail fit inside that staircase; e.g. $\langle \mathrm{Elem}((0,2),2),\,
  E((0,1,1),2)\rangle = 1$ ($e_2$ against $e_1^2$). The staircase is now padded uniformly to
  the degree, `SchubertBasis.transition_elementary` uses the same staircase and emits
  canonical keys (zeros stripped from the tail, tail sorted, `(0,)` if empty), and the
  `numvars == 1` slicing bug in `transition_schubert` is gone. `Elem -> Schub -> Elem` is
  now the identity and the delta property holds on every canonical key checked
  ($n \le 4$, degree $\le 4$). `SchubertPolyBasis.transition_elementary` emits the same
  canonical keys.
- `MonomialSlideBasis` / `MonomialSlidePolyBasis` declare each other as `dual_basis()`;
  `GrovePolyBasis` expands through its monomial basis so `expand()` returns a polynomial;
  `GrothendieckPolyBasis` products go through the `grothmult_py` kernel at $\beta = 1$
  instead of the ring-level route. The polynomial-algebra coproduct is the free-algebra
  product's adjoint again for every declared dual pair.
- `BaseSchubertRing` defines `__hash__` consistent with its `__eq__` (type and generating
  sets), so rings can be dict keys and cache keys; ring *elements* are explicitly unhashable
  (`__hash__ = None`) since they are mutable dicts.

### Changed

- **SymPy is imported lazily.** `schubmult.symbolic` exposes SymPy names as
  `schubmult.utils._lazy.LazyAttr` proxies that resolve on first call, attribute access or
  subclassing; the ring-domain protocol (`EXRAW`, `CoercionFailed`, `Ring`, ...) lives in the
  new SymPy-free `schubmult.symbolic.domain`; ring elements print through
  `schubmult.utils._printable.LazyPrintable` instead of subclassing SymPy's `Printable`;
  `schubmult.mult` and the kernels in `schubmult.mult.single` import SymPy/SymEngine only
  inside the functions that need them. `schubmult_py` with integer output never loads SymPy,
  and the CLI sets `OPENBLAS_NUM_THREADS`/`OMP_NUM_THREADS`/`MKL_NUM_THREADS=1` before
  importing numpy. Import time and CLI start-up drop accordingly; no public names moved.
- Ring elements print as linear text built from SymEngine's `str` (terms sorted by length
  then permutation) instead of SymPy's pretty printer, which took seconds on large double
  Grothendieck coefficients. `_repr_latex_` is disabled for these elements so notebooks show
  the fast form; call `latex(elem)` or `pretty(elem)` explicitly for the SymPy renderings.
- The PuLP requirement is `PuLP[cbc]>=3.3.2, <4` (was `PuLP>=2.7.0,<4`). `--display-positive`
  builds variables with `LpProblem.add_variable` and solves with `COIN_CMD` using the CBC
  binary from the `[cbc]` extra (`cbcbox`), replacing `LpVariable(...)` and `PULP_CBC_CMD`.
- Ruff `UP038` is no longer ignored; `isinstance` checks use `X | Y` unions.

### Added

- `benchmark_schubmult.py`: timing harness for the `schubmult_*`/`grothmult_*` kernels.
- `web/`: a small Flask wrapper exposing the CLI scripts through a web form and
  `POST /api/compute`, embeddable via `<iframe>` (see `web/README.md`, `web/DEPLOY.md`).
- Tests: `tests/rings/test_duality.py` covers `ElementaryBasis` and `MonomialSlideBasis`,
  includes colliding elementary keys, and checks that the free-algebra product is adjoint to
  the polynomial coproduct (and vice versa) for every dual pair; more polynomial-algebra and
  free-algebra basis round-trip tests in `tests/rings/`.
- CI runs on pushes to `redevelop` as well as `main`.

## 5.1.0

Grothendieck products on the command line and in `schubmult.mult`, including the quantum
and quantum double cases; the multiplication kernels stop expanding coefficients.

### Added

- **`grothmult_py`, `grothmult_double`, `grothmult_q`, `grothmult_q_double` command-line
  scripts.** The README and API reference on GitHub have described the Grothendieck CLI
  since 5.0.0 was tagged, but the 5.0.0 release only shipped `grothmult_py` (via the slow
  ring-expansion route) and `grothmult_double`; `grothmult_q` and `grothmult_q_double` did
  not exist. All four are now installed alongside the `schubmult_*` scripts, accept the
  same options (`--code`, `--display-mode`, `--mixed-var`, `--display-positive` for the
  double case), and have script tests with JSON fixtures.
- **`schubmult.mult.groth.grothmult_py(perm_dict, v, beta)`**: ordinary
  $\beta$-Grothendieck products in the $G$ basis, computed by expanding $G_v$ into Schubert
  polynomials and pushing each through the theta-code v-path layers with the binomial
  closed form `groth_elem_sym_coeff`. Replaces the ring-level `groth_mul_full_with_ring`
  route in `GrothendieckRing`; typical products are orders of magnitude faster.
- **`schubmult.mult.groth_quantum.grothmult_q`** and
  **`schubmult.mult.groth_quantum_double.grothmult_q_double`**: quantum and quantum double
  $\beta$-Grothendieck products for the Lenart-Maeno quantization $G^q_v = Q(G_v)$, with
  $Q_j = \beta^2 q_j$ so that $\beta = 0$ recovers the quantum double Schubert polynomials
  and $\beta = -1$ the Lenart-Maeno polynomials representing $QK_T(Fl_n)$. The rule is an
  equivariant quantum $K$-Pieri formula over Naito-Sagaki chains in the quantum Bruhat
  graph, assembled Molev-Sagan style. The type A rule and its specializations are proved.
  The implementation was also verified symbolically in
  $QK_T(Fl_3)$ and under random specializations in $QK_T(Fl_4)$ against the
  Maeno-Naito-Sagaki presentation, and its specializations ($q = 0$, $\beta = 0$,
  $y = 0$ with $\beta = -1$) are theorems or existing kernels. Also exported:
  `grothmult_q_pieri`, `grothmult_q_double_pieri`, `grothmult_q_double_top`,
  `lm_quantize`, `qgroth_poly`, `quantum_elem_sym`, `quantum_pieri_chains`.
- `DoubleGrothendieckElement.simplify()` puts the rational coefficients in $y$ and $\beta$
  in normal form (`sympy.cancel`, then `factor`), dropping terms that simplify to zero.
  `BaseRingElement.simplify()` applies `.simplify()` coefficientwise for any ring.
- `NilHeckeRing.isobaric(..., neg=True)` and `g_isobaric(neg=True)` for the
  $\partial_i(1 - \beta x_{i+1})$ convention.
- Test coverage for every kernel in `schubmult.mult` (`tests/mult/`), the C++
  acceleration layer (`test_accel.py`), and positivity (`test_positivity.py`).
- API reference regenerated from docstrings with pydoc-markdown and published with
  MkDocs (`docs/`, `pip install -e ".[docs]"`, GitHub Pages workflow).

### Changed

- **Multiplication kernels no longer expand coefficients.** `grothmult_double` and the
  quantum double kernels keep coefficients as structured products and flat fractions
  instead of calling `expand()`/`cancel()` on every term. This is what makes the quantum
  double Grothendieck kernel usable; `grothmult_double` itself is also considerably
  faster. Call `.simplify()` (or `sympy.cancel`) on the result if a normal form is wanted.
- `BaseRing.from_dict(element)` drops its unused `orig_domain` parameter and builds the
  element in one pass.
- `NilHeckeRing`/`NilHeckeElement` derive from `BaseRing`/`BaseRingElement`.

### Removed

- The research scripts that lived under `src/schubmult/_scripts/` (including the
  `unlinted/` tree and `lr_rule_verify`) are no longer part of the package. Only the eight
  `schubmult_*`/`grothmult_*` CLI entry points remain in `_scripts`.

### Fixed

- `grothmult_double` failed at import on Windows (`resource` is POSIX-only; the memory cap
  is now skipped where it is unavailable).

## 5.0.0

The multiplication kernels are now compiled C++. This release consolidates the
5.0.0b1 and 5.0.0b2 pre-releases.

### Changed

- **The Schubert multiplication kernels run in a C++ extension (`schubmult.schubmult_cpp`).**
  `schubmult_py`, `schubmult_double`, `schubmult_q_fast`, `schubmult_q_double_fast`,
  `schubmult_double_from_elems` and `schubmult_double_alt_from_elems` — and therefore
  every ring product built on them — dispatch to ports of the same algorithms in `cpp/`.
  Results are identical to the Python kernels (coefficients are still unexpanded symengine
  expressions); typical products are one to two orders of magnitude faster. The Python
  kernels remain as the fallback for permutations beyond the compiled size limit
  (`MAXN`, default 32). `SCHUBMULT_NO_CPP=1` forces the Python kernels.
- **Binary wheels for Linux, macOS and Windows** (CPython 3.10–3.14). The extension uses
  only the Python C API — coefficients are handled as `symengine` Python objects — so it
  has no SymEngine C++ dependency and builds from source with any C++17 compiler.
- Ring products no longer re-scan every coefficient's `free_symbols` when assembling the
  result, and products are computed directly in the ring's variables instead of in generic
  variables followed by a substitution pass.
- `requires-python` is now `>=3.10` (3.9 was declared but never supported).
- The PuLP requirement is `PuLP>=2.7.0,<4`. The PuLP 4 pre-releases are a rewrite with an
  incompatible API (no `LpVariable(name=...)`, no bundled CBC) and broke `--display-positive`.

### Added

- Standalone C++ command-line tools in `cpp/` (`schubmult_core`, `schubmult_double_core`,
  `schubmult_q_core`, `schubmult_q_double_core`) mirroring the CLI scripts, including
  `--display-positive` for the double kernel (MILP via `cbc`). These are development tools
  built with `make`; they need the SymEngine C++ headers.

### Fixed

- The script test fixtures are located relative to the test modules, so the test suite
  runs against a non-editable install.

## 4.2.0

### Fixed

- **Parabolic quantum ring constructors were unusable due to a circular import.**
  `schubmult.rings.schubert.schubert_ring` imported `quantum_schubert_ring` at module
  load time, closing a cycle through `parabolic_quantum_double_schubert_ring`. Entering
  the cycle at the parabolic module — as any of `ParabolicQuantumDoubleSchubertRing`,
  `make_parabolic_quantum_basis`, or `make_single_parabolic_quantum_basis` did — raised

  ```
  ImportError: cannot import name 'ParabolicQuantumDoubleSchubertElement' from
  partially initialized module '...parabolic_quantum_double_schubert_ring'
  ```

  The import is now deferred to the single call site that needs it. Reported by an
  external smoke test of 4.1.0, which found the bug while trying to compute QH*(P^3);
  that computation is now a regression test.

- **Five `dual_basis()` declarations raised instead of returning the dual basis.**
  Each imported the right class name from the wrong module:
  `GrothendieckPolyBasis` looked for `GrothendieckBasis` in `free_algebra.schubert_basis`,
  `GlidePolyBasis` and `LascouxPolyBasis` both looked in `free_algebra.fundamental_slide_basis`,
  and `LascouxBasis` looked for `LascouxPolyBasis` in `polynomial_algebra.key_poly_basis`.
  `GrovePolyBasis` declared no dual at all and inherited the base implementation, which
  returns `None`. Every declared dual pair now round-trips in both directions.

### Added

- Grothendieck polynomial multiplication (`schubmult.mult.groth`,
  `schubmult.mult.groth_double`) and a double Grothendieck ring
  (`rings.schubert.double_grothendieck_ring`).
- Lascoux and glide polynomial bases, in both the free algebra
  (`rings.free_algebra.lascoux_basis`, `glide_basis`) and the polynomial algebra
  (`rings.polynomial_algebra.lascoux_poly_basis`, `glide_poly_basis`).
- Chevalley/Monk formula module `rings.schubert.chevalley`.
- Double Grothendieck polynomial separated-descents multiplication (`schubmult.mult.separated_descents`).
- Weak order operations on `Permutation`: `weak_order_leq`, `weak_order_meet`,
  `weak_order_join`.
- Verification scripts `groth_lr_rule` and `verify_quantum_triple_positive`.

### Removed

- `rings.combinatorial.bounded_double_rc_factor_algebra`, an abandoned line of work
  that could not be imported: it required `DecoratedRCGraph`, which had already been
  commented out of `combinatorics.rc_graph`. Its three classes
  (`BoundedDoubleRCFactorAlgebra`, `BoundedDoubleRCFactorAlgebraElement`,
  `BoundedDoubleRCFactorPrintingTerm`) were advertised by `dir(schubmult)` but raised
  `AttributeError` on access. Nothing referenced them. The unrelated
  `BoundedRCFactorAlgebra` is unaffected.
- The commented-out `DecoratedRCGraph` class body and its `full_CEM_double` /
  `elem_squash` helpers, which had no live definitions or callers.

### Notes

- The free algebra is the dual of the polynomial algebra, so each free algebra basis
  is the dual basis to the correspondingly named polynomial basis. The naming
  convention carries the pairing: `SchubertBasis` / `SchubertPolyBasis`,
  `GrothendieckBasis` / `GrothendieckPolyBasis`, `LascouxBasis` / `LascouxPolyBasis`,
  `GlideBasis` / `GlidePolyBasis`, `GroveBasis` / `GrovePolyBasis`, `KeyBasis` /
  `KeyPolyBasis`, `ForestBasis` / `ForestPolyBasis`, `FundamentalSlideBasis` /
  `FundamentalSlidePolyBasis`, `MonomialSlideBasis` / `MonomialSlidePolyBasis`,
  `CompositionSchubertBasis` / `CompositionSchubertPolyBasis`,
  `SeparatedDescentsBasis` / `SepDescPolyBasis`, `ElementaryBasis` /
  `ElemSymPolyBasis`, and `WordBasis` / `MonomialBasis`. Where a dual is itself
  realized inside the free algebra it is named explicitly: `ForestDual`, `GlideDual`,
  `GroveDual`.
- The PyPI project description is generated from `README.md`, which documents the
  current (4.x) API. Releases before this one carried a v1.x-era description.
