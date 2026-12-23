# Contributing to schubmult

Contributions are welcome, including bug fixes, mathematical counterexamples, tests, documentation, and measured performance improvements. For substantial changes, open an issue first to discuss the approach.

## Reporting issues

For bugs, include the schubmult and Python versions, operating system, installation method, and a minimal reproducible example. For an incorrect result, include the actual output and the expected result, with enough detail to verify why the expected result is correct. Please search existing issues before opening a new one.

## Development setup

schubmult requires Python 3.10 or later. An editable installation builds the native C++ extension, so you may need a C++ compiler and build tools for your platform.

```bash
git clone https://github.com/matthematics/schubmult.git
cd schubmult
python -m pip install -e ".[test]"
python -m pip install ruff
```

The `test` extra installs pytest, pytest-xdist, and mypy. SageMath-specific functionality and web deployment have additional requirements; see the relevant project documentation.

## Tests and checks

Run the full test suite before submitting a change:

```bash
python -m pytest
```

While developing, run the smallest relevant test module or selection, then run the full suite when practical. Script tests compare command-line output against cases in `tests/scripts/data`.

The CI checks include:

```bash
ruff check .
mypy
```

Some tests require optional external environments or dependencies and may be skipped when those are unavailable. Mention any relevant checks you could not run.

## Mathematical and algorithmic changes

Mathematical correctness is central to this project. For changes affecting formulas, multiplication rules, or combinatorial algorithms:

- State the conventions and assumptions that the implementation uses.
- Add a focused regression test, preferably with a small example that fails before the change.
- Explain the source of the expected result: for example, a theorem or reference, a hand-checkable calculation, or an independent computation.
- Do not treat agreement between two code paths as independent verification if they share the same underlying implementation.
- Clearly identify experimental or empirically checked behavior; do not describe it as proved.

Keep symbolic expressions factored when possible. Use the `schubmult.symbolic` facade for SymPy/SymEngine functionality, and avoid expanding expressions solely to normalize them or check whether they vanish.

## Pull requests

Ordinary feature and bug-fix branches should be based on `develop`, and pull requests should target `develop`. `main` is reserved for releases and the repository's hotfix process.

In your pull request:

- Describe the problem and the change, and link any related issue.
- Summarize the tests and checks you ran.
- Call out changes to public behavior, APIs, or documentation.
- Keep the change focused; separate unrelated refactors when practical.

Please make sure the test suite and applicable checks pass before requesting review. 
