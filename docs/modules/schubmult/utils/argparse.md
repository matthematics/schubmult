<a id="schubmult.utils.argparse"></a>

# schubmult.utils.argparse

Shared command-line parsing for the ``schubmult_*`` scripts (`schub_argparse`).

<a id="schubmult.utils.argparse.parabolic_blocks"></a>

#### parabolic\_blocks

```python
def parabolic_blocks(blocks)
```

Return the simple reflections and ambient rank specified by CLI block sizes.

<a id="schubmult.utils.argparse.supported_schubert_types"></a>

#### supported\_schubert\_types

```python
def supported_schubert_types(prog_name: str) -> tuple[str, ...]
```

Types available for a CLI program, also used by the web calculator.

<a id="schubmult.utils.argparse.schub_argparse"></a>

#### schub\_argparse

```python
def schub_argparse(prog_name,
                   description,
                   argv,
                   quantum=False,
                   yz=False,
                   coprod=True)
```

Parse the common CLI of the ``schubmult_*`` scripts and return ``(args, formatter)``.

Permutations are given as space-separated integers separated by ``-`` (or Lehmer codes with
``--code``); ``quantum`` adds the ``--parabolic`` options, ``yz`` the double-variable and
``--display-positive`` options, ``coprod`` the ``--coprod`` mode. ``--display-mode`` selects the
``formatter`` (a callable rendering expressions as LaTeX, pretty, basic, sympy, or ``None`` for
raw). Hidden ``-g`` dumps the parsed arguments to a JSON file for the script test suite and
exits. Also initializes SymPy printing and logging.

<a id="schubmult.utils.argparse.grothendieck_cli_variables"></a>

#### grothendieck\_cli\_variables

```python
def grothendieck_cli_variables(args)
```

Coefficient alphabets for the two double Grothendieck CLIs.

