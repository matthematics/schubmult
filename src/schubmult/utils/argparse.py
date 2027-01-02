"""Shared command-line parsing for the ``schubmult_*`` scripts (`schub_argparse`)."""

import sys  # noqa: F401
from argparse import SUPPRESS, Action, ArgumentParser, ArgumentTypeError, RawDescriptionHelpFormatter

# from sympy import init_printing
from schubmult.utils.logging import init_logging

# Indexed.sympify_sympystr = lambda x, p: f"{p.doprint(x.args[0])}_{x.args[1]}"


class _RemovedMultAction(Action):
    def __call__(self, parser, namespace, values, option_string=None):  # noqa: ARG002
        parser.error("--mult has been removed; multiply by polynomials with the ring API, e.g. DSx(w) * x[1]")


def _positive_int(text):
    try:
        value = int(text)
    except ValueError:
        raise ArgumentTypeError(f"invalid integer value: {text!r}") from None
    if value < 1:
        raise ArgumentTypeError(f"must be at least 1, got {value}")
    return value


def parabolic_blocks(blocks):
    """Return the simple reflections and ambient rank specified by CLI block sizes."""
    generators = []
    n = 0
    for size in blocks:
        generators.extend(range(n + 1, n + size))
        n += size
    return generators, n


def supported_schubert_types(prog_name: str) -> tuple[str, ...]:
    """Types available for a CLI program, also used by the web calculator."""
    return ("A", "B", "C", "D") if prog_name in ("schubmult_py", "schubmult_double", "schubmult_q", "grothmult_py", "grothmult_double") else ("A",)


def _validate_double_options(parser, prog_name, args):
    """Reject shared double-variable flags that a CLI cannot honor."""
    supported = {
        "schubmult_double": {"--down", "--no-check", "--expand", "--optimizer-message", "--probabilistic"},
        "schubmult_q_double": {"--optimizer-message", "--probabilistic"},
        "grothmult_double": {"--expand", "--optimizer-message"},
        "grothmult_q_double": set(),
    }.get(prog_name, set())
    enabled = (
        ("--down", args.down),
        ("--no-check", not args.check),
        ("--expand", args.expa),
        ("--optimizer-message", args.msg),
        ("--probabilistic", args.probabilistic),
    )
    for flag, is_enabled in enabled:
        if is_enabled and flag not in supported:
            parser.error(f"{flag} is not supported for {prog_name}")

    positivity_options = (args.down, not args.check, args.msg)
    if any(positivity_options) and not (args.display_positive and not args.same):
        parser.error("--down, --no-check, and --optimizer-message require --display-positive --mixed-var")
    if (args.down or not args.check) and (
        prog_name != "schubmult_double" or len(args.perms) != 2 or getattr(args, "coprod", False)
    ):
        parser.error("--down and --no-check are supported only for two-factor schubmult_double products")
    if args.probabilistic and (
        (prog_name == "schubmult_double" and (args.display_positive or getattr(args, "coprod", False)))
        or (
            prog_name == "schubmult_q_double"
            and (args.slow or args.nilhecke is not None or args.nilhecke_apply is not None)
        )
    ):
        parser.error(f"--probabilistic is not supported in this {prog_name} mode")
    if args.msg and prog_name == "schubmult_q_double" and (args.nilhecke is not None or args.nilhecke_apply is not None):
        parser.error("--optimizer-message is not supported with --nil-hecke or --nil-hecke-apply")


def schub_argparse(prog_name, description, argv, quantum=False, yz=False, coprod=True):
    """Parse the common CLI of the ``schubmult_*`` scripts and return ``(args, formatter)``.

    Permutations are given as space-separated integers separated by ``-`` (or Lehmer codes with
    ``--code``); ``quantum`` adds the ``--parabolic`` options, ``yz`` the double-variable and
    ``--display-positive`` options, ``coprod`` the ``--coprod`` mode. ``--display-mode`` selects the
    ``formatter`` (a callable rendering expressions as LaTeX, pretty, basic, sympy, or ``None`` for
    raw). Hidden ``-g`` dumps the parsed arguments to a JSON file for the script test suite and
    exits. Also initializes SymPy printing and logging.
    """
    schubert_types = supported_schubert_types(prog_name)
    supports_classical = len(schubert_types) > 1
    signed_rank = "--rank 2 " if prog_name == "schubmult_q" else ""
    parser = ArgumentParser(
        prog=prog_name,
        description=description,
        epilog=f"""Example:
        {prog_name} 5 1 7 3 2 6 4 - 2 1 6 3 5 4 {"" if not yz else "[ --display-positive]"}
            or equivalently
        {prog_name} --code 4 0 4 1 0 1 - 1 0 3 0 1 {"" if not yz else "[ --display-positive]"}
        {f"For signed permutations: {prog_name} --type B {signed_rank}-1 - 2 1" if supports_classical else ""}
        {f"    or alternatively: {prog_name} --coprod --code 2 0 3 0 1 - 2 4" if coprod and not quantum else ""}
    """,
        formatter_class=RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "perms",
        nargs="+",
        action="append",
        help="Space-delimited permutations separated by hyphens, e. g. 3 4 1 2 - 5 1 2 4 3",
        metavar="hyphen-separated list of perms",
    )
    parser.add_argument("-", nargs="+", action="append", dest="perms", help=SUPPRESS)

    if prog_name.startswith("grothmult_"):
        parser.add_argument(
            "--beta",
            default=None,
            metavar="EXPR",
            help="Use the sympified expression EXPR as beta in the multiplication",
        )

    if prog_name in ("grothmult_double", "grothmult_q_double"):
        parser.add_argument(
            "--multiplicative-variables",
            action="store_true",
            help="Use beta=-1 and replace coefficient coordinates by 1-1/y_i (also 1-1/z_i with --mixed-var)",
        )

    parser.add_argument(
        "-np",
        "--no-print",
        action="store_false",
        default=True,
        dest="pr",
        help="Compute the result but do not print it",
    )

    parser.add_argument(
        "--code",
        action="store_true",
        default=False,
        dest="ascode",
        help="Permutations represented by the Lehmer code",
    )

    if supports_classical:
        parser.add_argument(
            "--type",
            type=str.upper,
            choices=schubert_types,
            default="A",
            dest="schubert_type",
            help="Schubert type (default: A); types B/C/D use signed one-line notation",
        )

    # Hidden so the exact "--mult" is rejected rather than abbreviated to --multiplicative-variables.
    parser.add_argument("--mult", nargs="*", action=_RemovedMultAction, help=SUPPRESS)

    if not quantum and coprod:
        parser.add_argument(
            "--coprod",
            action="store_true",
            default=False,
            help="Compute the coproduct (different syntax: one permutation, then a hyphen, the variable index positions to split on)",
        )

    if yz:
        parser.add_argument(
            "--display-positive",
            action="store_true",
            default=False,
            dest="display_positive",
            help="Display a positive form (type A with --mixed-var only)" if prog_name == "grothmult_double" else
            "Display the result in terms of the positive roots, or if mixed variable attempt to display the result as a positive algebraic combination of terms of the form y_i - z_j",
        )

        parser.add_argument(
            "--optimizer-message",
            action="store_true",
            default=False,
            dest="msg",
            help="Display debug output during integer optimization for --display-positive",
        )

        if prog_name == "grothmult_double":
            parser.add_argument(
                "-j",
                "--jobs",
                type=_positive_int,
                default=1,
                metavar="N",
                help="Solve up to N integer programs of --display-positive at once (1 disables parallelism). "
                "Default: 1. Each solver process needs its own memory",
            )

        parser.add_argument(
            "--down",
            action="store_true",
            default=False,
            help="Use the reversed input order when finding a positive form (schubmult_double with --display-positive --mixed-var)",
        )

        parser.add_argument(
            "-nc",
            "--no-check",
            action="store_false",
            default=True,
            dest="check",
            help="Do not check if positive result matches the original",
        )

        parser.add_argument(
            "--mixed-var",
            action="store_false",
            dest="same",
            help="Used mixed variables y and z",
        )

        parser.add_argument(
            "--expand",
            action="store_true",
            default=False,
            dest="expa",
            help="Expand the output rather than leaving it as originally computed (slow)",
        )

        parser.add_argument(
            "--simplify",
            action="store_true",
            default=False,
            dest="simplify",
            help="Print coefficients in cancelled form numer / prod (1 + beta*y_i)**e instead of as computed (Grothendieck scripts only)",
        )

        parser.add_argument(
            "--probabilistic",
            action="store_true",
            default=False,
            dest="probabilistic",
            help="Prune intermediate terms that vanish at random points of a prime field (Schwartz-Zippel, error probability ~1e-26); much faster on large products and the output contains only nonzero coefficients (schubmult_double and schubmult_q_double)",
        )

    if quantum:
        parser.add_argument(
            "--parabolic",
            nargs="+",
            type=_positive_int,
            required=False,
            default=[],
            help="Parabolic block sizes; their sum is the ambient rank. Use all ones for a finite full flag; omit for the unrestricted type A product or with --rank for a B/C/D complete flag.",
        )

        if prog_name == "schubmult_q":
            parser.add_argument(
                "--rank",
                type=_positive_int,
                default=None,
                metavar="N",
                help="Ambient rank for type B/C/D; required for a complete flag unless --parabolic supplies the rank",
            )

        parser.add_argument(
            "--basic-pieri",
            action="store_true",
            default=False,
            dest="slow",
            help="Use basic quantum Pieri computation instead of the optimized algorithm",
        )
        if yz:
            parser.add_argument(
                "--nil-hecke",
                type=int,
                required=False,
                default=None,
                dest="nilhecke",
                metavar="N",
                help="Use rank N for the Fomin-Gelfand-Postnikov commuting difference-operator expansion",
            )

            parser.add_argument(
                "--nil-hecke-apply",
                type=int,
                required=False,
                default=None,
                dest="nilhecke_apply",
                metavar="N",
                help="Use rank N to expand perm1 into commuting difference operators, then apply to Schub indexed by perm2",
            )

    disp_mode_list = ["basic", "sympy", "pretty", "latex", "raw"]

    if not yz and not quantum:
        disp_mode_list = ["basic", "sympy", "raw"]

    parser.add_argument(
        "--display-mode",
        type=str,
        required=False,
        choices=disp_mode_list,
        default="basic",
        dest="disp_mode",
        help="Method of displaying the output. Default basic",
    )

    parser.add_argument(
        "-g",
        action="store_true",
        dest="gen",
        help=SUPPRESS,
    )

    parser.add_argument(
        "-debug",
        action="store_true",
        dest="debug",
        help=SUPPRESS,
    )

    parser.add_argument(
        "--secret",
        action="store_true",
        dest="secret",
        help=SUPPRESS,
    )

    args = parser.parse_args(argv)
    if yz:
        _validate_double_options(parser, prog_name, args)
    if getattr(args, "multiplicative_variables", False):
        if args.beta is not None and _sym().sympify(args.beta) != -1:
            parser.error("--multiplicative-variables requires --beta=-1")
        if args.display_positive:
            parser.error("--multiplicative-variables cannot be combined with --display-positive")
        args.beta = "-1"

    for perm in args.perms:
        try:
            for i in range(len(perm)):
                perm[i] = int(perm[i])
        except Exception as e:
            print("Permutations must have integer values")
            raise e

    if getattr(args, "schubert_type", "A") != "A":
        if args.ascode:
            parser.error("--code is only supported for type A")
        if getattr(args, "coprod", False):
            parser.error("--coprod is only supported for type A")
        if prog_name == "grothmult_double":
            if args.display_positive:
                parser.error(f"--display-positive is not supported for type {args.schubert_type} Grothendieck products")
            if args.jobs != 1:
                parser.error("--jobs is only supported with type A Grothendieck positivity")
        if yz:
            for enabled, flag in (
                (args.probabilistic, "--probabilistic"),
                (args.down, "--down"),
                (args.msg and not args.display_positive, "--optimizer-message"),
                (not args.check, "--no-check"),
                (args.simplify, "--simplify"),
            ):
                if enabled:
                    parser.error(f"{flag} is not supported for type {args.schubert_type}")
        if args.schubert_type == "D" and any(sum(value < 0 for value in perm) % 2 for perm in args.perms):
            parser.error("type D requires an even number of negative entries in each permutation")
        if quantum and args.slow:
            parser.error("--basic-pieri is only supported for type A")

    if prog_name == "schubmult_q":
        if args.schubert_type == "A":
            if args.rank is not None:
                parser.error("--rank is only supported for types B, C, and D")
        else:
            parabolic_rank = sum(args.parabolic)
            if args.rank is None:
                if not parabolic_rank:
                    parser.error("--rank is required for type B/C/D unless --parabolic supplies the ambient rank")
                args.rank = parabolic_rank
            elif parabolic_rank and args.rank != parabolic_rank:
                parser.error("--rank must equal the sum of the --parabolic block sizes")
            if args.schubert_type == "D" and args.rank < 3:
                parser.error("type D requires rank at least 3")
            if any(len(perm) > args.rank for perm in args.perms):
                parser.error("permutation entries exceed the ambient rank")

    if args.gen:
        import json

        argv.pop(argv.index("-g"))
        args.__dict__["cmd_line"] = [prog_name, *argv]
        del args.__dict__["gen"]
        cmd = " ".join(args.cmd_line)
        cmd = cmd.replace("--", "").replace(" - ", "T").replace(" ", "_")
        with open(f"{cmd}.json", "w") as js:
            json.dump(args.__dict__, js, ensure_ascii=False, indent=1)
        exit(0)

    # SymPy is only needed to render symbolic output; defer it so integer-only runs never load it
    if args.disp_mode == "latex":
        formatter = (  # noqa: E731
            lambda bob, width=None: _sym().latex(_sym().sympify_sympy(bob), order="old").replace("\\left", "").replace("\\right", "")
        )
    elif args.disp_mode == "pretty":
        # pretty we need to keep centered
        formatter = (  # noqa: E731
            lambda bob, width=None: _sym().pretty(_sym().sympify_sympy(bob), order="old")
            if width is None
            else _sym().pretty(_sym().sympify_sympy(bob), order="rev-lex" if args.same else "none", use_unicode=False).replace("\n", "\n" + " ".join(["" for i in range(width)]))
        )
    elif args.disp_mode == "basic":
        formatter = lambda bob, width=None: repr(_sym().sympify(bob))#, order="none")  # , order="rev-lex" if args.same else "none")  # noqa: E731
    elif args.disp_mode == "sympy":
        formatter = lambda bob, width=None: _sym().sstr(_sym().sympify_sympy(bob), order="old")  # , order="rev-lex" if args.same else "none")  # noqa: E731
    elif args.disp_mode == "raw":
        formatter = None
    init_logging(debug=args.debug)
    return args, formatter


def grothendieck_cli_variables(args):
    """Coefficient alphabets for the two double Grothendieck CLIs."""
    from schubmult.symbolic.poly.variables import ChangeOfVariables, GeneratingSet

    y, z = GeneratingSet("y"), GeneratingSet("z")
    if args.multiplicative_variables:
        # Distinct source names let simplification distinguish the additive
        # coordinates from the multiplicative characters used in the result.
        var2 = ChangeOfVariables(GeneratingSet("_groth_y"), y, lambda i, target: 1 - 1 / target[i])
        var3 = ChangeOfVariables(GeneratingSet("_groth_z"), z, lambda i, target: 1 - 1 / target[i])
    else:
        var2, var3 = y, z
    return var2, var2 if args.same else var3


def _sym():
    """The `schubmult.symbolic` facade (SymPy loads only if a SymPy-backed formatter is used)."""
    import schubmult.symbolic as symbolic

    return symbolic
