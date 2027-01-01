"""Embeddable web wrapper around the schubmult_* / grothmult_* CLI scripts.

Run with:

    conda activate schubmult_312
    python web/app.py

Then open http://localhost:5000/

The page at /embed renders only the form + results (no <html> chrome) so it
can be dropped into an <iframe> from another site.

Configuration via environment variables:

    SCHUBMULT_ALLOWED_ORIGINS   Comma-separated list of origins allowed to
                                embed via <iframe> (frame-ancestors).
                                Default: 'self' only.
                                Example: "https://your-site.com,https://www.your-site.com"
    SCHUBMULT_COMPUTE_TIMEOUT   Per-request compute timeout in seconds.
                                Default: 30.
    SCHUBMULT_MAX_PERM_LENGTH   Max integers across all permutations in a
                                single request. Default: 64.
    SCHUBMULT_MP_START_METHOD  multiprocessing start method for the compute
                                workers: "fork" or "spawn". Default: "fork"
                                on Linux, "spawn" elsewhere.
    SCHUBMULT_WORKER_MAX_REQUESTS  Requests a compute worker serves before it
                                is recycled (bounds memoization-cache memory).
                                Default: 200.
    SCHUBMULT_MAX_DOWNLOAD_BYTES  Captured stdout limit for download requests,
                                measured in UTF-8 bytes. Default: 100,000,000.
    SCHUBMULT_DISABLE_SUBPROCESS  Set to "1" to compute in the request process
                                instead of a worker. The time limit then uses
                                SIGALRM, which needs requests on the main
                                thread (uWSGI or gunicorn sync workers).
"""

import io
import logging
import logging.handlers
import multiprocessing as mp
import os
import re
import shlex
import signal
import sys
import threading
import time
import traceback
from contextlib import contextmanager, redirect_stderr, redirect_stdout

from flask import Flask, jsonify, render_template, request

from schubmult.utils.argparse import supported_schubert_types

app = Flask(__name__)

# ---------- access logging ----------
# Logs each /api/compute request with the exact command line that would be
# invoked (argv), but NEVER the output. Path configurable via env var
# SCHUBMULT_ACCESS_LOG; defaults to web/access.log next to this file.
# Set SCHUBMULT_ACCESS_LOG=- to log to stderr instead.
_DEFAULT_LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 "access.log")
_ACCESS_LOG_PATH = os.environ.get("SCHUBMULT_ACCESS_LOG", _DEFAULT_LOG_PATH)

access_logger = logging.getLogger("schubmult.web.access")
access_logger.setLevel(logging.INFO)
access_logger.propagate = False
if not access_logger.handlers:
    _fmt = logging.Formatter("%(asctime)s %(message)s",
                             datefmt="%Y-%m-%dT%H:%M:%S%z")
    if _ACCESS_LOG_PATH == "-":
        _h: logging.Handler = logging.StreamHandler()
    else:
        try:
            _h = logging.handlers.RotatingFileHandler(
                _ACCESS_LOG_PATH, maxBytes=2_000_000, backupCount=5,
                encoding="utf-8")
        except OSError:
            _h = logging.StreamHandler()
    _h.setFormatter(_fmt)
    access_logger.addHandler(_h)


def _client_ip() -> str:
    xff = request.headers.get("X-Forwarded-For", "")
    if xff:
        return xff.split(",")[0].strip()
    return request.remote_addr or "-"


def _log_access(flavor: str, argv: list[str] | None, *, status: str,
                error: str | None = None) -> None:
    cmdline = shlex.join(argv) if argv else "-"
    ua = request.headers.get("User-Agent", "-").replace("\n", " ")[:200]
    msg = (f"ip={_client_ip()} flavor={flavor} status={status} "
           f"cmd={cmdline!r} ua={ua!r}")
    if error:
        msg += f" error={error!r}"
    access_logger.info(msg)

PERM_TOKEN_RE = re.compile(r"^-?\d+$")

# flavor -> (module name under schubmult._scripts, program name)
FLAVORS = {
    "py": ("schubmult_py", "schubmult_py"),
    "groth": ("grothmult_py", "grothmult_py"),
    "double": ("schubmult_double", "schubmult_double"),
    "groth_double": ("grothmult_double", "grothmult_double"),
    "q": ("schubmult_q", "schubmult_q"),
    "groth_q": ("grothmult_q", "grothmult_q"),
    "q_double": ("schubmult_q_double", "schubmult_q_double"),
    "groth_q_double": ("grothmult_q_double", "grothmult_q_double"),
}


def _script_module(flavor: str):
    import importlib

    if flavor not in FLAVORS:
        raise ValueError(f"Unknown flavor {flavor!r}")
    return importlib.import_module(f"schubmult._scripts.{FLAVORS[flavor][0]}")


# ---------- config ----------
ALLOWED_ORIGINS = [
    o.strip() for o in os.environ.get("SCHUBMULT_ALLOWED_ORIGINS", "").split(",")
    if o.strip()
]
COMPUTE_TIMEOUT = float(os.environ.get("SCHUBMULT_COMPUTE_TIMEOUT", "30"))
MAX_PERM_LENGTH = int(os.environ.get("SCHUBMULT_MAX_PERM_LENGTH", "64"))  # the compute timeout is the real guard
MAX_INT_VALUE = 64  # reject permutation entries above this
# Some inputs blow up combinatorially and can print gigabytes; cap captured
# stdout/stderr so a runaway script can't exhaust memory or the response body.
MAX_OUTPUT_BYTES = int(os.environ.get("SCHUBMULT_MAX_OUTPUT_BYTES", str(1024 * 1024)))
MAX_DOWNLOAD_BYTES = int(os.environ.get("SCHUBMULT_MAX_DOWNLOAD_BYTES", "100000000"))
MP_START_METHOD = os.environ.get(
    "SCHUBMULT_MP_START_METHOD",
    "fork" if sys.platform.startswith("linux") else "spawn",
)
WORKER_MAX_REQUESTS = int(os.environ.get("SCHUBMULT_WORKER_MAX_REQUESTS", "200"))
_MAX_IDLE_WORKERS = 4


class _CappedBuffer(io.StringIO):
    """StringIO that discards writes past a size cap instead of growing forever.

    The cap counts characters by default, or UTF-8 bytes with count_bytes=True.
    The truncation notice is additional to the cap.

    With stop_on_cap=True, hitting the cap raises BrokenPipeError instead of
    silently swallowing further writes. Every script's main() already wraps
    its print loop in `except BrokenPipeError: pass` (so it behaves nicely
    when piped into e.g. `head`), so raising here unwinds straight out of the
    loop instead of letting it keep formatting/stringifying (potentially huge)
    remaining terms that would just be discarded anyway.
    """

    def __init__(self, max_chars: int, *, stop_on_cap: bool = False, count_bytes: bool = False):
        super().__init__()
        self._max_chars = max_chars
        self._truncated = False
        self._stop_on_cap = stop_on_cap
        self._count_bytes = count_bytes
        self._size = 0

    def write(self, s: str) -> int:
        if self._truncated:
            if self._stop_on_cap:
                raise BrokenPipeError("output truncated")
            return len(s)
        encoded = s.encode("utf-8") if self._count_bytes else None
        size = len(encoded) if encoded is not None else len(s)
        remaining = self._max_chars - self._size
        if remaining <= 0 or size > remaining:
            prefix = encoded[:max(remaining, 0)].decode("utf-8", errors="ignore") if encoded is not None else s[:max(remaining, 0)]
            super().write(prefix)
            self._truncated = True
            unit = "bytes" if self._count_bytes else "characters"
            super().write(f"\n... [output truncated at {self._max_chars} {unit}]\n")
            if self._stop_on_cap:
                raise BrokenPipeError("output truncated")
        else:
            super().write(s)
            self._size += size
        return len(s)


def _tokenize(s: str) -> list[str]:
    """Split user input into shell-like tokens. Accepts spaces, commas, '-'."""
    s = s.strip()
    if not s:
        return []
    s = s.replace(",", " ")
    return shlex.split(s)


def _build_argv(prog: str, perms_raw: str, *, ascode: bool, coprod: bool,
                display_positive: bool, mixed_var: bool, parabolic: str | None,
                simplify: bool = False, probabilistic: bool = False,
                multiplicative_variables: bool = False, schubert_type: str = "A",
                rank: str | int | None = None) -> list[str]:
    """Build sys.argv-like list to pass to the script's main(). Validates input."""
    argv: list[str] = [prog]
    allowed = supported_schubert_types(prog)
    if not isinstance(schubert_type, str) or schubert_type.upper() not in allowed:
        raise ValueError(f"Invalid type {schubert_type!r} for {prog}; choose from {', '.join(allowed)}.")
    schubert_type = schubert_type.upper()
    signed = schubert_type != "A"
    if signed:
        for enabled, flag in ((ascode, "--code"), (coprod, "--coprod"), (probabilistic, "--probabilistic"), (simplify, "--simplify")):
            if enabled:
                raise ValueError(f"{flag} is not available for type {schubert_type}.")
        argv.extend(("--type", schubert_type))

    rank_value = None
    if rank is not None and str(rank).strip():
        if prog != "schubmult_q" or not signed:
            raise ValueError("rank is only available for schubmult_q in types B, C, and D.")
        rank_text = str(rank).strip()
        if not rank_text.isdigit() or not 1 <= int(rank_text) <= MAX_INT_VALUE:
            raise ValueError(f"Rank must be an integer in [1, {MAX_INT_VALUE}].")
        rank_value = int(rank_text)

    tokens = _tokenize(perms_raw)
    if not tokens:
        raise ValueError("No permutation supplied.")

    int_count = 0
    for tok in tokens:
        if tok == "-":
            continue
        if not PERM_TOKEN_RE.match(tok):
            raise ValueError(f"Invalid token {tok!r}: expected integers and '-' separators.")
        v = int(tok)
        if not signed and v < 0:
            raise ValueError(f"Negative entry {v} not allowed.")
        if abs(v) > MAX_INT_VALUE:
            raise ValueError(f"Permutation entry {v} out of allowed range "
                             f"[{-MAX_INT_VALUE if signed else 0}, {MAX_INT_VALUE}].")
        if not ascode and v == 0:
            if signed:
                raise ValueError("Signed permutation entries must be nonzero.")
            raise ValueError(f"Permutation entry {v} not allowed: "
                             f"one-line entries must be >= 1. "
                             f"(Use --code if you meant a Lehmer code.)")
        int_count += 1

    if int_count > MAX_PERM_LENGTH:
        raise ValueError(f"Too many integers ({int_count}); limit is "
                         f"{MAX_PERM_LENGTH} per request.")

    if "-" not in tokens and not coprod:
        raise ValueError("Need at least two permutations separated by '-'. "
                         "Example:  3 1 4 2 - 2 5 1 4 3")

    # In signed one-line notation, the absolute values must permute 1..n.
    if not ascode:
        chunks: list[list[str]] = [[]]
        for tok in tokens:
            if tok == "-":
                chunks.append([])
            else:
                chunks[-1].append(tok)
        for idx, chunk in enumerate(chunks, start=1):
            if not chunk:
                raise ValueError(f"Permutation #{idx} is empty.")
            try:
                vals = [int(t) for t in chunk]
            except ValueError as e:  # pragma: no cover -- already validated
                raise ValueError(str(e)) from None
            n = len(vals)
            if sorted(map(abs, vals)) != list(range(1, n + 1)):
                if signed:
                    raise ValueError(f"Permutation #{idx} ({' '.join(chunk)}) must use each absolute value from 1 to {n} exactly once.")
                raise ValueError(
                    f"Permutation #{idx} ({' '.join(chunk)}) is not a permutation "
                    f"of 1..{n}: entries must be distinct positive integers forming "
                    f"the initial interval 1..{n}. "
                    f"(Use --code if you meant a Lehmer code.)"
                )
            if schubert_type == "D" and sum(v < 0 for v in vals) % 2:
                raise ValueError(f"Permutation #{idx}: type D requires an even number of negative entries in each permutation.")

    if coprod:
        argv.append("--coprod")
    if ascode:
        argv.append("--code")
    if display_positive:
        argv.append("--display-positive")
    if mixed_var:
        argv.append("--mixed-var")
    if simplify:
        argv.append("--simplify")
    if multiplicative_variables:
        if prog not in ("grothmult_double", "grothmult_q_double"):
            raise ValueError("--multiplicative-variables is only available for double Grothendieck flavors.")
        argv.append("--multiplicative-variables")
    if probabilistic:
        argv.append("--probabilistic")
    # Validate parabolic but do NOT append it yet; --parabolic uses nargs="+" and
    # would greedily swallow the perm tokens. We append it *after* the perms.
    ptoks: list[str] = []
    if parabolic:
        ptoks = parabolic.replace(",", " ").split()
        for t in ptoks:
            if not t.isdigit():
                raise ValueError(f"Invalid parabolic block size {t!r}: expected positive integers.")
            if int(t) < 1 or int(t) > MAX_INT_VALUE:
                raise ValueError(f"Parabolic block size {t} out of range [1, {MAX_INT_VALUE}].")
    if prog == "schubmult_q" and signed:
        parabolic_rank = sum(map(int, ptoks))
        if rank_value is None:
            if not parabolic_rank:
                raise ValueError("Rank is required for type B/C/D unless parabolic block sizes supply it.")
            rank_value = parabolic_rank
        elif parabolic_rank and rank_value != parabolic_rank:
            raise ValueError("Rank must equal the sum of the parabolic block sizes.")
        if schubert_type == "D" and rank_value < 3:
            raise ValueError("Type D requires rank at least 3.")
        if any(len(chunk) > rank_value for chunk in chunks):
            raise ValueError("Permutation entries exceed the ambient rank.")
    argv.extend(tokens)
    if rank_value is not None:
        argv.extend(("--rank", str(rank_value)))
    if ptoks:
        argv.append("--parabolic")
        argv.extend(ptoks)
    return argv


def _serve(conn) -> None:
    """Compute-worker loop. The worker outlives a single request so the kernels'
    memoization caches keep accumulating, as they would in one CLI process."""
    while True:
        try:
            flavor, argv, download = conn.recv()
        except (EOFError, OSError):
            return
        out, err, _, elapsed = _run_inline(flavor, argv, download=download)
        conn.send((out, err, elapsed))


def _worker_main(conn) -> None:
    if os.name == "posix":
        os.setsid()  # Let a timeout stop external solvers along with this worker.
    _serve(conn)


class _WorkerUnavailable(RuntimeError):
    pass


class _Worker:
    def __init__(self, ctx):
        self.owner = os.getpid()
        self.conn, child_conn = ctx.Pipe()
        self.proc = ctx.Process(target=_worker_main, args=(child_conn,), daemon=True)
        self.proc.start()
        child_conn.close()
        self.uses = 0

    def kill(self) -> None:
        self.conn.close()
        if self.proc.is_alive():
            if os.name == "posix":
                try:
                    os.killpg(self.proc.pid, signal.SIGKILL)
                except ProcessLookupError:  # worker hasn't called setsid() yet
                    self.proc.kill()
            else:
                self.proc.kill()
        self.proc.join(1.0)


_idle_workers: list[_Worker] = []
_idle_lock = threading.Lock()


def _acquire_worker() -> _Worker:
    # Create workers only in the serving process, never while a WSGI master is importing the app.
    with _idle_lock:
        while _idle_workers:
            worker = _idle_workers.pop()
            if worker.owner != os.getpid():
                continue  # inherited through a pre-forking server; belongs to the parent
            if worker.proc.is_alive():
                return worker
            worker.kill()
    return _Worker(mp.get_context(MP_START_METHOD))


def _release_worker(worker: _Worker) -> None:
    worker.uses += 1
    if worker.uses < WORKER_MAX_REQUESTS:
        with _idle_lock:
            if len(_idle_workers) < _MAX_IDLE_WORKERS:
                _idle_workers.append(worker)
                return
    worker.kill()


class _ComputeTimeout(KeyboardInterrupt):
    """Raised at an inline deadline. A KeyboardInterrupt, so the kernels' Ctrl-C cleanup (e.g. killing MILP solvers) runs."""


@contextmanager
def _deadline(seconds: float | None):
    """Raise _ComputeTimeout in this thread after ``seconds``, via SIGALRM.

    Signals only reach the main thread, so elsewhere this does nothing. Python
    runs the handler between bytecodes: a long native call (e.g. a large
    SymEngine expansion) overruns the deadline until it returns.
    """
    if seconds is None or not hasattr(signal, "setitimer") or threading.current_thread() is not threading.main_thread():
        yield
        return
    armed = True

    def on_alarm(signum, frame):
        if armed:
            raise _ComputeTimeout

    previous = signal.signal(signal.SIGALRM, on_alarm)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        armed = False
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, signal.SIG_DFL if previous is None else previous)


def _timeout_result() -> tuple[str, str, bool, float]:
    return ("", f"Computation exceeded the {COMPUTE_TIMEOUT:g}-second limit and was stopped. "
                "Try smaller permutations or run the command locally.\n", True, COMPUTE_TIMEOUT)


def _run_inline(flavor: str, argv: list[str], *, download: bool = False,
                timeout: float | None = None) -> tuple[str, str, bool, float]:
    """Capture CLI output in this process, stopping after ``timeout`` seconds where _deadline can."""
    out = _CappedBuffer(MAX_DOWNLOAD_BYTES if download else MAX_OUTPUT_BYTES, stop_on_cap=True, count_bytes=download)
    err = _CappedBuffer(MAX_OUTPUT_BYTES)
    start = time.perf_counter()
    try:
        with _deadline(timeout):
            try:
                mod = _script_module(flavor)
            except ValueError as e:
                return ("", f"{e}\n", False, 0.0)
            with redirect_stdout(out), redirect_stderr(err):
                try:
                    mod.main(argv)
                except (SystemExit, BrokenPipeError):
                    pass
                except Exception:
                    err.write(traceback.format_exc())
    except _ComputeTimeout:
        return _timeout_result()
    except Exception:
        err.write(traceback.format_exc())
    return (out.getvalue(), err.getvalue(), False, time.perf_counter() - start)


def _run_script(flavor: str, argv: list[str], *, download: bool = False) -> tuple[str, str, bool, float]:
    """Run the script in a (reused) worker process with a hard timeout, falling
    back to computing in this process with a deadline (see _deadline) if workers
    are disabled or cannot start.

    Returns (stdout, stderr, timed_out, elapsed_seconds). elapsed_seconds
    times only the script's main() call, not process spawn/import overhead.
    """
    if os.environ.get("SCHUBMULT_DISABLE_SUBPROCESS") == "1":
        return _run_inline(flavor, argv, download=download, timeout=COMPUTE_TIMEOUT)
    deadline = time.monotonic() + COMPUTE_TIMEOUT
    try:
        worker = _acquire_worker()
    except Exception:
        # some restricted hosts disallow fork/exec
        return _run_inline(flavor, argv, download=download, timeout=COMPUTE_TIMEOUT)
    try:
        worker.conn.send((flavor, argv, download))
        # read before joining: a child blocked writing a large result into the pipe never exits
        remaining = deadline - time.monotonic()
        if remaining <= 0 or not worker.conn.poll(remaining):
            worker.kill()
            return _timeout_result()
        out, err, elapsed = worker.conn.recv()
    except (EOFError, OSError) as e:
        worker.kill()
        raise _WorkerUnavailable("The compute worker exited without returning a result. "
                                 "Try smaller permutations or run the command locally.") from e
    _release_worker(worker)
    return (out, err, False, elapsed)


# ---------- routes ----------

@app.context_processor
def _widget_types():
    return {
        "types_by_flavor": {flavor: supported_schubert_types(prog) for flavor, (_, prog) in FLAVORS.items()},
        "compute_timeout": COMPUTE_TIMEOUT,
    }


def _csp_header() -> str:
    if ALLOWED_ORIGINS:
        ancestors = "'self' " + " ".join(ALLOWED_ORIGINS)
    else:
        ancestors = "'self'"
    return (
        "default-src 'self'; "
        "script-src 'self' 'unsafe-inline'; "
        "style-src 'self' 'unsafe-inline'; "
        f"frame-ancestors {ancestors};"
    )


@app.after_request
def _add_security_headers(resp):
    resp.headers["Content-Security-Policy"] = _csp_header()
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["Referrer-Policy"] = "no-referrer"
    return resp


@app.route("/")
def index():
    return render_template("index.html", embed=False)


@app.route("/embed")
def embed():
    return render_template("index.html", embed=True)


BOOLEAN_FIELDS = ("ascode", "coprod", "display_positive", "mixed_var", "simplify", "probabilistic",
                  "multiplicative_variables", "download")


def _field_type_error(data) -> str | None:
    if not isinstance(data, dict):
        return "Request body must be a JSON object"
    for name in ("flavor", "perms"):
        if not isinstance(data.get(name, ""), str):
            return f"{name} must be a string"
    if not isinstance(data.get("parabolic"), str | None):
        return "parabolic must be a string or null"
    for name in BOOLEAN_FIELDS:
        if not isinstance(data.get(name, False), bool):
            return f"{name} must be a boolean"
    return None


@app.route("/api/compute", methods=["POST"])
def compute():
    data = request.get_json(force=True, silent=True)
    error = _field_type_error(data)
    if error:
        flavor = data.get("flavor", "py") if isinstance(data, dict) else "-"
        _log_access(str(flavor), None, status="reject", error=error)
        return jsonify({"ok": False, "error": error}), 400

    flavor = data.get("flavor", "py")
    perms_raw = data.get("perms", "")
    ascode = data.get("ascode", False)
    coprod = data.get("coprod", False)
    display_positive = data.get("display_positive", False)
    mixed_var = data.get("mixed_var", False)
    parabolic = (data.get("parabolic") or "").strip() or None
    rank = data.get("rank")
    simplify = data.get("simplify", False)
    probabilistic = data.get("probabilistic", False)
    multiplicative_variables = data.get("multiplicative_variables", False)
    download = data.get("download", False)

    if flavor not in FLAVORS:
        return jsonify({"ok": False, "error": f"Unknown flavor {flavor!r}"}), 400
    prog = FLAVORS[flavor][1]

    # drop options the flavor does not support (the frontend greys them out too)
    if flavor not in ("groth_double", "groth_q_double"):
        simplify = False
        multiplicative_variables = False
    if flavor not in ("double", "q_double"):
        probabilistic = False
    if flavor == "py":
        display_positive = False
        mixed_var = False
        parabolic = None
    elif flavor == "groth":
        coprod = False
        display_positive = False
        mixed_var = False
        parabolic = None
    elif flavor == "double":
        parabolic = None
    elif flavor == "groth_double":
        coprod = False
        parabolic = None
        display_positive = False  # not yet ready for general use
    elif flavor == "q":
        display_positive = False
        mixed_var = False
        coprod = False
    elif flavor == "groth_q":
        display_positive = False
        mixed_var = False
        coprod = False
    elif flavor == "q_double":
        coprod = False
    elif flavor == "groth_q_double":
        coprod = False
        display_positive = False  # not supported by grothmult_q_double yet
    if coprod:
        probabilistic = False  # the coproduct path does not go through the pruning kernel

    try:
        argv = _build_argv(prog, perms_raw, ascode=ascode, coprod=coprod,
                           display_positive=display_positive,
                           mixed_var=mixed_var, parabolic=parabolic,
                           simplify=simplify, probabilistic=probabilistic,
                           multiplicative_variables=multiplicative_variables,
                           schubert_type=data.get("type", "A"), rank=rank)
    except ValueError as e:
        _log_access(flavor, None, status="reject", error=str(e))
        return jsonify({"ok": False, "error": str(e)}), 400

    _log_access(flavor, argv, status="run")
    try:
        stdout, stderr, timed_out, elapsed_seconds = _run_script(flavor, argv, download=download)
    except _WorkerUnavailable as e:
        _log_access(flavor, argv, status="unavailable", error=str(e.__cause__ or e))
        return jsonify({"ok": False, "error": str(e), "argv": argv}), 503
    if timed_out:
        _log_access(flavor, argv, status="timeout")
    return jsonify({
        "ok": not timed_out,
        "argv": argv,
        "stdout": stdout,
        "stderr": stderr,
        "timed_out": timed_out,
        **({"error": stderr.strip()} if timed_out else {}),
        "elapsed_seconds": round(elapsed_seconds, 3),
    })


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5000, debug=False)
