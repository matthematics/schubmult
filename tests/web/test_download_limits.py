import importlib.util
import multiprocessing as mp
import signal
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

import pytest


def _load_web_app(monkeypatch):
    pytest.importorskip("flask")
    path = Path(__file__).resolve().parents[2] / "web" / "app.py"
    spec = importlib.util.spec_from_file_location("schubmult_web_test", path)
    module = importlib.util.module_from_spec(spec)
    with monkeypatch.context() as setup:
        setup.setitem(sys.modules, spec.name, module)  # Flask locates templates relative to the imported module.
        setup.setenv("SCHUBMULT_ACCESS_LOG", "-")
        setup.delenv("SCHUBMULT_MAX_DOWNLOAD_BYTES", raising=False)
        spec.loader.exec_module(module)
    return module


@pytest.fixture
def web_app(monkeypatch):
    return _load_web_app(monkeypatch)


def test_cold_widget_needs_no_compute_worker(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("Loading the widget must not start a worker or run a computation")

    monkeypatch.delenv("SCHUBMULT_DISABLE_SUBPROCESS", raising=False)
    monkeypatch.setattr(threading.Thread, "start", unexpected)
    monkeypatch.setattr(mp.process.BaseProcess, "start", unexpected)
    monkeypatch.setitem(sys.modules, "schubmult._scripts.schubmult_py", SimpleNamespace(main=unexpected))
    client = _load_web_app(monkeypatch).app.test_client()
    for path in ("/embed", "/"):
        response = client.get(path)
        assert response.status_code == 200 and b'id="sm-go"' in response.data


def test_default_download_limit(web_app):
    assert web_app.MAX_DOWNLOAD_BYTES == 100_000_000
    buffer = web_app._CappedBuffer(web_app.MAX_DOWNLOAD_BYTES, stop_on_cap=True, count_bytes=True)
    chunk = "x" * 1_000_000
    for _ in range(100):
        assert buffer.write(chunk) == len(chunk)
    assert buffer.tell() == 100_000_000
    assert not buffer._truncated
    with pytest.raises(BrokenPipeError):
        buffer.write("x")
    assert buffer._truncated


def test_utf8_limit_preserves_complete_characters(web_app):
    buffer = web_app._CappedBuffer(5, count_bytes=True)
    buffer.write("\u03b1")
    buffer.write("\u03b2\u03b3")
    content = buffer.getvalue()
    assert content.startswith("\u03b1\u03b2\n")
    assert "truncated at 5 bytes" in content
    assert "\ufffd" not in content
    buffer.write("ignored")
    assert buffer.getvalue() == content


@pytest.mark.parametrize("download,limit", [(False, 10), (True, 30)])
def test_inline_selects_limit_and_keeps_stderr_small(web_app, monkeypatch, download, limit):
    monkeypatch.setattr(web_app, "MAX_OUTPUT_BYTES", 10)
    monkeypatch.setattr(web_app, "MAX_DOWNLOAD_BYTES", 30)

    def main(argv):
        import sys

        sys.stderr.write("e" * 11)
        sys.stdout.write("x" * 31)

    monkeypatch.setattr(web_app, "_script_module", lambda flavor: SimpleNamespace(main=main))
    out, err, timed_out, _ = web_app._run_inline("py", ["schubmult_py"], download=download)
    assert out.startswith("x" * limit + "\n")
    assert f"truncated at {limit}" in out
    assert err.startswith("e" * 10 + "\n")
    assert "truncated at 10 characters" in err
    assert not timed_out


@pytest.mark.parametrize("download", [False, True])
def test_runner_passes_download_choice(web_app, monkeypatch, download):
    monkeypatch.delenv("SCHUBMULT_DISABLE_SUBPROCESS", raising=False)
    messages = []
    worker = SimpleNamespace(conn=SimpleNamespace(
        send=messages.append, poll=lambda timeout: True,
        recv=lambda: ("output", "", 0.1),
    ))
    monkeypatch.setattr(web_app, "_acquire_worker", lambda: worker)
    monkeypatch.setattr(web_app, "_release_worker", lambda worker: None)
    assert web_app._run_script("py", ["schubmult_py"], download=download) == ("output", "", False, 0.1)
    assert messages == [("py", ["schubmult_py"], download)]


@pytest.mark.parametrize("mode", ["worker", "disabled", "unavailable"])
def test_timeout_stops_computation_and_solver_and_allows_retry(web_app, monkeypatch, mode):
    if mode == "worker" and "fork" not in mp.get_all_start_methods():
        pytest.skip("requires fork")
    monkeypatch.setenv("SCHUBMULT_DISABLE_SUBPROCESS", "1" if mode == "disabled" else "0")
    if mode == "unavailable":
        def fork_denied():
            raise OSError("fork denied")

        monkeypatch.setattr(web_app, "_acquire_worker", fork_denied)
    monkeypatch.setattr(web_app, "MP_START_METHOD", "fork")
    monkeypatch.setattr(web_app, "COMPUTE_TIMEOUT", 1)
    monkeypatch.setattr(web_app, "WORKER_MAX_REQUESTS", 1)
    client = web_app.app.test_client()
    previous_handler = signal.getsignal(signal.SIGALRM)
    reader, writer = socket.socketpair()
    with reader, writer:
        def main(argv):
            if argv[1] == "1":
                subprocess.run([sys.executable, "-c", "import time; print('started', flush=True); time.sleep(10)"],
                               stdout=writer, check=True)
            print("finished")

        monkeypatch.setattr(web_app, "_script_module", lambda flavor: SimpleNamespace(main=main))
        start = time.monotonic()
        response = client.post("/api/compute", json={"perms": "1 - 1", "download": True})
        assert 1 <= time.monotonic() - start < 3
        assert response.status_code == 200
        assert not response.json["ok"] and response.json["timed_out"]
        assert "1-second limit" in response.json["error"]
        assert response.json["stdout"] == ""
        writer.close()
        reader.settimeout(1)
        assert reader.recv(64) == b"started\n"
        assert reader.recv(1) == b""  # neither the computation nor its solver still owns stdout
    assert signal.getitimer(signal.ITIMER_REAL) == (0.0, 0.0)
    assert signal.getsignal(signal.SIGALRM) is previous_handler
    assert client.post("/api/compute", json={"perms": "2 1 - 1"}).json["stdout"] == "finished\n"


@pytest.mark.parametrize("download", [None, False, True])
def test_api_passes_download_choice(web_app, monkeypatch, download):
    calls = []

    def run(flavor, argv, *, download):
        calls.append(download)
        return ("1  (4, 1, 2, 3)\n", "", False, 0.1)

    monkeypatch.setattr(web_app, "_run_script", run)
    payload = {"flavor": "py", "perms": "3 1 2 - 2 1 3"}
    if download is not None:
        payload["download"] = download
    response = web_app.app.test_client().post("/api/compute", json=payload)
    assert response.status_code == 200
    assert response.json["stdout"] == "1  (4, 1, 2, 3)\n"
    assert calls == [download is True]


def test_api_rejects_non_boolean_download(web_app, monkeypatch):
    def run(*args, **kwargs):
        pytest.fail("Invalid request must not compute")

    monkeypatch.setattr(web_app, "_run_script", run)
    response = web_app.app.test_client().post("/api/compute", json={"download": "false"})
    assert response.status_code == 400
    assert response.json == {"ok": False, "error": "download must be a boolean"}


def test_worker_passes_download_choice(web_app, monkeypatch):
    messages = iter([("py", ["schubmult_py"], True)])
    replies = []

    def recv():
        try:
            return next(messages)
        except StopIteration:
            raise EOFError from None

    def run(flavor, argv, *, download):
        assert download is True
        return ("output", "", False, 0.1)

    monkeypatch.setattr(web_app, "_run_inline", run)
    web_app._serve(SimpleNamespace(recv=recv, send=replies.append))
    assert replies == [("output", "", 0.1)]


def test_real_computation_matches_display_and_download(web_app, monkeypatch):
    monkeypatch.setattr(web_app, "COMPUTE_TIMEOUT", 30)
    monkeypatch.setattr(web_app, "MP_START_METHOD", "fork")
    monkeypatch.delenv("SCHUBMULT_DISABLE_SUBPROCESS", raising=False)
    argv = ["schubmult_py", "3", "1", "2", "-", "2", "1", "3"]
    display = web_app._run_inline("py", argv)
    download = web_app._run_inline("py", argv, download=True)
    assert display[0]
    assert display[:3] == download[:3]
    assert display[1:3] == ("", False)
    if "fork" not in mp.get_all_start_methods():
        return
    try:
        worker_download = web_app._run_script("py", argv, download=True)
        assert worker_download[:3] == display[:3]
    finally:
        for worker in web_app._idle_workers:
            worker.kill()
        web_app._idle_workers.clear()


def test_quantum_classical_rank_reaches_real_script(web_app, monkeypatch):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    response = web_app.app.test_client().post("/api/compute", json={
        "flavor": "q", "type": "C", "perms": "-1 - -1", "rank": 2,
    })
    assert response.status_code == 200
    body = response.json
    assert body["ok"] and body["stderr"] == ""
    assert body["argv"] == ["schubmult_q", "--type", "C", "-1", "-", "-1", "--rank", "2"]
    assert "q_1" in body["stdout"] and "(-2, 1)" in body["stdout"]


def test_quantum_classical_parabolic_supplies_web_rank(web_app):
    argv = web_app._build_argv(
        "schubmult_q", "-2 -1 - -2 -1", ascode=False, coprod=False,
        display_positive=False, mixed_var=False, parabolic="2", schubert_type="C",
    )
    assert argv[-4:] == ["--rank", "2", "--parabolic", "2"]


@pytest.mark.parametrize(
    ("payload", "message"),
    [
        ({"flavor": "q", "type": "C", "perms": "-1 - -1"}, "Rank is required"),
        ({"flavor": "q", "type": "C", "perms": "-2 -1 - -2 -1", "rank": 3, "parabolic": "2"}, "sum of the parabolic"),
        ({"flavor": "q", "perms": "2 1 - 2 1", "rank": 2}, "only available"),
    ],
)
def test_quantum_classical_web_rejects_invalid_rank(web_app, monkeypatch, payload, message):
    def run(*args, **kwargs):
        pytest.fail("Invalid request must not compute")

    monkeypatch.setattr(web_app, "_run_script", run)
    response = web_app.app.test_client().post("/api/compute", json=payload)
    assert response.status_code == 400
    assert message in response.json["error"]


@pytest.mark.parametrize("flavor", ["groth_double", "groth_q_double"])
@pytest.mark.parametrize("download", [False, True])
def test_multiplicative_variables_reach_real_script(web_app, monkeypatch, flavor, download):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    client = web_app.app.test_client()
    payload = {
        "flavor": flavor, "perms": "2 1 - 2 1",
        "multiplicative_variables": True, "simplify": True, "download": download,
    }
    response = client.post("/api/compute", json=payload)
    assert response.status_code == 200
    body = response.json
    assert body["ok"]
    assert "--multiplicative-variables" in body["argv"]
    assert body["stderr"] == ""
    assert "y_1" in body["stdout"] and "y_2" in body["stdout"]
    assert "beta" not in body["stdout"] and "β" not in body["stdout"]
    assert ("q_1" in body["stdout"]) == (flavor == "groth_q_double")
    # Turning the checkbox off restores the existing symbolic-beta convention.
    payload["multiplicative_variables"] = False
    original = client.post("/api/compute", json=payload).json
    assert "--multiplicative-variables" not in original["argv"]
    assert original["stdout"] != body["stdout"]


@pytest.mark.parametrize("flavor", ["py", "groth", "double", "q", "groth_q", "q_double"])
def test_multiplicative_option_unavailable_for_other_flavors(web_app, monkeypatch, flavor):
    def run(flavor, argv, *, download):
        assert "--multiplicative-variables" not in argv
        return ("result", "", False, 0.1)

    monkeypatch.setattr(web_app, "_run_script", run)
    response = web_app.app.test_client().post("/api/compute", json={
        "flavor": flavor, "perms": "2 1 - 2 1", "multiplicative_variables": True,
    })
    assert response.status_code == 200


@pytest.mark.parametrize("invalid", ["false", 1, None])
def test_multiplicative_option_requires_boolean(web_app, monkeypatch, invalid):
    def run(*args, **kwargs):
        pytest.fail("Invalid request must not compute")
    monkeypatch.setattr(web_app, "_run_script", run)
    response = web_app.app.test_client().post("/api/compute", json={"multiplicative_variables": invalid})
    assert response.status_code == 400
    assert response.json == {"ok": False, "error": "multiplicative_variables must be a boolean"}


@pytest.mark.parametrize("field", ["ascode", "coprod", "display_positive", "mixed_var", "simplify", "probabilistic"])
@pytest.mark.parametrize("invalid", ["false", 0, 1, None])
def test_boolean_options_require_booleans(web_app, monkeypatch, field, invalid):
    monkeypatch.setattr(web_app, "_run_script", lambda *a, **k: pytest.fail("Invalid request must not compute"))
    response = web_app.app.test_client().post("/api/compute", json={"perms": "2 1 - 2 1", field: invalid})
    assert response.status_code == 400
    assert response.json == {"ok": False, "error": f"{field} must be a boolean"}


@pytest.mark.parametrize(("body", "error"), [
    ([1], "Request body must be a JSON object"),
    ("2 1 - 2 1", "Request body must be a JSON object"),
    (None, "Request body must be a JSON object"),
    ({"perms": ["2 1 - 2 1"]}, "perms must be a string"),
    ({"perms": None}, "perms must be a string"),
    ({"flavor": ["py"], "perms": "2 1 - 2 1"}, "flavor must be a string"),
    ({"flavor": "q", "perms": "2 1 - 2 1", "parabolic": [1, 1]}, "parabolic must be a string or null"),
    ({"flavor": "q", "perms": "2 1 - 2 1", "parabolic": 0}, "parabolic must be a string or null"),
])
def test_malformed_field_types_are_rejected(web_app, monkeypatch, body, error):
    monkeypatch.setattr(web_app, "_run_script", lambda *a, **k: pytest.fail("Invalid request must not compute"))
    response = web_app.app.test_client().post("/api/compute", json=body)
    assert response.status_code == 400
    assert response.json == {"ok": False, "error": error}


def test_null_parabolic_is_accepted(web_app, monkeypatch):
    monkeypatch.setattr(web_app, "_run_script", lambda *a, **k: ("result", "", False, 0.1))
    response = web_app.app.test_client().post("/api/compute", json={"flavor": "q", "perms": "2 1 - 2 1", "parabolic": None})
    assert response.status_code == 200
    assert response.json["argv"] == ["schubmult_q", "2", "1", "-", "2", "1"]


def test_multiplicative_worker_matches_inline(web_app, monkeypatch):
    if "fork" not in mp.get_all_start_methods():
        pytest.skip("This worker test requires fork")
    monkeypatch.setattr(web_app, "COMPUTE_TIMEOUT", 30)
    monkeypatch.setattr(web_app, "MP_START_METHOD", "fork")
    monkeypatch.delenv("SCHUBMULT_DISABLE_SUBPROCESS", raising=False)
    argv = web_app._build_argv(
        "grothmult_q_double", "1 2 4 3 - 1 3 4 2",
        ascode=False, coprod=False, display_positive=False, mixed_var=True,
        parabolic="1 2 1", simplify=True, multiplicative_variables=True,
    )
    inline = web_app._run_inline("groth_q_double", argv, download=True)
    assert inline[0] and inline[1:3] == ("", False)
    try:
        result = web_app._run_script("groth_q_double", argv, download=True)
        assert result[:3] == inline[:3]
        # Reusing the worker for a request with the option off must not retain
        # the prior request's coordinates or beta specialization.
        original_argv = [arg for arg in argv if arg != "--multiplicative-variables"]
        original = web_app._run_script("groth_q_double", original_argv)
        assert original[0] != result[0]
        assert original[1:3] == ("", False)
    finally:
        for worker in web_app._idle_workers:
            worker.kill()
        web_app._idle_workers.clear()


@pytest.mark.parametrize(("typ", "coefficient"), [("B", 1), ("C", 2)])
def test_signed_single_type_reaches_kernel(web_app, monkeypatch, typ, coefficient):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    response = web_app.app.test_client().post("/api/compute", json={"type": typ, "perms": "-1 - -1"})
    assert response.status_code == 200
    assert response.json["argv"] == ["schubmult_py", "--type", typ, "-1", "-", "-1"]
    assert response.json["stderr"] == ""
    assert response.json["stdout"].strip() == f"{coefficient}  (-2, 1)"


def test_signed_double_allows_mixed_variables(web_app, monkeypatch):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    response = web_app.app.test_client().post("/api/compute", json={
        "flavor": "double", "type": "d", "perms": "-2 -1 - 2 1", "mixed_var": True,
    })
    assert response.status_code == 200
    assert response.json["argv"] == ["schubmult_double", "--type", "D", "--mixed-var", "-2", "-1", "-", "2", "1"]
    assert response.json["stderr"] == ""
    assert "(-2, -1)  y_1 - z_1" in response.json["stdout"]


@pytest.mark.parametrize(("flavor", "typ", "perms", "mixed", "line"), [
    ("groth", "B", "-1 - -1", False, "1  (-2, 1)"),
    ("groth", "C", "-1 - -1", False, "2  (-2, 1)"),
    ("groth_double", "D", "-2 -1 - 2 1", False, "(-1, -2)  1"),
    ("groth_double", "D", "-2 -1 - 2 1", True, "(-2, -1)  (-y_1 + z_1)/(1 + β*y_1)"),
])
def test_signed_grothendieck_products(web_app, monkeypatch, flavor, typ, perms, mixed, line):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    response = web_app.app.test_client().post("/api/compute", json={
        "flavor": flavor, "type": typ, "perms": perms, "mixed_var": mixed, "display_positive": True,
    })
    assert response.status_code == 200 and response.json["ok"]
    prog = "grothmult_py" if flavor == "groth" else "grothmult_double"
    assert response.json["argv"] == [prog, "--type", typ, *(["--mixed-var"] if mixed else []), *perms.split()]
    assert response.json["stderr"] == ""
    assert line in response.json["stdout"].splitlines()


@pytest.mark.parametrize(("payload", "argv", "line"), [
    ({"type": "C", "perms": "-1 - -1"}, ["--type", "C", "--display-positive", "-1", "-", "-1"], "(-1,)  r_0"),
    ({"type": "D", "perms": "-2 -1 - 2 1", "mixed_var": True},
     ["--type", "D", "--display-positive", "--mixed-var", "-2", "-1", "-", "2", "1"], "(-2, -1)  y_1 - z_1"),
])
def test_signed_double_allows_display_positive(web_app, monkeypatch, payload, argv, line):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    response = web_app.app.test_client().post("/api/compute", json={"flavor": "double", "display_positive": True, **payload})
    assert response.status_code == 200
    assert response.json["argv"] == ["schubmult_double", *argv]
    assert response.json["stderr"] == ""
    assert line in response.json["stdout"]


@pytest.mark.parametrize(("payload", "message"), [
    ({"flavor": "q_double", "type": "B"}, "choose from A"),
    ({"flavor": "groth_q", "type": "B"}, "choose from A"),
    ({"flavor": "groth_q_double", "type": "D"}, "choose from A"),
    ({"type": "E"}, "Invalid type"),
    ({"type": None}, "Invalid type"),
    ({"perms": "-1 - 1"}, "Negative entry"),
    ({"type": "B", "perms": "-1 1 - 1"}, "absolute value"),
    ({"type": "C", "perms": "0 - 1"}, "nonzero"),
    ({"type": "C", "perms": "-65 - 1"}, "out of allowed range"),
    ({"type": "D", "perms": "-2 -1 - -1"}, "Permutation #2: type D requires an even number"),
    ({"type": "B", "ascode": True}, "--code"),
    ({"flavor": "groth", "type": "C", "ascode": True}, "--code"),
    ({"flavor": "groth_double", "type": "B", "ascode": True}, "--code"),
    ({"flavor": "groth_double", "type": "D", "simplify": True}, "--simplify"),
    ({"type": "D", "coprod": True}, "--coprod"),
    ({"flavor": "double", "type": "B", "probabilistic": True}, "--probabilistic"),
])
def test_invalid_type_requests_do_not_compute(web_app, monkeypatch, payload, message):
    monkeypatch.setattr(web_app, "_run_script", lambda *a, **k: pytest.fail("Invalid request reached the worker"))
    response = web_app.app.test_client().post("/api/compute", json={"perms": "1 - 1", **payload})
    assert response.status_code == 400
    assert not response.json["ok"]
    assert message in response.json["error"]


def test_type_a_does_not_send_new_flag_to_other_scripts(web_app, monkeypatch):
    monkeypatch.setattr(web_app, "_run_script", web_app._run_inline)
    client = web_app.app.test_client()
    payload = {"flavor": "q", "perms": "2 1 - 2 1"}
    for data in (payload, {**payload, "type": "A"}):
        response = client.post("/api/compute", json=data)
        assert response.status_code == 200
        assert response.json["argv"] == ["schubmult_q", "2", "1", "-", "2", "1"]
        assert response.json["stderr"] == ""
