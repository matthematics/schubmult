# schubmult web API

This document describes the HTTP API exposed by the schubmult web wrapper. The
same endpoint powers the `[schubmult]` WordPress widget; it is also usable
directly from `curl`, JavaScript, or any HTTP client.

**Base URL:** `https://schubmult.pythonanywhere.com`
(replace with your own host if you self-deploy)

All endpoints are CORS-friendly; the only cross-origin restriction is on
`<iframe>` embedding (controlled by the `Content-Security-Policy:
frame-ancestors` header on the server).

---

## Endpoints

| Method | Path           | Purpose                                    |
|--------|----------------|--------------------------------------------|
| `GET`  | `/`            | Full HTML page with the widget.            |
| `GET`  | `/embed`       | Chrome-less version of the widget for `<iframe>`. |
| `POST` | `/api/compute` | Run a Schubert polynomial computation.     |

---

## `POST /api/compute`

### Request

`Content-Type: application/json`. Body fields:

| Field              | Type    | Default | Description                                                             |
|--------------------|---------|---------|-------------------------------------------------------------------------|
| `flavor`           | string  | `"py"`  | Which kernel: `py`, `groth`, `double`, `groth_double`, `q`, `groth_q`, `q_double`, or `groth_q_double`. See below. |
| `type`             | string  | `"A"`   | Classical type (case-insensitive). `py`, `double`, `q`, `groth`, and `groth_double` accept A, B, C, D. The other quantum flavors accept only A. Unsupported types return HTTP 400. |
| `perms`            | string  | `""`    | One-line permutations separated by `-`. E.g. `"3 1 2 - 2 1 3"`. With `ascode=true`, these are Lehmer codes instead. |
| `ascode`           | boolean | `false` | Type A only: treat each token sequence as a Lehmer code rather than a permutation. |
| `coprod`           | boolean | `false` | Compute the coproduct of a single permutation along a split index list. Only honoured for `py`/`double`. With `coprod=true`, `perms` is one permutation followed by `-` followed by the split indices, e.g. `"1 4 2 3 - 1 2"`. |
| `display_positive` | boolean | `false` | (`double`/`q_double` only) Display coefficients in a root-positive form (type A and mixed variables solve a MILP; slower). In B/C/D (`double`), a single variable set gives polynomials in the negative simple roots `r_i = y_{i+1} - y_i` and `r_0 = y_1` (B), `2*y_1` (C) or `y_1 + y_2` (D); with `mixed_var` coefficients are in `Z_{>=0}[y][y_i - z_j]` (D: `Z_{>=0}[y_i + y_j][y_i - z_j]`). |
| `mixed_var`        | boolean | `false` | (`double`/`groth_double`/`q_double`/`groth_q_double` only) Use two variable sets `y`, `z` instead of just `y`. |
| `parabolic`        | string  | `""`    | (`q`/`groth_q`/`q_double`/`groth_q_double` only) Space-separated block sizes of the parabolic subgroup, e.g. `"2 2"` for `Gr(2,4)` or `"1 2 1"` for `Fl(1,3;4)`. Input permutations must be increasing on each block (minimal coset representatives). For `q` in B/C/D, their sum supplies the ambient rank. |
| `rank`             | string or integer | `""` | (`q` in B/C/D only) Ambient rank for a complete flag. Required when `parabolic` is empty; otherwise it may be omitted or must equal the block-size sum. Type D requires rank at least 3. |
| `simplify`         | boolean | `false` | (Type A `groth_double`/`groth_q_double` only) Print coefficients in cancelled form `numer / prod (1 + β*y_i)**e` instead of as computed. Slower. |
| `multiplicative_variables` | boolean | `false` | (`groth_double`/`groth_q_double` only) Set `β=-1` and calculate with coefficient coordinates `1-1/y_i` (also `1-1/z_i` with `mixed_var=true`), using `ChangeOfVariables`. |
| `probabilistic`    | boolean | `false` | (`double`/`q_double` only, not with `coprod`) Prune intermediate terms that vanish at random points of a prime field (Schwartz–Zippel). Much faster on large products and the output contains only nonzero coefficients; a product is wrong with probability below 10⁻²⁰. |
| `download`         | boolean | `false` | Use the larger stdout limit for file output (all flavors). The response is still JSON; the widget saves `stdout` as a text file. |

### Permutation input rules (when `ascode=false`)

In type A, each `-`-separated chunk must be a **bona fide permutation of `{1,…,n}`**:
distinct positive integers forming the initial interval. The server will
reject input like `1 1 2` or `3 1 4` with an explanatory `400`. If you wanted
a Lehmer code (which has no such constraint), set `ascode=true`.

In B/C/D, the **absolute values** in each chunk must permute `1..n`. A minus
sign attached to an integer is its sign; a standalone `-` separates factors.
In D, every factor must have an even number of negative entries.

### Flavor / option compatibility matrix

| Option             | `py` | `groth` | `double` | `groth_double` | `q` | `groth_q` | `q_double` | `groth_q_double` |
|--------------------|:----:|:-------:|:--------:|:--------------:|:---:|:---------:|:----------:|:----------------:|
| `coprod`           |  ✓   |    —    |    ✓     |       —        |  —  |     —     |     —      |        —         |
| `display_positive` |  —   |    —    |    ✓     |       —        |  —  |     —     |     ✓      |        —         |
| `mixed_var`        |  —   |    —    |    ✓     |       ✓        |  —  |     —     |     ✓      |        ✓         |
| `parabolic`        |  —   |    —    |    —     |       —        |  ✓  |     ✓     |     ✓      |        ✓         |
| `rank`             |  —   |    —    |    —     |       —        | B/C/D |   —     |     —      |        —         |
| `simplify`         |  —   |    —    |    —     |       ✓        |  —  |     —     |     —      |        ✓         |
| `multiplicative_variables` | — | — | — | ✓ | — | — | — | ✓ |
| `probabilistic`    |  —   |    —    |    ✓     |       —        |  —  |     —     |     ✓      |        —         |

Checkbox options not supported by a flavor are ignored. `rank` is rejected
outside `q` in B/C/D. In B/C/D, options that would
otherwise be available only in type A (`ascode`, `coprod`, `double`'s
`probabilistic`, and `groth_double`'s `simplify`) are disabled in the form and
return HTTP 400 if requested directly. Both `double` and `groth_double` support
`mixed_var`: the first factor and the result use `y`, and every later factor uses
`z`. Without it all factors use `y`. Only `double` supports `display_positive`
for these types.
The `groth_q` and `groth_q_double`
flavors (quantum Grothendieck polynomials) use a proved type A quantum K-theoretic Pieri rule; their
coefficients are polynomials in the quantum parameters `q_i` and `β` (and rational in `y` for
`groth_q_double`).  With `parabolic`, `q`/`q_double` use the Peterson--Woodward comparison
(quantum cohomology) while `groth_q`/`groth_q_double` project by Kato's ring homomorphism
`QK_T(G/B) -> QK_T(G/P)` (arXiv:1906.09343); for the latter the input permutations must be
minimal coset representatives or the request is rejected.

The multiplicative-variable checkbox passes `--multiplicative-variables` to the
corresponding CLI; its default is off, preserving the existing symbolic-`β`
convention. Quantum parameters are not changed by the coordinate conversion;
any requested parabolic projection still applies. With this option, `simplify`
cancels rational coefficients in the multiplicative characters. It works in
both display and download modes. As with other flavor-specific options, `true` is
ignored for unsupported flavors.

### Field types

The body must be a JSON object. A `flavor` or `perms` that is not a string, a
`parabolic` that is neither a string nor `null`, or a boolean field that is not
`true` or `false` (for example `"false"`, `0`, or `null`) is rejected with HTTP
400, also when the flavor ignores that field.

### Limits

- **`SCHUBMULT_MAX_PERM_LENGTH`** integers per request (default 64, may be
  lower on this host). Each integer counts; `-` separators don't.
- **Per-entry range:** integers must be in `[-64, 64]`.
- **Compute timeout:** `SCHUBMULT_COMPUTE_TIMEOUT` seconds (default 30). On
  timeout, the server stops the worker and returns HTTP `200` with `ok: false`,
  `timed_out: true`, and an `error` message stating the configured limit.
- **Displayed stdout and stderr:** `SCHUBMULT_MAX_OUTPUT_BYTES` (default
  1,048,576 characters; the legacy setting counts characters, not bytes).
- **Download stdout:** with `download=true`, `SCHUBMULT_MAX_DOWNLOAD_BYTES`
  (default 100 MB = 100,000,000 UTF-8 bytes). Stderr retains the display limit.
  A truncation notice is appended if output exceeds its limit; the notice is
  additional to the limit. Downloads remain memory-buffered JSON responses, not
  streamed files, and do not create a result file on the server.

### Response

`Content-Type: application/json`:

```json
{
  "ok": true,
  "argv": ["schubmult_py", "3", "1", "2", "-", "2", "1", "3"],
  "stdout": "1  (4, 1, 2, 3)\n",
  "stderr": "",
  "timed_out": false
}
```

| Field       | Description                                                                |
|-------------|----------------------------------------------------------------------------|
| `ok`        | `true` if the script ran to completion, `false` on validation error or timeout. |
| `argv`      | The full CLI invocation that was executed (useful for reproducing locally). |
| `stdout`    | Captured standard output of the script. This is the actual answer.         |
| `stderr`    | Captured standard error (warnings, debug messages).                        |
| `timed_out` | `true` if the request was killed by the server-side timeout.               |

On a validation error the response is HTTP `400` with:

```json
{ "ok": false, "error": "Permutation #1 (1 1 2) is not a permutation of 1..3 ..." }
```

### Stdout format

The script prints one term per line:

```
<coefficient>  <permutation as Python tuple>
```

For example `schubmult_py 3 1 2 - 2 1 3` prints:

```
1  (4, 1, 2, 3)
```

For `double` and `q_double` the coefficient is a polynomial in `y` (or in `y`,
`z` if `mixed_var=true`); for `q` and `q_double` the permutation may be
preceded by quantum-deformation factors `q_i`.

---

## Examples

### Ordinary Schubert product
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"py","perms":"3 1 2 - 2 1 3"}'
```

### Grothendieck product
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"groth","perms":"3 1 2 - 2 1 3"}'
```

### Type C double Schubert product with signed input and mixed variables
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"double","type":"C","perms":"-1 - 2 1","mixed_var":true}'
```

### Type C quantum Schubert product in rank two
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"q","type":"C","perms":"-1 - -1","rank":2}'
```

### Double Schubert product, mixed variables, root-positive display
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"double","perms":"3 1 2 - 2 1 3",
       "mixed_var":true,"display_positive":true}'
```

### Quantum Schubert product with parabolic subgroup
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"q","perms":"3 1 2 - 2 1 3","parabolic":"1"}'
```

### Quantum Grothendieck product in QK(Gr(2,4))
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"groth_q","perms":"1 3 2 4 - 2 4 1 3","parabolic":"2 2"}'
```

### Quantum Grothendieck product
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"groth_q","perms":"2 1 - 2 1"}'
```

### Lehmer-code input
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"py","perms":"2 0 - 1 0","ascode":true}'
```

### Quantum double Grothendieck product in multiplicative characters
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"groth_q_double","perms":"2 1 - 2 1","multiplicative_variables":true,"simplify":true}'
```

The equivalent CLI invocation is:

```bash
grothmult_q_double 2 1 - 2 1 --multiplicative-variables --simplify
```

### Coproduct (split a permutation along an index list)
```bash
curl -X POST https://schubmult.pythonanywhere.com/api/compute \
  -H 'Content-Type: application/json' \
  -d '{"flavor":"py","perms":"1 4 2 3 - 1 2","coprod":true}'
```

### Browser / JavaScript
```js
const r = await fetch('https://schubmult.pythonanywhere.com/api/compute', {
  method: 'POST',
  headers: {'Content-Type': 'application/json'},
  body: JSON.stringify({flavor: 'py', perms: '3 1 2 - 2 1 3'}),
});
const j = await r.json();
console.log(j.ok ? j.stdout : j.error);
```

### Python
```python
import requests
r = requests.post(
    "https://schubmult.pythonanywhere.com/api/compute",
    json={"flavor": "double", "perms": "3 1 2 - 2 1 3", "mixed_var": True},
)
data = r.json()
print(data["stdout"])
```

---

## Error reference

| HTTP | Cause                                                | Example `error` text                                 |
|------|------------------------------------------------------|------------------------------------------------------|
| 400  | Unknown flavor                                       | `Unknown flavor 'foo'`                               |
| 400  | Empty input                                          | `No permutation supplied.`                           |
| 400  | Non-integer token                                    | `Invalid token 'x': expected integers and '-' separators.` |
| 400  | Out-of-range integer                                 | `Permutation entry 99 out of allowed range [-64, 64].` |
| 400  | Too many integers                                    | `Too many integers (50); limit is 24 per request.`   |
| 400  | Missing `-` separator (and not `coprod`)             | `Need at least two permutations separated by '-'.`   |
| 400  | Tokens are not a real permutation (and not `ascode`) | `Permutation #1 (3 1 4) is not a permutation of 1..3 ...` |
| 400  | Bad parabolic block size                             | `Parabolic block size 0 out of range [1, 64].`       |
| 200, `timed_out=true` | Computation exceeded the timeout       | `Computation exceeded the 30-second limit and was stopped. Try smaller permutations or run the command locally.` |
| 503  | The compute worker exited mid-computation (e.g. out of memory) | `The compute worker exited without returning a result. Try smaller permutations or run the command locally.` |

---

## Embedding

Use the bundled WordPress plugin (`schubmult-embed.php`) and the shortcode

```
[schubmult]
```

The iframe auto-resizes to fit the widget. See `web/DEPLOY.md` for the full
deployment guide.

---

## Source

The web wrapper lives in [`web/app.py`](https://github.com/matthematics/schubmult/blob/main/web/app.py)
of the [schubmult repository](https://github.com/matthematics/schubmult).
The underlying CLI tools `schubmult_py`, `grothmult_py`, `schubmult_double`, `grothmult_double`,
`schubmult_q`, `grothmult_q`, `schubmult_q_double`, `grothmult_q_double` are documented in the project README.
