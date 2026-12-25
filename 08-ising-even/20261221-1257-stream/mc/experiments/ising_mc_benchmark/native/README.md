# Ising C++17 measurement backend

`boundary.py` and `vector.py` select the compiled loop by default. The
command line remains `python -B -E -s SCRIPT STAGE ABSOLUTE_NEW_DIR`.
Run only through the project's authorized sealed procedure. The separate
`series.py` algorithm remains unchanged.

## Build

From `experiments/ising_mc_benchmark` in a fresh Linux source snapshot,
use the same CPython interpreter for building and running. The pinned target
is CPython 3.9.25, NumPy 2.0.2 and a C++17 compiler with integer
`std::to_chars`. The build needs matching CPython development headers.
It does not need NumPy headers, a package installer or a network connection.

```sh
make -B -C native PYTHON=/path/to/python
```

For headers staged separately, append
`PYTHON_INCLUDE=/path/to/include/python3.9`. Use
`PYTHON_PLATINCLUDE=/path/to/platform/headers` if the platform configuration
headers are split out. The extension is `native/_ising_mc<EXT_SUFFIX>`,
where CPython supplies its platform and ABI tag. Keep it beside
`native/__init__.py`. Rebuild after changing interpreters, headers, compiler
or source. Record the build command, compiler, source and binary digests,
interpreter, NumPy version and effective backend in the external run record.

## Selection and validation

An unset `ISING_MC_BACKEND` or the value `native` requires the compiled
module. An incompatible or missing module stops the run before creating
the output directory. `ISING_MC_BACKEND=python` selects the original loop
without importing the extension. Other values are rejected. Both paths
share the same Python model, rate certificate, generator initialization,
retained `math.fsum` reductions and summary encoding.

Run the existing source tests under the explicit reference switch because
their fault injection patches the Python `moments` functions. Use the
separate native validation and review suites for the compiled loop.
The entrypoint stage checks remain authoritative. The extension's two
low-level interfaces are for integration and synthetic tests only.

- `native.measure(out, rng, lam, layers, discard, keep, R, t, c)` draws
  exactly one Poisson layer array and one integer group per index from
  the supplied generator. It writes JSON lines to the open text stream
  and returns the two retained measurement lists.
- `native.moments(R, t, c, order, label)` evaluates one prescribed order
  and label without drawing or writing anything.

`R` is a row-major square transfer matrix, `t` the trial vector and
`c = H t` its full Hamiltonian insertion. All three are native-endian
C-contiguous binary64 arrays. Dimension four selects the three scalar
boundary groups. Dimension three selects the two vector groups. The
layer sum uses checked unsigned 64-bit arithmetic. Out-of-range inputs
fail without truncation. See [the frozen plan](PLAN.md) for the review
boundary and arithmetic contract.
