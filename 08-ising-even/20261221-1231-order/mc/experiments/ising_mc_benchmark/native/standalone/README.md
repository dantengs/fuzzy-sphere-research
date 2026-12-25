# Standalone Ising pilot

This optional Linux C++17 target reduces repeated interpreter startup.
The [default backend](../README.md) and both original entrypoints are
unchanged. Only the scalar `boundary pilot` and vector `vector pilot`
contracts are represented. [The engineering plan](PLAN.md) grants no
permission to run or publish an experiment.

## Build and sealed execution

All paths below start in `experiments/ising_mc_benchmark`. Use an isolated
source snapshot on an approved compute node. Build with the pinned CPython
3.9.25, NumPy 2.0.2, C++17 with unsigned 128-bit integers and floating-point
`std::to_chars`, matching development headers, OpenSSL and the same system
math library used to prepare the inputs.

```sh
make -B -C native/standalone all check-pack probe PYTHON=/path/to/python
```

The optional Make variables `PYTHON_INCLUDE`, `PYTHON_PLATINCLUDE`,
`NUMPY_INCLUDE`, `NPYRANDOM`, `NPYMATH`, `OPENSSL_INCLUDE` and
`OPENSSL_LIBDIR` select compiler-only include directories, static archives
and the OpenSSL library directory. The `probe` target requires the
independent synthetic adapter in `validation/probe.cpp`. Its `PROBE_SRC`
and `PROBE_OUT` defaults can be overridden. Ship neither test executable
to production.

For one authorized sector, set `SECTOR` to `boundary` or `vector`,
`PACK` to an absolute fresh filename and `OUT` to an absolute fresh
directory name. Their parents must exist. Prepare under the same locked
environment as the Python reference. Only the preparer imports Python
modules. The separate checker validates the pack and output path without
sampling or creating the directory.

```sh
/path/to/python -B -E -s native/standalone/prepare.py "$SECTOR" pilot "$PACK"
native/standalone/check-pack "$SECTOR" pilot "$PACK" "$OUT"
```

Before any measurement, independently verify the exact represented
model, dyadic rate certificate and initial generator state. Bind the
approved source, dependency and binary hashes, the **entire pack** digest,
effective configuration, target platform and permissions in the external
trusted manifest. Verify the locked artifact hashes at launch. The
embedded SHA-256 checksum detects corruption but cannot establish who
prepared the file. Verify the linked executable has no Python symbols
or interpreter dependency.

Only after all applicable locks and an explicit independent authorization,
stage just the production executable and the approved sector-specific
pack. From that isolated location the invocation is

```sh
./ising-standalone "$SECTOR" pilot "$PACK" "$OUT"
```

The executable needs the system C++ runtime, math library, OpenSSL
`libcrypto` and normal system libraries. NumPy's distribution libraries
are statically linked. No interpreter, Python packages, source data, other
sector, spectra or reference calculations are read during sampling.

Both C++ entrypoints are silent. Status 0 denotes completion of the requested
operation. Status 2 rejects the command or stage, 3 rejects the pack, 4
indicates a destination error, and 5 indicates a runtime failure. A successful
check does not guarantee later writability. Preserve every failure and all
partial files. Output creation is exclusive with private permissions.
A completed draw is recorded before starting the next one. A failed
measurement records its available input with null moments. An output failure
stops further draws. No automatic retry, continuation or stage progression.

### Provenance and timing

The unchanged summary keys `python` and `numpy` describe **preparation
versions**. Set the external runtime identity to standalone C++17 and
record the exact linked library hashes, compiler, flags and system
environment. Preserve dependency licenses with packaged distributions.
Synthetic checks can compare complete generator states. The production
schema records the draws and summaries only, so byte equality alone does
not independently certify the unrecorded terminal generator state.

Report compile, preparation, independent verification and direct
launch-through-close costs separately. Direct launch includes integrity
checks, file creation, every discard and retained draw, serialization and
summary. Include all setup in cold cost. Amortize setup only over actual
authorized uses. Do not rerun a physical stream to produce cost estimates.

## Version 1 input format

The canonical pack is ASCII, one space between tokens and an LF after
every line. Integers are nonnegative decimal without redundant zeros
unless explicitly specified. Each floating token contains 16 lowercase
hex digits, the most significant byte of a binary64 value first.

| Line | Contents |
|---|---|
| 1 | `ISING-MC-STANDALONE-1` |
| 2 | Sector and `pilot` |
| 3 | `3.9.25 2.0.2` |
| 4 | Lowercase hex bytes of the preparer's ASCII `sys.version` |
| 5 | Stream, discarded count, retained count, layer count |
| 6 | Total beta, layer width, field, V0 and V1 |

A trial block has seven lines. Scalar blocks occur in even then odd order.
The vector pack has one block. Each state word is 16 lowercase hex digits.

| Line in trial | Contents |
|---|---|
| 1 | Three seed integers and the certified block power |
| 2 | State high and low words, increment high and low words, cache flag and cached integer |
| 3 | Rate, diagonal shift and absolute prefactor |
| 4 | Full folded Hamiltonian in row-major order |
| 5 | Trial vector |
| 6 | Transfer matrix in row-major order |
| 7 | Full Hamiltonian insertion vector |

The final line is `sha256` and the 64 lowercase hex digits of the digest
of all preceding bytes, including the last trial line's LF. Packs over
64 KiB, non-regular files and final-component symlinks are rejected.
The independent external lock remains essential for the rate certificate,
stream identity and full physical construction.

## Implementation references

- The [NumPy distribution API](https://numpy.org/doc/2.0/reference/random/c-api.html)
  supplies the pinned static sampling functions. The runner reproduces the
  [Poisson layer loop](https://github.com/numpy/numpy/blob/v2.0.2/numpy/random/_common.pyx#L905-L914)
  and [scalar integer fill](https://github.com/numpy/numpy/blob/v2.0.2/numpy/random/_bounded_integers.pyx.in#L315-L332).
- The independent PCG64 adapter implements the
  [128-bit post-step permutation](https://github.com/numpy/numpy/blob/v2.0.2/numpy/random/src/pcg64/pcg64.h#L261-L267),
  [cached 32-bit words](https://github.com/numpy/numpy/blob/v2.0.2/numpy/random/src/pcg64/pcg64.h#L349-L368)
  and [binary64 conversion](https://github.com/numpy/numpy/blob/v2.0.2/numpy/random/_common.pxd#L59-L60).
  The pack starts with the original zero-draw state, so the runner needs
  no second seed-expansion implementation.
- The numerical helpers use [C++ shortest conversion](https://en.cppreference.com/cpp/utility/to_chars),
  with [CPython notation thresholds](https://github.com/python/cpython/blob/v3.9.25/Python/pystrtod.c#L1033-L1041)
  and an error-free floating expansion with ties-to-even final rounding
  for compatibility with [math.fsum](https://github.com/python/cpython/blob/v3.9.25/Modules/mathmodule.c#L1291-L1317).
  Byte parity must be checked on the target toolchain.
