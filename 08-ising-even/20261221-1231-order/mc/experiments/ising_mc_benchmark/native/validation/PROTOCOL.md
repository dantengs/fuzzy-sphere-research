# Locked verification of the C++ measurement loop

This procedure only replays the frozen pilot for engineering verification.
It provides no new scientific samples, statistical test, exact reference,
physical conclusion, historical revision or authority to advance a stage.
Independent ROOT approval is required **before each gate for each sector**.
Do not automate the sequence.

## Fixed scope

The basis, trial signs, all coherent terms, ordered-pair convention and
absolute normalization are those of ONEGAP_CONTRACT.md, VECTOR_CONTRACT.md,
BOUNDARY_PLAN.md and VECTOR_PLAN.md at base
`b4512513e3816ed1af1f253fc01e4a49e5cc3602`. Keep N = Ne = 5, h = 3.160,
V0 = 9.5, V1 = 2.0, total beta = 0.5, step = 0.025, 20 layers. Keep every
record from index −64 to 511, with only indices 0 through 511 included
in summaries. No cutoff or post hoc selection. Each invocation processes
one sector at most.

| Sector | Original trials | PCG64 seeds |
| --- | --- | --- |
| boundary | even, odd | [20261221, 301, 0], [20261221, 301, 1] |
| vector | vector | [20261221, 401, 2] |

Neither original nor compiled workers receive historical files, reference
observables, solutions, solver states, other workers' outputs or any input
derived from observations. They use separate immutable source snapshots,
fresh processes and fresh private working directories. They share a Unix
account, so isolation depends on the reviewed source and isolated inputs,
not OS-level access controls between workers. Run away from result trees.

## Gates

1. **G1 precheck** uses no production stream. Pinned signed tests reconstruct
   the interaction and trials independently from fermionic occupations and
   angular momentum projectors. Check both parities for boundary or the
   vector sector alone. Test rate coverage, labels, midpoint contractions,
   full insertion, normalization and direct C++ moments. The deterministic
   algebra tests cover the original rate settings without sampling them.
   Only the pilot scripted record test runs. Also verify Python injection,
   compiled defaults, rejected backend settings, missing-extension behavior,
   malformed orders and null moments, arithmetic errors, layouts and failed
   output writes. Check the validator against malformed synthetic records
   and timing fields. Retain the locked models for the comparator only.
2. **G2 replay** requires reviewed successful G1 for exactly the same
   inputs. Run a single unmodified Python pilot and a single compiled pilot.
   Seal each worker's files before comparing. Require exact file sets and
   byte identity of every raw JSONL and summary file. Independently replay
   each PCG64 call in sequence, including discards. Check the least covering
   binary64 rate by rational recurrence, verify every order, index, label,
   half sum and pair by explicit scalar arithmetic, then recompute the
   retained means, absolute prefactor, normalized energies and scalar gap.
   Require identical types and signed zeros. No fitted tolerance. G1 uses
   the original independent algebra tolerances. G2 publishes status only.
3. **G3 timing** requires reviewed successful G2 for the same inputs.
   Run exactly four identical pilot pairs in order Python/native,
   native/Python, Python/native, native/Python. No warm-up discard.
   Check every file against its paired output and the sealed G2 file
   digests. Do not pool or analyze any repeated measurement. No extra
   random streams or larger stages. Only G3 publishes comparative times.

A failure, missing artifact, interrupted subprocess, private diagnostic,
validation error or inconclusive lock stops progression. Retain all attempts
under fresh IDs. No automatic retry, relaxed criterion, stream replacement,
one-sided rerun or deletion of outliers. Any fix requires independent review,
a new versioned snapshot and a new G1 before further replays. Never use
scientific outcomes for performance tuning.

## Execution boundary

Use one CPU in one ResearchCluster epyc9755 task. Preflight Python 3.9.25,
NumPy 2.0.2, SciPy 1.13.1, C++17 toolchain and header compatibility. ROOT
retains the dated job script, source archive, compiler flags, build log,
artifact hashes, configuration, hardware, scheduler exit status and resource
accounting. Bind a single CPU, preserve affinity and pin BLAS threads.
Use private outer redirection even on interpreter startup. Files in all
source directories are read-only. Use canonical absolute paths.

* REF contains only the three frozen LF blobs boundary.py, vector.py,
  series.py. TESTS contains only the matching test_* Python files.
* CAND contains the three candidate modules and native/ with __init__.py,
  Makefile, kernel.hpp, module.cpp and a single ABI-tagged _ising_mc*.so.
  PLAN.md and .gitignore are optional inside native/.
* V contains this document and driver.py, worker.py, audit.py and pair.py.
  Its sibling review/ supplies test_native_edges.py.
* CHECK, PAIR and PERF are distinct, fresh directories with existing
  private writable parents. Their contents remain sealed. Save the external
  source and attempt locks in the independent operational ledger. The
  internal SHA-256 digests detect drift and do not authenticate a writer.

The following commands are **alternatives for separately approved jobs**.
Use exactly one launch command and its matching read command. Set S to
`boundary` or `vector` according to the signed authorization.

```sh
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

G1

```sh
python -I -B -W error "$V/pair.py" precheck "$S" pilot "$REF" "$CAND" "$TESTS" "$CHECK"
python -I -B -W error "$V/pair.py" read precheck "$S" pilot "$CHECK"
```

G2

```sh
python -I -B -W error "$V/pair.py" replay "$S" pilot "$REF" "$CAND" "$TESTS" "$CHECK" "$PAIR"
python -I -B -W error "$V/pair.py" read replay "$S" pilot "$PAIR"
```

G3

```sh
python -I -B -W error "$V/pair.py" timing "$S" pilot "$REF" "$CAND" "$TESTS" "$PAIR" "$PERF"
python -I -B -W error "$V/pair.py" read timing "$S" pilot "$PERF"
```

Only the reader's validated JSON may leave the private attempt. Require
both exit statuses and Slurm success separately. Exit 2 with no JSON is
insufficient evidence. Every receipt has mode, sector, stage and status.
Failure adds only an allowlisted nonnumeric reason. G3 success adds
timings_ns, keyed by python and native. Each scope is an ordered list of
four positive integer nanosecond values. No other fields are permitted.

## Timing and reporting

Use perf_counter_ns wall times. Primary matched scope **process** runs
from launching a fresh worker until it exits. It includes interpreter start,
imports, extension loading, checks of the single-thread environment, setup,
measurement, raw and summary writes, small timing and runtime records, and
teardown. It excludes build, queue, parent validation, cross-comparison and
durable storage synchronization. This is instrumented worker latency.

**main** starts after imports and includes model setup and all original
file writes through close. **sample** sums the full trial calls. **draw**
sums time inside the raw file contexts, after entry and before exit,
including random draws, propagation, measurement, retained-list work, JSONL
formatting and writes. It excludes open, final context flush and close.
The same probes apply to each backend. The extra native **measure** probe
confirms one actual compiled entry per trial and costs one timing wrapper
per trial. It measures the complete native loop including NumPy and Python
callbacks. No isolated propagation-only claim follows from it.

Report the four matched observations per backend or their medians and
ranges. For any speedup, use the median of the four pairwise Python/native
time ratios for the **same** scope and give its range. Include process and
draw separately. Report order sensitivity or a range spanning unity. Do
not use G2, the earlier instrumented Python profile, or an unmatched native
subroutine as a speedup baseline. These timings describe this pilot and
machine only, with no significance test or extrapolation.
