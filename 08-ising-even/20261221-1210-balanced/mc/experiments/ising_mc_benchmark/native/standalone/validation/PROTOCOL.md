# Standalone pilot verification

This is an engineering replay of the frozen pilot. The standalone executable
uses native distribution routines and a prepared PCG64 state. The scientific
protocol specifies Python Generator calls. This comparison does not change
that protocol, earlier evidence, the preferred production path or statistical
decisions. No higher stage, new seed, additional scientific sample, solver,
reference spectrum, tuning or release of observables is authorized.

Bind the frozen ONEGAP and VECTOR contracts and BOUNDARY_PLAN and VECTOR_PLAN
at `b4512513e3816ed1af1f253fc01e4a49e5cc3602`, the v1 native sources at
`0f37b440d46dc8d2b389edfa905ba1ce93bd1628`, standalone PLAN.md and the
dated externally archived build. Keep the same ordered basis, signs,
insertion, absolute normalization and trial coherence. Use N = Ne = 5,
h = 3.160, V0 = 9.5, V1 = 2.0, beta = 0.5, dt = 0.025, 20 layers,
64 discarded draws then 512 retained pairs. Boundary seeds are
[20261221, 301, 0] and [20261221, 301, 1]. Vector uses [20261221, 401, 2].
Each invocation covers one sector and one explicitly authorized gate.

## Independent gates

* G1 **precheck** uses no production stream draws. Run the original
  signed occupation, orbital and trial checks plus scripted tests from
  immutable sources in a fresh Python process. Independently regenerate
  every byte of the prepared model from the resulting folded inputs.
  Verify the represented dyadic block-rate certificate by sequential
  rational recurrence, both initial generator words and increment, the
  cache, transfer, insertion, restoration, metadata and checksum.
  Run parser rejection tests with a separately built no-draw executable.
  Inspect ELF dependencies and imported symbols, then isolate an identical
  executable copy and its pack in a read-only target directory.
* G1 also compares the production header against synthetic NumPy 2.0.2
  calls for every raw 32-bit and 64-bit value, uniform, bounded label and
  Poisson order with the entire state after each operation. Include forced
  cache reuse and rejection, a Poisson branch change and scalar against
  vector draw equivalence. Compare exact sum bits to math.fsum and native
  JSON numbers to Python repr, including subnormals, ties and signed zero.
  Verify null moments on bad orders or arithmetic failure and immediate
  stop on a failed write. Store every probe and diagnostic privately.
* G2 **replay** requires a reviewed successful G1. Invoke the original
  Python command once and the isolated C++ command once. Seal each output
  before comparison. Require identical file sets and bytes. The independent
  v1 auditor reproduces the complete pilot PCG64 order and label sequence,
  half sums, scalar arithmetic, paired moments, discards and summaries.
  No terminal production RNG state is exported or checked. State-transition
  claims are limited to the synthetic fixtures. No restart or universal
  equivalence claim follows.
* G3 **timing** requires a reviewed successful G2. Four fixed matched
  triples use the identical pilot inputs. With P for original Python, V
  for the v1 extension and S for standalone, the order is PVS, SVP, VSP,
  PSV. Each pair runs in either relative order twice. No warm-up discard.
  All files must match the locked G2 Python output exactly. All repeats
  count only as engineering timings, with no pooled scientific analysis.

Any missing evidence, drift, unexpected diagnostic or discrepancy stops
progression. Keep failed attempts, including partial outputs. No automatic
retry or outlier removal. Fixes require independent review, another immutable
versioned build and a fresh G1. Treat each successful status as evidence for
review only. ROOT decides separately whether to authorize the next gate.

## Staging and isolation

Use one CPU of one approved ResearchCluster epyc9755 compute task. Check affinity,
Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1, compiler and library versions,
readelf, nm and ldd before launch. Preserve an external immutable archive,
trusted hashes of sources, dependencies and executables, compiler flags,
full commands, build times, authorization IDs, job state and resource
accounting. Internal digests detect drift. They do not authenticate a writer.

The canonical SNAP contains ref-lf/, tests/, build-1/candidate/ and
suite1/native/validation/. No prior attempt directory is read. Place a new
candidate in SNAP/build-standalone-VERSION/candidate with the three v1
modules and native/{kernel.hpp,__init__.py,standalone/}. Keep the extension
library only in build-1. Set V to the new native/standalone/validation
directory. The production executable and check-pack belong in its parent.
Build the synthetic adapter as validation/probe using the same toolchain.
Keep review/check_cli.py alongside the validation directory.

Use private outer capture from a result-free directory, canonical absolute
paths and a fresh private parent for each attempt. Children receive distinct
working directories. Standalone receives only its pack and a new output
path besides sector and stage, with an unusable PATH. Startup is a direct
executable invocation. Linkage, symbol checks and source review establish
the intended dependency boundary. The workers share a Unix account and
these checks provide no OS-level sandbox.

Set S to the single approved sector, boundary or vector.

```sh
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

Run only the separately approved gate and matching reader. Preserve both
exit codes. Check scheduler completion independently.

G1

```sh
python -I -B -W error "$V/gate.py" precheck "$S" pilot "$SNAP" "$CHECK"
python -I -B -W error "$V/gate.py" read precheck "$S" pilot "$SNAP" "$CHECK"
```

G2

```sh
python -I -B -W error "$V/gate.py" replay "$S" pilot "$SNAP" "$CHECK" "$PAIR"
python -I -B -W error "$V/gate.py" read replay "$S" pilot "$SNAP" "$PAIR"
```

G3

```sh
python -I -B -W error "$V/gate.py" timing "$S" pilot "$SNAP" "$PAIR" "$PERF"
python -I -B -W error "$V/gate.py" read timing "$S" pilot "$SNAP" "$PERF"
```

## Performance-only release

Only the reader may emit JSON. Fixed fields are mode, sector, stage and
status. Failure adds a fixed nonnumeric reason only. Exit 2 or no valid
receipt means insufficient evidence. G1 and G2 report status only.
Successful G3 adds timings_ns. The values for python, v1 and standalone
are four positive integer process times each, in round order.

All direct times use perf_counter_ns immediately around subprocess.run.
Include fresh process startup, imports or loader, all original work,
file writes through close and exit. No internal probes. Exclude queue,
compilation, external validation and durable sync. File caches are not
flushed. A fresh process does not guarantee a cold filesystem.

Report each median and range, then median and range of the four matched
P/S and V/S ratios separately. Note any range spanning one. Primary
comparison uses P/S. No speed threshold, significance test or extrapolation.

Report preparation and validation even if repeated use is intended.
`prepare` is one G1 direct process time including model construction
and pack creation. `verify_pack` is one G1 in-process time to read,
independently reconstruct and compare all pack bytes from the loaded
signed model. It excludes signed checks, parser rejection tests and probes.
Report the separately measured production build cost. A one-use estimate
adds build, prepare, verify_pack and direct standalone latency. Label it
a sum of separate measurements and identify any omitted verification or
deployment cost. Amortize only for justified identical reuse.
