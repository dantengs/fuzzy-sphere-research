# N=11 SO(5) DQCP scale estimate and next-computation plan

State date: 2026-09-05 Asia/Shanghai.  State version:
`dqcp-n11-scale-plan-20260905-v2`.

This checkpoint estimates and plans only.  It does not authorize or submit an
N=11 Slurm job.  Any high-memory scientific run remains subject to the explicit
approval rule in `clusterseu_submission_policy.md`.  Every future job must keep
`example-node-384-4` excluded and must not alter cluster configuration,
permissions, historical results, or validated caches.

## Model and counting boundary

The calculation is the four-flavour DQCP model with `N_orb=N`, `N_flavour=4`,
and `N_e=2N`.  The fixed-particle Hilbert dimension is therefore

\[
H_N=\binom{4N}{2N},\qquad
H_{11}=\binom{44}{22}=2,104,098,963,720.
\]

The exact full-Hilbert ratio is

\[
H_{11}/H_{10}=15.2640692641.
\]

This is not the relevant pair-worker growth factor because fixed Cartan and
orbital quantum numbers occupy a polynomially shrinking fraction of the full
space.  The exact N=6--10 pair plans give:

| N | ten-pair sum | mean pair | maximum pair |
|---:|---:|---:|---:|
| 6 | 17,352 | 1,735 | 2,922 |
| 7 | 178,500 | 17,850 | 29,692 |
| 8 | 1,945,925 | 194,593 | 324,756 |
| 9 | 22,163,210 | 2,216,321 | 3,693,307 |
| 10 | 261,354,458 | 26,135,446 | 43,565,189 |

Matched N=9 to N=10 shards grow by 11.6856--11.9002.  A central-binomial
factor with the empirically verified fixed-quantum-number correction predicts
about 12.1--12.2 for N=10 to N=11.  Rolling forecasts reproduce the known N=10
pair dimensions to about one percent or better.

An independent generating-function count gives the constrained diagonal
configuration counts `C10=348,468,960` and `C11=4,226,944,256`, hence
`C11/C10=12.1300452586`.  Applying that reproducible structural factor to each
N=10 pair gives:

| pair | N=10 exact | N=11 diagonal-ratio forecast |
|---|---:|---:|
| 01--02 | 21,969,024 | 266,485,255 |
| 03--04 | 21,921,665 | 265,910,789 |
| 05--06 | 43,565,189 | 528,447,714 |
| 07--08 | 21,646,006 | 262,567,032 |
| 09--10 | 21,599,159 | 261,998,776 |
| 11--12 | 21,914,641 | 265,825,587 |
| 13--14 | 21,960,172 | 266,377,880 |
| 15--16 | 43,549,313 | 528,255,138 |
| 17--18 | 21,592,135 | 261,913,575 |
| 19--20 | 21,637,154 | 262,459,657 |

The table sums to 3,170,241,404.  A separate finite-N-corrected pair fit gives
the same total scale and a maximum near 531 million.  Its rolling N=8--10
forecast errors are below about 1.2%; this is empirical model checking, not a
statistical confidence interval.

The planning estimate is:

| N=11 quantity | practical range | central planning value |
|---|---:|---:|
| typical/median pair sum | 263.5--271.8 million | about 266 million |
| heaviest pair sum | 523.7--540.2 million | about 531 million |
| sum of ten pair dimensions | 3.14--3.24 billion | about 3.17 billion |

The diagonal-ratio forecast spans 261.9--266.5 million over all eight light
pairs.  Across the more flexible finite-N fits the light-pair model spread is
about 255--274 million; use 274 million, rather than the typical/median range,
as the light-pair resource-admission upper value.

The deliberately pessimistic one-step stress case, in which the sector
fraction stops shrinking, gives a maximum pair near 665 million.  It is an
admission stress bound, not the central estimate.  Exact N=11 channel counts,
physical multiplets and the number of states needed to close `Delta<=5.5`
cannot be inferred from these combinatorial dimensions.

## Memory and storage consequences

The current worker uses the fermionic `Confs` and `Basis` types, not the
`SConfs`/`SBasis` variants.  `Confs` stores Int64 configurations and lookup
tables; each `Basis` stores Int64 group data and ComplexF64 basis coefficients.
With the exact diagonal count `C11=4,226,944,256`, the two-sector object floor
is

\[
56C_{11}+8[(2^{22}+1)+2^{22}]+8(s_{zz}+1)d_{pair},
\]

or about 285--289 GiB before eigensolver vectors, operators and temporaries.

The current DQCP worker sets `FuzzifiED.ElementType=Float64`.  At 72 retained
Float64 states, raw state matrices require approximately:

- 141--146 GiB for a typical pair;
- 281--290 GiB for a heavy pair;
- 1.65--1.70 TiB for all ten pairs.

The current NFS has about 1.98 TiB free.  The raw Float64 payload alone can fit
arithmetically, but leaves no safe allowance for Julia serialization overhead,
atomic-write copies, temporary files, other users or a durable reserve.  A
permanent all-sector N=11 cache is therefore operationally inadmissible under
the current capacity.  ComplexF64 or another future format would double these
raw figures and would not fit.  The present all-in-one worker also keeps both
sector bases and state matrices, oversolves 96 states with `ncv=160`,
materializes sparse `H`, `L2`, `C2`, and then a cross-sector `K` operator.  It
is rejected for N=11, including the nominally light pairs.  A larger memory
request alone is not an acceptable next step.

The four-flavour model uses 44 fermion modes at N=11 and still fits the current
Int64 bit representation.  The separate six-flavour N=11 66-mode limitation
does not apply here.

## Required dependency chain

### Gate 0: finish N=10 calibration

Wait for both N=10 v8 light and heavy pilots and the dependent merge/validation
chain to terminate.  Preserve terminal state, exit code, elapsed/CPU time,
sampled or terminal MaxRSS/MaxVMSize, requested resources, node identity,
stage timestamps, result hashes and independent validation.  The `.batch`
step RSS near 0.49 GiB is not meaningful for the numerical workload.  The
correct compute-step snapshots at 2026-09-05 23:08 +08 were about 86 GiB for
the light pair and 106 GiB for the heavy pair, but both jobs were still in
early basis construction; these are neither terminal peaks nor
admission-quality calibration evidence.  N=10 failure or OOM is evidence; it
must not cause an automatic larger retry.

### Gate 1: implement and validate a non-materializing N=11 census

Before any N=11 Hamiltonian run, implement two independent exact counters
(dynamic-programming/generating-function and character/Burnside trace).  They
must not instantiate `Confs`, `Basis`, `SConfs`, `SBasis`, `OpMat`, or an
eigensolver.  Both paths must reproduce the N=6--10 sector and pair dimensions
exactly.

The first N=11 cluster computation, after Gate 0 and separate approval, should
be this count-only census:

- one eligible non-reserved node, non-exclusive;
- 8 physical CPUs, SMT disabled;
- 32 GiB requested RAM, 2-hour short-partition limit;
- abort above 16 GiB RSS or on any counter disagreement.

Publish immutable, hash-bound CSV/JSON containing all 20 sector dimensions,
ten pair sums, integrality/sum checks, vector-byte tables for 50/72/96/160
vectors, structural operator-count estimates with BigInt intermediates, source
hashes, runtime and provenance.

Review is automatic if the exact largest pair is above 540.2 million.  Stop the
current architecture if it exceeds the 665-million stress bound.

### Gate 2: establish the N=11 pseudocritical coupling

No N=11 tuning is registered.  The current registry ends at N=10, and the KK
worker requires a same-N tuned Hamiltonian.  A fit to N=6--10 may supply only a
bracketing seed (roughly 0.97--0.98 for physical `V/U`), never a published N=11
coupling.

Compute only the vacuum/current/stress sectors required to solve

\[
f(v)=\frac{2(E_{\rm stress}-E_0)}{E_J-E_0}-3=0.
\]

Track states by exact quantum numbers and subspace overlap across `v`, not by
agreement with the desired stress value.  Start with about 12 states and
`ncv` near 40, increasing only when anchor closure requires it.  Use one sector
and one coupling point per process, warm starts where validated, and a genuine
sign-changing safeguarded bracket.

This phase is conditional on a matrix-free or comparably bounded operator
implementation that first reproduces N<=10.  Conditional high-memory envelope:

- `xeon8488c-1536-0`, exclusive;
- 96 physical CPUs, SMT disabled;
- 1,300,000 MB requested memory, seven-day limit;
- admission only when both bottom-up and N=10-telemetry models predict at most
  1,000,000 MB;
- watchdog stop near 1,100,000 MB, or at 6.5 days.

Accept the tuning only after a sign-changing bracket, continuous state branch,
tightened repeat calculation, `H/L2/C2` residuals no worse than `5e-7`, and
stable holdouts.  Register `v0=-V/U` in a new versioned table with sensitivity,
provenance and hashes.

### Gate 3: refit the N=11 generator

Refit the DQCP conformal generator at the accepted N=11 tuning.  Do not copy
lower-N coefficients.  Require affine density/pairing checks, Gram rank and
conditioning, vacuum leakage, current calibration, stress and held-out
diagnostics, plus immutable coefficient and summary hashes.

### Gate 4: staged pair-local pilots

Replace the all-in-one worker by separate processes:

```text
sector A cache -> validate/hash
sector B cache -> validate/hash
pair closure plan -> streamed K contraction
independent pair validation -> compact publication
authorized scratch cleanup -> next pair
```

Use chunked state matrices, release `H` before building `L2/C2`, preserve basis
fingerprints, stream state columns/rows, and form only the compact
`X_target^dagger K X_source` blocks.  Do not retain all `K X_source` images or
all-sector raw caches.  Preserve energies, symmetries, residuals, compact K
blocks, K-dagger-K spectra, signed/complex mixing coefficients, sensitivity
diagnostics, manifests and hashes.

Pilot order is the exact smallest pair from the census followed immediately by
the exact largest pair.  Use one pair pipeline at a time.  Admit a high-memory
pilot only under the Gate-2 memory envelope.  Stop if MaxRSS reaches about
1,100,000 MB, a stage exceeds twice its telemetry-calibrated time, a residual or
hash gate fails, or 72 retained states do not close `Delta<=5.5` without cutting
a degeneracy.  The implementation must explicitly compare states 72 and 73
inside the oversolved spectrum and reject a multiplet/near-degenerate block
that crosses the retained boundary.  Do not silently reduce the physical
window.

For pair scratch bytes

\[
B_{pair}=w(d_++d_-)n_{states},
\]

where `w` is the measured serialized element width (`8` bytes for the current
Float64 state matrix, `16` for a ComplexF64 format).  Require free NFS of at
least `2.2*B_pair + 0.4 TiB`, with the factor re-estimated from actual serialized
N<=10 payloads immediately before admission.  Never accumulate multiple pair
caches.  Scratch removal requires later explicit approval and only follows
independent validation and hashing of compact outputs.

### Gate 5: conditional production and fallback

Only if both light and heavy pilots pass may the remaining pairs run serially
in increasing predicted-memory order.  Merge/postprocessing starts only after
all ten independent pair validators pass.  Preserve the N=10 threshold,
50/72-window, closure, Hermiticity, non-negative K-dagger-K, norm,
orthogonality, adjoint and one-to-one coverage gates.

If targeted tuning, a one-sector cache, or the heavy-pair pilot fails admission,
memory, time or closure, stop the explicit-sparse path.  The fallback is a
validated matrix-free/distributed block-Krylov implementation with checkpointed
vectors, chunked out-of-core storage and streamed contractions.  It must pass
N=6/8 exact regression and N=9/10 comparison before returning to N=11.

## Decision

The recommended immediate work is to let N=10 v8 finish while implementing and
regression-testing the two independent non-materializing counters.  The first
N=11 run should be the count-only census, not a diagonalization.  No full N=11
batch or scientific high-memory pilot should be submitted until the census,
terminal N=10 telemetry, storage model and N=11 tuning plan have been reviewed.

## State delta

COMPLETED: structural N=11 scale estimate and no-submission execution design.

EVIDENCE: exact N=6--10 plans, FuzzifiED storage types, current worker lifetime,
N=10 memory studies, live read-only cluster inventory and NFS capacity.

NEW_CONCLUSIONS: typical pair about 266M, heavy pair about 531M, total about
3.17B; current all-in-one worker and an operationally unsafe permanent
all-sector cache are rejected.

UNRESOLVED: terminal N=10 v8 telemetry, exact N=11 census, tuned N=11 `V/U`,
matrix-free performance, state count required for finite-window closure.

NEXT_ACTION: implement/test the two counters locally while N=10 v8 completes;
then request explicit approval for the count-only census.

CONFIDENCE: high for exact Hilbert arithmetic and dependency ordering;
moderate-high for pair dimensions; low for wall time and peak memory until the
calibration gates complete.
