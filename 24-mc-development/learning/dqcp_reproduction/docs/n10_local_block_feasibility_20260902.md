# N=10 local block-method feasibility estimate (2026-09-02)

## Verdict

- **Full N=10 zero-weight spectrum (20 exact discrete-symmetry sectors, 50 states per sector): not safely feasible on the current 61.6-GiB machine with the existing `OpMat` + ARPACK implementation.**
- **A reduced, targeted N=10 spectrum may be experimentally possible only after solver changes** (8--12 states, smaller Krylov space, release `H` before constructing `L^2` and `C_2`, and preferably matrix-free/out-of-core matvec). This would not reproduce the full 500-state calculation.
- **N=10 OPE blocks are not locally feasible** with the current method; they require a large-memory node.

## Evidence

| calculation | largest/observed basis dimension | memory evidence | local assessment |
|---|---:|---:|---|
| N=9 spectrum, sector 1 | 942,277 | 5.419 GiB measured locally | feasible |
| N=10 spectrum, largest observed sector | 10,984,404 | paper reports 96.7 GB for the maximal sector | exceeds 61.6 GiB |
| N=10 OPE, block sector 4 | 36,326,666 | production job requested 260 GiB | infeasible |

The N=10/N=9 spectrum dimension ratio is 11.657. Scaling the measured N=9
peak linearly gives 63.2 GiB; allowing for the increased interaction count gives
about 78.0 GiB. Both exceed the safe local envelope, and the direct published
measurement (96.7 GB, 7075 s on 40 Xeon cores) is stronger evidence.

At `ncv=110`, the N=10 maximal sector's Krylov vectors alone occupy about
9.00 GiB. Reducing to `ncv=34` saves only 6.22 GiB, so merely asking for fewer
eigenstates is insufficient. The current worker also retains `H` while building
`L^2` and `C_2`; constructing and releasing these matrices sequentially could
reduce the peak materially, but a conservative estimate remains roughly
65--85 GiB, still unsafe once the OS and Julia overhead are included.

The existing 20-sector calculation is already an exact block decomposition by
the implemented commuting quantum numbers. Further exact subdivision is not
available without introducing new symmetry-adapted bases. Matrix-free or
disk-backed Krylov is therefore a solver rewrite rather than a command-line
change.

## Time and storage

- The published largest-sector time is 7075 s (1.97 h) on 40 cores. On the
  current 16-thread configuration, a largest sector is roughly a 3--6 h job if
  it fits; all 20 sectors are of order 2--4 days of uninterrupted compute.
- The local disk has about 166 GiB free. That is enough for selected checkpoints,
  but not comfortable for a full disk-backed replacement of a ~100-GB in-memory
  workflow plus all sector outputs.
- Do not overlap an N=10 trial with the currently running N=9 sequence.

## Recommended route

1. For the full paper-level N=10 spectrum, use at least **128 GiB RAM** (preferably
   192 GiB or more). The conservative production allocation was 400 GiB.
2. Resume the existing remote N=10 spectrum calculation: sectors 1--12 already
   completed, so only sectors 13--20 remain.
3. If remote access is unavailable and only the principal low operators are
   needed, first patch the worker for sequential operator release, then run one
   N=10 sector with 8--12 states and a hard 48-GiB abort limit as a feasibility
   probe. Treat this as a reduced calculation, not the full result.
4. For N=10 OPE, use a **256-GiB minimum**, with 384 GiB preferred for margin.

