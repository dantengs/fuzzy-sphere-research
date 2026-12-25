# Original Zhou SO(5) DQCP N=10, Job 2833

The source was the pinned FuzzifiED 2.0.1 archive (SHA-256
`f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`).
The example changed only `nm = 7` to `nm = 10` and the pairing coefficient
`-0.9` to the paper's `-0.9437`, with `U = 1`. The 1.5 TB Xeon node was
exclusive and the process affinity selected 96 distinct physical cores,
48 per socket. Julia used 96 threads and BLAS used 16.

The stderr receipt contains 1 completed `BuildSegSpaces` call, 18
`BuildCompSpace` calls, 36 completed composite operator builds, and 18
finished Lanczos solves. The largest composite block had dimension
1,934,848 with 692 angular coupling channels and 21 sectors. GNU time
recorded 36:17.67 wall time and 17,631,900 KiB maximum process RSS
(16.815 GiB). This is a complete solver workload measurement, not a
successful spectrum export.

After all 18 blocks, the unchanged example's final
`filter(st -> st[2] ≈ 2 && st[3] ≈ 0, result)[1][1]` raised a BoundsError
because the filter returned no row. The script kept its raw eigenvalues and
global-Casimir expectations only in process memory and printed no final
spectrum. The receipt cannot tell whether the target was outside the
requested 10-state window, the Casimir expectation missed the threshold,
or another classification issue occurred. Do not attribute the failure to
Lanczos or to a missing physical state without a block-level record.

Receipts: `results/slurm-2833.out`, `results/slurm-2833.err`,
`results/time-2833.txt`. A rerun must first write each block's raw
energies, Casimir values and residuals atomically and support skipping
completed blocks. It must leave the raw result intact even if the final
normalization target is not identified.
