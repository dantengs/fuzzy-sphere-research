# Why N=22 model setup slows down at 256 Julia threads

Diagnostic Slurm job 2831 ran two isolated Julia processes sequentially on
`example-node-384-4`. Both used the same pinned FuzzifiED 2.0.1 source with the
v0.0.2 channel-owned matvec patch, `N=22`, `h=3.16`, 16 BLAS threads, and
`FuzzifiED.NumThreads=64`. Only the Julia thread count differed: 64 versus
256. The raw step-by-step log is `results/model_profile_2831.log`.

| Model-construction step | 64 Julia threads | 256 Julia threads |
|---|---:|---:|
| `CoupleDecomps` density | 3.835 s | 124.534 s |
| `CoupleDecomps` pair A | 1.833 s | 125.376 s |
| `CoupleDecomps` pair B | 2.002 s | 124.949 s |
| Sum of these three | 7.670 s | 374.859 s |

Other measured model-setup operations were small. This explains essentially
all of the six-minute setup stage in jobs 2815 and 2826. The source path is
`CoupleDecomps` -> `StoreComps` -> `SimplifyTerms`; `StoreComps` computes
components in a loop, and `SimplifyTerms` unconditionally uses
`Threads.@threads` with 64 sharded dictionaries and locks. The 256-thread
process repeatedly schedules many threads over small per-component term
lists. This is a Julia-thread path, so capping `FuzzifiED.NumThreads` for the
numerical backend does not cap it. The ~367-second difference in the three
`CoupleDecomps` calls is measured; task/lock scheduling as the dominant cause
is inferred from the source and the low GC times, not isolated by a runtime
thread profiler.

A minimal future fix would use a serial loop inside `SimplifyTerms` for small
term lists and preserve the existing threaded path for genuinely large lists.
The cutoff should be selected by a small isolated benchmark and checked for
numerical equality. No production source code was changed for this diagnosis.
