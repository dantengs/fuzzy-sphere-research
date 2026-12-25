# Phase 1b N=6 `00p` BlockLanczos pilot diagnosis

Status: **failed diagnostic pilot**.  This document records a dirty-tree
development receipt; it is not an acceptance artifact and cannot validate
Phase 1b or any other O(5) sector.

## Evidence

- Independent review: `phase1b_independent_review.md`, SHA-256 `0E3E13F2C6B360763D5CB2E1F684A7B3A482DD1A23A301D50595AE01E9832429`, verdict **conditional/fail-closed**.
- Physical run directory: `results/phase1b/20260908T051930183Z`.
- Receipt SHA-256: `BB2232A98512B9491C1F37FF7D23DC9462197F19434F3FC565AF00FC1C2759C8`.
- Component SHA-256: `8AA40E0C7716EB47BEF7A20C39FA8FFC229E8C238C001C854E617016F4EE418E`.
- Independent review SHA-256: `0E3E13F2C6B360763D5CB2E1F684A7B3A482DD1A23A301D50595AE01E9832429`; verdict **conditional / fail-closed**.
- Independent review SHA-256: `0E3E13F2C6B360763D5CB2E1F684A7B3A482DD1A23A301D50595AE01E9832429`; verdict **conditional / fail-closed**.
- The receipt records the original workspace and the temporary ASCII effective
  launch path used solely to avoid the local CUDA compiler path limitation.
- Measured peak device use was 4254 MiB, below the 7.2 GiB gate.

## Gate outcome

- `p=3`, analytic initialization unexpectedly passed its direct CPU/GPU check;
  this is an **unexpected negative-control pass** and fails the pilot.
- `p=3`, CUDA-default-like initialization failed the complete labelled-projector
  gate at the repeated energy `0.5096889404480954`: expected rank 3, union
  rank 5, principal sine `0.9550004098110993`.
- `p=4`, analytic initialization passed only its direct CPU/GPU comparison, but
  fails the mandatory `p=4` versus `p=8` labelled-subspace sensitivity gate
  (energy-cluster rank mismatch).  It is **not accepted**.
- `p=4`, CUDA-default-like initialization failed the labelled-projector gate:
  expected rank 4, union rank 5, principal sine `0.9799387998452658`.
- `p=8` passed the direct CPU/GPU checks in both initialization modes, but is
  only a candidate.  Three independent-process repeats and a clean-HEAD receipt
  remain mandatory blockers.

For `p=8`, analytic/default-like respectively: GPU H residual was
`4.7023020589099836e-11` / `9.47958292696521e-12` (applied limit `1e-8`),
relative eigenvalue error `7.771561172376096e-16` / `6.106226635438361e-16`,
and maximum labelled-projector sine `3.650024149988857e-8` /
`3.332000937312528e-8`.  Returned/converged counts were `56/56` and `62/62`
for GPU, respectively.

## Boundary

No numerical threshold was relaxed.  The adapter has no cache reads/writes,
and no `p=8` result is promoted above `computed_unvalidated`.
