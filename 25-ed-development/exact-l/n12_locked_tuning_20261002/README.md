# N12 repaired-LockedLanczos coupling pilot — 2026-10-02

Submitted Job **3067**, `N12LockedGTune`, at 2026-10-02 21:36:17 Asia/Shanghai. Initial state PENDING, waiting for predecessor validation and the large node. The `sbatch --test-only` diagnostic mentioned3066; that was a validation probe, not a submitted compute job. The real submission receipt is3067.

The user explicitly authorized this separate coupling optimization after the fixed-g KK/OPE work was already submitted. Job3064 remains unchanged.

## Scope and acceptance

Find a bounded finite-N root of `F(g)=2*(ET-E0)/(EJ-E0)-3`. The role candidates are the lowest C2=0 in (0,0,L0), C2=3 in (0,1,L1), and C2=0 in (0,0,L2). This condition does not certify a critical CFT, a global ground state over every sector, or primary status.

Start from g=0.9753477137817606, where Job3059 gives F=+0.00750197156877. Try right endpoint1.05, then1.12 if needed. At most12 distinct couplings. Success requires BOTH |F|<=1e-5 AND sign-changing bracket width<=1e-4, a candidate inside that bracket, ordinary-Lanczos agreement at initial/final points, and every anchor's overlap>=0.95 at the closest distinct evaluated coupling. Unbracketed, unresolved-identity or exhausted-budget cases are failures with preserved results, never reported as tuned.

All returned Ritz vectors receive original unshifted H residual and orthogonality checks<=1e-7. The selected and lower states must have resolved Casimir identity (absolute C2 residual<=1e-6). The returned low-energy window must close away from a spectral boundary. Use a deterministic random full-block starting vector, with k8→12→24 if role/window coverage requires expansion. No symmetry-pure warm start.

## Source isolation and resources

- Remote root: `/nfs/work/researcher/ZhouN12LockedTuning_20261002`.
- Protected source basis/run are hardlinks from the completed Job3059 snapshot; no source writes.
- Frozen FuzzifiED source tree SHA `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`.
- Independent repaired KrylovKit copy; LockedLanczos SHA `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`.
- Reviewed controller SHA `ae05d93840fb0a914da60577d1b99fa6bb4cbb57e5e402d8595924371198cef7`.
- Xeon1.5TB node,96 physical cores,1450GiB allocation,1350GiB process RSS guard,5-day maximum walltime.
- Build g-independent segment/composite geometry once; update `H=Hden-g*Hpair` coefficients per point. Builder BLAS64 is the Job3063 measurement choice; solver action BLAS1 retains frozen parallel matvec behavior. Whole-run speedup is not yet measured.
- Dependency: `afterok:3065,afterany:3064`. N6/N10 solver comparison must succeed; wait for existing fixed-g work to leave the shared large node. Release gate also reads all16 PASS case receipts and matching repair SHA.
- Batch first repeats the actual N6 controller smoke in Linux, then starts N12. Stage monitor records CPU totals and maximum RSS. No recurring monitoring is scheduled.

## Validation before submission

Local N4 and N6 controller smoke passed, including same-g ordinary/repaired comparisons and distinct-g continuity. N6 initial energies: E0=7.198807809887242, EJ=11.270732946706095, ET=13.234334675487235. Minimum distinct-g anchor overlap0.9999999737. These are small-system functional tests, not evidence of N12 optimization or performance.

Remote manifest/package loading, source SHA checks, Julia parsing, shell syntax and Python compilation passed. Scientific and memory review is in `REVIEW.md`; N12 memory remains an estimate until measured.

Submission receipt and Slurm job ID are saved under `receipts/`. Accepted coupling, if reached, is written remotely to `results/scan/selected_g.toml`; immutable point vector checkpoints and provenance are in `results/scan/points/`.
