# zhou_v0.0.4: N10 LockedLanczos coupling and CPU test

Submitted **Job3068**, `Zhou004_N10LockedTune`, at **2026-10-03 10:48:31 Asia/Shanghai**. It requests the exclusive EPYC9755-0 node and has no predecessor dependency. Submission receipt: `receipts/submitted.txt`.

Initial check confirmed **RUNNING** on `example-node-384-0`, with the predecessor release gate passed and Linux N6 startup validation in progress. Independent pre-submission review passed745 checks including60 measured small-N thread samples. See `REVIEW.md` and `receipts/initial_status.txt`.

This branch starts from `Zhou_v0.0.3-freeze` (`541543104f00677adcaebbd1adfd61806df92130`). It adds an independent N10 coupling controller and measured thread selection on an exclusive EPYC9755 node. Existing N12 Jobs3064 and3067 are unchanged.

## Physics

Use the frozen Hamiltonian `H(g)=Hden-g*Hpair`, saved N10 segment basis, and global Casimir with the corrected even-N phase. The signed tuning function is

`F(g)=2*(ET(g)-E0(g))/(EJ(g)-E0(g))-3`.

The candidates are the lowest C2=0 state in (0,0,L0), C2=3 state in (0,1,L1), and C2=0 state in (0,0,L2). At the historical g=0.9437, their energies give F=-2.34966115897e-6, already within the F tolerance. First test a narrow nearby bracket, expanding in both directions within [0.85,1.08] only if necessary. At most16 distinct couplings.

Success requires |F|<=1e-5 AND a sign-changing bracket width<=1e-4, absolute original-H residuals and orthogonality<=1e-7, resolved lower/selected C2 states (absolute Casimir residual<=1e-6), and closed low-energy windows. Same-g ordinary Lanczos must agree at initial and final points. Each selected anchor must have overlap>=0.95 with the closest distinct evaluated coupling. Reuse geometry, not a symmetry-pure initial vector: every solve starts from a reproducible full-block random vector.

The result is a finite-N current/stress-gap matching test, not proof of a critical CFT or of primary status. Budget, identity and numerical failures preserve evidence rather than returning an accepted coupling.

## CPU changes and their limits

The frozen segment builder loops over operator/sector pairs sequentially; native OpMat action and BLAS contraction parallelize different portions. A single thread count for the entire process cannot optimize both. Krylov iterations also perform reductions, orthogonalization, allocations and restarts in addition to H-vector products.

Historical Job2855 on EPYC9755 measured the largest N10 block:64 matvec workers took183.45ms per Hx, versus201.05ms at256. Thus higher utilization alone is not a performance target. Job3065 established repaired LockedLanczos correctness for N6/N10, but its N10 k32/k64 solves were about1.33/1.52 times the ordinary solver walltime.

This version adds:

- Separate native-worker and BLAS-thread sweeps on actual N10 segment bases, with warm forward/reverse measurements and full numerical comparisons. These are representative, bounded-width construction probes, not measurements of every complete builder operation.
- Full H/C2-vector sweeps for each actual tuning block; choose the fewest workers within5% of the fastest measured setting. Retain BLAS1 inside the frozen composite action.
- Reuse g-independent geometry over the coupling scan.
- Stage walltime, process CPU time, busy cores, allocations/GC and H-callback timing/call counts, so matrix action and solver overhead can be distinguished.
- A full-node physical affinity check and both process CPU totals and peak-RSS telemetry. Whole-node utilization is divided by256 physical cores, not512 SMT logical CPUs. Kernel speedups are not advertised as whole-run speedups.

## Deployment

Remote root: `/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003`.

Node: `example-node-384-0`, exclusive,256 physical cores,350GiB requested memory,330GiB RSS guard,24-hour walltime cap. The batch validates the completed N6/N10 repaired-solver comparison receipts, repeats the actual N6 controller test on Linux, then benchmarks and performs the N10 scan. No dependency on N12 is introduced and no automatic monitoring is scheduled.

The saved basis is a protected hardlink snapshot with SHA `9b7b4b991619f800011743b60053e22bac11deea28df424e0c5bf875dba10728`. Historical anchors and run SHA are in `code/n10_anchors.toml`. FuzzifiED retains source-tree SHA `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`. The isolated repaired LockedLanczos SHA is `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`; its source and prior review are preserved under `solver/`.

Validation before submission: the final frozen-code N6 smoke passed nine anchor evaluations. Maximum H residual4.30e-10, Casimir residual6.89e-13, orthogonality error1.20e-13, ordinary/repaired energy disagreement4.09e-14, and minimum distinct-g overlap0.999999974. All callback counts matched solver accounting. Root-control regression and16 performance telemetry contract assertions passed. Remote source checks, Julia loading/parsing, shell validation and predecessor release gate passed. See `receipts/smoke_n6_final_summary.json`, `receipts/tuning_root_test.log`, `receipts/perf_unit.log` and `receipts/remote_preflight.txt`.

Submission receipts are recorded under `receipts/`; the final remote candidate is `results/scan/selected_g.toml`. A submitted job is not yet a completed tuning result.
