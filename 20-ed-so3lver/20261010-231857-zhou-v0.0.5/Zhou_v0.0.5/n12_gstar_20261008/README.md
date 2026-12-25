# N12 spectrum, KK and OPE at the accepted coupling

Submitted **Slurm Job3101** at 2026-10-08 19:50:21 (cluster clock). Submission acknowledgement: PENDING; no subsequent chat polling was performed, as requested. The submission receipt is `receipts/submitted.txt`. Runtime monitoring is automatic inside this job, with records under `/nfs/work/researcher/Zhou005_N12Gstar_20261008/telemetry/job-3101/`.

Compute at **g=1.0092383457693275**, the point accepted by Job3083's finite-N stress/current-gap criterion. The selected-g receipt SHA isf2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390. This is a new calculation; old-g eigenvectors, generator calibration and OPE normalization are not reused.

## Computation and scope

- Reuse only the exactly pinned, g-independent integer basis470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777 and half-sector basisa0188178a08bc9211036bdf11c88e4fde35723e9b340588ad36cbc38c82c6ab7. Original payload bytes and metadata remain unchanged, with explicit origin records in new runs.
- Compute the seven integer blocks(0,0),L=0–3 and(0,1),L=0–2. The initial minimum window is24 states; numerical validity is mandatory and terminal-cluster requests can extend by4/8. Target coverage can trigger an independent40-state calculation. If24-state production itself is incomplete, the source honestly becomes the complete40-state producer.
- Sources are the first10 states plus complete boundary clusters in four blocks. Full payload SHA and selected-view identity are separate; original producer metadata and actual_requested are preserved. Source counts are derived, not fixed to the old41.
- Recalculate KK calibration, L0/L1/L2 and current-sector projections, raw/projected OPE, then new half-sector L0/L1 and phi-phi-J with an independent T14 component crosscheck. The half blocks share one segment-operator construction. All four final raw OPE magnitudes use fresh new-g normalization.

The package retains the validated optimized CompOperator93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600, source tree673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1. The original segment builder and physical Hamiltonian/Casimir/generator formulas are unchanged. Ordinary Lanczos is used.

## Slurm and resource monitoring

Remote root: `/nfs/work/researcher/Zhou005_N12Gstar_20261008`.

The batch requests exclusive `xeon8488c-1536-0`,96 physical cores,1450GiB memory,7days, and `--acctg-freq=task=30`. Integer pairs run as two48-core socket-bound processes; their run metadata is identical and only disjoint, verified block outputs are joined. Serial analysis retains physical-core affinity. Construction and action thread policies are separate.

The entire pipeline is wrapped by the job-scoped monitor:

- Every5seconds: process-tree CPU and aggregate RSS, including both spectrum workers. Live cumulative CPU is a sampled lower bound; final `wait4` includes the top child and waited descendants.
- Every30seconds: asynchronous Slurm `sstat` snapshots, preserving raw output/errors. `AveCPU` is CPU time and is converted using NTasks; average use is divided by actual elapsed time and96 physical cores.
- Final records distinguish sampled aggregate RSS, maximum individual-process RSS from `wait4`, and Slurm `MaxRSS` under `jobacct_gather/cgroup`. Shared pages may be counted more than once in aggregate RSS; unavailable Slurm data are null, never zero.
- Aggregate RSS1350GiB protection, TERM/INT forwarding, and orphan cleanup preserve telemetry even on failure. The monitor runs only for the lifetime of this Slurm job. Cluster accounting storage is disabled, so snapshots and final statistics are saved as files rather than relying on later `sacct` availability.

Live/final files are under `telemetry/job-JOBID/`, including `latest.json`, process/Slurm samples and `finalsummary.json`. Scientific results are under `results/`; final physics summary and raw OPE CSV are produced only after all required gates pass.

## Verification

Actual new-g N4/N6 tests atg=.95 recomputed integer and half spectra and reproduced internally consistent new-g OPE; stale old-g states and normalization are rejected. Independent KK checks cover all selected windows (39 states forN4,40 forN6), not falsely relabelled eigensolver windows. Final-summary corruption tests and14 Linux monitor tests passed. The production batch repeats a complete Linux N6 smoke before starting N12.

Results remain finite-N, selected-window numerical evidence. Physical parity, repeated representation identity, exact CFT-primary certification and continuum extrapolation are not implied by numerical completion.
