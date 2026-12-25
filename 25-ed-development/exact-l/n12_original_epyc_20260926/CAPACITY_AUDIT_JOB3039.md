# Original Zhou N=12 EPYC capacity result — Job 3039

**Result:** The original, co-resident H/C2 max-pair construction did not fit the reviewed safe EPYC policy. Job 3039 stopped during `pair_segment_H`, before that row build finished. It never built the C2 row or either composite operator, performed a matvec, or wrote `max_pair_resource.ckpt`. There was no rerun.

| Item | Verified result |
| --- | --- |
| Node/job | `example-node-384-4`, Slurm 3039, exclusive, 64 physical CPUs, BLAS=1 |
| Scheduler result | `OUT_OF_MEMORY`, `ExitCode=0:125`, Slurm runtime `00:11:47` |
| Resource limits | Slurm hard `--mem=350G`; 0.25 s monitor guard 340 GiB; node RealMemory 376000 MiB = 367.19 GiB |
| Last guard sample | `terminate_at_cap`, VmRSS/VmHWM 357,243,240 KiB = 340.69 GiB |
| GNU time peak | MaxRSS 365,942,948 KiB = 348.99 GiB; monitor command exited 75 after 4:24.12 |
| Slurm memory event | `Detected 1 oom_kill event in StepId=3039.batch` after the monitor sent SIGTERM |
| Slurm MaxRSS | Unavailable after completion: accounting storage disabled and `sstat` no longer exposes the step. GNU time and the full 0.25 s monitor log are preserved. |

The fast monitor observed a rise from 346,708,120 KiB to 357,243,240 KiB in 1.75 seconds and requested termination at the reviewed 340 GiB guard. GNU time recorded a higher transient peak, 348.99 GiB, below the 350 GiB Slurm hard allocation. The scheduler also recorded one cgroup OOM kill. These receipts establish that this original implementation **cannot complete the N=12 max pair under the safe 340 GiB guard / 350 GiB hard allocation**. They do not establish its eventual peak on a larger machine, or that the full EPYC node's 367.19 GiB could never suffice under a different policy.

## Scope and source identity

- The target pair was `(sA,sB,L)=(1,1,2)`, expected dimension 158,405,709, with provisional resource-model coupling `g=0.9753477137817606`. The job never reached `BuildCompSpace`, so it did not directly measure the pair dimension.
- The runner preserved the frozen A schedule: H row, C2 row with H resident, H composite and matvec, then C2 composite and matvec with H resident. No eigensolve was requested.
- Frozen production package: `/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl`; `.jl` tree SHA `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`; original `seg_operator.jl` SHA `a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`; production `comp_operator.jl` SHA `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.
- Deployment manifest SHA `96b2c9e5e798058e4d8e2fb8da0d887e23aae1d45ba4513b613f9e924930060e`; pair runner SHA `513c39c12926f396b8da5c813ed95a7c8cc223f0f5ee4514ff562232b291122d`; pair sbatch SHA `7169728296e2a9bdc19d904a6a2d1efd151bf693cc3c42369b464dd211f38704`; fast monitor SHA `85723dc77b134980d684baf598fedd4932c1479715fe878e8a676709c22a8211`.
- Independently built original segment checkpoint from Job 3033: payload 49,340,348,110 bytes, SHA `ed245f1c01a174397aaaddfb1e1b321656d8f18a240ff708f957aa4cdcb44df8`. Job 3034 deserialized and validated it, including all 25 sectors and group dimensions `[32482,54839,28257]`; the checkpoint and SHA sidecar remained intact after Job 3039.
- Shared deterministic input vector SHA `b8eab59b277ef9939e94d6eb3c274a5e959ebd9ef10e9a4e3d0d5cfbd40f962a` (1,267,245,672 bytes, norm 1). The job failed before reading it for a matvec.
- The two-line reviewed segment/input receipt SHA was `0f77f008578f291cdf3f6b7a923b948b76eeea6f8a2880098352da219efd88a3`.

## Stage and artifact checks

`same_package_segment_load` completed in 109.994 s and its basis SHA matched the independent Job 3033 checkpoint. `pair_segment_H` began at VmRSS 49,827,648 KiB; no corresponding `done` event exists. Slurm's `OUT_OF_MEMORY` state and the absence of `checkpoints/n12_pair/max_pair_resource.ckpt` were checked after completion. The preserved segment checkpoint SHA was recomputed after the failure.

Receipts in `receipts/job3039`（原路径 `receipts/job3039`） are the original Slurm stdout/stderr, stage log, full monitor samples, GNU time output, and the Job 3034 validation result. `receipts.sha256` pins their copied bytes. The remote source of truth remains under `/nfs/work/researcher/ZhouN12OriginalEPYC_20260926/`; no remote checkpoint or job output was cleaned up.
