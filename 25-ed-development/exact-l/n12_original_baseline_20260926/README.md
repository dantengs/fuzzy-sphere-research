# Original Zhou N=12 capacity control

This probe uses the frozen N=11 production FuzzifiED package at
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl`.
The package source-tree SHA is
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`;
`seg_operator.jl` is `a02a4d51...` and `comp_operator.jl` is `192f119b...`.
The original package is used directly on the cluster; it is not copied into
this deployment.

The N=12 segment checkpoint from Job 3021 is read-only. Before the N=12
pair run, the separate cross-package witness must validate its payload SHA,
complete segment spaces, and the exact two-file source difference. The
baseline script pins the resulting `witness.toml` SHA. No N=12 basis build
or checkpoint rewrite is performed by this probe.

The pair follows the frozen runner's A schedule: build H segment rows,
build C2 segment rows while H rows are resident, construct CompSpace,
construct H composite operator, apply H to a deterministic vector, construct
C2 composite operator while H remains resident, and apply C2 to the same
vector. All four row/composite objects stay live through the second matvec.
The N=12 vector is generated once for both baseline and corrected runs, read
as raw Float64 bytes, and checked against one pinned SHA. Full Hψ and C2ψ
arrays are stored with hashes in the same atomic pair checkpoint directory,
so a later streaming comparison can use identical input and full output.
The code checks the exact `(sA,sB,L)=(1,1,2)` dimension `158405709` both
from `BuildCompSpace` and an independent channel sum. The provisional
`g=0.9753477137817606` is for resource modeling; it is not an N=12 g-star
claim. The run does no Hamiltonian eigensolve.

The Slurm job requests 64 physical cores, BLAS=1, `--mem=1450G` on
`example-node-1536-0`, with a 1350 GiB process/cgroup cap sampled every five
seconds. A cap trip exits 75 and gives a lower bound, not a successful fit.
The probe records each stage's wall time, RSS/HWM, summary sizes, separate
H/C2 matvec summaries, `/usr/bin/time -v`, process samples, and atomic
checkpoint SHA. Its output directory is independent of Job 3021. The node
does not have `/usr/bin/time` on every partition, so stage and process RSS
logs remain the primary telemetry where it is absent.

Deployment files are exactly the entries in `deployment.sha256`, staged at
`/nfs/work/researcher/ZhouN12OriginalBaseline_20260926/code`. Smoke runs use N=4
and N=6 under the same original production package on a normal node.
`submit_held.sh` queues the N=12 job with a Slurm user hold and an
`afterok:3021` dependency. It does not start until released. After Job 3021
finishes, the separate cross-package witness and shared input file must pass
review; only then write a two-line tab-separated
`/nfs/work/researcher/ZhouN12OriginalBaseline_20260926/reviewed_inputs.tsv` with
keys `witness_sha256` and `input_sha256`, and release the held job.
