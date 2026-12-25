# Independent original Zhou N=12 EPYC capacity probe

This deployment runs on `example-node-384-4` while Xeon Job 3021 remains
independent. It loads the frozen N=11 production FuzzifiED package directly
from `/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl`.
The package `.jl` tree SHA is `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`;
original `seg_operator.jl` and production `comp_operator.jl` SHAs are
`a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`
and `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.

`n12_original_segments.jl` builds the complete N=12 segment basis in a
fresh Julia process, writes one atomic segment checkpoint with payload SHA,
and stops. `n12_original_pair.jl` later loads only that same-package
checkpoint in a second fresh process. It uses the frozen runner A schedule:
H and C2 segment rows coexist, then H and C2 composite operators coexist,
with both applied to one pinned deterministic vector. Exact max pair is
`(sA,sB,L)=(1,1,2)`, D=`158405709`, provisional resource-only
`g=0.9753477137817606`. There is no Hamiltonian eigensolve.

The completed segment job requested the full EPYC node (`--exclusive
--mem=0`), 64 physical CPUs, BLAS=1. Its five-second 320 GiB monitor missed
a short 342.15 GiB RSS peak. The node reports RealMemory=376000 MiB
(367.19 GiB). The prepared pair job therefore uses a 350 GiB hard Slurm
cgroup allocation and a 340 GiB guard sampled every 0.25 seconds; this
leaves 17.19 GiB node headroom at the hard limit and 27.19 GiB at the
software guard. A guard trip establishes only that the pair exceeds the
guarded capacity. The pair job is prepared but must wait for the segment
checkpoint SHA review and the shared input-vector SHA receipt.

`validate_original_segments.sbatch` separately deserializes and checks the
complete Job 3033 checkpoint on EPYC-4 under a 220 GiB hard cgroup, without
modifying it or rebuilding any segment basis.

`smoke_original_two_process.sbatch` runs N=4 and N=6 on normal nodes,
testing the exact two-process same-package load path. All staged files are
listed in `deployment.sha256` at
`/nfs/work/researcher/ZhouN12OriginalEPYC_20260926/code`.
`smoke_fast_monitor.sbatch` repeats the N=4/N=6 pair using the validated
small-N segment checkpoints and the 0.25-second monitor used by the prepared
EPYC pair job.
