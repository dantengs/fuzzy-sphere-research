# Full N=22 Ising run on Zhou_v0.0.2

The selected code is branch `Zhou_v0.0.2` at `de51343465c9ed839ee9869bbef749db95b07ac7`.
It uses the pinned upstream FuzzifiED 2.0.1 source with only the validated
`patches/comp_operator_channel_owned.patch` applied. The resulting
`src/so3lver/core/comp_operator.jl` SHA-256 is
`3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16`.
The separate `idel_stack` patch is not combined into this run.

The Hamiltonian and symmetry setup are unchanged from the previous full
N=22 run: `N=22`, `V0=4.75`, `V1=1`, `h=3.16`, `L=0`, Ising-even,
particle-hole-even, with 10 requested states, `tol=1e-9`, and `ncv=20`.
The Ising driver SHA-256 is
`314bed762a668414918d426e77aedab51a2640cf0553c2690242be777ab7e6fb`.

The batch job requests the complete `example-node-384-3` node with
`--exclusive --mem=0`, 256 Julia threads, and one permitted hardware thread
per physical core. The launcher verifies and enforces 256 distinct
`(socket,core)` pairs. BLAS uses 16 threads outside the composite matvec;
the upstream matvec temporarily uses one BLAS thread.

The deployment root is `/nfs/work/researcher/Zhou_v0.0.2_n22_20260923`.
The result TOML, Slurm logs, and GNU time receipt are written in its
`results/` directory. No N=22 result is claimed before the job completes.

Slurm accepted the run as **job 2815** on `example-node-384-3`.
`AllocTRES=cpu=512,mem=376000M,node=1` confirms the complete node allocation;
the launcher reported 256 selected physical cores, 128 on each socket, from
the 512 hardware threads. The copied optimized `comp_operator.jl` and Ising
driver matched the expected SHA-256 values before Julia started. At the
initial check the job was running in `model_setup` with an empty error log.

Job 2815 was subsequently OOM-killed in `segment_space`, before Hamiltonian
assembly and eigensolve. `model_setup` took 368.358 s. GNU time recorded
383,839,764 KiB (366.058 GiB) maximum process RSS before the full-node
376000M cgroup killed the process at about 10:11 wall time. The channel-owned
matvec patch had not yet been exercised. Raw failure records are
`results/n22_v002_oom_2815.toml`, `results/n22-v002-rss-2815.txt`, and
`results/n22-v002-2815.stderr.log`.

Job 2826 is the same physical calculation on the same fully allocated EPYC
node. It retains 256 Julia threads and 256 distinct physical-core affinity,
but caps FuzzifiED construction at 64 workers and switches to 256 workers
only for the eigensolve matvec. It also requests a full GC after Hamiltonian
and projector assembly. The validated small-N run returned the known N=6
ground energy. The stage-capped driver is
`scripts/run_ising_n22_v002_stagecap.jl`, and its result path is
`/nfs/work/researcher/Zhou_v0.0.2_n22_20260923/results/n22_v002_stagecap.toml`.
At the first check Job 2826 was running in `model_setup`; no N=22 energy had
been produced.

At 29:31 elapsed, Job 2826 remained RUNNING with an empty error log. It
completed `model_setup` in 361.776 s and `segment_space` in 411.832 s, the
latter with 145.779 GiB process high-water RSS. The composite dimension is
20,671,144. Hamiltonian assembly was in progress; Slurm's sampled maximum
RSS was about 190.3 GiB. No eigenvalues had been produced at this checkpoint.

On the user's request, the agent monitored Job 2826 for a continuous
620-second window, starting when Slurm elapsed time was 6:49 and ending at
17:08. The job stayed RUNNING with an empty stderr and increasing CPU time.
During the window `segment_space` completed in 411.832 s, with a 145.779 GiB
process high-water mark and the expected 20,671,144-dimensional composite
space. Hamiltonian assembly was in progress at the end of the window;
Slurm's sampled `MaxRSS` was 170,327,760 KiB (about 162.4 GiB). This verifies
the earlier 256-worker build-stage OOM did not recur. The window does not
certify later projector or eigensolver memory use or a completed spectrum.
