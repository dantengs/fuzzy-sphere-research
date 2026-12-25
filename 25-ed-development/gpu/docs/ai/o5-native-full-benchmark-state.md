# Ordinary O(5) native exact-L full benchmark checkpoint

Updated: 2026-09-14 (Asia/Shanghai)

## Frozen comparison scope

- Hamiltonian: `density - 0.197 * gradient - 0.0985 * field` from
  `scripts/O5Phase1Common.jl`.
- Sector: `00p`, target `L=0`.
- Requested levels: eight, with a solver tail; FP64.
- Old path: full M-scheme `H + L2` CUDA penalty oracle.
- New path: paper-style native exact-L six-tower basis and complete physical
  Hamiltonian. Component-only results are not admissible.
- Timing phases: build, H2D, solve, D2H, physical post-validation, total
  compute, and cold-process wall time.
- GPU memory: CUDA process-local pool used/reserved high-water marks are the
  primary algorithm-allocation evidence. Windows/WDDM device-wide increment
  is retained separately because NVML does not expose per-process memory on
  this host.

## Gate A evidence

- Independent N=4 old-M oracle: `scripts/OldMSchemeExactLOracle.jl`.
- Test: `test/old_mscheme_exact_l_oracle_runtests.jl`, 34/34 passed locally.
- N=4 `00p,L=0`: old dimension 78, exact-L dimension 20.
- Complete source channel contract derived from exact FuzzifiED Terms:
  density has six one-body and all 15 distinct-flavour `T dot T` channels;
  gradient has six one-body, five `(a,6)` `T dot T` channels, and only
  `66 <-> 12`, `66 <-> 34`, `66 <-> 55` transfers.
- Transfer rank is `K=N-2`. JW signs are `(-1)^n1`, `(-1)^n3`, and `+1`,
  respectively. Reverse blocks are installed as forward adjoints.
- Coefficients must be projected from the actual normal-ordered source Terms
  at each N with infinity-norm residual below `1e-10`.

## Native dimensions

| N | old full M-scheme dimension | native `00p,L=0` dimension | reduction |
|---:|---:|---:|---:|
| 6 | 4,450 | 284 | 15.669x |
| 7 | 39,751 | 1,456 | 27.302x |
| 8 | 411,905 | 10,442 | 39.447x |
| 9 | about 4.29 million (Ry+ estimate from 8,579,544 raw M=0 configurations) | 75,622 | about 56.7x |

## Fresh old-path measurements with process-pool telemetry

Artifacts live under `results/end-to-end-comparison/20260914-full-o5/`.

| N | dim | penalty nnz | build s | H2D s | solve s | D2H s | post s | compute s | cold wall s | pool used high MiB | pool reserved high MiB | WDDM increment MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 4,450 | 206,820 | 1.073 | 0.162 | 15.403 | 0.099 | 1.375 | 18.203 | 31.603 | 37.794 | 96 | 148 |
| 7 | 39,751 | 3,009,993 | 3.863 | 0.147 | 22.904 | 0.148 | 1.658 | 28.830 | 41.535 | 794.789 | 928 | 1,088 |
| 8 | 411,905 | 46,944,553 | 44.413 | 0.386 | 47.297 | 0.161 | 4.128 | 96.963 | 109.593 | 5,628.118 | 5,728 | 5,888 |

All eight published states passed full-space H and L2 residual gates. The
cutoff intersects an energy cluster, so the oversolve tail is retained in the
raw summaries and conclusions must compare complete available clusters.

## Pure-CPU comparison added

The formal one-thread CPU batch `20260914T040502273Z-full` compares the old
M-scheme and paper-native exact-L routes at N=6, 7, and 8 with two fresh
processes per method and size.  Its median in-process totals are
12.096/15.050 s, 21.661/15.377 s, and 291.618/27.095 s (old/new), giving
0.80x, 1.41x, and 10.76x old-over-new speedups.  The eigensolve-only speedups
are 1.20x, 3.83x, and 83.96x.

Absolute peak RSS is 0.565/0.602 GiB, 0.771/0.690 GiB, and 4.342/1.614 GiB;
incremental peak RSS is 0.108/0.147 GiB, 0.318/0.236 GiB, and 3.891/1.157 GiB.
Consequently N=8 gives approximate 2.69x absolute and 3.36x incremental RSS
reductions.  RSS was sampled every 50 ms; worker `Sys.maxrss()` independently
confirms about 2.67x at N=8.

The first eight ordered energies agree at `3.66e-15`, `4.27e-15`, and
`7.22e-15`.  Independent review is a conditional pass because degeneracies
cross the eight-state boundary and, at N=8, the sixteen-state solve boundary.
This supports the spectrum values and performance comparison, but not a claim
that either truncated vector set is a complete invariant subspace.

For native exact-L, CPU eigensolve medians (2.487, 2.507, 2.763 s) are
2.44x, 2.54x, and 2.68x faster than the CUDA eigensolve medians (6.060, 6.370,
7.416 s).  Cross-run GPU in-process totals are nevertheless 1.59x, 1.46x, and
1.31x shorter.  Because the CPU run used Julia 1.11.7 with
`--compiled-modules=no` and the CUDA batch used the Julia 1.10.12 project
environment and a different build harness, only the solver-phase comparison
isolates CPU versus GPU behavior; the total-time difference must not be called
a GPU eigensolver speedup.

The follow-up CPU-build profiler identifies the discrepancy.  The broad CPU
build timer includes a nearly N-independent 8.230/7.935/8.544 s outside the
internal basis/coefficient/operator timers, accounting for
89.4%/89.6%/77.3% of the N=6/7/8 CPU/GPU build gap.  A same-CPU Julia
1.10-versus-1.11 control reproduces this cost in both runtimes; Julia 1.11
adds only 0.65--1.05 s on the first build, and warmed N=7/8 build differs by
less than 0.3%.  The dominant cause is cold JIT plus mismatched timer
boundaries, not Julia 1.11 CPU arithmetic or eigensolve speed.

On Julia 1.11 the second same-process build takes 0.126/0.868/10.554 s at
N=6/7/8.  Replacing only the broad CPU build with its internal physical time
gives derived boundary-aligned totals 6.820/7.442/18.552 s, faster than the
GPU totals by 1.39x/1.42x/1.12x.  A persistent prepared session is therefore
the required next comparison protocol; at N=8 the remaining real bottleneck
is CPU-side sparse operator assembly.

## Julia 1.11.7 GPU migration gate

Branch `codex/exact-l-julia111-gpu-benchmark` now has full Julia 1.11.7 N=6,
7, and 8 results.  A narrow Windows compilecache transport workaround,
dependency-ordered bootstrap, and isolated pinned environment remove the
former `pipe_open EBADF` failure.  The Hamiltonian, GPU code, CUDA.jl 5.11.3,
KrylovKit 0.10.4, FuzzifiED 1.3.0, and CUDA runtime 12.9 remain fixed.

Two fresh processes per `(N, Julia)` pair give Julia 1.10/1.11 median total
compute times of 13.664/19.048, 14.954/20.920, and 26.732/33.206 seconds.
Thus Julia 1.10 remains preferable for one-shot processes.  A paired N=8
same-process profile gives second-pass eigensolve times 2.670/2.288 seconds
and total times 14.000/13.457 seconds, so Julia 1.11 is faster after warmup.
The first-call eigensolve overhead is 5.552 seconds larger in Julia 1.11 and
accounts for essentially all of its cold slowdown.

N=8 active CUDA-pool memory falls from 90.19 to 80.22 MiB and reserved memory
from 160 to 128 MiB under Julia 1.11.  All formal and warm-profile runs pass;
the maximum cross-runtime energy error is `1.55e-15`, maximum matvec error
`3.55e-16`, and maximum residual `8.72e-9`.

## Local machine

- GPU: NVIDIA GeForce RTX 4070, 12,282 MiB, driver 616.92.
- CPU: AMD Ryzen 9 9950X, 16 cores / 32 logical processors.
- RAM: 61.613 GiB physical.

## Completed hard gates

1. Native CPU density/gradient/field/full-H operator: complete; 184/184.
2. N=4 term/full oracle equivalence and independent review: PASS.
3. Recursive 9j sparse assembly: complete; 51/51 and N=6 entrywise oracle
   agreement at `5.7e-15` or better.
4. Native GPU solve and fresh N=6,7,8 controlled runs: complete; 16/16 GPU
   tests and two valid new-method runs per N.
5. Independent Gate-D end-to-end review: PASS; no physical disagreement.
6. N=9 local CPU/GPU decision and computation: complete locally.  CPU peak
   was 26.67 GiB, GPU pool peak was 1.216 GiB, so no cluster split was needed.
7. Independent pure-CPU old/new batch: conditional pass; 12/12 child
   processes complete and incorporated into the final report and summary.
8. Julia 1.11.7 GPU runtime migration: PASS for N=6/7/8.  Retain Julia
   1.10.12 for one-shot jobs; use a persistent Julia 1.11 worker when its
   warmed throughput and lower N=8 CUDA-pool use are valuable.
9. CPU 1.11 versus GPU 1.10 phase attribution: complete; the apparent GPU
   total advantage is dominated by cold-JIT/timer-boundary mismatch.

Final report: `docs/ai/o5-exact-l-full-benchmark-final.md`.
