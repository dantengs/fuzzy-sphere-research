# O(5) native exact-L: Julia 1.11 CPU versus Julia 1.10 GPU phase attribution

Updated: 2026-09-14 (Asia/Shanghai)

## Result

The Julia 1.11 CPU eigensolver is not the source of the observed slowdown.
It is faster than the Julia 1.10 CUDA eigensolver at every tested size.  The
CPU run loses end-to-end only because its cold-process `build` timer includes
about eight seconds of first-call compilation outside the three physical
assembly timers, whereas the GPU timing boundary excludes most of that
top-level compilation.

## Measured phase decomposition

All entries are medians of the two accepted runs except the dedicated warm
profiles below.  `CPU outside` is `CPU build - (basis + coefficient +
operator)`.

| N | CPU 1.11 build | CPU physical build | CPU outside | GPU 1.10 build | build gap | CPU/GPU solve | CPU/GPU total |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 10.689 s | 2.459 s | 8.230 s | 1.485 s | 9.204 s | 2.487 / 6.060 s | 15.050 / 9.483 s |
| 7 | 11.052 s | 3.117 s | 7.935 s | 2.198 s | 8.854 s | 2.507 / 6.370 s | 15.377 / 10.558 s |
| 8 | 22.364 s | 13.820 s | 8.544 s | 11.317 s | 11.047 s | 2.763 / 7.416 s | 27.095 / 20.750 s |

The outside-timer CPU cost accounts for 89.4%, 89.6%, and 77.3% of the
CPU/GPU build gap at N=6, 7, and 8.  CPU solve then recovers 3.572, 3.863,
and 4.653 seconds relative to CUDA, but not enough to offset the cold-build
penalty.  Post-validation is equal or slightly faster on CPU.

The remaining physical-build disadvantage is only 0.974, 0.919, and 2.503
seconds.  At N=8 it consists mainly of operator assembly (CPU 11.312 versus
GPU-run host assembly 9.777 seconds) and coefficient projection (2.165 versus
1.306 seconds).  Note that the so-called GPU build still occurs on the CPU;
the GPU is used only after H2D.

## Is Julia 1.11 itself responsible?

No.  A new same-CPU, same-source, `--compiled-modules=no` profiler ran two
builds in each fresh process under Julia 1.10.12 and 1.11.7:

| N | first build Julia 1.10 / 1.11 | 1.11 overhead | second build Julia 1.10 / 1.11 | 1.11 warm overhead |
|---:|---:|---:|---:|---:|
| 6 | 10.201 / 11.254 s | 10.3% | 0.1186 / 0.1260 s | 6.2% |
| 7 | 10.772 / 11.808 s | 9.6% | 0.8668 / 0.8683 s | 0.18% |
| 8 | 21.233 / 21.882 s | 3.1% | 10.5279 / 10.5541 s | 0.25% |

Both Julia versions pay essentially the same roughly eight-second first-call
cost.  Julia 1.11 adds only 0.65--1.05 seconds to the first build, and at N=7
and N=8 the warmed physical build differs by less than 0.3%.  The large
end-to-end difference is therefore a cold-JIT/timing-boundary artifact, not a
large Julia 1.11 numerical-performance regression.

The second build also reuses multiplet/RME and recoupling-related caches, so
it falls to 0.126, 0.868, and 10.554 seconds on Julia 1.11.  This is direct
evidence that a persistent prepared session is the correct production design.

## Timing-aligned interpretation

If the CPU total is adjusted only by replacing its broad build time with its
internally measured physical build, matching the GPU timer boundary, the
derived CPU totals are 6.820, 7.442, and 18.552 seconds.  Against the measured
GPU totals of 9.483, 10.558, and 20.750 seconds, CPU would be faster by about
1.39x, 1.42x, and 1.12x.  These are boundary-aligned derived values, not new
end-to-end measurements.

Replacing the build with the measured same-process second build gives an
upper-bound persistent-session projection of 4.487, 5.193, and 15.285 seconds,
or CPU advantages of about 2.11x, 2.03x, and 1.36x.  This stronger projection
also benefits from physics-cache reuse and must not be presented as a cold-run
result.

## Engineering consequence

1. Move Julia/package loading and first method compilation outside the timed
   calculation.
2. Keep a persistent prepared exact-L session and reuse the basis, projected
   coefficients, multiplet/RME tables, and recoupling caches.
3. At N=8 and above, optimize the CPU-side sparse operator assembly; it is the
   remaining growing bottleneck.
4. Re-run CPU and GPU with identical timer boundaries before claiming an
   end-to-end backend speedup.  For N=6--8, the current data support CPU solve,
   not GPU solve, as the faster backend.

## Artifacts

- Machine-readable attribution:
  `results/julia-runtime-comparison/20260914-exactl-gpu/cpu111_vs_gpu110_phase_attribution.json`
- Julia 1.11 build profiles: `cpu111-build-profile-n6.csv`,
  `cpu111-build-profile-n7.csv`, and `cpu111-build-profile-n8.csv` under the
  same result root.
- Julia 1.10 controls: `cpu110-no-build-profile-n6.csv`,
  `cpu110-no-build-profile-n7.csv`, and `cpu110-no-build-profile-n8.csv`.
- Profiler: `scripts/profile_o5_julia111_cpu_build.jl`.
