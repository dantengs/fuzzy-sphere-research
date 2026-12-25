# Zhou_v0.0.1: SO3lver Ising reproduction

This branch pins Zheng Zhou's `FuzzifiED.jl` at commit
`877d1403f97a7044645af48df5caa8cd0e211a8a` (version 2.0.1). The unmodified
upstream source archive is `upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz`,
SHA-256 `f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`.
The extracted source in `upstream/FuzzifiED.jl/` is a local deployment copy.

`scripts/run_ising.jl` follows the upstream
`examples/so3lver/ising_benchmark.jl` Hamiltonian and SO(3) segment construction.
It reports energies with the upstream `-1000 I` numerical shift removed.

- `N=22`, `h=3.16`, even Ising sector, particle-hole-even projector, 10 states:
  reproduce the public SO3lver large-size claim and upstream benchmark setup.
- `N=18`, `h=3.153`, even Ising sector, no particle-hole projector, 2 states:
  compare the same physical block against the archived Exact-L result at
  `/nfs/work/researcher/ising_v0.0.1/ising_n18_64cores_results.toml`.

Both runs use 64 physical cores: `N=18` on `example-node-384-3` and `N=22` on
`example-node-384-4`, submitted concurrently. Timings are separated into
model setup, segment basis, composite basis, Hamiltonian assembly, symmetry
projector, and eigensolve. The script records Linux VmHWM after each stage.
The prior Exact-L timing is from a separate job on the `N=18` node, so it is a
cross-run comparison; runtime and dependency versions are recorded separately.
The `N=18` run uses one BLAS thread, matching the archived Exact-L control.
The `N=22` run uses 16 BLAS threads for segment-space diagonalization; the
upstream composite matvec temporarily switches BLAS to one thread internally.

The released upstream benchmark defaults to `nm=16`; `N=22` is stated in the
official SO3lver documentation. This experiment changes only the size and
parameter of the benchmark, and explicitly records any failure or resource
limit rather than treating an unfinished job as a completed reproduction.

The initial `N=22` ten-state, particle-hole-even job (2774) built the
20,671,144-dimensional space and Hamiltonian but was OOM-killed while building
the separate particle-hole projector. `submit_n22_no_ph.sbatch` retries the
same Hamiltonian and Ising-even `L=0` space for two lowest states without this
extra projector; its results must be labelled as an unprojected run.
`submit_n22_xeon_ph.sbatch` repeats the original ten-state projector run on
an exclusive 1.5 TB Xeon node with all configured Slurm memory allocated.
Jobs 2777 and 2778 both completed. The PH-even Xeon result took 1:51:56 and
peaked at 354.629 GiB RSS; see `COMPARISON.md` and `results/n22_xeon_ph.toml`.
Job 2812 adds a same-parameter, same-symmetry N=18 physics check at `h=3.16`;
its gap times sqrt(N) agrees with the N=22 result to 0.044%.
