# SO3lver Ising reproduction and Exact-L comparison

## Provenance and protocol

- Zhou source: FuzzifiED.jl `877d1403f97a7044645af48df5caa8cd0e211a8a`
  (v2.0.1), with FuzzifiED_jll v1.3.0+0 and Julia 1.11.7. The archived
  upstream tarball SHA-256 is in `README.md`; installed dependency versions are
  in `Manifest.cluster.toml`.
- Exact-L source: FuzzySphereLDiag.jl `b40b0a8491f1a19e6ded91039a8630893356727b`
  with the unchanged `ising_v0.0.1` target-partitioned operator copied into
  `exactl_control/`, also on Julia 1.11.7.
- The comparison uses one EPYC 9755 node (`example-node-384-3`), 64 Julia threads,
  one BLAS thread, `N=18`, `V0=4.75`, `V1=1`, `h=3.153`, `L=0`, Ising-even. The
  Zhou run does not apply the additional particle-hole projector. The upstream
  `-1000 I` shift is removed from reported physical energies.
- Runs are separate processes on the same node. Timings include JIT compilation
  within each measured stage; they are observations, not isolated kernel limits.

## N=18 results

| Measurement | Zhou SO3lver | Exact-L original | Exact-L target partition |
|---|---:|---:|---:|
| Fixed-block dimension | 217,548 | 217,548 | 217,548 |
| Ground energy | -26.491495527279767 | -26.491495527280506 | -26.491495527280506 |
| First excited energy | -21.733181844983505 | -21.733181844981914 | -21.733181844981914 |
| Mean matvec, 100 repeats | 23.199 ms | 47.361 ms | 36.805 ms |
| Two-state eigensolve | 5.718 s | 6.018 s | 5.576 s |
| Maximum process RSS | 3.850 GiB | 1.571 GiB | 1.571 GiB (same control process) |

Zhou setup/assembly is 3.709 s model, 4.197 s segment space, 0.536 s
composite space, and 17.008 s Hamiltonian operator, totaling 25.450 s before
the matvec benchmark and eigensolve. The Exact-L sector build alone took
34.832 s; its operator setup time was measured but not persisted by the copied
upstream control script. Energy differences between Zhou and Exact-L are
7.39e-13 (ground) and 1.59e-12 (first excited). The complete raw data are
`results/n18.toml`, `results/exactl_n18_control.toml`, and the GNU time receipt
`results/exactl-rss-2776.txt`.

## N=22 status and retry

The public SO3lver documentation reports an Ising ground-sector dimension of
about 20.7 million and Hamiltonian memory of 76.5 Go. Job 2774 used the
upstream benchmark's `h=3.16`, even Ising and particle-hole sectors, and
requested 10 states, with 64 Julia threads and 16 BLAS threads on
`example-node-384-4`. It reproduced the composite dimension **20,671,144**.
Segment-space construction took 307.902 s. Hamiltonian assembly took
1,850.169 s and reached a 219.875 GiB process high-water mark (the current
RSS after that stage was about 82 GiB). The next stage, construction of the
additional particle-hole projector, exceeded the 320 GiB Slurm memory request.
Slurm reported an OOM kill before the eigensolver started. The raw stage
record and error receipt are in `results/n22_failed_ph.toml` and
`results/n22_failed_ph.stderr.txt`. There is **no N=22 energy** from job 2774.

Job 2777 is a separate retry on the same node with the same SO3lver
Hamiltonian, `N=22`, `h=3.16`, `L=0`, and even Ising sector. It omits the
particle-hole projector and requests the two lowest states, with 340 GiB of
Slurm memory. This tests the published large-size ground-sector calculation
without representing the upstream ten-state, particle-hole-even benchmark.
Its intended result file is `results/n22_no_ph.toml`.

Job 2778 reruns the original ten-state, particle-hole-even N=22 calculation
on the dedicated `example-node-1536-0` node. Slurm reports `RealMemory=1547300M`;
`--exclusive --mem=0` allocated the whole node (192 logical CPUs and all
configured memory). The Julia process still uses 64 threads and 16 BLAS
threads, as in failed job 2774, so that the test changes node and memory
headroom without changing the physics script. The submitted script is
`submit_n22_xeon_ph.sbatch`; results and GNU time receipt are written under
`results/n22_xeon_ph.toml` and `results/n22-xeon-ph-rss-<jobid>.txt`.
