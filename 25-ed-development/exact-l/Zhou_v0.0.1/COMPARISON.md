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

## N=22 completed outcomes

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

Job 2777 completed the same SO3lver Hamiltonian without the extra
particle-hole projector on `example-node-384-4`, requesting two states and 340 GiB
of Slurm memory. Job 2778 completed the original ten-state,
particle-hole-even calculation on exclusive `example-node-1536-0`. Slurm reports
`RealMemory=1547300M`; `--exclusive --mem=0` allocated the whole node (192
logical CPUs and all configured memory). Both processes used 64 Julia threads
and 16 BLAS threads. Both returned exit status 0.

| N=22 measurement | EPYC no PH, job 2777 | Xeon PH-even, job 2778 |
|---|---:|---:|
| Composite dimension before PH projection | 20,671,144 | 20,671,144 |
| Ground energy after removing -1000 I | -31.886263381257777 | -31.886263381257777 |
| First excited energy | -27.559787897228944 | -27.559787897230080 |
| Segment space | 318.785 s | 679.179 s |
| Hamiltonian assembly | 1,794.928 s | 4,121.825 s |
| PH projector | omitted | 151.301 s |
| Eigensolve | 427.240 s (2 requested) | 1,726.544 s (10 requested) |
| Process peak RSS | 219.936 GiB | 354.629 GiB |

The Xeon run's GNU `time` receipt gives **1:51:56** total wall time and
354.629 GiB maximum RSS. KrylovKit reported 11 converged eigenvalues (one
more than requested); the lowest physical energies are
`[-31.886263381257777, -27.55978789723008, -21.34577357483829]`.
The first two energies agree with the independent no-PH run to 0 and
1.14e-12 respectively. No separate full-space residual for the 20-million
dimensional eigenvectors was computed; convergence is reported by KrylovKit.
This is a cross-node comparison with a different target symmetry and state
count, not a hardware speedup benchmark. The official 76.5 Go refers to
Hamiltonian memory, while the figures above are whole-process peak RSS.

Raw results are in `results/n22_no_ph.toml` and `results/n22_xeon_ph.toml`;
GNU time receipts are `results/n22-no-ph-rss-2777.txt` and
`results/n22-xeon-ph-rss-2778.txt`.

## Same-parameter N=18 to N=22 physics check

Job 2812 computed N=18 with the **same** `V0=4.75`, `V1=1`, `h=3.16`,
`L=0`, Ising-even, particle-hole-even setup as Xeon job 2778. This avoids
comparing the original N=18 control at `h=3.153` with N=22 at `h=3.16`.

| Observable | N=18, job 2812 | N=22, job 2778 |
|---|---:|---:|
| Ground energy E0 | -26.608565382033703 | -31.886263381257777 |
| E0/N | -1.478253632335206 | -1.449375608238990 |
| First excited energy E1 | -21.823362509657840 | -27.559787897230080 |
| Gap E1-E0 | 4.785202872375862 | 4.326475484027696 |
| Gap times sqrt(N) | 20.301896402462 | 20.292968794773 |

The radius of the fuzzy sphere scales as sqrt(N), so a fixed scaling
dimension suggests a gap proportional to N^(-1/2), subject to finite-size
corrections. The two scaled gaps differ by only -0.044%. This is a strong
smoothness check for the lowest gap in these same symmetry sectors, but two
sizes do not establish a continuum extrapolation or operator identity.
The raw N=18 data are `results/n18_h316_ph.toml`; the exact run script is
`submit_n18_h316_ph.sbatch`.
