# N=9 exact-L bounded-concurrency scaling

All rows use the same 14,238-dimensional `C+ W+++`, `q1=q2=0`, `L=0` calculation and must pass the saved physics gates.

Values are median `[min, max]` over three independent processes.

| Variant | CPUs / concurrency | Runner wall (s) | Speedup | Exact phase (s) | Phase speedup | Peak RSS (GiB) | RSS ratio | CPU allocation use | Memory request use |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| c1 | 1 | 700.165 [694.674, 716.138] | 1.000x | 397.351 [388.628, 397.367] | 1.000x | 3.033 [3.029, 3.055] | 1.000x | 99.4% | 50.5% |
| c2 | 2 | 554.916 [549.356, 557.952] | 1.262x | 256.684 [252.499, 265.354] | 1.548x | 3.913 [3.903, 3.931] | 1.290x | 65.0% | 48.9% |
| c4 | 4 | 461.755 [461.322, 488.241] | 1.516x | 178.197 [174.347, 202.593] | 2.230x | 5.638 [5.378, 5.765] | 1.859x | 40.0% | 47.0% |
| c5 | 5 | 419.459 [387.247, 430.862] | 1.669x | 126.693 [100.860, 143.667] | 3.136x | 6.170 [6.069, 6.604] | 2.034x | 39.3% | 51.4% |

`CPU allocation use` is workload process CPU divided by the matched workload wall and requested CPUs. It includes the currently serial backend-build phase. `Memory request use` uses Slurm `ReqTRES` and `Sys.maxrss`; it is not a replacement for scheduler MaxRSS when accounting is available.
All twelve jobs ran on `example-node-256-0` with one authenticated source-control manifest.
Backend-build wall across all jobs: `219.189 [213.550, 236.115]` s. Retained native backend: `0.627 [0.605, 0.632]` GiB. One warmed affine matvec still allocates `0.975 [0.975, 0.975]` GiB; this identifies grouped BlockLazy plus compact lift/restrict workspace reuse as remaining work.
For c5, the exact phase process-CPU/wall ratio is `3.986` (79.7% of five requested CPUs); whole-workload allocation use falls to about 39% because backend construction is serial.

Physics envelope: maximum energy error `2.309e-14`, maximum EC residual `5.350e-13`, minimum four-state fidelity `0.9999999999999971`.
