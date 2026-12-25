# N9 campaign measurements

Modes are separate. Scaling speedups require a completed one-core baseline with
matching mode, N, state count, repetitions and coupling workload. Blank means unavailable.
Non-complete rows show partial observed resource usage only. Core-seconds = cores × wall.
RSS is sampled aggregate RSS; short peaks can be missed and shared pages counted twice.

## batch_inner

| Job | Status | Cores | Wall s | Core-s | CPU efficiency | RSS GiB | Wall speedup | Batch median s | Batch speedup | Valid/requested |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| batch_inner_c08 | complete | 8 | 2116.7 | 16934 | 0.27593 | 4.9308 |  | 615.24 |  | 24/24 |

## inner

| Job | Status | Cores | Wall s | Core-s | CPU efficiency | RSS GiB | Wall speedup | Batch median s | Batch speedup | Valid/requested |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| inner_c01 | complete | 1 | 802.31 | 802.31 | 0.99172 | 4.7817 | 1 | 175.2 | 1 | 3/3 |
| inner_c02 | complete | 2 | 542.45 | 1084.9 | 0.73029 | 4.8029 | 1.479 | 90.102 | 1.9444 | 3/3 |
| inner_c04 | complete | 4 | 533.48 | 2133.9 | 0.36793 | 4.8407 | 1.5039 | 87.503 | 2.0022 | 3/3 |
| inner_c08 | complete | 8 | 502.92 | 4023.4 | 0.20505 | 4.799 | 1.5953 | 77.15 | 2.2709 | 3/3 |
| inner_c16 | complete | 16 | 461.25 | 7380 | 0.14892 | 4.8266 | 1.7394 | 63.027 | 2.7797 | 3/3 |
| inner_c32 | complete | 32 | 413.94 | 13246 | 0.12734 | 5.1729 | 1.9382 | 47.379 | 3.6978 | 3/3 |

## outer

| Job | Status | Cores | Wall s | Core-s | CPU efficiency | RSS GiB | Wall speedup | Batch median s | Batch speedup | Valid/requested |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| outer_c01 | complete | 1 | 4426.6 | 4426.6 | 0.99382 | 4.8258 | 1 | 1381.4 | 1 | 24/24 |
| outer_c02 | complete | 2 | 2409.4 | 4818.8 | 0.92866 | 4.9555 | 1.8372 | 711.7 | 1.941 | 24/24 |
| outer_c04 | complete | 4 | 1407.2 | 5628.6 | 0.81901 | 5.0031 | 3.1458 | 376.11 | 3.6729 | 24/24 |
| outer_c08 | complete | 8 | 949.33 | 7594.6 | 0.67406 | 5.084 | 4.6629 | 225.4 | 6.1285 | 24/24 |
| smoke_fixed | complete | 2 | 51.489 | 102.98 | 0.33946 | 0.63796 |  | 0.17197 |  | 24/24 |

## Equal-workload strategy comparison

This compares batch_inner and outer at equal cores and workload, separately from scaling speedups.

- batch_inner_c08 / outer_c08: whole-process wall ratio 2.2297; median batch wall ratio 2.7295.

- batch_inner_c08:  No completed one-core baseline with matching mode and workload.
- smoke_fixed:  No completed one-core baseline with matching mode and workload.
