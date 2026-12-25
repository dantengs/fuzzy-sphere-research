# N=10 K-dagger-K threshold robustness results (2026-09-08)

## Decision

The frozen nine-channel scan completed with `PASS_WITH_WARNINGS`: 6 locally robust
channels, 3 threshold-policy-sensitive channels, and 0 numerical failures. The
warnings do not indicate eigensolver non-convergence. All nine production channels
remain `eigensolver_cutoff_sensitive=false`, `cutoff_closed=true`, nested-50 complete,
and require no immediate higher-eigencutoff ED rerun.

## Provenance

- Branch: `codex/so5-dqcp-n11-census-scale`
- Production package revision: `c20bb9a91164d5c8b3074f5eececd93131e884f2`
- Array job: `1124` (tasks 0-8, all `COMPLETED`, exit `0:0`)
- Merge job: `1133` (`COMPLETED`, exit `0:0`)
- Result root: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_n10_kk_threshold_scan_20260908_c20bb9a_v2`
- Frozen diagnostics SHA-256: `a4bf854125287fa06ce04a98677d9397da1dc55ee77440c062a1c1d462492a71`
- Frozen K2 modes SHA-256: `e390a26f6b360d3094fe8019b744e4231644a1a246f0efd90affe4037458277d`

The earlier array `1112` exited before loading data because `/usr/bin/time` is not
installed on the small node; it produced no channel results. Its never-runnable merge
job `1122` was cancelled. Revision `c20bb9a` replaced that dependency with in-process
CPU/RSS and cgroup-v2 memory/swap/OOM sampling. Smoke job `1123` then passed and was
kept separate from the formal result.

## Pre-registered rule and channel results

The production count rule is `count(K2 <= threshold + 1e-12)`. The baseline is 0.25.
A channel passes the local robustness test when counts at 0.20, 0.25, and 0.30 are
identical and the nearest finite K2 breakpoint is at least 0.05 from the baseline.

| Channel | Result | Counts at 0.20/0.25/0.30 | Nearest margin | Baseline plateau |
|---|---:|---:|---:|---|
| n10_ch_0012 | WARN | 0 / 1 / 1 | 0.018830416 | [0.231169584, 12.170387376) |
| n10_ch_0017 | PASS | 3 / 3 / 3 | 0.074081822 | [0.175918178, 3.116289544) |
| n10_ch_0022 | WARN | 1 / 1 / 2 | 0.011947497 | [0.003054396, 0.261947497) |
| n10_ch_0024 | PASS | 3 / 3 / 3 | 0.122496520 | [0.127503480, 6.832861030) |
| n10_ch_0025 | PASS | 1 / 1 / 1 | 0.111456277 | [0.138543723, 13.007319221) |
| n10_ch_0030 | WARN | 2 / 3 / 3 | 0.049173557 | lower 0.200826443; no upper mode observed in the published source subspace |
| n10_ch_0039 | PASS | 0 / 0 / 0 | 0.064790658 | [0, 0.314790658) |
| n10_ch_0041 | PASS | 3 / 3 / 3 | 0.077663009 | [0.172336991, 0.828963142) |
| n10_ch_0061 | PASS | 1 / 1 / 1 | 0.131932771 | [0.118067229, 17.918364343) |

An independent numerical reviewer reproduced all nine margins and count triples and
signed the 6/3/0 result. In particular, channel 0030 is correctly a warning: its
finite lower breakpoint is only 0.049173557 away and the local count changes, so the
absence of an observed upper breakpoint cannot upgrade it to robust.

## Resource evidence

All tasks ran on `example-node-16-0`, with one CPU and 256 MiB requested per task. Each
Slurm task elapsed time was 2 seconds, dominated by scheduler and integrity-check
overhead; measured Python payload wall time was 0.0480-0.0838 seconds.

- Payload CPU time: 0.01125-0.01168 seconds per channel
- Allocation CPU utilization: 13.82%-23.99%
- Process peak RSS: 16,384 KiB per channel
- cgroup peak memory: 11,476,992-11,747,328 bytes
- cgroup swap peak: 0 bytes for every channel
- cgroup OOM / OOM-kill events: 0 / 0 for every channel
- Merge payload: 0.03595 seconds wall, 0.020876 seconds CPU, 58.07% CPU utilization,
  10,321,920 bytes cgroup peak memory, zero swap/OOM

The low CPU utilization is expected for this small hash-and-CSV workload. The array
isolates and audits channels but does not accelerate a compute-heavy kernel; using
large-memory nodes or launching higher-eigencutoff ED would waste cluster capacity.

## Final artifact hashes

- `merged/artifact_manifest.json`: `b995912b9bd6bc2acce79fde2acedf7ba9628a41a7e7cc1c72fd54c7c15fc002`
- `merged/merge_summary.json`: `3bb44abd430b64caf4bdc0bc5b46b54042cece83deb85871e565dccff81cc9f8`
- `merged/channel_threshold_summary.csv`: `e6f698e8a220ab9a8a24e98bc79b297a904dcb1d693be81d7bf5a21b81a7a44d`
- `merged/threshold_scan.csv`: `f6ce74e8e3cd9e0941dbecbc8dd00e5ff8569ae02c71562fc47966b38d2c6838`
- Root and merged `SUCCESS`: `b4e3f31eaed2d03c2defa2ad6899f314218d07bf1a9d972cde8cf239c4c9d61c`
