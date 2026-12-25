# N=9 certified RBM / EC pilot

The executable is `dqcp_rbm_ec_benchmark.jl`; the complete physical and
numerical contract is in `BENCHMARK_SPEC.md`.

- `benchmark_n9.toml`: fixed production N=9 grid/cache/gates.
- `benchmark_smoke_n5.toml`: cheap physical end-to-end validation.
- `RBMCore.jl` and `test_rbm_core.jl`: package-independent reduced-basis core
  and deterministic unit tests.
- `clusterseu_n9.slurm.sh`: reviewed control used by completed v3 job 2189.
- `results/smoke_n5`: local N=5 evidence only, never an N=9 result.
- `results/n9_certified_v3`: promoted checksum-verified N=9 job 2189 result.
- `results/n9_cluster_receipts_v3`: v3 control hashes, exact deployed sources,
  stdout/stderr, and external timing fallback receipt for job 2189.
- `results/n9_certified` and `results/n9_cluster_receipts`: retained historical
  v2 job-2188 evidence.

The N=9 result reports `physics_pass=true` and
`CERTIFIED_PHYSICS_AND_SPARSE_FULL_ED_SCAN_SPEEDUP`.  The exact scope and the
setup-excluded versus setup-inclusive timing ratios are summarized in the
parent `N9_ASSESSMENT.md`.
