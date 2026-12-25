# dqcp_dmrg v0.0.2（效率修订，尚未运行）

从 v0.0.1 复制，只修改求解调度和后端开关；模型、初态、PH 和验收逻辑不变。诊断依据和验证步骤见 `docs/efficiency_diagnosis_zh.md`。

- 新配置键：`combine_contract`、`mpo_splitblocks`、`threaded_blocksparse`、`[penalty_by_target.<name>]`、`noise_stages`、`noise_schedule`、`stage_advance_tolerance`、`stage_minimum_sweeps`、`stage_required_flat`、`eigsolve_tol`、`eigsolve_krylovdim`、`eigsolve_maxiter`。
- 不写新键时，除了噪声只在第一个 χ 阶段加（`noise_stages=1`）这一点，其余行为和 v0.0.1 相同。要完全复现旧行为，设 `noise_stages` 等于 χ 阶段数。
- 基准：`scripts/bench_matrix.ps1` → `scripts/bench_backend.jl` → `scripts/summarize_bench.py`。
- 示例配置：`examples/N8_vacuum_efficient.toml`（只是示例，未启动）。

v0.0.1 的取消决定仍然有效。没有新的授权，不运行任何计算。
