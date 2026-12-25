# 恢复开发第一轮：执行路径优化与 v2 集群测算（2026-09-15）

分支 `codex/fuzzy-sphere-physics-core-kimi`。本轮按候选清单落实三项执行路径优化，
物理语义经逐位对照验证不变，已提交 `f189140`（父提交 `c2c0c8c`）。

## 代码改动（3 文件，+274/-85）

| 文件 | 改动 | 验证 |
|---|---|---|
| `models/O5Vector/src/exact_l.jl` | hw/RME 缓存 worker 私有暂存并行预填（@sync 后合并）；target 索引表按块并行构建；JW 符号/目标占据分配消除（`_jw_sign`/`deltas`/`_NO_HITS`）；列块合并改单次 `sparse()`；新增 `generator_candidate`/`generator_candidate_stream` 流式 API（旧 `generator_candidates` 语义不变） | 与基线 checksum 逐位一致（N=6 L=0/1）；并行 vs 串行 diff=0.0；流式 vs 列表 diff≤8.1e-18 |
| `models/SO5DQCP/src/action.jl` | 并行阈值 32768→可配置默认 2048（`layout_parallel_dim`/`orbit_parallel_work`）；`tiles_per_worker` 默认 4→1（N7 快 48%、N8 快 24%、N9@32线程快 27%） | compact/full 串并行 diff=0.0；旧参数对比 4.4e-16（BLAS 分块舍入，远低于容差） |
| `packages/FuzzySphereCore/src/solvers.jl` | `orthogonalization=:auto`：每次求解开头一次性解析；n≥4096（BLAS≥4 线程）/8192 且 width≥32 选 `:block`，否则 `:mgs`；默认仍 `:mgs` | 默认调用与基线逐位一致；:auto 小 n 解析 :mgs 逐位一致；大 n 宽块 2.2–2.4x |

本地验证：`test/runtests.jl` 全过（470/470 口径）；独立审查（主会话执行，k3 子代理配额受限）
逐项重算 B1–B4 全部 PASS。

## 集群部署与作业

- 部署：`deployments/single_job_20260915_v2`（代码包 SHA256 `f34b03018923bf2e6e0a462019bb755d32ff00ecc30dcbba70154da0a2646c20`，depot 符号链接与 v1 相同）
- 冻结参考：`deployments/raw_dag_20260915_v3`（与 v1 一致，保证可比）
- 作业：**2395** = O5 N8（节点 example-node-384-3，排队中）；**2396** = DQCP N9（节点 example-node-384-4，运行中）
- 结果目录：`results/single_job_20260915_v2/{o5,dqcp}`
- 冒烟测试通过（O5 N4 E0=0.13785878562159737 与文档基准一致）
- 心跳自动化 `fuzzy-sphere-v2-scaling-monitor` 每 30 分钟检查，完成后自动对比 v1 基线并汇报

## v1 基线（results/single_job_20260915，同型号节点）

| 配置 | O5 action/s | O5 solve/s | DQCP action/s | DQCP solve/s |
|---|---:|---:|---:|---:|
| new_8 | 1.53e-4 | 0.206 | 2.73e-2 | 6.97 |
| new_16 | 1.28e-4 | 0.166 | 2.25e-2 | 5.76 |
| new_32 | 2.51e-4 | 0.155 | 1.74e-2 | 4.47 |
| new_64 | 6.92e-4 | 0.147 | 1.46e-2 | 3.84 |
| new_128 | 6.38e-2 | 1.19 | 1.05e-1 | 24.99 |
| new_256 | 3.94e-1 | 6.61 | 6.12e-1 | 151.44 |

## 遗留

- O5 装配 N=8 端到端收益待 v2 测算量化（N=6 本地噪声内持平，预期收益在 N8 尺寸）
- `prepare_exact_l` 四个 Hamiltonian 算符仍逐个调度（跨算符并发需预投影/加锁，未做）
- `project_terms` 的 per-signature 循环仍串行（cg/ninej 全局锁，收益有限）
- 128/256 核回退是否缓解由 v2 测算回答；若仍回退需逐核带宽/锁剖析
