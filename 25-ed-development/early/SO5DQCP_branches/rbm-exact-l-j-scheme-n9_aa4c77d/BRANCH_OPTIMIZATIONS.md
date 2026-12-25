# `codex/rbm-exact-l-j-scheme-n9` 当前 tip 优化说明

## 分支身份

- 固定提交：`aa4c77de2c14baedab292136149c17bab5582105`
- 提交标题：`chore: record cluster-example Julia-8 N9 submission`
- 前期已认证基线：`92f52fb8e74b56994288bf3a69cf76693aff55b1`
- 后续分支：`codex/dqcp-fuzzy-sphere-extensions-n9-memory`
- 归档：`git_snapshot/`

这条分支把 `92f52fb` 中的 m-scheme RBM/EC 基线扩展成了真正可运行的四塔 exact-L N=9 后端。它仍只处理四味、半填充 SO(5) DQCP，不是六味 O(5) vector-model 路线。

## 相对 `92f52fb` 新增的提交

| 提交 | 作用 |
|---|---|
| `bd5bcc5` | 完成 N=9 exact-L、compact C×D8、RBM/EC 后端和结果 |
| `e051901` | 提交 cluster-example N=9 exact-L repeat |
| `b4f08d4` | 增加 Julia 外层并行的 N=9 solve batch |
| `aa4c77d` | 固化 Julia-8 集群提交记录和执行入口 |

## Julia 代码优化

### 1. 四塔 exact-L Hamiltonian 完整化

`exact_l_backend/FourTowerDQCP.jl` 实现固定 `(1,3)|(2,4)` coupling tree：

- 单塔最高权态与 reduced matrix element；
- Pandya density reconstruction；
- 跨 cluster pair transfer 和代数 adjoint；
- N=4/N=6 dense、N=8 packed、N=9 grouped BlockLazy action；
- `H(V0)=Hden+V0*Hpair` 的 matrix-free 作用。

N=9 不建立全局 edge list、dense Hamiltonian、CSC 或完整 `Utree`，而是保留 130 个 coupled groups。这样把加性 `q1=q2=0, L=0` 空间控制为 213,944 states，并允许后续紧化到离散对称扇区。

### 2. compact `C+ W+++` 投影

`FourTowerCD8.jl`、`compact_cd8.py` 和 `so5_casimir.py` 共同完成：

- C×D8 orbit decomposition；
- alpha multiplicity-aware generator routing；
- orbit-local signed isometry；
- `lift/restrict`；
- compact matrix-free Hamiltonian；
- SO(5) Casimir 和 sector identity 检查。

N=9 目标块从 942,277 个 m-scheme states 或 213,944 个 additive exact-L states，缩到 14,238 个 `C+ W+++`, `q1=q2=0`, `L=0` states。

### 3. exact-L RBM/EC 接入

`rbm/FourTowerRBMAdapter.jl`、`FourTowerCompactRBMAdapter.jl` 和 `exact_l_n9_minimal_ec.jl` 把 compact action 接到 reduced-basis 核心：

- 四个非查询耦合用于共享快照；
- ground RBM rank 4；
- four-state EC rank 16；
- 独立第五态用于目标边界 gap；
- 保存 direct residual、Ritz residual、energy error、subspace fidelity 和 SHA-256。

失败的 endpoint-only rank-8 EC 被保留为 `NOT_CERTIFIED`；正式结果通过增加两个非查询快照收敛，没有放宽残差门槛。

### 4. 外层 solve 并行

`b4f08d4` 把四个 snapshot Lanczos 和一个独立 query solve 放在 Julia 外层并行；每个 BlockLazy action、BLAS 和 OMP 仍保持单线程，从而避免多层线程过量订阅。N=6 两组 equivalence 回归共 34/34 通过，串行与并行调度的能量和 rank 不变。

## 完成的 N=9 数值闭环

- additive exact-L：81,136 FourChannels、213,944 states、130 groups；
- compact block：14,238 states；
- compact 前五能量与独立 FuzzifiED inventory 最大差 `4.48e-13`；
- compact invariance 最大残差 `8.92e-15`；
- ground RBM：rank 4，最大能量误差 `7.46e-14`，direct residual `1.62e-13`，fidelity `0.9999999999999967`；
- four-state EC：rank 16，最大能量误差 `5.68e-14`，direct residual `5.43e-13`，subspace fidelity `0.9999999999999982`；
- 第四/第五态 gap：`0.19724439065756627`。

固定 `V0=-0.915` 的 compact 前五能量为：

| state | energy |
|---:|---:|
| 1 | 12.482947731823366 |
| 2 | 14.903393854580393 |
| 3 | 17.220290692214427 |
| 4 | 18.754347198546610 |
| 5 | 18.951591589204178 |

## 资源结果与提交时状态

本提交内的本地串行 compact exact-L 记录为：shared setup `131.786 s`、EC training `229.713 s`、peak RSS `3.267 GiB`。对照 m-scheme job 2189 的 942,277 维块，向量维数缩小约 `66.18x`，但这不是等比例 wall-time 声明。

在 `aa4c77d` 提交时：

- job 2257 已提交并记录健康运行检查点；
- Julia-8 job 2269 已提交，当时是 `PENDING (Priority)`；
- 后继 `e55410c` 已补齐这两次 isolated run 的完成状态，并加入 jobs 2277--2288 的正式 scaling campaign。

因此，本快照中的“pending”是提交时历史状态，不是当前集群状态。

## 能力边界

- 已完成：N=4/6/8 validation ladder、N=9 BlockLazy、compact C×D8、ground RBM 和 four-state EC；
- 未完成：重复 SO(5) copy resolution、rectangular source-target observables、OPE、直接 `K-dagger-K` primary；
- 未验证：其他 charge sector 和其他 exact `L`；
- 需要最新并发/内存结论时，应使用后继 `dqcp-fuzzy-sphere-extensions-n9-memory_e55410c`。

## 主要产物

- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/`；
- `PROJECT_STATE.md`、`INTEGRATION_REVIEW.md`；
- `rbm/results/exact_l_n9_compact_rbm_ec/`；
- `CLUSTER_REPEAT_2257.md`、`CLUSTER_THREADS8_REPEAT_2269.md`。

