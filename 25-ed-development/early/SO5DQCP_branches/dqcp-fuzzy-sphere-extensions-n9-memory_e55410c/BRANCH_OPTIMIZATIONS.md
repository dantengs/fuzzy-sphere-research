# `codex/dqcp-fuzzy-sphere-extensions-n9-memory` 分支优化说明

## 分支身份

- 固定提交：`e55410cbbdba62135a0b056b956e15738d80ad1e`
- 当前为目标外层仓库 checkout 分支
- 父分支：`codex/rbm-exact-l-j-scheme-n9@aa4c77d`
- 提交标题：`bench: certify N9 bounded-concurrency scaling`
- 归档：`git_snapshot/`

这是当前 SO(5) DQCP exact-L N=9 的最新性能/内存分支。它保留 `aa4c77d` 的完整物理后端与 RBM/EC 结果，同时抽取可复用 exact-L/K 基础设施、限制并发内存，并用十二个集群作业认证并发缩放。

## 本分支四个提交

| 提交 | 优化内容 |
|---|---|
| `0eb2dd6` | 抽取通用 `ExactLKKCore`，增加 fail-closed `DQCPExactLAdapter` |
| `909d654` | 限制 N=9 solve 并发、复用工作区、降低保留内存 |
| `8d961ef` | 验证 compact 构造期对象可释放 |
| `e55410c` | 完成 c1/c2/c4/c5 三重复集群缩放认证 |

## Julia 架构优化

### 1. 通用核心与模型 adapter 分离

`lib/ExactLKKCore/` 提供只依赖 Julia 标准线性代数/稀疏数组的模型无关接口：

- adapter capability contract；
- checked block 与 target-by-source transition；
- complete-dense multiplicity-certified spectrum；
- 小 K 模式投影；
- 带显式 component factor 的相位固定实约束拟合；
- unsupported capability 直接抛错，不返回空矩阵伪装成功。

`lib/DQCPExactLAdapter/` 是四塔 DQCP 的窄 adapter：

- 四味、半填充；
- `q1=q2=0`, `two_L=0`；
- 固定 `(1,3)|(2,4)` coupling tree；
- `H=Hden+V0*Hpair`；
- 当前只把 N=4 complete-dense block 声明为通用 core 的认证范围。

N=8 packed 和 N=9 BlockLazy 仍经模型专用路径调用，不因存在通用接口而被误报成 dense-core 能力。

### 2. 有界 outer concurrency

N=9 有四个 snapshot solve 和一个独立 query solve。新参数 `--max-concurrent-solves` 让它们按 wave 执行：

- 并发数受硬上限控制；
- 每个 solve 拥有独立 affine scratch；
- BLAS/OMP 和 BlockLazy action 均为单线程；
- 最多只有五个独立 solve，因此五个 CPU 是当前有用上限，申请八个 CPU 会空置三个。

### 3. 工作区与生命周期优化

- 复用 Lanczos vectors 和 reorthogonalization buffers；
- compact orbit isometry 建好后释放构造期 C/D8 actions 和 projectors；
- 验证这些对象释放不会改变 compact action、能量、残差或 subspace fidelity；
- 将 Slurm 内存申请从旧的 64 GiB 收紧为 c1/c2/c4/c5 的 6/8/12/12 GiB。

仍未解决的主要分配来自 warmed affine matvec，单次约 `0.975 GiB`。下一步需要 per-solve BlockLazy workspace、`lift!`/`restrict!` 和融合的 `Hden+V0*Hpair` action。

## 十二作业集群认证

jobs 2277--2288 在同一节点 `example-node-256-0` 上运行 Julia 1.10.12；每个 c1/c2/c4/c5 配置有三个全新进程。所有结果 hash、source-control hash、branch/commit、作业号、资源申请、PASS stdout、空 stderr 和物理门均通过。

三次运行的中位数：

| 并发 | runner wall | 相对 c1 | exact phase | 相对 c1 | peak RSS | 内存申请 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 700.165 s | 1.000x | 397.351 s | 1.000x | 3.033 GiB | 6 GiB |
| 2 | 554.916 s | 1.262x | 256.684 s | 1.548x | 3.913 GiB | 8 GiB |
| 4 | 461.755 s | 1.516x | 178.197 s | 2.230x | 5.638 GiB | 12 GiB |
| 5 | 419.459 s | 1.669x | 126.693 s | 3.136x | 6.170 GiB | 12 GiB |

c5 exact phase 的 CPU/wall 比为 `3.986`，相当于五个申请 CPU 的 `79.7%`；但串行 backend build 约 `219 s`，使全作业 CPU allocation use 只有约 `39%`。

相对旧 isolated pilots，c1 peak RSS 从 3.272 降至 3.033 GiB（约 7.3%），c5 从 7.150 降至 6.170 GiB（约 13.7%）。这些是内存峰值改善；由于新十二作业是同节点并行压力测试，不能用其绝对 wall time 与旧 isolated 作业比较 kernel 快慢。

## 物理结果保持不变

十二个作业均使用同一 14,238 维 compact `C+ W+++`, `q1=q2=0`, `L=0` 问题：

- snapshots：`V0=-0.920,-0.9175,-0.9125,-0.910`；
- query：`V0=-0.915`；
- ground RBM rank 4；
- four-state EC rank 16；
- 最大 EC energy error：`2.31e-14`；
- 最大 direct EC normalized residual：`5.35e-13`；
- 最小 four-state fidelity：`0.9999999999999971`；
- 第四/第五态 gap：`0.19724439065763733`。

因此并发优化改变的是调度、缓冲区与资源使用，不改变已认证的谱和 reduced-space 结果。

## 能力边界

- 当前生产可用范围：已测试的 N=9 compact sector/window 的 ground RBM 与 four-state EC；
- 通用 DQCP adapter 的 complete-dense 正式范围仍只有 N=4；
- N=9 继续使用 model-specific BlockLazy/compact backend；
- rectangular observables、OPE、直接 K†K、重复 SO(5) copy resolution 和其他 sector/L 仍 fail closed；
- 还未证明旧/新 kernel 的隔离 A/B wall-time 改善。

## 主要代码与产物

- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/lib/ExactLKKCore/`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/lib/DQCPExactLAdapter/`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/exact_l_n9_minimal_ec.jl`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/clusterseu_exact_l_n9_scaling.slurm.sh`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/analyze_n9_scaling.py`；
- `git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/results/n9_scaling_20260914_v1/`；
- `OPTIMIZATION_BRANCH_REPORT.md` 和 `SCALING_REPORT.md`。

