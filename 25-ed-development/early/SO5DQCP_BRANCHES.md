# SO(5) DQCP fuzzy-sphere 计算分支整理

更新时间：2026-09-14  
目标目录：`X:\research\SO5 DQCP fuzzy sphere`

## 1. 整理范围

本文件只整理四味、半填充的 SO(5) DQCP fuzzy-sphere 计算：

- `N_f = 4`；
- `N_e = 2 N_orb`；
- 模型标识为 `so5_dqcp_sp4_half_filled`；
- Hamiltonian 主体为 `GetDenIntTerms + V/U * GetPairIntTerms`；
- 包含谱、K 投影、OPE、有限尺寸分析、缓存复用、RBM/EC 和 exact-L/J-scheme 工作。

六味、`N_e=N_orb` 的 O(5) vector-model 分支（所有主要 `codex/o5-*` 性能和调参分支）不属于本次 SO(5) DQCP 物理分支，未混入提交级快照。它们的 FuzzifiED 性能优化经验可以借鉴，但不能直接继承其 Hamiltonian、生成元系数或物理结果。

## 2. 当前分支关系

```text
SO(5) DQCP 主代码仓库

codex/so5-dqcp-k-projection @ 6cf69dc
└── codex/so5-dqcp-n11-census-scale
    ├── origin 快照 @ 270683c
    └── 当前本地版本 @ a25da0f（比 origin 超前 24 个提交）

外层 exact-L/RBM 仓库

初始认证里程碑 @ 92f52fb
└── codex/rbm-exact-l-j-scheme-n9 @ aa4c77d
    └── codex/dqcp-fuzzy-sphere-extensions-n9-memory @ e55410c（当前 checkout）
```

`codex/o5-rbm-pilot` 与 `codex/so5-dqcp-k-projection` 在源仓库中都指向 `6cf69dc`，是同一提交的两个名称，不是两套不同代码。因此这里只保留一次 K-projection 快照。

## 3. 归档目录结构

```text
SO5DQCP_branches/
├── so5-dqcp-k-projection_6cf69dc/
│   ├── git_snapshot/                 # 只含提交 6cf69dc 中的 SO5 DQCP 文件
│   ├── git_snapshot_6cf69dc.tar      # 同一快照的原始 git archive
│   └── BRANCH_OPTIMIZATIONS.md
├── so5-dqcp-n11-census-scale_a25da0f/
│   ├── git_snapshot/                 # 当前本地 a25da0f 的 SO5 DQCP 文件
│   ├── git_snapshot_a25da0f.tar
│   └── BRANCH_OPTIMIZATIONS.md
├── rbm-exact-l-j-scheme-n9_92f52fb/
│   ├── git_snapshot/                 # 提交 92f52fb 的精确快照
│   ├── git_snapshot_92f52fb.tar
│   ├── working_tree_extensions/      # 未提交 exact-L/FourTower 扩展
│   ├── precursor_quick_test/         # N=5/6 RBM 快速可行性测试
│   └── BRANCH_OPTIMIZATIONS.md
├── rbm-exact-l-j-scheme-n9_aa4c77d/
│   ├── git_snapshot/                 # 当前 rbm-exact-l 分支 tip
│   ├── git_snapshot_aa4c77d.tar
│   └── BRANCH_OPTIMIZATIONS.md
├── dqcp-fuzzy-sphere-extensions-n9-memory_e55410c/
│   ├── git_snapshot/                 # 当前外层 checkout 的精确快照
│   ├── git_snapshot_e55410c.tar
│   └── BRANCH_OPTIMIZATIONS.md
├── initial/
│   └── dqcp_reproduction/            # 源仓库未提交的 DQCP 代码与产物原样副本
├── shared_artifacts/
│   └── remote_results/               # 已下载的 DQCP 集群结果
├── TRANSFER_MANIFEST.csv              # 逐文件大小与 SHA-256
└── TRANSFER_VERIFICATION.md           # 迁移校验结果
```

整理采用“复制并保留原件”的方式，没有删除或移动原仓库文件。这避免破坏现有 Git worktree、绝对缓存路径和已经通过哈希验证的结果引用。

## 4. 分支总览

| 分支 | 提交 | 核心 Julia 内容 | 已完成内容 | 推荐用途 |
|---|---|---|---|---|
| `codex/so5-dqcp-k-projection` | `6cf69dc` | DQCP 专用生成元拟合、K†K、投影态、projected OPE | N=5--8 K 投影和实际投影态 OPE；T' 识别；模型和数值质量门 | 已验证的低 N 谱/K/OPE 基线 |
| `codex/so5-dqcp-n11-census-scale` | `a25da0f` | cache-aware external OPE、F/G tensor 分量、N=6--10 adapter、signed complex K2 | 继承 K-projection；完成缓存驱动外部 OPE 实现和大量物理/兼容性修复；N=10 tensor 投影绑定 | 当前 SO5 DQCP Julia 开发主线 |
| RBM/EC 初始认证里程碑 | `92f52fb` | affine sparse RBM、四态 EC、完整空间残差证书 | N=9 m-scheme 固定扇区 v3；rank-3 ground RBM 和 rank-18 EC | 历史基线与对照 |
| `codex/rbm-exact-l-j-scheme-n9` | `aa4c77d` | N=9 BlockLazy exact-L、compact C×D8、rank-4/rank-16 RBM/EC、外层 solve 并行 | N=4/6/8/9 validation ladder；14,238 维 compact N=9；独立 FuzzifiED 五态交叉核对 | 完整 exact-L N=9 功能基线 |
| `codex/dqcp-fuzzy-sphere-extensions-n9-memory` | `e55410c` | 通用 ExactLKKCore、DQCP adapter、有界并发、工作区复用和构造对象释放 | jobs 2277--2288；c1/c2/c4/c5 三重复缩放；内存申请收紧 | 当前 exact-L/RBM 性能主线 |

每条路线的详细实现、验证数字和能力边界见对应目录中的 `BRANCH_OPTIMIZATIONS.md`。

## 5. 三条路线解决的问题不同

### 5.1 K-projection 路线：解决“态是谁”

`so5-dqcp-k-projection` 不以加速 ED 为主要目标。它在 DQCP 自己的态上重建近似共形生成元，计算 `K†K`，从简并或近简并的 Hamiltonian 态中识别 primary/descendant，并把投影后的态用于 OPE。主要价值是避免仅按能量排序误认高阶 primary。

### 5.2 N11/external-OPE 路线：解决“怎样复用已有深谱缓存得到缺失三点函数”

`so5-dqcp-n11-census-scale` 的 Julia 主体不是重新进行 N=11 ED。它尽可能复用 N=6--10 已有、带哈希和 sector 身份的 FuzzifiED 状态缓存，重建稀疏 operator action，补算 `lambda_SSS`、`lambda_STT`、`lambda_TTT` 等外部 OPE。它重点处理 source/target 扇区、F/G tensor 分量、复系数、相位和 Wigner--Eckart 一致性。

### 5.3 RBM/exact-L 路线：解决“怎样降低相邻耦合扫描或空间表示的成本”

`rbm-exact-l-j-scheme-n9` 包含两类互补优化：

1. 在现有 m-scheme 稀疏块中用 reduced-basis/eigenvector continuation 减少重复 diagonalization；
2. 用 exact total-L 四塔表示直接缩小向量空间。

`92f52fb` 首先完成第一类 m-scheme RBM/EC 认证。`aa4c77d` 随后把第二类推进到 N=9：完成 213,944 维 additive exact-L、14,238 维 compact `C+ W+++`、BlockLazy action、rank-4 ground RBM 和 rank-16 four-state EC。`e55410c` 再把这套 N=9 后端抽象为通用 core + DQCP adapter，并认证 c1/c2/c4/c5 有界并发与内存收紧。

## 6. 已转移的共享 DQCP 产物

`SO5DQCP_branches/shared_artifacts/remote_results` 包含从原技术学习仓库复制的四组明确 DQCP 结果：

- `clusterseu_prod_20260905_kk_n9_projected_ope`：N=9 projected OPE；
- `clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3`：N=10 缓存驱动 projected OPE，含 `SUCCESS`、`VALIDATED`、投影系数、K2 谱和校验文件；
- `atlas_v6`：N=6--10 full-spectrum atlas；
- `plans_v6`：full-spectrum/K 投影计算计划与 multiplet membership。

目标根目录原有的下列产物继续作为当前分支的旁证，没有重复删除或覆盖：

- `optimization/stage_c_v4/`：N=6--10 full spectrum 与 projected-OPE Stage-C 结果；
- `optimization/n10_publication_bundle_20260909_939818f/`：N=10 publication bundle；
- `optimization/n10_coupling_assessment_20260909_939818f/`：N=10 coupling assessment；
- `optimization/blind_vst_20260909/`、`blind_vst_20260910/`：target-blind V/S/T 分析；
- `optimization/n10_heavy_basis_benchmark_20260906_v3` 至 `v6`：N=10 basis 构造与资源诊断；
- `optimization/sqrt_n_extrapolation_20260910/`：有限尺寸横轴敏感性分析；
- `optimization/rbm_exact_l_j_scheme_n9_20260913/`：N=9 RBM、exact-L oracle 和集群回执原位置。

## 7. 提交内容与工作区内容的边界

必须保留以下区分：

- `git_snapshot` 是指定提交的精确、可追溯内容；
- `legacy_worktree_snapshot...` 来自源仓库的脏工作区，包含大量未提交代码、测试输出、图、CSV 和中间数据；
- `working_tree_extensions` 是外层 RBM 分支之后继续开发、尚未提交的 FourTower exact-L 代码；
- `shared_artifacts` 是下载的计算结果，不代表其生成代码一定已包含在同一个 Git 提交中。

`working_tree_extensions` 只对应 `92f52fb` 时点。其主要内容后来已在 `aa4c77d` 固化；继续使用时应优先选择提交级新快照，而不是旧的未提交副本。

不得把后三类直接描述成已由对应 commit 固化的产物。

## 8. 快照完整性

| 快照 | SHA-256 |
|---|---|
| `git_snapshot_6cf69dc.tar` | `0D8EABA3C42DD56ABDD95D114E682ABC48732FECED4E9960C18E5229A38650ED` |
| `git_snapshot_a25da0f.tar` | `6090F9052C4A7A95883441D85C2ABC91E76F66B672CB75C64370D108C0320691` |
| `git_snapshot_92f52fb.tar` | `CE97677E1C9A475295430E89378012D36344B9FDFB9BFB73D60808A0C3BBE9E3` |
| `git_snapshot_aa4c77d.tar` | `6CB0E0B2906E7FB95F17C181495CF54A232EA97C0A3343574618CA19A8166EC5` |
| `git_snapshot_e55410c.tar` | `FFCA937C91CF35C3F4724956DF4EDC3B81AB5D56230EBEC2E24A9FBA52BCAC1D` |

五个 `git_snapshot` 均检查为不包含 `dqcp_reproduction/o5_run`，因此没有把六味 O(5) vector-model Julia 代码混入独立 SO(5) DQCP 快照。

## 9. 当前使用建议

1. 低 N 已验证的 DQCP K 投影和 projected OPE：从 `so5-dqcp-k-projection_6cf69dc/git_snapshot` 开始。
2. 新的外部 OPE、缓存复用和 N=10 tensor 工作：从 `so5-dqcp-n11-census-scale_a25da0f/git_snapshot` 开始。
3. 当前 N=9 exact-L/RBM/EC 与资源优化：使用 `dqcp-fuzzy-sphere-extensions-n9-memory_e55410c/git_snapshot`。
4. 需要功能完整但尚未加入最新 scaling 抽象的基线：使用 `rbm-exact-l-j-scheme-n9_aa4c77d/git_snapshot`。
5. `rbm-exact-l-j-scheme-n9_92f52fb` 只作为 m-scheme RBM/EC 初始认证和演化历史；其 `working_tree_extensions` 已被后续提交取代。
6. `legacy_worktree_snapshot` 只用于恢复旧计算和核对历史产物；新开发不应直接在其中继续堆叠。
