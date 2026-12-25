# `codex/so5-dqcp-k-projection` 分支优化说明

## 分支身份

- 固定提交：`6cf69dcfa098160a646ac9f014f343f737becc12`
- 提交标题：`results: add projected DQCP OPE through N8`
- 源仓库中的别名：`codex/o5-rbm-pilot` 也指向同一提交
- 模型：四味、半填充 `so5_dqcp_sp4_half_filled`
- 归档：`git_snapshot/`

本分支是项目中第一条明确把六味 O(5) vector model 与四味 SO(5) DQCP 分开的 Julia 物理分支。它的优化重点不是底层 SpMV 性能，而是生成元构造、态识别、K 投影和 OPE 物理正确性。

## Julia 文件及职责

### `dqcp_k_projection.jl`

主计算程序，完成以下工作：

1. 构造四味 DQCP 模型，强制检查 `nf=4`、`Ne=2*N_orb`、Sp(2) 配对矩阵和注册的逐尺寸 `V/U`；
2. 用 `Ne`、`Lz`、两个 Cartan charge 和离散对称性构造 FuzzifiED sector；
3. 对角化 Hamiltonian，并用 `L²`、`C2_Sp`、parity 和 sector 标签识别态；
4. 从局域 density-squared 与 symplectic-pair-squared 构造 DQCP 自己的生成元候选；
5. 拟合生成元、归一化 `S -> ∂S` 矩阵元并计算 `K†K`；
6. 在 singlet、vector 5、tensor 14 通道中投影低 K² 模式；
7. 输出生成元系数、K² 谱、sector diagnostics、summary 和投影上下文。

### `dqcp_projected_ope.jl`

使用实际 K 投影态而不是最近能量本征态计算 OPE：

- `f_phi_phi_S`；
- `f_phi_phi_J`；
- `f_phi_phi_T`；
- `f_phi_phi_stress`；
- 第二个 tensor scalar primary `T'` 的能量与 OPE。

程序同时计算 forward/backward 方向，检查共轭、归一化、投影变换和简并子空间一致性。

### 测试

- `test_dqcp_k_projection.jl`：模型身份、CLI、拟合门、pair branch 和 K² 基本逻辑；
- `test_dqcp_projected_ope.jl`：投影态、OPE 共轭和变换一致性。

## 主要优化内容

### 1. 从 O(5) vector generator 改为 DQCP 原生 generator

旧六味模型的生成元候选和拟合系数不能用于四味 DQCP。本分支重新使用 DQCP 的局域 density² 与 symplectic-pair²，并把 gradient 项降为可选敏感性测试。这样避免了跨模型迁移导致的错误共形分类。

### 2. 用强制 affine match 固定 microscopic Hamiltonian 约定

程序把局域积分产生的 operator 与 FuzzifiED 的 `GetDenIntTerms`、`GetPairIntTerms` 做作用级仿射匹配。尤其针对 FuzzifiED 1.3.0 `GetPairingObs` 默认 monopole-charge 分支的符号不一致，显式使用 `mom_incr=false`。匹配残差超过 `1e-8` 时停止，不写出 K 谱。

### 3. 生成元拟合由 fail-open 改为 fail-closed

拟合必须同时通过：

- Gram 满秩；
- 条件数小于默认 `1e5`；
- 真空泄漏不退化；
- `phi` 和 `T` 后裔 holdout fidelity；
- 无非有限值和必要残差门。

若失败，程序保留 raw DQCP generator，并写明 `raw_dqcp_generator_retained_fit_rejected`，不会为了得到更小训练误差而发布不可辨识系数。

### 4. 从能量排序升级为 K†K 子空间投影

K 投影能够在近简并能量本征态中寻找 primary 线性组合。它改变的是分类和态混合，不修改 Hamiltonian 本征值。对高阶 `T'`，这一步尤其重要：`T'` 是相邻 tensor eigenstates 的混合，不能用单一 raw candidate 的 OPE 替代。

### 5. 增加 target-cutoff closure

每个通道同时保存被保留的最大 K²、未保留的最小 K²和 closure margin，避免 `target_states` 截断恰好切开候选 primary 子空间。

## 已完成的数值内容

- N=5--8 的默认两候选生成元拟合均通过；
- N=4 smoke 的 Gram rank 为 `1/2`，正确拒绝拟合并保留 raw generator；
- N=5 三候选 gradient 方案虽降低泄漏，但条件数约 `6.88e5`，正确拒绝；
- N=5--8 的 `S/J/T/stress` 投影 OPE 与原结果在机器精度内一致；
- 新增 `T'` projected OPE；
- forward/backward 最大共轭误差约 `8.89e-16`；
- N=5--8 默认运行的最大 Hamiltonian residual 约 `7.53e-10`；
- 模型边界与 CLI 测试在当时记录为 `17/17 PASS`。

代表性 projected OPE：

| N | `f(phi phi S)` | `f(phi phi T)` | `Delta(T')` | `f(phi phi T')` |
|---:|---:|---:|---:|---:|
| 5 | 0.144803771 | 1.132324816 | 4.508122198 | 0.031423837 |
| 6 | 0.158967003 | 1.151504391 | 4.449729870 | 0.039975099 |
| 7 | 0.169681063 | 1.164471367 | 4.409099877 | 0.046658347 |
| 8 | 0.178218007 | 1.173775895 | 4.381461452 | 0.052041259 |

## 产物

`git_snapshot/dqcp_reproduction/dqcp_k_projection/results/` 中保留：

- N=4--8 canonical/sensitivity 结果；
- `projected_ope_n5_n8.csv`；
- `projected_ope_summary.md`；
- 新旧谱、分类和 OPE 匹配表；
- primary novelty audit；
- model boundary 与 run comparison。

额外的未提交 queue-projection 代码、N=6--8 更大截断结果和后续 full-spectrum 数据位于：

`../initial/dqcp_reproduction/`

它们不是提交 `6cf69dc` 的组成部分。

## 能力边界

- 本分支完成的是 N=5--8 的有限通道 K 投影，不是完整 `ell<=3, Delta<5.5` atlas；
- higher vector scalar 不在 `phi x phi` OPE 中，需要不同外态或算符；
- `T'` continuum 仍需要更高 N 和系统有限尺寸分析；
- generator 改善不能单独证明 DQCP 是真实幺正 CFT；
- 若需要 N=9/N=10 缓存、external OPE 或最新复系数修复，应转到 `so5-dqcp-n11-census-scale_a25da0f`。

