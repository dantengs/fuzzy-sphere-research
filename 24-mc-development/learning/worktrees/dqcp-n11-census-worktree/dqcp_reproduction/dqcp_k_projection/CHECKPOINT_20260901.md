# SO(5) DQCP K 投影检查点（2026-09-01）

## 项目状态

- Git 分支：`codex/so5-dqcp-k-projection`
- 状态版本：`dqcp-k-v4-projected-ope`
- 模型：`so5_dqcp_sp4_half_filled`
- 当前范围：本地 `N_orb=4,5,6,7,8`；没有远程任务
- OPE 状态：N=5--8 已用实际投影态完成；新增高阶 tensor primary `T'`

## 模型边界

| 属性 | SO(5) DQCP（本分支） | O(5) vector model（旧分支） |
|---|---|---|
| flavour 数 | 4 | 6 |
| 填充 | `Ne=2*N_orb`，`nu=2` | `Ne=N_orb`，`nu=1` |
| Hamiltonian | density + Sp(2) pair | density/gradient/field |
| 生成元候选 | DQCP density²、pair†pair；gradient 仅作敏感性测试 | O(5) vector 模型自己的三候选 |
| 参数与系数 | 只在 DQCP 态上拟合 | 不得转移到 DQCP |

程序在运行时检查 `nf=4`、`Ne=2*N_orb`、Sp(2) 配对矩阵和 `model_id`；六味配置会直接报错。

## 已完成计算

| 运行 | 拟合秩 | 条件数 | 真空泄漏 raw → fit | 改善倍数 | `phi/T` fit fidelity | 采用的生成元 |
|---|---:|---:|---:|---:|---:|---|
| N=4 smoke，两候选 | 1/2 | 1 | `1.808e-4 → 1.87e-30` | 欠约束，不计 | `0.999823 / 0.999936` | raw（秩门拒绝） |
| N=5，两候选默认 | 2/2 | `1.254e4` | `2.417e-4 → 3.270e-5` | 7.39 | `0.999707 / 0.999849` | fitted |
| N=5，三候选 gradient | 3/3 | `6.881e5` | `2.417e-4 → 1.451e-5` | 16.66 | `0.999691 / 0.999846` | raw（条件数门拒绝） |
| N=6，两候选默认 | 2/2 | `7.847e3` | `2.969e-4 → 8.552e-5` | 3.47 | `0.999612 / 0.999783` | fitted |
| N=7，两候选默认 | 2/2 | `6.237e3` | `3.411e-4 → 1.570e-4` | 2.17 | `0.999537 / 0.999738` | fitted |
| N=8，两候选默认 | 2/2 | `5.417e3` | `3.868e-4 → 2.444e-4` | 1.58 | `0.999471 / 0.999707` | fitted |

`N=5--8` 的默认两候选拟合均通过满秩、条件数 `<1e5`、真空泄漏不退化和 holdout
四道门。三候选 gradient 方案虽然泄漏更小，但条件数过大，不能用于物理输出。

N=4 的“失败”不是 Hamiltonian 对角化或 K 谱计算失败，而是两个候选在校准真空上的
Gram 矩阵只有秩 1。秩亏零空间能把训练泄漏压到 `1.87e-30`，但系数不唯一，属于
低 N 欠约束过拟合；程序因此保留 raw 生成元。N=4 也不是论文注册的应力调谐点，只作
显式 `V/U` smoke test。

## K†K 初步结果

在 `K²<=0.25` 下，N=5 到 N=8 的 singlet、vector 5、tensor 14 三个标量通道
都各有 2 个小 K² 模式。最低真空、S、phi、T 是预期主态；vector/tensor 的第二个小 K²
模式是较高标量 primary。与旧 Table VI 严格匹配后，它们分别对应 row 30 和 row 79，
不是旧表之外的新 family。

N=7/8 的 vector 第二个小模式为 `K²≈0.104/0.091`，下一模式为
`K²≈0.567/0.564`；tensor 下一模式为 `K²≈3.892/3.953`。小 K² 子空间与下一组模式
已有分离。singlet 通道当前只在 target closure 内保留了真空和 S，尚不能据此检查更高
singlet primary/descendant 混合。

将新投影按 `(N, ell, SO(5) rep, parity, channel ordinal)` 与旧 FFK atlas 严格合并后，
N=6--8 的 24 个可比标量模式全部同意旧 `I/P/D` 标签。低能 `phi,S,T,J,stress`
在 N=5--8 的 20 个谱值也都在 `1e-10` 门内完全回归；K 投影改变分类和简并子空间中的
态混合，不改变 Hamiltonian 本征值。完整表见 `results/matched_old_new_comparison.md`。

## 投影 OPE 结果

| N | f(phi phi S) | f(phi phi J) | f(phi phi T) | f(phi phi stress) | Delta(T') | f(phi phi T') |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.144803771 | 0.741858645 | 1.132324816 | 0.080367148 | 4.508122198 | 0.031423837 |
| 6 | 0.158967003 | 0.746717851 | 1.151504391 | 0.094545063 | 4.449729870 | 0.039975099 |
| 7 | 0.169681063 | 0.749990644 | 1.164471367 | 0.105327978 | 4.409099877 | 0.046658347 |
| 8 | 0.178218007 | 0.752681559 | 1.173775895 | 0.113898125 | 4.381461452 | 0.052041259 |

最低 S/J/T/stress 投影态与原始本征态重合，四类 OPE 的最大投影前后差为
`2.22e-15`。`T'` 是 SO(5) 14、spin 0、parity + 的第二个 scalar primary，投影时混合
两条相邻能量本征态；其 `K²` 在 N=5--8 均为数值零，因此上表 OPE 是本轮真正新增的
可比物理量。forward/backward 最大共轭误差 `8.89e-16`。

新颖性审计没有发现 Table VI 之外的新 primary family；但独立确认了旧表已标 P、此前
图谱未命名的 higher vector scalar（5，row 30）和 `T'`（14，row 79）。前者不属于
`phi x phi = 1 + 10 + 14`，不能从本轮同一个三点函数提取 OPE。

## 质量证据

- 模型边界与 CLI 测试：17/17 通过；
- 局域 density²、pair†pair 的球面积分分别与 `GetDenIntTerms`、`GetPairIntTerms`
  在固定粒子数扇区仿射匹配，残差约 `1e-15`；
- 六个扇区的最大相对 Hamiltonian 残差：N=5 `7.53e-10`，N=6 `3.56e-10`，
  N=7 `5.05e-10`，N=8 `4.84e-10`；
- 同一 8 线程、source 24/target 40 设置下，记录计算时间 N=7 `16.8 s`、
  N=8 `171.3 s`；N=8 六扇区维数最高为 `261498`，约为 N=7 的 11 倍；
- forward/backward 生成元共轭误差约 `1e-15`；
- FuzzifiED 1.3.0 的 `GetPairingObs` 默认 monopole-charge 分支存在符号不一致，本分支
  使用 `mom_incr=false`，并用上述积分匹配作为强制验证，失败时不写 K 谱。

## 尚未解决

1. 当前只投影三个标量表示通道，尚未覆盖完整 `ell<=3, Delta<5.5` 复核队列。
2. higher vector scalar 不出现在 phi-phi OPE；要计算其 OPE 需要选择允许 rep 5 的外态或微观算符。
3. `T'` 的低 N 能量方差随 N 快速下降，但最终外推仍需要更高 N 或更系统的有限尺寸模型。
4. DQCP 是赝临界近似 CFT；生成元质量改善不等价于证明存在真实幺正 CFT。

## 下一步

保持额度优先，不重复已经通过的低 N 回归。下一步应选择能耦合 higher vector scalar 的
三点函数，并逐步扩展到其余 spin/表示通道；完整谱投影按物理优先级串行进行。

## 文件

- `dqcp_k_projection.jl`：主计算；
- `dqcp_projected_ope.jl`：实际投影态与 OPE 提取；
- `test_dqcp_projected_ope.jl`：低 N 投影/共轭/变换一致性测试；
- `results/projected_ope_summary.md`、`projected_ope_n5_n8.csv`：N=5--8 OPE 总表；
- `results/primary_novelty_audit.csv`：新旧 primary family 审计；
- `test_dqcp_k_projection.jl`：模型边界与 CLI 测试；
- `results/run_comparison.csv`：统一比较；
- `results/matched_old_new_comparison.md`：严格匹配的新老谱、分类与 OPE 状态总表；
- `results/matched_spectrum_old_new.csv`、`matched_classification_old_new.csv`、
  `matched_ope_old_new.csv`：机器可读匹配表；
- `results/model_boundary.csv`：两模型边界；
- 每个 canonical run 目录：`summary.csv`、`generator_coefficients.csv`、
  `k2_spectrum.csv`、`sector_diagnostics.csv`。
