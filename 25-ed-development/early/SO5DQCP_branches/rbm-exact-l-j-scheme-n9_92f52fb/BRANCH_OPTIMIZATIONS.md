# `codex/rbm-exact-l-j-scheme-n9@92f52fb` 初始认证里程碑

## 分支身份

- 仓库：目标目录外层 Git 仓库
- 固定提交：`92f52fb8e74b56994288bf3a69cf76693aff55b1`
- 当时分支：`codex/rbm-exact-l-j-scheme-n9`
- 当前同名分支 tip：`aa4c77de2c14baedab292136149c17bab5582105`
- 模型：四味、半填充 SO(5) DQCP
- 生产测试：N=9、`Ne=18`
- 固定扇区：`q00_P+_W+++_Ry+`，FuzzifiED labels `[1,1,1,1,1]`

这是外层仓库有意保持很窄的初始认证提交。它没有把此前大量未提交的 DQCP 工作区一起纳入提交，而是只固化 N=9 m-scheme RBM/EC、exact-L oracle、结果和审阅证据。后续生产级 FourTower N=9 代码已固化在相邻的 `rbm-exact-l-j-scheme-n9_aa4c77d` 和 `dqcp-fuzzy-sphere-extensions-n9-memory_e55410c` 快照中。

## 已提交 Julia 代码

### `RBMCore.jl`

与 FuzzifiED 解耦的 reduced-basis 核心：

- 增量正交化快照块；
- 构造 `Q' H0 Q`、`Q' H1 Q`；
- 求解低维 affine Ritz 问题；
- 由正交补 Gram 块计算低成本残差证书；
- 直接完整空间残差；
- principal-subspace fidelity；
- online timing。

### `dqcp_rbm_ec_benchmark.jl`

FuzzifiED 物理驱动，主要优化如下：

1. 将 `Hden` 与 `Hpair` 合并为一个 union sparse pattern；
2. 查询新耦合时只更新数值系数，不重建 `OpMat`；
3. 分别训练 ground-state RBM 和 four-target eigenvector continuation；
4. 在 query grid 上用 residual-greedy 自动增加快照；
5. 在两个不属于训练网格的 deterministic holdout coupling 上做完整 ED；
6. 检查能量、态/子空间 fidelity、残差、Ritz 上界、正交性和条件数；
7. 用两端点独立构造的 FuzzifiED operator action 验证 affine 表示；
8. 保存 CSV/TOML、SHA-256、timing、RSS 和 deployment receipt。

### 测试与执行副本

- `test_rbm_core.jl`：18 个 package-independent 单元测试；
- `export_fuzzified_n4_terms.jl`：导出 N=4 literal FuzzifiED Terms，供 exact-L oracle 使用；
- `results/n9_cluster_receipts*/deployment_*`：集群实际执行过的 Julia driver/core/config 副本。

## RBM/EC 优化逻辑

### 1. Affine sparse operator 复用

DQCP 的扫描 Hamiltonian 写为

```text
H(V) = Hden + V Hpair.
```

程序把两个稀疏矩阵的索引集合合并一次，之后通过 `activate!` 更新 union pattern 上的值。ARPACK 求解和 residual action 共用同一可变 `OpMat`，避免在九个或更多耦合点重复执行大规模 sparse assembly。

### 2. Residual-greedy 快照选择

先从少量耦合快照建立 reduced space，再在查询网格中寻找最大认证残差点并增加 exact snapshot，直到残差低于门槛。这样 rank 由 Hamiltonian manifold 的实际复杂度决定，而不是预先固定为查询点数。

### 3. 单态与多态路线分开

- ground RBM：每个快照只取基态，当前 N=9 rank 为 3；
- multistate EC：每个快照保留六态，为四个目标态提供边界保护，最终 rank 为 18。

两条路线分别计时和认证，因此不能把 ground-state 加速套用到 EC。

### 4. 完整空间残差证书

低维 Ritz residual 不是唯一依据。程序同时计算完整 m-scheme 空间的直接 `Hψ-Eψ`，并比较 reduced certificate 与 direct residual。所有 holdout 还执行完整 sparse ED。

### 5. Hardened v3 物理门

相对 v2，v3 关闭了两个重要漏洞：

- 不再只在单个耦合验证 affine action，而是在扫描区间两个端点分别独立装配，并各使用两个确定性 probe；
- holdout 求五个 exact states，显式要求第四/第五态能隙大于 `1e-6`，保证 four-state fidelity 不被截断边界污染。

## N=9 已验证结果

cluster-example job 2189 的结果：

| 指标 | 结果 |
|---|---:|
| m-scheme block dimension | 942,277 |
| diagonal configurations | 29,549,824 |
| affine union nonzeros | 150,467,850 |
| shared sparse setup | 288.969 s |
| process peak RSS | 10.385 GiB |
| endpoint affine-action mismatch | `6.05e-16` |
| ground RBM rank | 3 |
| ground worst query residual | `1.77e-9` |
| EC rank | 18 |
| EC worst query residual | `3.34e-9` |
| holdout max energy error | `6.04e-14` |
| minimum four-state subspace fidelity | `0.9999999999999967` |
| minimum fourth/fifth-state gap | `0.546222` |

计时结论：

- 九次 sparse ground-state ED：`35.180 s`；
- RBM offline + 九点 online：`10.961 s`；
- 排除共享 setup 后：`3.2096x`；
- 包含首次共享 setup：`1.0807x`；
- 已训练后的九点 online-only：约 `1807x`。

因此准确结论是：rank-3 ground RBM 已可用于测试过的固定扇区和短耦合窗口；它不是 cold-start、全 sector 或 OPE 加速结论。

## Exact-L oracle（提交内）

提交内的 Python oracle 和 Julia Terms export 完成：

- N=9 exact-L discrete character census；
- 同一 `q00_P+_W+++_Ry+` block 从 942,277 个 m-scheme states 降为 14,238 个 exact `L=0` states，向量维数比 `66.18x`；
- N=4 full-DQCP oracle 与 FuzzifiED Hden/Hpair term keys、系数、Hermiticity、rotation 和 pair-transfer 一致。

这些结果只证明 representation opportunity 和小 N oracle，不等于提交内已经存在生产 exact-L Hamiltonian backend。

## `working_tree_extensions` 中的未提交 FourTower 后端

### `exact_l_backend/FourTowerDQCP.jl`

工作区扩展已经实现：

- 单 tower highest-weight 和 reduced matrix elements；
- `(1,3)|(2,4)` four-tower coupled basis；
- cluster pair projector；
- 跨 cluster density 的 Pandya reconstruction；
- `24 -> 13` pair transfer 以及代数 adjoint；
- dense ScalarTask、matrix-free、packed CSC 和 lazy transition table；
- 独立 global-Fock/literal FuzzifiED truth action；
- Lanczos low-energy solver。

验证状态：

- N=4：完整 26 维 exact-L block 与 literal FuzzifiED Terms 的 Hden/Hpair/谱一致；
- N=6：556 维 reduced block 通过独立 m-scheme two-probe action regression；
- N=8：26,452 维、17,352 个 FourChannels，首次覆盖 alpha multiplicity；显式约 7300 万 ScalarTask 路线因约 8.69 GB 内存未保留，改为约 1.07 GB packed CSC；
- N=8 `Hden-0.915 Hpair` matvec 约 `0.0837 s`，160-step reorthogonalized Lanczos 约 `16.6 s`。

### `rbm/FourTowerRBMAdapter.jl`

提供统一 `ExactLBackend` 接口，把 FourTower 的 Hden/Hpair matrix-free callback 接到 `RBMCore`：

- N=6 dense-exact adapter；
- N=8 packed/Lanczos adapter；
- 可注入未来 N=9 lazy callback；
- exact snapshot solve、残差和 EC training。

当前 adapter 对 N=9 主动报错：N=9 lazy action 尚未正式接入和验证。

## `precursor_quick_test`

这是 2026-09-12 的 N=5/6 ground-RBM 可行性代码，早于正式 N=9 driver：

- N=5 小块查询不足，setup-inclusive 性能未通过；
- N=6、161 个点、rank 5，setup-inclusive 约 `2.15x`，证明密集扫描有价值；
- 没有认证多态、K†K、OPE 或内存峰值。

它作为算法演化旁证保留，不应作为当前生产入口。

## 能力边界

- ground RBM ready：仅限测试过的 N=9 固定 sector 和短耦合窗口；
- multistate EC accuracy ready：是；
- multistate EC performance ready：否，缺完整九点四态 sparse-ED timing baseline；
- exact-L N=4/6/8 工作区后端：对声明测试通过；
- exact-L N=9 production ready：否；
- 未覆盖其他 sector、K†K、OPE、SO(5) copy resolution 或 continuum；
- `working_tree_extensions` 尚未提交，使用前应建立独立 commit 和回归基线。

## 产物位置

- 提交级源代码与 v2/v3 N=9 结果：`git_snapshot/optimization/rbm_exact_l_j_scheme_n9_20260913/`；
- 当前未提交 exact-L 后端：`working_tree_extensions/exact_l_backend/`；
- FourTower/RBM 接口：`working_tree_extensions/rbm/FourTowerRBMAdapter.jl`；
- 早期 N=5/6 快测：`precursor_quick_test/`。
