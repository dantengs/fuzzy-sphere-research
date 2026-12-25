# `codex/so5-dqcp-n11-census-scale` 分支优化说明

## 分支身份

- 基线：`codex/so5-dqcp-k-projection@6cf69dc`
- 源仓库记录的 origin tip：`270683c3f0f422789bfcbb3e75735d064c01a402`
- 当前归档 tip：`a25da0f2a41330713360c52ea9252797512ee5e2`
- 当前版本比 origin tip 超前 24 个提交
- 模型：`so5_dqcp_sp4_half_filled`
- 归档：`git_snapshot/`

分支名称来自 exact N=11 census 扩展，但对 Julia 代码而言，更准确的描述是“SO(5) DQCP full-spectrum/K-projection 之后的 cache-aware external-OPE 主线”。N=11 census 本体主要是 Python 非物化计数；它为 Julia 计算提供空间规模和内存决策依据。

## 相对 K-projection 分支新增的 Julia 模块

主要位于：

`dqcp_reproduction/dqcp_analysis/vst_blind_comparison/external_ope/`

### 通用缓存核心

- `external_ope_cache_core.jl`：定义投影态、缓存 contract、singlet isolation、输出 staging 和通用收缩；不依赖 FuzzifiED；
- `external_ope_cache_worker.jl`：调用具体 adapter，计算 SSS/STT/TTT/VVT，写机器可读结果，并把最终发布留给独立 validator；
- `external_ope_cache_worker.jl` 后续增加 Julia 1.11 world-age 修复以及 `LinearAlgebra` 显式导入。

### N=6--9 adapter

- `n6_n9_action_factory.jl`：从 DQCP microscopic definitions 重建 B00/B20、F/G tensor、vector 和共轭方向 operator action；
- `n6_n9_cached_scientific_adapter.jl`：读取 hash-bound cache、materialize signed projected legs，并向通用 worker 提供标准接口；
- `diagnose_n6_n9_tensor_components.jl`：检查 tensor F/G component overlap、能量一致性和相位锚点；
- `direct_external_ope_n6_n9.jl`：短路径 direct pilot 和阻塞原因报告。

### N=10 adapter

- `n10_cached_fg_scientific_adapter.jl`：绑定 N=10 的 weight-11、zero-sector、projected-OPE 和 K2 产物；重建微观 operator；
- `n10_microscopic_operators.jl`：冻结 N=10 所需 microscopic operator 定义；
- `n10_charged_fg_locked_inputs.toml`：绑定缓存、SHA-256、sector、state ordinal、signed coefficient 和 operator mapping；
- `clusterseu_full_spectrum_v1_adapter.jl`：完整谱缓存 inspection adapter，在 tensor component 不完备时 fail closed。

### charged F/G pilot

- `charged_fg_contractions.jl`：F/G tensor 收缩及 convention 转换；
- `charged_fg_minimal_worker.jl`：端点 cache/K2 最小计算；
- `charged_fg_manifest_preflight.jl`：提交前校验 manifest；
- 对应 Julia 测试检查收缩、source/target、禁止通道和 adapter core identity。

## 优化与修复的详细内容

### 1. 从重复 ED 改为缓存驱动的 operator action

分支优先复用已经验证的 N=6--10 state cache。adapter 根据缓存中的精确 sector 标签重建 `Confs/Basis`，再构造稀疏 operator action；不重新做已有深谱 ED，也不把 raw-state operator 转成巨大的 dense matrix。

收益：

- 避免重复最昂贵的 eigensystem 计算；
- source 和 target basis 由类型与标签显式约束；
- 可以在保留投影系数符号/相位的条件下只 materialize 必要态；
- 允许 N 和 endpoint pair 独立分片。

### 2. target-blind 状态选择

状态只能由固定 SO(5) 标签、K2 threshold、energy ordinal 和 hash-bound projection record 选择，不能读取 bootstrap 数值并按接近目标值挑态。这防止 external OPE 计算被后验答案污染。

### 3. signed complex K2 系数贯穿全链路

本分支明确禁止把投影系数变成 `abs2`。局部超前提交修复了 complex K2 coefficient assembly，并记录：

- raw state indices；
- coefficient real/imaginary parts；
- materialization phase semantics；
- K2 与 energy variance；
- projection artifact SHA-256。

这样才能在简并子空间内保留正确干涉、符号和三点函数相位。

### 4. F/G tensor component 与相位锚定

TTT/STT 不能只使用一个零权 tensor 态并假定另一个分量相同。代码显式构造：

- charged `F` component；
- diagonal zero-sector `G` component；
- `F†GF` 与 `G³` trace convention；
- F/G 能量 tie、norm tie、phase anchor 和 component-permutation gate。

N=10 后续提交把 `T_G` 绑定到 zero-sector `ell=0, C2=5` 的精确 raw state，把 `T_F` 绑定到带符号的历史 projection artifact，并物化相关投影系数。

### 5. singlet operator isolation

程序用 density-squared 与 symplectic-pair-squared 两个 microscopic candidate 的 stress/S response 解线性系统，隔离 primary singlet operator。质量门包括：

- 共同实相位；
- response rank；
- rescaling-invariant condition number `<=1e5`；
- stress cancellation；
- singlet normalization；
- candidate 重标度不改变最终 operator action。

失败时结果为 `NOT_COMPARABLE` 或明确 blocker，不会偷偷切换到更接近外部答案的 proxy。

### 6. 物理方向和 Hamiltonian 系数修复

局部 24 个提交中最重要的物理修复包括：

- charged-sector source/target 标签门；
- K2 数据复用时保持 channel identity；
- pair candidate 先按 unit strength 与 `GetPairIntTerms` 匹配，再只乘一次物理 `V0`，防止错误平方或符号变化；
- vector labels 显式传给 FuzzifiED `Basis`；
- projected-state index gate；
- N=10 tuple/sector-label vector 解析修复；
- forbidden OPE controls 与 particle-hole parity 结构零检查。

### 7. Julia 1.11 兼容性

分支修复动态 include/module adapter 的 world-age 问题，并把 contraction 放到 latest world 中运行；缓存哈希读取和 TOML locked inputs 也改为 Julia 1.11 可用路径。

### 8. 产物发布与可恢复性

worker 先写 receipt-covered staging；只有独立 validator 可以创建最终 `SUCCESS`。manifest 绑定 source commit、source-tree hash、operator-contract hash、cache hashes、basis hashes 和输出根，避免同名缓存或旧脚本被误用。

## Python/报告提供的数值旁证

### Exact census

- N=10 单进程对八进程同节点加速：counter `5.253x`；
- N=11 exact diagonal configurations：`4,226,944,256`；
- 十个 parity-pair dimension 之和：`3,170,217,276`；
- 最大 pair dimension：`528,363,490`；
- N=11 八进程 counter 约 `3.18 s`、cgroup peak 约 `118.5 MiB`。

这些数字只证明非物化结构计数可扩展，不证明 N=11 basis、Hamiltonian 或 eigensolve 可行。

### N=10 已有数据复用

旁证报告确认 N=10 full-spectrum/K-projection/OPE 管线已经完成：

- N=10 共 703 个保留能级；
- `Delta<=5.5` 内 206 个；
- 61 个 K-projection channel diagnostics 通过；
- 已有 N=10 projected OPE 结果和精确缓存 identity；
- 因此 external-OPE 代码选择复用缓存，而非重新提交 heavy ED。

## 当前状态

### 已完成

- K-projection 分支全部功能；
- cache contract 和通用 external-OPE worker；
- N=6--9 与 N=10 adapter；
- charged F/G 最小计算路径；
- N=10 projection role、F/G component 和 signed coefficient 绑定；
- source/target、phase、conjugacy、condition、forbidden-channel、hash 和非有限值门；
- Julia 1.11 兼容性修复。

### 尚未完全闭环

- 当前提交中没有一套新的 N=6--10 external `SSS/STT/TTT` 最终 publication result bundle；
- N=9 template 仍明确缺少第二个独立 cache-bound tensor leg；
- N=10 虽已在代码中绑定 `T_F/T_G` 并物化系数，但仍需要使用当前 `a25da0f` source identity 的完整执行、validator 和最终结果回执；
- 不能把 adapter inspection PASS 等同于 scientific worker 的最终 PASS；
- branch name 中的 N=11 不代表已经完成 N=11 ED。

## 归档产物位置

- 提交内代码和低 N K-projection 结果：`git_snapshot/`；
- 从旧工作区复制的 full-spectrum、队列、脚本和历史分析：`../initial/`；
- 已下载的 N=9/N=10 projected OPE、atlas 和 plans：`../shared_artifacts/remote_results/`；
- 目标根目录中的 Stage-C、N=10 publication bundle、blind VST 和 basis benchmark 继续保留在 `optimization/`。

## 推荐使用方式

本分支是继续 SO(5) DQCP Julia 开发的首选基线。新运行应使用 `a25da0f` 快照，而不是旧的 `270683c` source bundle；同时必须重新绑定部署 hash，不能把旧集群结果回执当成新代码已经执行的证明。

