# Phase 1c + Phase 3 合并设计：压缩基底上的 KK/OPE 管线 × lazy action × fork-join 治理

日期：2026-09-16。状态：设计定稿，待实施。前置：Phase 1a（bf86cde）、Phase 1b（81ac71b）
已完成；集群战役 2439/2441/2442 在跑（N=10 验收、甜区、N=9 对照）。

## 0. 为什么合并

三件事共享同一个内核——**全空间稀疏作用的一次并行执行**：

1. Phase 1c 需要在大 N 下算压缩基底间的矩阵元 ⟨f|O|i⟩ = (W_t f)† O (W_s i)，
   其中 O（生成元候选、插入算符）在 N=10+ 不宜物化 W_t†OW_s；
2. Phase 3 的 lazy action 是全空间 H 的免物化 matvec；
3. fork-join 治理（128/256 核 ED 回退，甜区重测已证实机制未除）要重写
   matvec 的并行结构为单区域、有界任务数。

分开做会写三遍 matvec；合并后 lazy action 是唯一新内核，1c 的 lazy 矩阵元
是它的调用方，fork-join 治理是它的并行结构属性。

## 1. 数据 schema（1c 的存储约定）

压缩扇区结果沿用现有 `<sector>.jls` 结构（E, V, metadata），差异：

- `metadata.basis = "flavour_hw"`，`metadata.casimir`（0.0 单态 / 2.0 vector），
  `metadata.full_dim`（原 exact-L 维数）；
- V 是压缩空间向量（dim ≪ full_dim）；
- isometry W 单独存 `operators/o5_L{L}_q1{q1}_q2{q2}_p{parity}_hw.jls`
  （与现有 operator checkpoint 同目录、同命名扩展），含 filter 元数据
  （degree、tol、residual、probe 估计）以便复核；
- 物理公式（截断 E0+4.5/alpha、delta_target、KK、OPE 拟合、guard 规则）
  逐行不变——它们只依赖 (E, V, 矩阵元)，不依赖基底表示。

## 2. 矩阵元的两种形态

- **N ≤ 9（含）**：压缩维度 ~10²–10³，直接物化 O_comp = W_t† O W_s
  （`flavour_hw_transition` 已实现），下游 `scalar_projection`/`ope` 代码
  零改动，只需把 StateSet 换成压缩版。
- **N ≥ 10**：lazy 对。`matrix_elements(O, s, t)` 替换为逐对计算
  m_ij = dot(W_t * t.V[:,j], apply(O, W_s * s.V[:,i]))。
  每对成本 = 2 次 isometry GEMV + 1 次全空间作用（稀疏或 lazy）。
  生成元候选有 3 个算符 × 源/目标各 ~10² 态：~10⁴ 对 × ~10¹⁰ flops ≈
  分钟级，可接受；且天然按对并行。

## 3. lazy action 设计（唯一新内核）

`LazyO5Action`（models/O5Vector/src/lazy_action.jl，新文件）：

- matvec 复用 `fill_columns!` 的值计算路径：对输出向量每个列块，
  重跑"通道查表 + RME 乘积 + k-way merge 求和"累积进 y，
  与 arena 物化路径**共享同一份内核代码**（物化 = 内核 + CSC 写出；
  lazy = 内核 + 直接 axpy 进 y）。逐位一致性校验即"同一内核两种输出
  模式差分为零"，N=4/5/6 全扇区校验；
- **单并行区域**：每次 matvec 一个 `@sync`+`@spawn` 组，worker 拥有
  不相交输出列切片，端到端完成该切片的查表-收缩-归约；每次 matvec
  恰好 1 个屏障（对照 DQCP 现状 5 个）；
- **任务数上限**：worker 数 = min(请求核数, 64)（甜区实测上限），
  超出核数空闲——这是回退根因分析方案 1 的落地，128/256 核下
  调度开销不再随 T 增长；
- 内存：RME/角动量缓存（只读共享）+ 每 worker arena（复用）+
  x, y。H 存储为零。N=10 全空间 lazy matvec 预计 ~0.3–1 s@64c
  （重算 vs 查表的实测比值待测），N=11 全扇区因此可行；
- 与压缩基底串联：y = W†(LazyH(W x))。W 的 GEMV（30 GB 读）
  在 64 核内存带宽下 ~150 ms，占主导但可接受；N=11 起 W 也需
  迭代/分块（列入 N=12 评估，不在本期）。

## 4. fork-join 治理的验收预期

甜区重测（2441）确认：arena 后 ED 的 128/256 核回退原样保留
（1.19 s / 6.24 s vs 64 核 0.148 s），机制 = 每 matvec 5 屏障 ×
无界任务数。lazy action 落地后重测同一 scaling 曲线，验收标准：

- 128 核 ED ≤ 2× 64 核时间；256 核 ≤ 4×（当前为 8× / 42×）；
- 若达标，生产核数上限可从 64 放宽到 128；
- DQCP 侧同一治理（5 区域合并）沿用本设计的单区域结构，另行排期。

## 5. 实施顺序（每步独立可验）

1. **1c-a schema**：compressed_sector.jl 的 run 输出改为 §1 schema
   （W checkpoint + basis 元数据）；N=6/7 回归（与现有 jls 结构 diff）。
2. **1c-b 物化路径接入**：n8/n10 pipeline 的 model_preparation 增加
   `compressed=true` 分支：prepare_flavour_hw + 压缩 StateSet；
   N=4 四扇区 KK/OPE 端到端与现行单进程结果对照（沿用 2410/2411
   的验证方法，阈值 1e-15）。
3. **3-a lazy 内核**：LazyO5Action + 逐位校验（N=4/5/6 全扇区 matvec
   diff=0 vs arena 物化）+ N=9/10 matvec 计时。
4. **3-b 甜区复测**：lazy 版 ED scaling（验收 §4）。
5. **1c-c lazy 矩阵元**：N=10 四扇区压缩管线完整重跑（KK/OPE/
   RBM/Casimir 全分析），与 N=8 物理结论对照。

依赖：1c-a/b 不依赖 3；3-a 是 1c-c 在大 N 的前置。
风险：lazy matvec 若比物化慢 >5×，N=10 保留物化 H（32 GB 可承受），
lazy 仅用于 N=11+；该决策点在步骤 3-a 的计时结果。
