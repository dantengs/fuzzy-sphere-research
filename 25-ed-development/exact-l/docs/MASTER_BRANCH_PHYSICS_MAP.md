# 模糊球物理计算全分支体系技术演进全景总图 (Master Branch Physics Map)

本文档系统性梳理 `X:\research\fuzzy-sphere-physics-core-kimi` 仓库从最初单体基线到当前生产版本的**全部分支演进脉络、物理优化机制、数学公式及实测失败归因**。

---

## 一、 全分支演进与物理优化一览表

| 序号 | 分支名称 (Branch) | 对应标签/基线 | 核心物理/数学方案 | 物理收益 | 致命瓶颈/失败归因 | 详尽审计文档 |
| :---: | :--- | :--- | :--- | :--- | :--- | :--- |
| **1** | `baseline-legacy-archive` | 原始基线 | 单体式 KrylovKit/Arpack 稀疏对角化 | 确立早期物理参照谱 | 缺乏张量解耦，$N=9$ 稀疏度丧失，内存与算力指数爆炸 | [`BRANCH_AUDIT_BASELINE_LEGACY.md`](BRANCH_AUDIT_BASELINE_LEGACY.md) |
| **2** | `codex/fuzzy-sphere-physics-core` | 初始内核分层 | 模块化角动量信道与四粒子 Fock 空间抽象 | 解耦物理代数与模型算符 | 未解决非阿贝尔对称性投影问题，高维大空间无法求解 | [`BRANCH_AUDIT_PHYSICS_CORE.md`](BRANCH_AUDIT_PHYSICS_CORE.md) |
| **3** | `codex/fuzzy-sphere-physics-core-kimi` | 多模型集成 | `FuzzySphereCore` + `O5Vector` + `SO5DQCP` 多模型统一接口 | 统一模型定义，支持多模型测试 | `build_block_lazy_sector` 组装阶段单线程循环耗时严重 | [`BRANCH_AUDIT_KIMI_UNIFIED.md`](BRANCH_AUDIT_KIMI_UNIFIED.md) |
| **4** | `codex/fuzzy-sphere-physics-core-kimi-ds` | `baseline-pre-gemini` | **切比雪夫多项式滤波 + 全局等距压缩矩阵 W** ($W^\dagger H W$) | 严格滤除非目标 Casimir 杂质态 | **240 GB W 内存墙**：$N=11$ Stress 扇区光 $W$ 自身就占 240 GiB，全系统 > 450 GiB 爆内存 | [`BRANCH_AUDIT_KIMI_DS_CHEBYSHEV.md`](BRANCH_AUDIT_KIMI_DS_CHEBYSHEV.md) |
| **5** | `codex/fuzzy-sphere-physics-core-kimi-ds-gemini` | `v0.2.0-unified-optimizations` | **全空间谱移位罚项法** ($\mathcal{H}_{\text{eff}} = H + \mu C_2$) + RealNeutral | 消除 240 GB $W$ 矩阵，中性扇区内存减半 | **病态条件数与假收敛**：$\mu$ 小则矢量态漏入，$\mu$ 大则残差高达 107.8 假收敛 | [`BRANCH_AUDIT_GEMINI_V020.md`](BRANCH_AUDIT_GEMINI_V020.md) |
| **6** | `codex/fuzzy-sphere-v0.4.0-zero-alloc-memory-sync` | `v0.4.0` / `v0.4.1` (当前基线) | **小空间联合 Rayleigh-Ritz 投影** + 零内存分配 + 断点保护 | 消除 BLAS 单核瓶颈与全空间显式加罚，建立断点保护与质量门禁 | 13 通道同时常驻打爆 384 GB 物理内存 (Stress 被 OOM 强杀)；小空间依然残留 $\mu$ 罚项导致杂质泄漏 | [`BRANCH_AUDIT_V040_ZERO_ALLOC.md`](BRANCH_AUDIT_V040_ZERO_ALLOC.md) |

---

## 二、 关键物理优化机理深度剖析

### 1. 为什么“切比雪夫滤波 + W 矩阵”被废除？
- **物理构想**：利用多项式 $P_m(C_2) = \sum_k c_k T_k(C_2)$ 强力衰减非 Singlet 能量本征态，提取投影基底 $W$。
- **崩溃根因**：$W \in \mathbb{R}^{83.67\text{M} \times 360}$ 无法在内存中常驻。8300 万维下的巨型矩阵存储超出了常规超算单节点物理容量。

### 2. 为什么“全空间罚项法”彻底破产？
- **物理构想**：定义 $\mathcal{H}_{\text{eff}} = H + \mu C_2$。如果一个态不是 Singlet ($C_2 > 0$)，其能量被人工抬高。
- **失败根因**：
  1. $H$ 本身的能量展宽大于 $\mu C_2$。$C_2=2$ 的矢量态物理能量可能比 $C_2=0$ 的单态低很多，小罚项根本无法改变其能量排序；
  2. 增大 $\mu$ 导致矩阵极其病态，Krylov 迭代陷入虚假停滞，产生高达 107.8 的残差。

### 3. 当前任务为什么失败？
- **Stress 扇区 (Job 2521)**：在全空间计算 $C_2$ 时一次性在内存中构建了全部 13 个伴随荷跃迁扇区，瞬时内存突破 317 GiB 触发内核 OOM Killer；
- **Scalar 扇区 (Job 2520)**：未经预滤波的 72 维小基底无法捕获纯单态，小空间内部残留的 $\mu=3$ 罚项无法消除 $C_2=2$ 矢量态污染（Casimir 偏差 2.001，残差 10.77）。

---

## 三、 下一步唯一正确架构：流式零空间投影 (Streaming Nullspace Projection)

1. **全空间纯 H Krylov 展开**：全空间不碰 $C_2$，内存严格锁死在 32~48 GiB；
2. **13 通道流式借还**：单个通道现算现用，计算小内积矩阵块后立即彻底释放内存；
3. **小空间精确代数 SVD**：在 $72 \times 72$ 微型矩阵上做严格的 SVD 零空间截断，数学上 100% 杜绝杂质态。
