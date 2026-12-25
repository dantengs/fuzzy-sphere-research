# Fuzzy Sphere Physics Core (统一物理与高性能核心库) 分支全景与物理指南

更新日期：2026-09-17  
当前统一发布版本：`v0.2.0-unified-optimizations`  
对应代码库：`X:\research\fuzzy-sphere-physics-core-kimi`

## 1. 仓库定位与架构全景
本仓库是所有前期探索（技术学习、SO5 DQCP、O5 Vector）大一统收敛后的**终极生产级物理核心库**。
实现了统一的解耦架构：
`FuzzySphereCore`（模型无关底层算子与求解器） + `models/O5Vector` + `models/SO5DQCP`。

---

## 2. 5 大主干分支与演进脉络

### 1. **`codex/fuzzy-sphere-physics-core-kimi-ds-gemini`** (最新活跃生产主分支, Commit: `cc9f3b4` / `b816b6c`)
- **物理目标**：
  实现高维模糊球全量物理量（$E_0, \alpha, \Delta_s, \Delta_\phi, \lambda_{\text{OPE}}$）从 $N=6$ 到 $N=11$ 的机器精度（$<10^{-14}$）端到端精确提取，完成 CFT 有限尺寸标度（FSS）外推。
- **优化目标**：
  - **`StressAnchor`（惩罚 Lanczos）**：利用 $[H, C_2]=0$ 对易能级排斥，消灭 $N=10$ 应力扇区 240 GB 矩阵 $W$ 内存墙，内存直降 300 倍至几十 MB；
  - **`FastChebyshev`**：`tol=1e-9` 默认轻量滤波，耗时全局缩短 28%~30%，主角度重叠度 `1.0000000000`；
  - **`RealNeutral`**：中性扇区纯实数 Float64 路径，内存与 SpMV 带宽减半（50%）；
  - **`StrippedSector` + `AtomicRME-Purge`**：DQCP 脱表扇区治理，常驻内存削减 33%~80%；
  - **`FuzzySphereCore.MemoryGovernance`**：模型无关阶段生命周期状态机与分片缓存抽象包。

### 2. **`codex/fuzzy-sphere-physics-core-kimi-ds`** (Tip Commit: `e10dc24`)
- **物理目标**：打通 P1 全扇区 KK/OPE 分析（消除能窗系统误差），完成 P2 SO(5) 多重态表示论权图与宇称交叉验证。
- **优化目标**：实现 N1 流式免物化约化矩阵元与 N2a/N2b 自适应双缓冲切比雪夫滤波，将 $N=10$ 标量滤波峰值从 365 GB 压降至 292 GB。

### 3. **`codex/fuzzy-sphere-physics-core-kimi`** (Tip Commit: `bad4d8a`)
- **物理目标**：完成双项目（O5 矢量模型与 SO5 DQCP）的代码解耦与统一 Julia 单体包目录树治理。
- **优化目标**：消除重复代码，统一 `AffineFamily` 与 `BlockAction` 抽象接口，建立自动化物理回归门禁。

### 4. **`codex/fuzzy-sphere-physics-core`** (Tip Commit: `c2c0c8c`)
- **物理目标**：最早的原生物理核心，建立基本的 Exact-L 张量收缩与基底映射。
- **优化目标**：验证在单机环境下的可编译性与基本能谱重现。

### 5. **`baseline-legacy-archive`** (只读归档分支, Tag: `baseline-pre-gemini`)
- **定位**：对接手前的原始基线代码（Commit `e10dc24`）做 100% 逐比特无改动封存，供未来随时比对与历史复盘。
