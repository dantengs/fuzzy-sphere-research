# SO(5) DQCP 物理模型仓库 (so5-dqcp-fuzzy-sphere) 分支全景与物理指南

更新日期：2026-09-17  
对应代码库：`X:\research\SO5 DQCP fuzzy sphere`

## 1. 仓库定位与物理图景
本仓库专精于去局域化量子临界点（Deconfined Quantum Critical Point, DQCP）在模糊球几何上的微观哈密顿量与共形能谱求解。
核心采用四塔耦合（Four-Tower SO(5) Representation）表象，结合点群与粒子-空穴空间反演对称性（C/P 对称性），在微观层面构造具有完整 $\mathrm{SO}(5)$ 涌现对称性的临界自旋-电荷耦合系统。

---

## 2. 分支深度物理与优化解析清单

### 1. **`codex/dqcp-fuzzy-sphere-extensions-n9-memory`** (Tip Commit: `e55410c`)
- **物理目标**：
  在 $N=9$ 尺寸下（全空间 $\dim = 213,944$），完成紧凑轨道基底（$\dim = 14,037$）的共形态谱提取与有界并发标度验证，确保临界耦合点 $\theta = -0.915$ 处的能量收敛性。
- **优化目标**：
  提出有界并发（Bounded-Concurrency）内存控顶方案。针对四塔跃迁张量在多线程下的瞬态开销，引入收缩任务（`BlockTask`）分块，将 $N=9$ 的求解峰值内存成功压制在 5.10 GB 内，杜绝了无界线程导致的内存尖峰。

### 2. **`codex/rbm-exact-l-j-scheme-n9`** (Tip Commit: `aa4c77d`)
- **物理目标**：
  探究四塔角动量 $J$-scheme 耦合下的自适应降阶基底（RBM）表示能力，检验 $N=9$ 体系是否能由小空间精确基底张成连续参数谱。
- **优化目标**：
  实现 8 线程（Julia-8）环境下的外层多线程收缩调度（`test_exact_l_outer_threads.jl`），优化群论块乘法的局部访存模式，建立标准基准测试规约（`BENCHMARK_SPEC.md`）。
