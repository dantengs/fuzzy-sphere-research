# Fuzzy Sphere 技术学习仓库 (fuzzy-sphere-learning) 分支全景与物理指南

更新日期：2026-09-17  
对应代码库：`X:\research\fuzzy sphere技术学习`

## 1. 仓库定位与物理图景
本仓库是整个项目技术探索与理论验证的发源地，完整记录了从传统高维多体对角化，到代数结构重构（Exact-L / KK 谱分解 / RBM 降阶基底法）的技术演进历史。

---

## 2. 分支深度物理与优化解析清单

### 2.1 理论突破与 Exact-L / KK 谱分解类
1. **`codex/fuzzy-sphere-extensions`** (Tip Commit: `7e0a637`)
   - **物理目标**：在柱面几何 CFT 对应下，打通无需 $M$-scheme 投影的原生 Exact-L 轨道空间与 K 投影（Kaluza-Klein 谱分解），彻底解决传统多体基底在非零角动量下的基底混淆问题。
   - **优化目标**：设计 `ExactLKKCore` 与 `O5ExactLAdapter` 分层解耦架构，分离李代数角动量运动学与具体哈密顿量，实现高精度数值门禁。
2. **`codex/o5-kk-exactl-integration`** (Tip Commit: `6a43364`)
   - **物理目标**：在 O(5) 矢量模型中将六叶重耦（Recoupled six-leaf basis）与角动量本征基底完全融合。
   - **优化目标**：实现 `O5NativeExactLFullCPU.jl`，利用代数稀疏性大幅削减矩阵维度（$N=8$ 空间维数削减至原先的数十分之一）。

### 2.2 降阶基底法（RBM / Certified-Greedy）类
3. **`codex/o5-rbm-pilot`** / **`codex/so5-dqcp-k-projection`** (Tip Commit: `6cf69dc`)
   - **物理目标**：实现基于自适应贪心基底（Certified-Greedy RBM）的参数空间能谱快照提取，并在 $N \le 8$ 完成受控投影 OPE 系数提取。
   - **优化目标**：探索在小样本训练能谱下，通过少量全局基底还原大参数区间物理谱的可行性，避免逐点全量 ED。
4. **`codex/o5-rbm-common-coupling`** (Tip Commit: `64e817c`)
   - **物理目标**：在连续参数曲线上建立公共耦合（Common Coupling）波函数基底流，检验相变点附近的态保真度与交叉能级。
   - **优化目标**：修复多节点断点续跑时的依赖链断裂，确立确定性参数波扫描协议。

### 2.3 算子与矩阵向量乘（SpMV）底层性能优化类
5. **`codex/o5-n67-numerical-optimization`** / **`codex/o5-row-owner-spmv-optimization`** (Tip Commit: `ddc7ea6`)
   - **物理目标**：针对 $N=6, 7$ 中等尺寸体系，追求矩阵向量乘（Matvec）的极限硬件吞吐。
   - **优化目标**：提出“行主拥有者（Row-Owner Tile）”线程安全分块，消除多线程并发原子锁（Atomic Lock），实现近乎线性的多核 CPU 加速比。
6. **`codex/o5-2d-common-coupling-test`** (Tip Commit: `469eb7e`)
   - **物理目标**：在 $N=9$ 桥接点验证二维参数空间 $(U_1, h_1)$ 网格扫描。
   - **优化目标**：修正跨 NUMA 节点的桥接线程亲和性分配，避免双路服务器跨总线数据拥堵。

### 2.4 大规模超算作业与容错续跑类
7. **`codex/so5-dqcp-n11-census-scale`** (Tip Commit: `270683c`)
   - **物理目标**：评估 SO(5) DQCP 四塔模型在 $N=11$ 极端尺度下的态空间拓扑普查（Census Scale）。
   - **优化目标**：确立“科学结果物理正确性高于激进近似”的原则，建立大尺度状态枚举的内存估算上限模型。
8. **`codex/o5-n10-cluster-example-resume`** (Tip Commit: `fd11b62`)
   - **物理目标**：突破 $N=10$ 尺度下的物理谱求解。
   - **优化目标**：构建针对 Slurm 超算节点偶发被杀的断点保存（Checkpointing）与自动恢复机制。
9. **`codex/o5-fitzpatrick-improvement`** (Tip Commit: `84e4050`)
   - **物理目标**：评估粗粒度离散采样点对标度因子 $\alpha$ 提取的误差边界。
   - **优化目标**：引入 Fail-closed 严格门禁协议，只要检测到谱残差超过设定阈值即刻阻断无效算力消耗。
10. **`codex/o5-published-scale`** (Tip Commit: `ac27cbe`)
    - **物理目标**：复现已发表文献中的低能能谱与临界指数。
    - **优化目标**：建立整套回归测试基准，作为所有后续前沿优化的“零误差黄金对照组”。
