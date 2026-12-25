# O(5) Vector Model 物理模型仓库 (o5-vector-model-fuzzy-sphere) 分支全景与物理指南

更新日期：2026-09-17  
对应代码库：`X:\research\O5 vector model fuzzy sphere`

## 1. 仓库定位与物理图景
本仓库聚焦于连续 Wilson-Fisher 临界点的三维 O(5) 矢量玻色子模型在模糊球上的显式构造。
物理机制上利用六叶重耦图（Six-Leaf Recoupled Diagram）消除磁量子数冗余，直接工作在轨道角动量本征空间（Exact-L Space），通过应力张量锚定光速标度因子 $\alpha$，从而在球面上精确提取基本场 $\phi$、单态 $S$ 以及高自旋保守流的共形维数与 OPE 乘积系数。

---

## 2. 归档分支与前沿分支演进图谱

本仓库各分支作为 O(5) 矢量模型在技术迁移至通用物理核心库之前的关键开发足迹（归档在 `archive/o5/` 前缀下）：

### 2.1 六叶 Exact-L 与 KK 谱分解突破
1. **`archive/o5/fuzzy-sphere-extensions`** & **`archive/o5/o5-kk-exactl-integration`**
   - **物理目标**：在全角动量扇区严格对齐李代数生成元与 Casimir 算符，实现矢量、标量与自旋-2 应力张量在不同 $L$ 空间的精确对偶。
   - **优化目标**：实现原生 Exact-L 六叶稀疏生成器，彻底淘汰高维稠密置换展开。

### 2.2 参数扫描与 RBM 贪心降阶
2. **`archive/o5/o5-rbm-pilot`** & **`archive/o5/o5-rbm-common-coupling`** & **`archive/o5/o5-2d-common-coupling-test`**
   - **物理目标**：在微观势能面 $(U_1, h_1)$ 二维网格中追踪能级反交叉（Level Repulsion）与共形不动点相变流。
   - **优化目标**：构建跨多计算节点的公共基底池，实现高通量网格并行的极速采样。

### 2.3 极致 SpMV 与大尺寸集群攻坚
3. **`archive/o5/o5-row-owner-spmv-optimization`** & **`archive/o5/o5-n67-numerical-optimization`**
   - **物理目标**：验证高阶切比雪夫多项式滤波的收敛精度。
   - **优化目标**：重构行主拥有者（Row-Owner Tile）内存排布，释放现代 AVX-512 向量流水线算力。
4. **`archive/o5/o5-n10-optimized-continuation`** & **`archive/o5/o5-n10-cluster-example-resume`**
   - **物理目标**：向 $N=10$（52万维）与 $N=11$（525万维）极端极限尺寸推进。
   - **优化目标**：开发容错断点持久化机制，为后续 N2a/N2b 动态分块切比雪夫滤波打下坚实基础。
