# ising_v0.0.1: Optimized Target-Partitioned Exact-L for 3D Ising Model

## 1. 架构目标
将 `alpha_0.2.0` 分支中经过验证的 **Partition-by-target（目标切片无锁并发）** 和 **零全量私有缓冲区** 内存治理架构迁移到 Exact-L 3D Ising 模型计算中，彻底消除原版代码在高核心（64/256核）下的内存暴涨与单核串行归约瓶颈。

## 2. 核心重构组件
- `src/IsingOptimized.jl`:
  - `TargetPartitionedOperator`: 按输出通道（Target Channel Blocks）对两体跃迁和对角项进行聚合，基于 FLOP 贪心装箱均衡划分给工作线程。
  - 各线程专职原地写入独占的输出切片 `view(y, off+1 : off+dim_ch)`，实现**零内存分配、零私有全尺寸向量、零单核串行归约**。
  - 彻底规避 64/256 核下因全尺寸私有缓冲区引发的 OOM 危机。

## 3. 集群 64 核心实测基准 (N=18, Dim=217,548)
- 运行节点：`example-node-384-3` (AMD EPYC 9755, 64 物理核分配)
- **数值精度**：
  - 矩阵向量乘法（Matvec）相对误差：$2.83 \times 10^{-15}$ (机器精度完全吻合)
  - 基态能量：$E_0 = -26.491495527281$ (与原版误差 $7.11 \times 10^{-15}$)
  - 第一激发态：$E_1 = -21.733181844982$ (与原版误差 $7.11 \times 10^{-15}$)
- **性能与内存对比**：
  - **缓冲区内存削减**：$106.22\text{ MB} \to 3.48\text{ MB}$（**节省 96.7% 内存**！）
  - **Matvec 单次耗时**：$59.96\text{ ms} \to 50.51\text{ ms}$（加速 1.19x）
  - **全量 ARPACK 求解**：原版 $7.20\text{ s} \to$ 优化版 **$6.75\text{ s}$**
