# dqcp_dmrg

在模糊球面上，用密度矩阵重整化群（DMRG）研究具有 SO(5) 对称性的退禁闭量子临界点（DQCP）。当前开发版本是 [v0.4.0](../calibration-n12/v0.4.0/README.md)。[v0.3.0](../../main/v0.3.0/README.md) 提供模型、子群分块、原生矩阵乘法和检查点实现。两版目录需要一起检出。

## 从哪里开始

| 工作 | 入口 |
|---|---|
| 初次运行或合并后复核 | [N=6 冷启动与续算](../cal1416-1224/qa/n6/README.md)和[主线维护](docs/branches.md) |
| 理解算法 | [求解流程](../../main/v0.4.0/docs/计算流程与代码结构.md)、[组件库](v0.4.0/docs/components/README.md)、[基础组件](../../main/v0.3.0/docs/components/README.md) |
| 查找结果和误差 | [N=10 四态定标](../../main/v0.4.0/results_cluster/calibration_n10/README.md)、[有限尺寸预测](../../main/v0.4.0/results_cluster/finite_g/README.md)、[收敛与性能审查](../../main/v0.4.0/docs/收敛与性能审查.md) |
| 核验性能数据 | [双根、J 和 T 性能复查](../../main/v0.4.0/docs/review/README.md)、[实验历史](../../main/docs/experimental-history.tsv) |
| 继续开发 | [可开发项目](v0.4.0/docs/可开发项目.md)、[分支和准入要求](docs/branches.md)、[迁移对应表](../../main/docs/imported-history.tsv) |

## 开放定标

[N=12 的逐点能级、内存和两档精度](v0.4.0/results_cluster/calibration_n12/README.md)包括初筛失败的点、两端拟合、留出点、新耦合处的四态实算及同一耦合的升档复核。可直接查看[每个耦合的峰值](../../main/v0.4.0/results_cluster/calibration_n12/memory.csv)。

## 物理约定

系统有 N 个轨道，半填充粒子数为 2N。令相互作用的无量纲比值为 $g=V/U$，物理哈密顿量写作 $H=H_d-gH_p$。真空及标量 S 使用 Spin(5) 单态双根，规定轨道磁投影为零。守恒流 J 和应力张量 T 分别使用子群分块的单根求解。所有能级由去掉选态惩罚后的 H 独立读出。

以 $D=E_J-E_0>0$ 固定 $\Delta_J=2$，用 $R=2(E_T-E_0)/D-3$ 的零点定标。在实际耦合处另算 $\Delta_S=2(E_S-E_0)/D$。插值给出下一次实算的位置。记录同键维迭代漂移和升键维变化时，两种变化分开列出。

## 使用范围

- 现行完整轨道模型允许 N=4、5、6、7、8、10、12、14。历史脚本中的尺寸、作业名和旧仓库路径保留用于复核。大于 14 的外推仅用于估算。
- 本项目不再启动新的精确对角化（ED）测试。默认验收只跑 DMRG。旧版对照脚本和公开结果保留供查阅。
- 原始数据、首次失败及后续修正保留在各版目录。旧的 N=12 盲测与后来公开的定标批次分离。分支可见性和数据范围见 AGENTS.md（原附件 AGENTS.md）。
- [v0.1.0](../../main/v0.1.0/README.md) 和 [v0.2.0](../../main/v0.2.0/README.md) 保留早期单根实现。依赖、外部算法及其来源沿用对应版本的说明。
