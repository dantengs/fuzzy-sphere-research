# N=5 标准基态 PQMC：本轮代码树

计算分支 `codex/ising-ground-pqmc`，物理计算提交 `a528f5d6868f24850786f77f04aa8ca3aa39139f`；比较脚本另提交于 `d9024c80e1955f33236037ea2b7bc945ec2f7e45`。独立 ED 分支 `codex/ising-ground-fuzzified`，提交 `58f44b35f02e865319e8653f6f7ba7d528c1aece`。旧分支与旧结果保留，未合并或推送。

以下列出本轮实际入口和直接复用组件；历史四扇区脚本仍在旧源码中，但不参与本轮计算。

```text
.worktrees/
├─ ising-ground-pqmc/experiments/ising_mc_benchmark/
│  ├─ ground.py               逐层 pCN/Metropolis、单行列式权重、QR、基态测量与统计
│  ├─ physics.py              复用同模型的赝势张量和辅助场分解
│  ├─ estimates.py            复用联合比值的分块删一代数
│  ├─ test_ground.py          三项代数预检，在 epyc9755 执行
│  ├─ ground_compare.py       九耦合、投影/热化/步长与独立 ED 比较
│  ├─ GROUND_CONTRACT.md      同一哈密顿量、单试探态、E 与 X/N 定义
│  └─ PLAN_GROUND.md          冻结参数、随机流和收敛标准
└─ ising-ground-fuzzified/experiments/ising_fuzzified_benchmark/
   ├─ ground.jl              固定粒子数完整空间的基态和有限投影参考
   ├─ model.jl               独立 FuzzifiED 哈密顿量构造
   ├─ n5_ground.sbatch        epyc9755 单线程 Julia 入口
   └─ GROUND_CONTRACT.md

.coordination/ising-ground-pqmc-20261220/
├─ KERNEL_MAP.md              复用组件及模型专用公式的边界
├─ SOURCE_REVIEW.md           独立源码审查
├─ REFERENCE_DIAGNOSTICS.md   ED 参考误差诊断的固定定义
├─ COMPARE_SOURCE_REVIEW.md   比较脚本审查
├─ RUN_N5.json                源码、参数文件与集群作业记录
├─ mc_n5.sbatch               288 项 MC 数组
├─ compare.sbatch             在集群执行比较
└─ results/n5-r1/             两端最终数据、全部对比和失败信息
```

本轮只测基态能量与横向极化；没有增加各扇区谱或多维 G/K。保存标量测量序列及统计摘要用于复核，不保存辅助场轨迹或检查点。
