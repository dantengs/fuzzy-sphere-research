# r2 原始统计复核：仅预备，未执行

从 r1 已使用的独立脚本机械移植，仅改为 KEEP=131072、两半各65536、种子根2026123001、r2版本标识和来源pin。`direct_g`、`estimate`、`agreement`、`references` 等数学函数的AST与原版完全相同；所有科学门槛保持不变。未导入或运行数值代码，未读取r2物理结果。

- MC：`fee053a99b2f94d134de9dda417a5c2642627e66`
- 比较：`adb40a76b43dc2ee9de8320f59a3be2542370e9a`
- ED：`58f44b35f02e865319e8653f6f7ba7d528c1aece`，按既定方案复用。

已上传并核对哈希：

```text
0a82b1f7a29cba8494f18983756d07be8656286d39f869302f1bd9c52a7160de  review_ground_raw.py
a07de1e7b9eed20dbf94ad87b7a305ceb8407c05ac50813a036a0141396ef621  raw_review.sbatch
```

远端根目录为 `/scratch/researcher/ising_ground_n5_20261220_r2`。脚本按任务读取远端原始标量，在normal/epyc9755的单CPU、4GiB分配内重算时域自相关、联合jackknife及冻结门槛；只输出紧凑CSV/JSON到 `raw-review/`，不复制或清理原始NPZ。3.375GiB原始标量不需下载本机，是否清理由复核结束后的明确决定另行处理。

本次没有提交作业，未修改协调者维护的 `RUN_N5.json`。等MC输出固定、获准揭盲且r2比较作业完成后，再提交：

```powershell
ssh ResearchCluster "sbatch --parsable --output=/scratch/researcher/ising_ground_n5_20261220_r2/raw-review-%j.log /scratch/researcher/ising_ground_n5_20261220_r2/raw_review.sbatch"
```

提交前仍需核实epyc9755节点/资源可用性。Slurm脚本本身包含 `--partition=normal --constraint=epyc9755`，审查程序在打开结果前检查分配存在及节点特征。
