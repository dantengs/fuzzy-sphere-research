# N5 常规重要性采样 PQMC 代码树

MC 分支 `codex/ising-mc-pqmc`，计算提交 `10239e1b6725f15158a75beafc50f62f5274be70`。
ED 分支 `codex/ising-fuzzified-pqmc`，提交 `391fabf42864a9ccbd32f00177e7c0b97cfab908`。
揭盲比较脚本另提交于 MC 分支 `8c39177c0164b36cfc8e6dfa15054e6e740135bf`，未改变计算提交。两个工作树均干净，未合并或推送。
分支属于 `dqcp_standalone` 的独立 Git 仓库；顶层仓库及旧 worktree 的已有修改未覆盖。

```text
.worktrees/
├─ ising-mc-pqmc/experiments/ising_mc_benchmark/
│  ├─ physics.py              复用 Ising 哈密顿量、辅助场、试探列和 G/K 插入
│  ├─ convergence.py          复用 QR、行列式相位与体积恢复
│  ├─ estimates.py            复用比值与联合统计代数
│  ├─ pqmc.py                 新增 pCN/Metropolis 重要性采样及相位重加权
│  ├─ pqmc_table.py           各链、两半样本、步长与链间比较
│  ├─ pqmc_compare.py         揭盲后按冻结门槛与独立 ED 机械比较
│  ├─ test_pqmc.py            三项非物理数值代数测试
│  ├─ PQMC_CONTRACT.md        同模型、九耦合、四试探列及共同归一化
│  └─ PLAN_PQMC.md            冻结的采样量、种子、误差和失败判据
└─ ising-fuzzified-pqmc/experiments/ising_fuzzified_benchmark/
   ├─ model.jl               独立 FuzzifiED 哈密顿量、对称扇区和投影量
   ├─ run.jl                 九组耦合、三种投影时间的独立确定性参考
   ├─ n5.sbatch              epyc9755 单线程 Julia 作业
   └─ PQMC_CONTRACT.md

.coordination/ising-pqmc-20261220/
├─ KERNEL_REUSE_ZH.md         文献、可复用内核与模型边界
├─ SOURCE_REVIEW.md           独立源码审查
├─ RUN_N5.json                本轮冻结版本与任务信息
├─ mc_n5.sbatch               216 项、最多 96 并发的 MC 数组
├─ compare_pqmc.py            冻结判据的机械比较
└─ results/n5-r1/             MC/ED 最终统计、逐项比较和失败清单
```

保留早期短投影与延长投影的代码和结果；本轮采用新采样方法，不改旧判定。
本轮只检验有限投影 MC 估计是否可靠，未授权扩大尺寸，也未声称获得完整谱或 CFT 标度维数。
