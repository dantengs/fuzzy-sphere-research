# N=5 标准基态 PQMC：高统计量验证代码树

当前分支 `codex/ising-ground-statistics` 属于独立仓库 `dqcp_standalone`。采样源码提交 `fee053a99b2f94d134de9dda417a5c2642627e66`，比较脚本提交 `adb40a76b43dc2ee9de8320f59a3be2542370e9a`。旧分支、结果和失败判定保留；未合并或推送。

```text
.worktrees/
├─ ising-ground-statistics/experiments/ising_mc_benchmark/
│  ├─ ground.py             标准单试探态 PQMC；逐层 pCN/Metropolis、QR 稳定化
│  ├─ physics.py            原 Ising 哈密顿量、赝势和辅助场分解
│  ├─ estimates.py          联合比值的分块删一统计
│  ├─ test_ground.py        三项已通过的代数测试，内核未变
│  ├─ ground_compare.py     所有链、收敛测试与独立 FuzzifiED 比较
│  ├─ GROUND_CONTRACT.md    哈密顿量、试探态和 E、X/N 的约定
│  ├─ PLAN_GROUND.md        原收敛门槛和失败处理
│  └─ PLAN_STATISTICS.md    本轮固定测量量、种子及成本
├─ ising-ground-pqmc/       第一轮标准基态 PQMC，保留 FAIL
└─ ising-ground-fuzzified/experiments/ising_fuzzified_benchmark/
   ├─ ground.jl            独立基态和连续虚时间投影参考
   ├─ model.jl             FuzzifiED 哈密顿量构造
   └─ GROUND_CONTRACT.md

.coordination/ising-ground-statistics-20261220/
├─ SOURCE_REVIEW.md         无结果上下文的独立源码复核
├─ ED_REUSE.md              同目标独立 ED 的原样复用记录
├─ REFERENCE_DIAGNOSTICS.md 固定参考误差定义
├─ RUN_N5.json              源码、参数与集群作业记录
├─ N5_REPORT_ZH.md          完整九耦合结论、误差与所有失败
├─ N5_RESULT_REVIEW.md      全部原始标量的独立统计复核
├─ all_ground_estimates.md  全部288链的E、x、SE及ED差值
├─ interim-01/             按用户要求保留的250链中期分析
└─ results/n5-r2/           本轮最终统计与比较
```

本轮测量总基态能量 E 和横向极化 x=X/5。N=5 为轨道数，粒子数同为 5。九组耦合、四个总投影时间、两个时间步及四种初态/热化设置均保持不变；每链固定测量 131072 次。所有数值计算在 epyc9755 计算节点执行。

独立 ED 源码仍为 `58f44b35f02e865319e8653f6f7ba7d528c1aece`。复用原作业 32746 的同目标参考，不向采样端提供精确结果或本征态。先通过基态收敛，再推进各扇区谱和 G/K。

完整执行已结束：7个耦合点PASS，p=1与p=8 FAIL，整批FAIL。全部有限投影与基态ED对照达标；仍保留1个初态/热化链对及4个四链散布失败。运行期间按用户要求进行了固定250链的中期分析，随后完成原定全批，未修改参数、随机流或判据。原始标量留在集群，本机仅保留紧凑统计与报告。
