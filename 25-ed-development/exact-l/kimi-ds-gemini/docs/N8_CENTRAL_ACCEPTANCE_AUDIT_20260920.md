# N8 中央验收独立复核

日期：2026-09-20  
范围：`n8_acceptance.jl`、raw240 / Atlas / q11 三个 runner、`n8_pipeline.jl`、代码回归入口，以及 Kimi 介入前 SO5DQCP 结果审计文档。此次只做静态检查和指定测试文件的小幅回归补充；没有在本机运行 Julia、物理数值或集群作业。

## 当前状态与放行条件

按主控最新状态，候选 A 的 cluster-example code gate 作业 2576 在 `main` 阶段因 L² witness support 断言失败，因此 **A 不得放行任何物理计算**。失败来自测试 oracle 的 support 表示不一致：oracle 将小于 `1e-14` 的稀疏分量截掉，而 witness 保留了微小 CG 分量；候选 B 已将该断言改成比较完整物理基底向量，并保留原 norm 阈值。主控报告 B 相对 A 只改了两个测试文件、生产代码不变。

截至主控发来状态时，B 的完整 code gate 正由作业 2577 运行。当前没有可报告的候选 B code gate PASS。只有 2577 全门实际通过后，才可提交候选 B 的 raw240、Atlas、q11 三个 cluster-example 窄谱作业；三者是独立验收范围。不得把静态审阅、局部测试或 A 的结果写成 B 的 PASS。

`cluster/code_regression.sbatch` 是代码回归入口：它运行 `test/runtests.jl`、`test/runtests_robust.jl` 和 Python 单测，并明确记为 `no physical N8 runner`。因此 2577 即使通过，也只代表冻结候选的代码门通过，不代表任何谱计算已执行或通过。

即使三项窄谱比较之后都通过，完整 N8 物理验收仍被独立 L² action witness 缺失阻断，N10 也不得据此放行。

## A、B、C 验收项

**A：阈值。** `experiments/n8_acceptance.jl` 是当前共用配置：H 残差 `2e-7`，L²/C² action 残差各 `5e-7`，Gram 缺陷 `1e-8`；E/L²/C² 行匹配、Casimir 标签和能量簇各使用独立的 `1e-8` 阈值。物理残差、标签容差和跨来源行匹配容差分开，三个 runner 调用共享实现。`test/test_n8_acceptance_match.jl` 保留真实 `action_verify_full` 调用，并纳入 C² full-action residual 与 Gram 超阈反例；该代码存在不等于集群测试已通过。当前生产判断未发现 A 类阈值被宽松别名复用的确定性误通过；结论是静态范围内未发现，不能表述为运行 PASS。

**B：最大匹配。** `n8_maximum_bipartite_match` 根据严格物理签名和独立 E/L²/C² 边界构造兼容图并求最大基数二分匹配；raw240、Atlas、q11 都调用该函数。现有 matcher 逻辑未发现确定的窄谱误通过路径。是否通过当前代码门，以作业 2577 的完整输出为准。

**C：独立 L² 物理见证（P1）。** 三个 runner 验证 H/C² 全作用残差，但 L² 只比较 Exact-L 标签 `ell*(ell+1)`；该值无法独立验证 Exact-L 构造和坐标映射。`n8_acceptance_record()` 明确给出 `physics_acceptance_L2_action_status=not_measured` 与 `blocked_missing_independent_L2_action_witness`。`experiments/n8_l2_witness.jl` 的原始基底原型没有接入三个 runner，因此目前不能解除 P1，也不能宣称完整 N8 通过。

## 窗口完整性和三个 runner 的边界

- **raw240**：对 20 个 PH/Cartan/X/Ry tuple 各比较旧 SO5DQCP 原始谱的 12 行，共 240 行；枚举兼容的 exact-L 分支、扩展边界简并簇，并要求每个局部窗口至少有两个 guard，或完整求解该紧化算子基底。报告把该证据标为 `guard_heuristic_only`，`window_closed=false`；guard 只支持有限窗口，不证明完整 Hilbert 谱。
- **Atlas**：另行比较 20×72=1,440 个 q=(0,0) 状态；局部边界簇扩展及两个 guard/基底完备条件之外，还独立检查合并后的每 tuple 全局 72 态 cutoff。raw240 PASS 不蕴含 Atlas 覆盖或 PASS。
- **q11**：比较八个 q=(1,1) 全局 sector，每 sector 目标 40 态并保留边界证据；若旧 CSV 的 40 行截断在非单态边界簇，runner 会 fail closed。q11 使用冻结 pre-Kimi 源码导出的参考谱，是单独补充门；它不替代 q00 raw240 或 Atlas，也不解除 L² P1。

上述窗口策略对“是否足够支撑各自有限目标谱窗”提供可审查证据，不能扩写成完整谱穷尽证明。完整证据还需结合每项 runner 的实际日志、完整 tuple/态计数、边界簇和残差结果。

## 求解器 D/E 与当前 N8 路径

复审记录中的 D/E 指向 `FuzzySphereCore.solve_nullspace_projected` 的其他 API 问题。当前三个 N8 exact-L runner 通过 `solve_legacy_branch` 调用 `FuzzySphereCore.cached_lowest!`；静态调用路径没有进入 `solve_nullspace_projected`。因此 D/E 不构成当前 N8 runner 的直接阻断项，仍应作为独立核心 API 议题维护。

## 基线边界

原始 SO5DQCP N8 raw CSV 位于冻结旧项目快照，20 个 tuple 各 12 行、共 240 行，SHA-256 为 `2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838`。同一旧项目的 Atlas 参考表是 20×72=1,440 行，来源和窗口均不同。不得把两种参考表合并成同一个验收对象。

Kimi 工作树现存的 `results/cluster_n8/dqcp/summary.toml` 是 Kimi exact-L pipeline 的有限 N8 诊断输出，不是上述 SO5DQCP 原始 CSV，也不证明本轮候选已重现旧谱。q11 参考谱则由冻结 pre-Kimi exporter 单独重建；它同样不等价于 q00 原始基线。字段、行数或“基线”一词相似不能证明来源相同。

细节依据：`docs/N8_DQCP_恢复方案与新代码复审_20260920_GPT.md` 第 3–7、11 节；`docs/LEGACY_SO5DQCP_CONVERGENCE_AUDIT_N6_N10_20260920.md` 第 3 节及 q11 范围说明；`docs/N8_DQCP_CLUSTERSEU_RECOVERY_LOG_20260920.md`。本报告的 2576/2577 状态来自主控的最新运行状态更新；作业结果后续变化时应以新的 cluster-example 日志和 summary 为准。
