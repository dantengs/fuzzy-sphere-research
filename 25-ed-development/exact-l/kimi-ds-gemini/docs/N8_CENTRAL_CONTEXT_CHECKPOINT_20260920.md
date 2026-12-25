# N=8 中央计算与优化上下文检查点

记录时间：2026-09-20 07:49 UTC（15:49 Asia/Shanghai）。本检查点的主进度来源最后修改于 07:40:38 UTC；07:45–07:48 UTC 后的 L2a/C/Atlas 状态来自主控追加更新。作业状态是带时间的交接快照，不是持续有效的实时状态；恢复后必须先查 Slurm。

> 上下文压缩后的恢复规则：主控每次恢复工作，先读本文件，再实时核查作业队列和下文指定的进度、验收及 L² 审计文档。沿用已验证事实与用户最新策略；不要从旧摘要重建状态，也不要把文档中的 RUNNING 当作当前状态。

## 用户目标与执行边界

- 用户最新策略：已确认的路线立即用于真实计算，同时继续改进数学物理和计算技巧；只有当优化接近完成时才先优化后提交。优化未通过独立物理与性能验收前，不得称为 PASS 或替换冻结计算。
- 科学数值计算和数值测试均在 cluster-example 执行。子智能体按 gpt-5.6-luna / max 工作；主控独立核对物理正确性、实际入口、作业输出和验收边界。
- 作业 2469（SimBootJob）及节点 example-node-384-0 受保护，不得取消、干预或把新作业压到该节点。每次提交前刷新队列并显式排除该节点。
- 完整 N=8 尚未通过，N=10 不放行。代码门通过、runner 启动、局部小体系 PASS、旧文档结论都不能替代完整 N=8 物理证据。

## 带时间的当前状态快照

| 对象 | 交接时已知状态 | 位置与含义 |
|---|---|---|
| 2469 | 2026-09-20 06:59:14 UTC 的集群只读快照显示 RUNNING 于 example-node-384-0，512 CPU / 350G。恢复后须重新查询。 | 保护作业；不做任何干预。 |
| 冻结候选 B，2578 | 主控在 2026-09-20 07:40 UTC 左右的最新进度记录为 RUNNING：q00 raw240 已完成 L=0 的 10 个分支并开始 L=1；没有完整谱或 N=8 通过结果。此处没有重新查询 Slurm。 | 部署 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-b；输出根 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-b/raw240。保持该冻结运行不变，不重复提交。 |
| 候选 B 代码门，2577 | 2026-09-20 07:18:15 UTC 完成，main、robust、Python 与 job 均 exit_zero，deploy/stage 哈希一致。 | 仅代码门通过；不证明 raw240、Atlas、q11 或完整 N=8 通过。 |
| 候选 B Atlas，2579 | 实际启动约 65 秒后在参考表读取阶段失败，未进入求解器。 | reader 把 normalized 谱行的代表 tuple 错误要求为每个成员的 tuple；详见下节。 |
| 候选 B q11，2580 | 第一 sector 的 40 态 H 相对残差 1.220e-10，但 Gram 最大绝对缺陷 0.0065845318750887595，超过 1e-8 门槛；exporter 拒绝。 | 旧源码 Gram 问题未修复；不把低 H 残差当作 q11 通过。 |
| q11 诊断，2581 | 只读诊断显示超限重叠位于共同 (E, ell, C2) 简并簇内；第一 sector Gram 本征值约 [0.9968208, 1.0041381]，未见秩亏。 | 诊断未改动状态、源码或阈值；簇内正交化加 Ritz 重验只是候选修复，不是已修复。 |
| 候选 C 代码门，2582 | 2026-09-20 07:48:24 UTC 完成：main、robust、Python、job 均 exit_zero，deploy/stage cmp 匹配。 | 冻结部署 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-c；代码门输出根 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-c。仅 Atlas 相关三文件变化，L² 草稿未纳入、q11 源码未变。此结果仅代码门通过。 |
| 候选 C Atlas 物理门，2584 | 2582 完整代码门通过后，主控按已审查的 Atlas 脚本提交了 2584；本记录时尚无队列复查或求解结果。 | 8 物理核、128 GiB、24 h，显式排除 example-node-384-0。冻结部署为 central-c；输出根 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-c/atlas。已提交不等于 RUNNING、solver 启动或物理 PASS；恢复时查队列和日志，勿重复提交。 |
| 独立 L² 小体系门，2583 | 主控于 2026-09-20 07:47 UTC 更新：COMPLETED，ExitCode 0:0；6 个 testset 共 248/248 通过，墙钟 37.794 秒，采样峰值 RSS 760147968 bytes。范围仅 N≤4。 | 独立冻结部署 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-l2a；输出根 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-l2a。未接入物理 runner，不构成 N=8 L² 通过或优化完成。 |

候选 B 与 C 身份：

- B 源清单 SHA-256：7af3d81dfa2be76f0cb0e61fe9d804674b31b1fb9fc04149f35f5d780f42bf6b；代码门为 2577。
- C 源清单 SHA-256：4e8b6df6c808de0437ec1eba402bd46ea38c3e84bc155e45f5bc1729b740f4bc；压缩包 SHA-256：3e96ca628f331d3b6225bcd99ab41b06d7fc089e27ac19a816f52e1b61924879。三项修改为 experiments/n8_atlas_regression.jl、test/test_n8_atlas_reference.jl、test/runtests.jl。提交前已记录远端文件哈希、五份脚本语法、只读身份检查通过；这不是 2582 的运行结果。
- L2a 源清单 SHA-256：8db13ccd34415f2ab51dbaef8fde2d6e47abe63680c976581e3bb1fe6e8a4ae1；tar SHA-256：340a0e8c20158c762c1f23ae484c2604b74f16236a9a40dce3be8fb9e9916c72。独立实验补充了 mask 覆盖、multiplicity、费米符号回归门；2583 的 N≤4 通过只验证这段有限范围。

## 剩余工作包

目前用可审计的工作包描述剩余量，不给未经测量的完成百分比或总工时估算：

1. **完成谱对照**：继续取得 B 的 raw240 全部 240 行/tuple 与窗口结果；C 的 Atlas 20×72=1,440 态门已作为 2584 提交，待真实结果后核对全局 cutoff、简并簇、标签和匹配。运行结束不自动等于通过。
2. **修复并验收 q11 正交性**：对 8 个全局 sector 完成有边界证明的旧谱导出；在保留 1e-8 Gram 门、旧源快照不变的条件下，验证共同简并簇处理、Ritz 回代、完整作用残差、重数和窗口。当前仅有首个 sector 的失败与只读诊断。
3. **完成 N=8 L² 验证并集成**：2583 只通过 N≤4 的 248 条测试。仍需在完整 N=8 exact-L 坐标空间证明 mask/channel/multiplicity 与符号覆盖，完成完整范数传播和数值误差说明，在 cluster-example 做 N=8 验证，再把独立 witness 接入所需 runner。
4. **完成其余 N=8 物理门**：按恢复方案逐项完成其他适用的完整物理验证，包括文档列出的 K/OPE、J/stress holdout、跨基底本征子空间核验；明确哪些属于 N=8 必需门，不用 raw240/Atlas/q11 的有限谱窗替代。
5. **实测优化收益**：对通过物理等价门的优化版与冻结基线用相同输入、资源和计时口径，在 cluster-example 比较墙钟、峰值 RSS 和必要的分配指标；没有可重复测量前，只报告候选和待验证假设。

在以上依赖完成并通过之前，完整 N=8 与 N=10 仍保持阻断。

## 已知失败根因与未决问题

- 候选 A 代码门 2576 的唯一主阶段失败是 L² witness 测试把 oracle 的稀疏 support 与 witness 的完整浮点 support 当成相同格式。oracle 用 abs(coef)>1e-14 截断，witness 保留微小 CG 分量。B 将断言改为完整物理基底向量比较；2577 的实测通过及 N4、two_L=6 的 oracle 外范数 2.41701238956784e-16 支持这是测试口径错误，不是生产算符偏离。
- B 的 Atlas 2579 失败是参考表语义：normalized 行代表能量排序后的一个簇成员，membership 表保留该簇中其他物理 tuple 成员；reader 错误地要求每个成员 tuple 都等于代表 tuple。C 对此作最小 reader/真实输入测试修正；2582 已于 07:48:24 UTC 完整通过代码门，2584 的 Atlas 物理门已提交、结果待核。不要通过放宽物理阈值来解决。
- q11 2580 旧源向量不正交导致拒绝。2581 仅支持“可能在共同 (E, ell, C2) 簇内处理”的诊断方向；后续若实施，须保留 1e-8 Gram 门、做 rank-revealing 正交化与压缩 H Ritz 重对角化，并重测完整 H/L²/C² 残差、标签、Gram 和 40 态窗口边界。旧模型源与只读快照不得改写。
- L² 因子化优化还不是已验证的 N=8 实现。候选 L2a 已由 2583 在 cluster-example 完成 N≤4 的 6 个 testset、248/248 通过；这些测试现已覆盖该有限范围的 mask、multiplicity 和费米符号回归，不能再把它们写成尚未补测试。仍未证明/覆盖完整 N=8 的占据和全磁量子数空间、跨 J 完整 Gram、CG 各层全空间 intertwining 残差、张量与组合误差传播及数值舍入误差界，也未接入 N=8 物理 runner。只用局部误差最大值、只投影到目标 J、或把 512eps 当作严格上界都不够。

## 不能混淆的阈值与覆盖范围

验收阈值来自共用 N=8 acceptance 配置，彼此独立：

- H 完整作用残差：2e-7；L²、C² 完整作用残差：各 5e-7；全态 Gram 最大绝对缺陷：1e-8。
- E、L²、C² 的旧新行匹配容差：各 1e-8。它们与作用残差、标签容差分开；Exact-L 标签 ell*(ell+1) 不能替代独立 L² action witness。
- raw240 是 q00 的 20 个 PH/Cartan/X/Ry tuple × 每 tuple 12 行，共 240 行。当前窗口策略记录为 guard_heuristic_only、window_closed=false；至少两个 guard 只能支持该有限窗口，不是完整 Hilbert 谱证明。
- Atlas 是独立的 q00 20 × 72 = 1,440 态覆盖，还要求 tuple 全局 72 态 cutoff 的边界证据。raw240 的结果不蕴含 Atlas。
- q11 是 8 个全局 q=(1,1) sector、每 sector 目标 40 态的独立旧源门；须检查完整边界简并簇和 guard。它不替代 q00，也不解除 L² 缺口。
- 完整 N=8 还受独立 L² action witness、窗口、multiplicity 及所需其他物理门约束；任何局部 PASS 都不能放行 N=10。

L² 因子化推导可按下式审查，而不是把各局部误差简单取最大：

令 T0、T1 为同一 exact-L 坐标与重数规范下的 M=0、M=1 嵌入，A+、A− 为原始梯算符，ell=two_L/2，alpha=sqrt(ell*(ell+1))。若 epsilon_iso=||T0' T0-I||<1，delta_plus=||A+T0-alpha*T1||，delta_minus=||A−T1-alpha*T0||，则 M=0 的归一化 L² 残差上界为 (||A−||*delta_plus + alpha*delta_minus)/sqrt(1-epsilon_iso)。||A−|| 必须覆盖完整 raw M=1 接收空间，包括目标 multiplet 之外的泄漏；L=0 另行处理。若没有严格舍入包络或向外舍入，结果只能称为带容差与裕量的数值因子化门，不能称形式证明。即使通过，也只覆盖实际核验的 (N,q1,q2,L) sector/embedding，不自动通过完整 N=8。

## 恢复后接手步骤

1. 先读本文件；随后查 live Slurm：作业 2469、2578、2584 的状态、节点、时长和相关日志/summary。确认 2469 仍受保护；本表的 RUNNING 只作为历史交接信息。
2. 对 2578 只监控冻结 B 的现有 raw240 运行；检查实际分支/sector、完整窗口、残差、tuple/multiplicity 匹配和输出完整性。不得重提或换码掺入现有运行。
3. 2582 已完整代码门通过，2584 已提交。恢复时查 2584 live queue、solver 入口日志和输出；不重复提交。待 Atlas 完成后，审查完整 20×72 行、global cutoff、简并簇、标签、匹配、残差与输出完整性。
4. 并行推进 L² 优化的缺口审计与实现；所有有数值意义的验证放 cluster-example。优化先给独立覆盖与数学论证，再用集群证据比较结果、时间和内存，验证前不得替换 B/C 的冻结工作。
5. q11 先保留旧源拒绝结论。若决定实施簇内正交化方案，建立隔离候选与独立审计，并核验边界簇和全量作用残差；不要改 2580 输入快照或阈值。
6. 仅在 raw240、Atlas、q11、L² witness 及完整 N=8 所需物理门都各自满足证据要求后，才讨论 N=10。

## 接手文件与路径索引

本地工作区根目录：X:/research/fuzzy sphere计算优化/kimi-ds-gemini

- 主要进度：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_CENTRAL_PROGRESS_20260920.md
- 验收阈值和范围：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_CENTRAL_ACCEPTANCE_AUDIT_20260920.md
- L² 独立数学审计：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_L2_FACTORIZED_REVIEW_20260920.md
- 集群路径审查：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_CENTRAL_CLUSTER_READINESS_20260920.md
- 恢复时间线与部署记录：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_DQCP_CLUSTERSEU_RECOVERY_LOG_20260920.md
- 原始恢复方案、验收和任务边界：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/N8_DQCP_恢复方案与新代码复审_20260920_GPT.md
- 旧 N=6–10 证据范围：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/docs/LEGACY_SO5DQCP_CONVERGENCE_AUDIT_N6_N10_20260920.md
- L² 实现与契约测试：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/experiments/n8_l2_witness.jl；X:/research/fuzzy sphere计算优化/kimi-ds-gemini/test/test_n8_l2_witness.jl
- Atlas reader 与真实参考表测试：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/experiments/n8_atlas_regression.jl；X:/research/fuzzy sphere计算优化/kimi-ds-gemini/test/test_n8_atlas_reference.jl；X:/research/fuzzy sphere计算优化/kimi-ds-gemini/test/runtests.jl
- q11 exporter、runner 与提交入口：X:/research/fuzzy sphere计算优化/kimi-ds-gemini/experiments/legacy_n8_q11_export.jl；X:/research/fuzzy sphere计算优化/kimi-ds-gemini/experiments/n8_q11_global_regression.jl；X:/research/fuzzy sphere计算优化/kimi-ds-gemini/cluster_n8/n8_q11_two_stage.sbatch
- L2a 小体系独立验证源文件与测试以冻结部署 manifest 为准；该候选没有合入 B/C，也未接入任何 N=8 物理 runner。

集群输入、部署与结果：

- raw240 只读基线：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv
- Atlas 只读基线目录：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt
- q11 只读旧源快照：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920
- B 部署 / raw240 输出：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-b；/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-b/raw240
- C 部署 / code gate 输出：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-c；/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-c
- L2a 独立部署 / 测试输出：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-l2a；/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-l2a
- B Atlas 与 q11 失败输出根：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-b/atlas；/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-b/q11
- C Atlas 作业 2584 输出根：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-c/atlas
- q11 2581 诊断输出：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/q11-gram-diagnostic-20260920

此文档是当前项目的上下文检查点，不是用户 memory 文件。每次恢复先读此文档，再用最新 Slurm 状态和日志替换所有动态作业状态。

## 主控复核与下一项（2026-09-20 07:50 UTC）

主控已通读本检查点并核对集群：2584在07:49UTC为RUNNING，2578仍RUNNING。2583的小体系日志与resources.json已下载至 X:/research/fuzzy sphere计算优化/review/n8_central_20260920/evidence_l2a。

正在推进的下一项为L²轻量入口：measure_factorized_l2_space(N; two_L,q1,q2,tower)，仅Tower+four_channels并复用因子化公式，避免build_sector的H/transition tables；需在已有L=0、L>0小N case比较旧sector入口与轻量入口的误差估计和coverage。由l2_implementation负责原两个文件，未部署；工作树可能继续变动，已验证248/248只属于冻结L2a，不能引用到新编辑。轻量空间检验不证明生产runner实际嵌入用了该空间，后续接线仍需验证。

剩余规模判断：至少两处实质实现/修复（L² N8可扩展验证及接线、q11正交与窗口处理），三组独立谱对照结果验收，另有OPE/KK/子空间及压力验证和公平性能测量。属于中等偏大的后续工作，并非只剩提交等待；当前没有依据给可靠总工时或完成百分比。不同L分支成本不均，不把10/330分支数量比例当剩余耗时比例。

## 2026-09-20 08:09 UTC：优先完成q11与L²（用户新指令）

用户明确优先q11修复和L²检验，要求有益并行即并行。当前三条并行：acceptance_audit负责q11 exporter/helper/tests；cluster_readiness独立审计q11；l2_implementation负责L²正式共同入口绑定。主控负责consumer v5和guard负例、集群测试与裁定。子模型仍gpt-5.6-luna/max，不继续其他优化；raw2578/Atlas2584保持运行。

L2b冻结（源清单cb4c591a8a06afa6a9d755253778ca0851304def03b8efe0fa1a8fa1ecbdfc19，tar eb5b78f7a2cf0decc25c945c7d022447d087d15624b031d2b4ee42ceebc2fd57）新增轻量入口。2585 completed/exit0，小体系306/306通过，六个N8空间pilot均阈值内。

2586 completed/exit0：对q00 L=0:32及q11 L=0:32全部66空间检查。65个非空（q00 33/q11 32）L²浮点算子误差估计阈值内，q11 L32为空；用独立单味占据权重卷积所得 d(L)=weight(2L)-weight(2L+2)逐空间核对dimension全部一致（raw M0计数2594212/2080544）。最大L²估计1.6934162357619537e-8，最大Gram估计5.758245704047527e-12；wall84.276474秒，采样峰值RSS1194070016B。输出runs/n8-central-l2b/test_2586；仍为全坐标空间数值估计，生产实际state/lift绑定正在实现，不能标完整N8通过。

q11设计v5：内部求48、发布40主态和8guard，受限同(E,L²,C²)簇polar+Ritz，完整旧算符重测48态、Gram Frobenius与max、40→41 gap>1e-8。跨40简并拒绝，不要求边界簇大小为1。主控已写consumer v5与guard/跨界反例，但未测试；exporter正在实现。独立source来源与postprocessing来源分开，阈值不变。主控已指出worker helper初稿的链式聚簇及Ritz前后能量漂移未约束，要求按anchor直径和1e-8逐谱匹配修复，尚未验证。

重要：工作树当前q11 consumer已期待v5，helper/exporter仍在编辑，不能直接拿整个工作树部署。q11候选应从冻结C只复制q11限定文件；生产L²候选另立，避免混入未测试变更。

## 2026-09-20 08:25 UTC：L2连接通过、整合D代码门已提交

用户询问优化进展。当前优先级仍为先q11修复与L2检验，raw2578/Atlas2584继续；16:25本地查询均RUNNING，Atlas已完成L0十个分支，进入L1。未改变物理模型、未放宽阈值，没有整体提速结论。

L2c已冻结并实测：2588 exit0，64/64（44+5+11+4）通过，wall69.16383秒，采样峰值RSS943411200字节。验证实际BlockLazySector/OrbitIsometry与state lift的绑定及负例，正例限N2；不等于真实N8求谱全部通过。源清单9d689b4f3b89a21467ff5cbc9f1fc9ad9f3f3490e39e8fb159db2137b0e68b39，tar b5230b0e86fffaaa190d44378f0a5e41db3739b737d9e59e5907a7ed74cca5f5。结果runs/n8-central-l2c/test_2588/telemetry/resources.json。

q11helper独立2587已23/23通过；helper SHA850a0c21208ce360dde77553276238b3ea74620f23b60f8905e8c1bbde77efe3，test SHA72afc3a0a448194751ff7450d0603c11e3eada8d4e549cee405bae7bfabbc4c5。Exporter v5冻结SHA2c6d24e5a3e0da08ed802fea7809ea5fbaf46f58fa1fafe873035bb193477fb1。独立agent核对FuzzifiED1.3实际OpMat API和diagnostics NamedTuple接口正确。仍未真实执行八sector导出，不称q11修好。

整合候选D从冻结C仅覆盖11个限定文件：L2 witness/test、common runner/bindingtest、q11 exporter/helper/helpertest、q11 consumer、acceptance matcher tests、q11 staticcontract tests、runtests加两个测试入口。没有混入其它dirty工作树。源清单75fa40d29f09028e46f815a04c95bbe6a9672aa7e54c1b927e7b7a6e5d39f248，tar9b0df5da6d206bf0de25dc0965880b58c739c9ff8065bf7c8b049da578dbdabe，162文件。远端只读deployments/n8-gemini-gpt-20260920-central-d；runs/n8-central-d。完整codegate已提交2589（尚待确认live/结果），8物理核16G，排除保护节点。必须完整codegate main/robust/Python均exit0及身份匹配后才提交D的q11真实两阶段任务。cluster_readiness正在只读复核consumer与exporter字段/错误放行风险，等报告。

接下来：查询2589与审计报告；修具体失败而不放宽物理阈值；成功后审查D的q11 sbatch、队列再提交八sector真实验收，保持既有raw/Atlas。眼前剩余为整体代码检查与q11八扇区真实验收，以及观察N8生产状态L2绑定；完整N8其余物理门仍未完成。每次上下文压缩仍先读本文。
## 2026-09-20 08:38 UTC：D全代码门通过、E补来源绑定、性能问题

2589 D完整代码门于08:33:46UTC结束，main/robust/Python/job全部exit0，主控cmp部署与stage一致。独立复审发现q11 consumer未核对exporter hash与payload.postprocessing来源；已由acceptance_audit只改consumer与acceptance test集中核验runtime exporter/helper SHA、refinement version与payload全部request元数据，加入篡改负例。候选E仅这两文件区别于D；manifest8a42637d0c98fb9e6fc434e12a2811e30aaec38cda0c3445175bcccaec4865e3，tar65f5c2a0714e3fccd093a2073933fc4a653d87dabf7e5fe70d5899f3aaf65064。完整代码门2591在RUNNING，目录runs/n8-central-e/code_regression_2591_20260920T083638Z。通过后使用已上传submit_e_q11.sh，参数为此code_regression目录名和E manifest；脚本严格核验四项exit0/部署身份/部署stage一致后才sbatch8物理核128G48h排除保护节点。还未提交真实q11。

用户新增要求：从物理计算量、CPU利用率、多核并行、内存评估真实优化价值。主控已读取现有遥测并保存 docs/N8_OPTIMIZATION_VALUE_ASSESSMENT_20260920.md；原始快照review/n8_central_20260920/performance_snapshot_20260920.json。08:34:53UTC快照raw全程平均5.673/8核70.91%，采样峰值2.65GB；Atlas5.440/8核68.00%、2.14GB；L²66空间84.276s平均1.100/8核13.74%、1.19GB。近1min raw86%/Atlas84%；阶段差异明显。raw已完成L0/L1共20分支进入L2；AtlasL1。均非最终峰值，不能拿64/128GiB申请值减RSS称省内存。L²已证实有限成本覆盖N8，有实际检验价值；q11是正确性修复（40→48增加工作）；总体提速与强扩展性未有公平基线，不得宣称完成或预测倍数。l2_implementation正在只读给出L²复杂度/证据边界说明。

接续优先仍是2591通过后真实q11八sector验收，不能为了性能评估而停止原目标。保护2469不动，额外2590 SimBootJob为其它用户任务不动。既有raw2578/Atlas2584保持运行。
## 2026-09-20 08:46 UTC：E全门通过，q11真实2592运行

2591候选E代码门已于08:45:33UTC完成，main/robust/Python/job四项exit0。submit_e_q11.sh再次逐项核对状态、源manifest、deploy/stage一致及部署哈希后提交2592；08:46UTC squeue确认RUNNING于epyc7j13-256-1，8物理核128G48h，排除保护节点。输出runs/n8-central-e/q11/n8_q11_2592；legacy_q11_export阶段已开始，尚无一个sector完成或物理PASS证据。下一步检查logs/legacy_q11_export.log、status.tsv与telemetry，检查所有8sector旧参考40+8、Gram/残差/边界，再核实current_q11_regression开始及真实N8 L²绑定，不能只看RUNNING。E正式source manifest仍8a42637d0c98fb9e6fc434e12a2811e30aaec38cda0c3445175bcccaec4865e3。

性能评估文档已完成（N8_OPTIMIZATION_VALUE_ASSESSMENT_20260920.md），增加了N6算符动作串行约0.95ms/并行约3.02ms的实际小体系反例（不是N8结果），强调CPU占用不等于强扩展性。L2只读agent复核原raw组合展开与新局部CG/channel路线确有不同工作量，但不能把全空间估计升级为逐态raw残差；原完整N8验收仍未通过。主控没有追加cache或更多算法变动。
## 2026-09-20 09:01 UTC：用户要求收缩防御性编程；N8 raw L²直接检验通过

用户最新明确要求物理计算优先，不要过多安全性验证。已审查并写docs/N8_DEFENSIVE_PROGRAMMING_REVIEW_20260920.md：保留H/L2/C2残差、Gram、简并完整性等物理必要检查；纯元数据变更只跑针对性测试，不再每次重复9分钟完整代码门；部署与driver身份一次记录即可。之前“任何候选都强制完整代码门”的主控工作约束被此明确更新取代，应按变更影响选择测试。保护作业/不改运行中冻结代码仍保留。不要再因factor的production_mapping_verified=false词义额外加门，独立审计撤回该P1认定：没发现映射反例，uniform全空间界不需逐态消费系数。

L2子智能体driver准备过久且继续扩展，主控已interrupt并接管最小driver review/n8_central_20260920/l2_n8_raw_crosscheck.jl，SHA5ab0234ab56efa5eeade136f4b2a2fba0014dd56719328b2bcb23a6023344166。仍使用冻结E已通过的生产代码；没有修改witness、没有新增cache、没有重新整套codegate。明确限额3M raw states、10M lift terms、100M ladder candidates，2物理核32GiB30min，排除保护节点。

作业2593 completed/exit0：真实N8 H(theta=-0.8904,u=1)各一个最低H本征态，q00 L32/dim1与q11 L31/dim2；实际lift到M0原始基底、独立bit-level升降作用得到完整L²残差。q00 raw support1362354，rawnorm1.0000000000003764，E62.05365034964775，Hres0，L²期望1056、测得1055.9999999987836，归一化L²残差1.4980769742245336e-11 < factor estimate1.6934162357619537e-8 <5e-7；错误L33标签残差约66拒绝。q11 raw support1770560，rawnorm1.000000000000484，E59.198172494173825，Hres1.4210854715202004e-14，L²期望992、测得991.9999999999228，残差5.96894628674025e-12 <factor1.3930144075541642e-8；错误L32标签残差约64拒绝。wall44.96893s，CPU49.090172s，2核利用率54.58%，采样峰值RSS900853760B。证据runs/n8-central-l2raw/test_2593/{q00_L32_raw_l2.toml,q11_L31_raw_l2.toml,telemetry/resources.json}，已下载本地review/n8_central_20260920/evidence_l2raw。

证据范围：新增两个真实N8高L本征态的完整raw-action交叉验证；不能宣称所有低L或全部态直接验证完毕。结合66空间uniform factor数值界，有实质独立验证进展，不改变完整N8未通过状态。

q11真实2592于08:53:59UTC失败：第7sector q11_P-_X-_Ry+的40/41 gap1.3500311979441904e-13，正确触发跨40简并拒绝。不是旧Gram错误，也不是多余安全检查。前六sector推进不等于全部验收；没有完整导出文件，未进入current_q11_regression。审计文档docs/N8_Q11_BOUNDARY_FINDING_20260920.md已提出将40明确为最低数、发布至整簇末k并保留至少2个簇后guard的科学方案，需同步计数/consumer/helper契约；尚未实施，不静默改阈值/切簇。当前用户优先L2与收缩防御性流程。
## 当前用户指令：立即实施q11边界整簇修复（v6，进行中）

用户已明确授权把第一项抓紧实现。acceptance_audit独占helper/exporter/helpertest，cluster_readiness独占consumer/acceptance matcher/staticcontract tests，均沿用luna/max；主控负责commonrunner/pipeline摘要、提交文档和集群相关测试。只跑相关三套测试，不重复全套9分钟。

统一v6契约：global minimum_states_per_sector40,initial_solver_requested_states48,maximum_solver_requested_states160,minimum_guard_states2,sector_count8,total_state_count/solver_total_state_count各actualsum。payload.request对应同名最低/初始/最大字段，删旧固定target/solver数量语义。persector states/requested_states/published_states均实际k，minimum_states40，solver_requested_states实际n，effective_ncv实际；guards编号k+1:n；window字段boundary_cluster_start/end/size、boundary_gap_after_published、guards_after_boundary_cluster、boundary_energy_cluster_tol、boundary_verified。窗口按相邻gap<=1e-8扩展，polar内部仍anchor直径聚簇，两个用途不可混淆。仅捕获明确WindowIncomplete异常增求16态，最高160；物理残差/Gram/rank失败不得重试掩盖。computed branch/global cutoff按reference实际k。

主控已改n8_legacy/pipeline中的q11_global_reference_state_count_required为minimum及描述文字，并更新docs/n8-q11-cluster-example-submit.md。目标F从冻结E复制8个限定源码/测试文件+上述doc，不混入其它工作树改动。review/n8_central_20260920/package_f.ps1、deploy_f.sh、q11v6_test.jl/.sbatch已准备，尚未打包/部署。targetdriver含helper、acceptance matcher、q11static三套，4物理核8G30min，排除保护节点。下一步等worker冻结，root复核字段/窗口循环，提交targettests通过后真实两阶段q11。不要误用此前要求全codegate的submit_e_q11脚本；用户已授权按影响测试。
## q11 v6修复已实现，定向集群测试2594

主控已接管helper与helpertest，acceptance_audit仅完成exporter，cluster_readiness完成consumer及其两套test。冻结F只覆盖8个约定源码/测试和提交说明；manifest8720675ffb0f9c85b3a4bc14a16725babf60c50bb2603881c64fd2eb2f221d64，archive57e0ca076b1845aff8deec43526cb206b4dc2da8903bbc4cf0acc430b828b180。远端deployments/n8-gemini-gpt-20260920-central-f只读；定向测试2594已提交，runs/n8-central-f/test_2594。driver加载exporter并测试helper、acceptance matcher、q11 static contract；未重复全代码门。

实现：minimum40向后保留相邻gap<=1e-8整簇，至少2个簇后guards；只有WindowIncomplete重试48+16直至160。helper新增40→41以及链式边界测试，内部polar聚簇仍anchor直径规则。consumer以actual k设置exact-L请求并做全局谱匹配，最低320与actual总量分开。修过worker window.minimum_states字段错配和fixture tolerance赋值顺序，仍待真实测试，不提前宣称通过。2594通过后手动sbatch frozen F的cluster_n8/n8_q11_two_stage.sbatch，8物理核128G48h，--exclude=example-node-384-0，旧源仍readonlybaseline，输出runs/n8-central-f/q11；不要用要求全代码门的旧submit_e脚本。原raw2578与Atlas2584仍RUNNING，保护2469与其它2590不动。

## 2026-09-20 高核实测进展（约20:44，Asia/Shanghai）

2610（64核主测）与同机8核参考2611均已完成，exit0，两个summary的physical_gate均为true。两次非warmup solver repetition的平均耗时如下；这些是稳态 `solve_seconds`，不含warmup，也不是全流程作业wall：

- block_ritz：8核1.402128249秒，64核2.164831773秒。
- KrylovKit：8核1.761415019秒，64核2.810081242秒。

不要用cold warmup时间替代稳态solver时间作核数比较。2612（128核）仍运行：block_ritz warmup 82.757秒、两次稳态81.441与82.092秒均通过；KrylovKit warmup 107.913秒、rep1 103.645秒通过，rep2仍运行。2614（256核）仍运行：block_ritz warmup 483.140秒通过，后续solver工作仍运行；暂不能报告该作业最终physical_gate或稳态均值。

约20:44的Slurm运行中快照：2612.0 AveCPU=13:58:05、MaxRSS=3367320K；2614.0 AveCPU=11:47:31、MaxRSS=4280480K。这些是运行期间的累计step统计快照，不是最终全流程指标或瞬时CPU曲线。作业结束前仍需分别检查summary和Slurm状态；不要把RUNNING或单次快照写成通过/终态。

用户最新原则：不从头重写solver，只适配成熟库；停止预算计数优化和主链pre-admission方向；Astra已实现按需workspace。PRIMME构建/测试脚本由另一位Luna准备过久，root已催促直接推进；此处只记录推进要求，不代表构建或物理测试已经运行、通过。

## DQCP方向说明

后续实施边界与已完成/未验证/暂缓项见 [DQCP_NEXT_DIRECTION_20260920.md](DQCP_NEXT_DIRECTION_20260920.md)。其余N8测算的取消确认由另一位Luna处理。

2594定向测试已完成exitcode0，332/332断言通过（helper34、matcher101、static197）；wall64.8537s，RSS624910336B。日志/资源已下载review/n8_central_20260920/evidence_q11v6。提交脚本曾把resources的exitcode误写exit_code，已修正；该错误发生在sbatch前，无重复作业。真实两阶段q11作业2595已提交，10:04UTC左右确认RUNNING于epyc7j13-256-1，8物理核128G48h。输出runs/n8-central-f/q11/n8_q11_2595；尚未获得八扇区完整导出或新旧谱比较结果。下一步直接看2595的legacy_q11_export日志及status，确认第7扇区完整边界簇、8扇区实际发布数和守卫，再看current_q11_regression，绝不能把332测试通过等同完整N8物理通过。

## 2026-09-20 19:41：用户新指令，冻结后由Astra medium只调研
已冻结完整当前代码及集群结果到review/exact_l_astra_research_20260920_193920，详见BASELINE.md。三名新agent astra_solver_research/astra_memory_decomposition/astra_pipeline_parallelism均gpt-6-astra medium。用户此轮仅研究成熟求解器接入、按需内存/问题拆分、全流程并行与独立扇区；不改生产、不提交或取消作业。未来算法工作先查成熟工具，确认缺口才自研。固定结果非终态；原2578/2584/2595继续。原luna agents均停止或完成，不参与此次研究。

Astra medium三项研究均完成，主控复核并写review/exact_l_astra_research_20260920_193920/reports/00_synthesis.md；01/02/03为分报告。首选KrylovKit BlockLanczos适配现有算符、PRIMME备选；校准共享canonical计数与按需family/C2工作区；先按L分片保留context共享，再测jobs×cores。wrapper固定8核，现有多RHS按列、MGS默认，生产漏存phase_seconds。所有仅研究未实测未实现；初次验证限一个简并toy+一个实际块，不以全Atlas/q11/K/OPE作首次试接门槛。归档source复核未被agent修改。

## 2026-09-20 20:00：用户授权快速实施1/2并推进资源测试

用户明确允许把实现派给对应GPT-6智能体。已复用三名Astra medium在隔离review/exact_l_astra_research_20260920_193920/candidate实现；原source快照和运行中部署不动。
- solver：Core Project pin KrylovKit0.10.4，lowest_states backend=:krylovkit可选、默认:block_ritz(:native别名)，新krylovkit_backend.jl保原H绝对/相对残差，warm seed+独立random块，实际block宽记录。cached_lowest按backend区分缓存。test_krylovkit_backend只旋转三重简并+错误warmseed。
- memory：affine_family keyword materialize_terms=false，terms=nothing只给at调用用，默认兼容；admission的action_bytes不再重复加canonical，保留其它scratch/transpose/meta及action数量上界。test_exact_l_memory_reuse有N4作用/共享/预算检查。
- root已接n8_legacy_regression的lazy family、N8_SOLVER_BACKEND及每次扩窗的wall和raw.info记录。仅candidate改，未回填工作树生产代码。
- resource：experiments/exact_l_resource_probe.jl和cluster_n8/exact_l_resource_probe.sbatch：N6/L0/q00/nev12默认，实际H比较block_ritz及krylovkit，fullH/C2/Gram、能量与C2重数检查，warmup+reps，分阶段时间和states.jls。可配置8/16/32核及EXACT_L_PROBE_DEPOT；BLAS1；测量脚本已有物理核绑定。用户授权提交此测试，无需再问。
- 2596安装失败：旧O5 compatCore0.1 vs当前Core0.2，candidate/models/O5Vector/Project.toml已改0.1,0.2。
- 2597失败：计算节点DNS不可外网下载。主控本机下载官方KrylovKit0.10.4、VectorInterface0.6.0、PackageExtensionCompat1.0.2到implementation/vendor，复制进candidate/vendor；离线Pkg.develop三个路径一次完成，不需Requires。依赖下载有hash记录。没有在本机运行Julia。
- 2598正在定向测试，离线Pkg解析成功更新远端candidate Project/Manifest（注意需下载同步本地）。目录/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-astra-impl1，candidate开发候选尚未只读冻结，scheduler/check-2598.out/.err；tests结果check_2598/telemetry。安装depot runs/n8-astra-impl1/depot。
下一步：2598通过后读取日志，下载resolved Project/Manifest，冻结候选，再提交probe小N6 reps1物理pilot8核（空闲xeon8474c-512-0），通过后8/16/32同节点顺序强扩展及同工作量2×8吞吐对照；大核只有实测值得才扩。原2578/2584/2595继续，保护2469/2590及example-node-384-0不动。资源测试不等于全N8通过，不能宣称加速。每次上下文压缩先读本checkpoint。

## 2026-09-20 20:07：集中 DQCP；pilot 接口修复
用户要求先集中 DQCP，继续仅 SO5DQCP exact-L 主链；不扩展 O5 模型计算。2598 两项定向测试已通过 1623 断言，解析后的 Project/Manifest 已同步 candidate。2599 N6/L0/q00 双 backend 均完成求解，但 driver 的 apply(full_c2, real V) 产生复输出/实输入 dtype 不匹配，SO5Casimir getindex 报错；不是物理检验通过。Astra pipeline 仅修 driver，使用 ComplexF64 同型逐列 mul! 和同 task workspace，阈值未改。root 核对并冻结新部署 deployments/n8-astra-impl2，旧 impl1 保留。复测2600已提交8核xeon8474c-512-0，输出 runs/n8-astra-impl1/pilot/probe_2600_single_r0。通过才提交 N8/L0 的8/16/32顺序同节点测试；implementation/submit_resources.sh已改指向impl2和2600，尚未上传提交。原2578、2584、2595仍运行未动。实现仍在隔离candidate，未回填dirty主工作树。
2600 已完成 exit0，N6 L0 q00 两个backend各warmup+1次重复均通过，summary physical_gate=true（包括跨backend谱/C2重数匹配）；本地证据 implementation/pilot_2600。已提交DQCP N8 L0 q00 nev12 reps2顺序同节点强扩展：2601=8核，2602=16核afterok2601，2603=32核afterok2602；runs/n8-astra-impl1/scaling/probe_JOBID_single_r0。继续先读summary/process.log检查实际进展，不把N6通过写成N8通过。若前序失败后序会DependencyNeverSatisfied，需处理自己的依赖作业。用户强调只集中DQCP。后续2×8吞吐对照尚未提交，主工作树实现未回填。

## 用户资源优先级更新：多机 > 同机CPU/内存绑定隔离 > 同CPU多个小测试
已采用两台同型号xeon8474c-512-0/1并行，避免全局串行。2601已结束：N8/L0/q00 dim1995 full26452，KrylovKit warmup+2reps均通过完整H/C2/Gram（Hmax5.73e-9,C2max4.90e-9，稳态solve约1.86s）；旧block_ritz warmup C2max1.0047e-6>5e-7未通过，故整体physical_gate=false，不能报告公平加速。2602/2603因依赖失败未启动，已明确scancel仅这两个自己的测试。
候选driver收紧双方求解tol=1e-10,atol=1e-9（物理验证阈值未变），冻结新deployments/n8-astra-impl3。双机交叉核数测试已提交：node0 2604(8核)->2605(16)->2606(32)；node1 2607(32核)->2608(16)->2609(8)。两条独立链同时运行，每条afterany避免一个结果失败卡住整个资源测量；每个job独立保留passed/failed，不以调度完成判物理通过。输出runs/n8-astra-impl1/parallel_scaling/probe_JOBID_single_r0。同型号双节点每种核数均测可分别算节点内强扩展，不能混不同节点耗时直接归因核数。原生产2578/2584/2595及保护节点不动。以后优先多机，无须另问许可。

## 20:18 用户质疑旧作业，实时只读诊断
2602/2603已取消并替换。新2604（N8 L0 q00 8核，impl3收紧solver精度）完整physical_gate=true、exit0；新旧backend各warmup+2reps均通过，不能外推全q11。2607(32核)仍运行，其block_ritz warmup通过。
2595非无CPU卡死：当前step1 CPU持续增长，samples近1秒增6.9CPU秒；已有L2分支文件20:12更新。summary按完整L批更新，记录8/132分支5pass3not_passed，另L2已有2个分支文件未汇入该summary。具体L0 P+X+ fullC2max1.6526e-6>5e-7，而Hmax8.122e-8通过，属于物理残差不合格。分支L2_binding=true且operator_bound within tolerance；summary仍有旧missingL2文案，不要直接复述为当前主线没有L2实现。
2578 summary180/330，40pass140failed（14个L×10分支构造前内存门拒绝，不是140次物理失败）；2584 summary20/330且20pass0failed，日志准入L2。两者仍需区分低更新频率与卡死，agent只读补查遥测。2590和2469 simpleboot日志20:15仍推进，CPU活跃，未见近期停滞证据；未改动。sacct unavailable（accounting disabled），不要用.batch低CPU当计算不运行，应读.0/.1或samples。

## 2026-09-20 20:36 UTC：N8高核资源探测已提交；PRIMME构建任务接续

用户要求补测64/128/256物理核，并最终报告全流程平均CPU利用率及约1秒采样结果。实现脚本仅在review/exact_l_astra_research_20260920_193920/implementation/submit_highcore.sh；脚本已改为LF，提交后未重跑。冻结deployments/n8-astra-impl3的driver/wrapper未改。wrapper继续使用既有measure.py --bind-physical，不新增监控。输出根目录runs/n8-astra-impl1/highcore。

提交前example-node-384-2/-3/-4均为IDLE、CPUAlloc=0、2 sockets×128 cores/socket、ThreadsPerCore=2、CPUTot=512。六个作业已提交并用squeue/scontrol核对：2610=节点-2/64核，已COMPLETED、ExitCode=0；2611=同节点8核afterany 2610，RUNNING；2612=节点-3/128核，RUNNING；2613=同节点8核afterany 2612，PENDING/Dependency；2614=节点-4/256核，RUNNING；2615=同节点8核afterany 2614，PENDING/Dependency。输出分别在runs/n8-astra-impl1/highcore/example-node-384-{2,3,4}/high_{64,128,256}与对应ref8_after_{64,128,256}。2610 exit0不代表物理门通过；summary/谱与残差尚待结果审查。

一次scontrol快照的CPU/分配字段：主测请求CPUs/Task=64/128/256；Slurm显示AllocTRES cpu=128/256/512，节点每物理核双线程，报告时保留该原始字段，不把它误作实际Julia线程数。一次sstat只读实际计算step .0（非.batch）：2611.0 MaxRSS=739680K/AveRSS=733004K/AveCPU=00:00:33；2612.0=3367320K/3239888K/01:58:08；2614.0=4280480K/4146424K/01:59:32。以上是运行中单次快照，不是全流程平均；sacct记账不可用，不据此补造已结束2610统计。作业完成后再读summary、Slurm stdout/stderr及已有采样，汇总全流程CPU均值和约1秒利用率。

接续PRIMME小型构建验证已获授权：从本地review/exact_l_astra_research_20260920_193920/candidate出发，在远端runs/n8-astra-primme1/candidate仅覆盖9个指定文件（Core Project.toml、FuzzySphereCore.jl、solvers.jl、primme_backend.jl、primme_shim.c、build_primme.sh、PRIMME_BUILD.md、primme-v3.2.3.tar.gz、test_primme_backend.jl）；保留已冻结的impl3，绝不改旧deployment。核对PRIMME tar SHA256=72fc4952ef9958b79a12de098384ff88995b7bcb1082958cd37aab05773a8a4。按PRIMME_BUILD.md用Julia 1.11.7与指定OpenBLAS库编译，并提交4物理核/16G/30分钟normal compute job运行test_primme_backend.jl；Julia使用--compiled-modules=no、--threads=4、复用runs/n8-astra-impl1/depot及shared depot。禁止联网Pkg.resolve；仅Manifest确有需要时做离线resolve，若失败先报告，不盲重试。无新增监控，仅Slurm日志与实际step .0的sstat。

## 2026-09-20 12:52 UTC：按最新要求停止N8测算并暂停PRIMME

用户要求停止N8其它测算并重梳路线；停止共享矩阵重复计数、预计内存准入工程，直接在Slurm内存限额内实跑并接受OOM结果。Astra正在隔离candidate实现按需H/C2工作区并移除runner预拒绝；旧冻结运行与部署保持原样。

已按用户明确授权执行 scancel：2595（n8-f-q11）、2584（n8-c-atlas）、2578（n8-b-raw240）、2614（n8-hi256-4）、2615（n8-ref8-4）。取消后我的唯一squeue快照显示2595、2584、2578、2614为COMPLETING，2615已不在队列；随后root独立squeue确认上述N8作业均已退出队列。2590与2469均仍RUNNING且未触碰。2610/2611/2612/2613在我的该次队列快照中没有队列行。没有删除任何输出或样本数据；保留路径包括runs/n8-central-b/raw240、runs/n8-central-c/atlas、runs/n8-central-f/q11/n8_q11_2595，以及runs/n8-astra-impl1/highcore下2614/2615对应的probe与Slurm日志。

PRIMME构建没有提交job，也没有运行编译或测试。新目录runs/n8-astra-primme1已建立，candidate由只读impl3复制，payload曾在其中覆盖指定9个文件；由于hash校验脚本格式错误，流程停在构建job提交前。candidate、临时payload和上传脚本保留待后续决策；不继续修复、构建或提交，除非用户重新授权。
## 当前主线：N11 实数内存优化并提交单任务
用户明确授权先优化再提交 N11 独占 epyc9755 256物理核/全内存测算。优先谱，OPE随后完善。当前状态和参数见 docs/N11_REAL_MEMORY_RUN_20260920.md；旧N8全验收不再是前置条件。astra_solver_research改谱入口后处理，astra_memory_decomposition整合新source并处理按需工作区，luna_cpu_telemetry准备资源与提交。尚未提交；主控需更新真实jobID与结果。

N11单任务已提交2616，example-node-384-2独占全内存/256线程，remote runs/n11-real-memory-20260920，当前preflight阶段；详细状态见N11_REAL_MEMORY_RUN_20260920.md。不要重复提交，旧N8保持取消。

## 用户要求与alpha_v0.0.1只读比较
已核实alpha HEAD/tag解引用c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c且clean。审查详见ALPHA_V001_VS_N11_REVIEW_20260920.md。原alpha已有N参数化谱/矩阵元DAG、公共basis和真实坐标保存，新入口重复调度且漏接OPE坐标/恢复链。2616无characters，不等于原scalar C+X1+X2+X+分支，不可作为同任务公平加速对照。原版已有realH/scratch/block共享不能当新增收益。建议alpha物理链为主仅移植具体内存修复；此轮仅审查，没有修改alpha或取消2616。
