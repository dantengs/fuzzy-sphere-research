# v0.7.0 CFT/OPE/KK 流水线与优化架构独立复审

审查日期：2026-09-19。对象：`kimi-ds-gemini/`，HEAD `9d3e84c27042a5982ca36b969ed6f870e26cd0f6` 加现场未提交修改。以下源码路径均相对此仓库，行号按本次读取版本。方法：静态调用链、Git diff/历史、现存 TOML 交叉核对，另独立运行 N3/N4 O5 公开入口探针；未执行会覆写 `results/` 的测试或实验，未修改生产文件。现存完整流水线结果数值是文件证据，不宣称本审查已独立复算。

## 结论

**不能据现有证据认定“阶段 E/F 已打通、两模型所需 CFT/OPE/KK 完整验收、O01—O03 已修复、准予生产发布 A+”。** 有真实的小体系谱、矩阵元、KK 计算组件及新求解器工作，但 v0.7.0 报告把拒绝的诊断拟合、旧流水线的重跑、能量字段命名和并发缓存改造扩张成了更强的完成结论。

此结论不等于“仓库完全没有 KK/OPE”：旧 `o5_conformal.jl`、`n8_pipeline.jl` 已有实际实现；历史 `results/n8_p1_complete/summary.toml` 甚至保存了 2026-09-17、`fit_accepted=true` 的结果。它们应被保留并区分历史来源，不能算成本轮完成新求解器、窗口、内存优化的验收。

## P1：O5 拒绝拟合的训练残差被描述为生产物理验收

- `experiments/o5_conformal.jl:4-10` 固定 N=4，用普通 `prepare`、`lowest_states(... method=:dense, nev=length(space))` 求完整小块；没有调用新 `flavour_hw_nullspace`，没有以该实验认证新大体系生产求解器。
- `experiments/o5_conformal.jl:17` 明确测试 `!result.fit_accepted`，注释说明 N4 没有独立第三后裔锚点。源码 `models/O5Vector/src/conformal.jl:78-96` 在没有第三态时仅有泄漏约束和标定约束两行，却要求 rank=3、三行且第三后裔被夹住才接受拟合。
- `results/o5_conformal.toml:9,17,22-25` 明确写 `fit_accepted=false`、`accepted=false`、rank=2、`third_bracketed=false`、diagnostic vacuum leakage=2.1985e-30。这个近零量是拟合样本内的诊断，不能替代独立验证。
- 原始生成元的真空泄漏是 **0.11795535905145768**（同文件 `:32`）；报告 `docs/物理计算审查与缺陷根治最终交付报告_20260919_v0.7.0.md:128` 只强调 diagnostic 的机器精度零泄漏，掩盖了生产接受条件未满足的关键事实。
- 投影后残差并非全体机器精度：raw 为 `[0,0,0.03727082894,0.02944841819]`，diagnostic 为 `[0,0,0.02827110996,0.01600611951]`（结果 `:16,28`）。它们可能是有限 N 下 low-K 子空间与 H 不闭合的真实投影误差，**不应直接判为求解器数值错误**；但也不能把全体投影态称为严格 H 本征态。`packages/FuzzySphereCore/src/conformal.jl:41-61` 明确计算的是所给源空间内残差。
- `alpha=3/(E_stress-E0)` 是预设 ΔT=3 的标定（`models/O5Vector/src/conformal.jl:67`），不是独立验证 ΔT=3。OPE 函数 `:121-128` 返回绝对微观比值，结果也正确写为 `finite-N microscopic-normalized estimator`。保留此物理解释，不能转述为已获得完整连续 CFT 的带符号 OPE 数据。

真实性核对：`git diff -- experiments/o5_conformal.jl` 只有 **5 行新增**，内容是计算、打印、保存 `E0` 和 `cft_first_gap`。该文件最近已提交变更来自 `86a32c1`（2026-09-14）。本轮重新产生结果可以算一次运行，不能称本轮新建完整 KK/OPE 算法或新求解器接线。

## P1：DQCP 两份谱结果未构成 CFT/OPE/KK 流水线

- `results/dqcp_n4_L0/summary.toml:5-12` 请求 L=0、target_casimir=0、3 态；`results/dqcp_n4_L1/summary.toml:5-12` 请求 two_L=2 即 L=1、**target_casimir=0**、1 态。L=1 是空间旋转自旋，仍是 SO(5) singlet；不能与 SO(5) vector 表示混淆。报告 `:132` 的“矢量扇区”若不明确空间自旋含义会误导。
- `experiments/run_dqcp_sector.jl:250-263` 所谓 CFT 处理仅计算第一能量、前两能量差、按能量容差分组计数；没有 stress 标定、尺度维数匹配、生成元、三点矩阵元、KK 投影。
- 因此这些文件支持“小 N 指定 singlet 扇区能谱回归结果”的说法；不能支持报告 `:19,123-133` 的“两模型端到端 CFT/OPE/KK 打通”。L0 的 summary 还记录 `resumed_from_checkpoint=true`（`:14`），应明确本次是恢复结果。
- 没有独立维数/边界证据时，请求 3 态和 1 态不能自动解释为“完整扇区能谱”；报告 `:185-186` 的“完整”应限缩。

## P1：旧 n8_pipeline 的接线、窗口与新结果仍需单独验收

`results/test_n4_o5/summary.toml` 是现场新增、时间为 2026-09-19 的真实 Exact-L 路径结果。不能忽略它；但它同样不是完整完成证据：

- `:16,19,23` 为 fit_accepted=false、rank=2、independent_vacuum_rows=0；`:32` 的投影 H 残差包含 0.03652620924。
- 目标窗扩展后 K² 差为零，源码 `experiments/n8_pipeline.jl:220,253` 的目标边界为 Δ=5.5→6.5，源边界仅 4.5；严格 lowering 定义（`packages/FuzzySphereCore/src/conformal.jl:25-29`）使高于全部源能量的新增目标行必然无贡献。该比较可以验证代码一致性，不能验证较低目标行是否遗漏。
- 源扩窗 Δ=4.5→5.0 也没有引入新态：结果 `[states.scalar].energies`（`:188`）13 态，`expanded_source_states=13`（`:13`）。因此 `source_window_ope_difference=0`（`:41`）不是独立更大源子空间的稳定性证据。
- `n8_pipeline.jl:8-22` 有守卫态和边界簇扩展代码，这是可保留的数值证据机制；它不是严格漏态计数证明。
- 该脚本的 solver 路径是 `cached_lowest!` / 旧 `lowest_states`（`:197,216,221`），O5 压缩走 dense/iter HW 的完整 W 并组装 `W'AW`（`:70-80`），不是新 `flavour_hw_nullspace`。故 N4 流水线结果不能认证新 nullspace 路径的完整物理后处理。
- complete 模式默认与 `compressed` 绑定（`:167-168,375`），一次索求所有压缩态（`:215-218`），扩窗差按构造复用旧对象并填零（`:244-251`）。若确已完整，它在数学上可以合理；但这不是实际扩窗实验，不是按需求缩小内存的窗口方案。
- O5 operator checkpoint 仅核对 sector metadata 和尺寸（`:37-55`），源码直接要求改模型代码后手工删除缓存（`:25-27`）；没有新代码/算符规范/载荷指纹认证。

## P1：compressed_sector 生产入口仍未修 F14

- `experiments/compressed_sector.jl:46-50` 仍声明并调用 `solve_penalized_eigenspace(... mu=2.0)`，没有换成报告描述的新入口。
- `:61-64` 的 check 模式仍计算 `de.W' * W`，但该函数没有定义 W。静态可确定该分支到达此行即产生未定义变量错误。
- `:6-10` 的 Chebyshev/W 序列化描述与 `:49-50,69` 的实际 penalty/只保存 eigenpairs 不符。
- `:42` 仍强制 full GC。不得仅把报告更新为“已根治接线”而保留这些行为。

## O01—O10 逐项核对

O5 公开入口独立实测：新增审查脚本 `o5_public_entry_probe.jl`，Julia 1.11.7、单线程、BLAS=1、禁用 compiled modules，输出仅为同目录 `.log`/`.toml`，退出码 0。N=3(dim=4) 和 N=4(dim=20)，默认参数、显式 `num_th=1`、提供实 C2 三种请求全部返回 converged；求解器自报最大 H 残差 3.18e-16、C 残差 1.51e-15。**这些 sol 字段自身不是独立完整 action 重算证据**；探针已另加 `full_h_residuals=norm(ref*v-E*v)` 和 `full_casimir_residuals=norm(p.observables.C2*v)` 作直接检验，见同目录结果。N3/N4 基态分别 0.08478746820493767、0.13785878562159742。**旧 F11 默认线程/模块名阻断在这些路径已实测消除**，不能重复旧问题作为当前失败项。这仍是小空间 p=n 的行为，未认证大体系迭代分支；脚本未做独立完整物理 oracle 对照。wrapper 的 `flavour_hw_iter.jl:99-110` 用 H/C 共同类型建 seed，core `solvers.jl:743-744` 由 seed 再提升类型，因此不能仅凭 H 实/C 复猜测该 wrapper 一定 MethodError。

重跑直接 action 检验已完成，六请求均返回 converged、进程退出码 0；**独立于 sol 诊断字段重算的最大完整 H 残差为 3.1754612961586523e-16，最大完整 C₂ 残差为 1.959480693276609e-15**。这里的“独立”仅指残差重算，不是 H/C₂ 算符或谱的独立物理实现；两者都使用同一模型装配结果。

| 项目 | 当前可确认实现 | 未完成或未验收的部分 |
|---|---|---|
| O01 composite 共用 arena | ObservableSum/SO5Casimir 构造器能归一化 terms，新增按任务 workspace；是实际并发改造 | `models/SO5DQCP/src/observables.jl:113-118` 仍逐项 clone `action_workspace(B)`，再加 wrapper bx/by；`tensors.jl:4-10,27-31` 每个 DensityTensor 仍有独立输入、输出和 scratch，`:16` 每项 gather。没有交接要求的共享一次布局/跨分量 scratch；原 plan 的 terms 也已持有可变 buffer，并非真正零工作区 plan。不能声称 O01 内存优化完成。 |
| O02 只读块/转置去重 | clone 共享只读 left/right；scratch 的 IdDict 去重可见于 `action.jl:242-246` | 原构造 `action.jl:71-77` 对每个 reverse task 调用 `Matrix(t.R24')`/`Matrix(t.R13')`，没有身份缓存去重实体转置。 |
| O03 missing RME/会话缓存 | serial `local_rme` 有 get! 复用 | `O5Vector/src/exact_l.jl:801-806` 并行路径提交所有 key；`:666-684` 每项无条件 compute 再覆写字典。缺失项过滤未做。DQCP `cleanup.jl:1-5` 仍全局无锁 empty shards + GC，无会话归属；新的 ScopedShardCache 没有接到这些数学缓存。 |
| O04 精确离散压缩 | 旧 DQCP compact_isometry 和 n8 pipeline 的选择 character 接线存在（`n8_pipeline.jl:100-105`） | 新 `solve_dqcp_sector` 仍直接 full BlockAction（`SO5DQCP.jl:67`），未把 compact 约化接成新求解器的优化路径；跨通道 OPE 等价与实际峰值需要认证。 |
| O05 闭合窗口/避免完整 W | 旧 n8 `cached_window` 和矩阵元流程存在 | 本轮示例扩窗无有效新增源态；压缩默认全谱/完整 W，未交付按用户物理需求的窗口证书与完整通道清单。 |
| O06 target tile Gram | 有逐电荷通道 streamed Gram，数学组件可保留 | `observables.jl:671-673` 仍分配完整 `k_dim×m` 实/虚 U；`:683-696` 整列作用后整体 Gram，没有目标 tile 输出新内核。 |
| O07 block/restart | 新 solver 确有多初值块与最终 H 残差检查；不能说毫无代码修复 | `solvers.jl:747-809` 固定 m/p，`:811` 后两遍 Block Lanczos；新路径未实现交接要求的厚重启/locking/预算准入。小 n≤m 时 p=n，退化成完整空间初始块，不能把 N4 通过当大规模有限块算法验证。旧 lowest_states 有 restart，不等于新 nullspace solver 已具备。详细数值缺陷以专门 solver 复审为准。 |
| O08 阶段 worker 策略 | 底层已有 owner bins、动态任务和布局阈值 | 没有本轮同工作量、多尺寸、阶段线程/BLAS 对照的端到端性能证据；TLS clone 也不是固定 worker 共享 composite arena。 |
| O09 依赖调度/有界预取 | 仓库有旧 raw 分阶段任务和新的 PhaseGovernor 外壳 | `memory.jl:145-185` 仅阶段变更、strip/cache eviction/GC；在 packages/models/experiments/scripts 搜索未找到其生产实例接线，也未找到新内存额度预留、StateStore 消费者释放、单步有界预取的实现。不能以模块名表示调度已完成。 |
| O10 直接 multiplicity basis | 交接明列长期研究储备 | 未见新实现；按原交接不应把它当本轮必须完成项，也不能称全部 O 优化完成。 |

## TLS 与内存统计的额外边界

1. `observables.jl:121-133,319-331` 的 TLS 字典缓存每个算符的 workspace；它按任务存活，streamed Gram 将局部 `T_charge=nothing`（`:698`）并不能清掉字典中的 clone。clone 继续引用其 source/target 与矩阵。因而“单通道局部赋 nothing 即释放 companion sector”的内存假设不成立，至少在 TLS 清理或任务结束前会保持可达。此处是静态所有权推论，峰值增幅尚未测量。
2. `memory.jl:118-131` 真正删除了 sleep 和第二次 full GC，但**仍有一次强制 full GC**，且 TLS 字典在 GC 之后才清空。本次 GC 不能释放当时仍由字典持有的对象；释放后待未来 GC。`run_dqcp_sector.jl:168,185` 仍在阶段调用此函数，`SO5DQCP.jl:72` 也调用。应准确表述为删除 sleep/减少 GC，不能说强制 GC 反模式全消失。
3. Win32 直接 API 查询（`memory.jl:83-94`）是真改进，但返回的是 WorkingSetSize 而非 PeakWorkingSetSize；失败路径 `:114-115` 静默改用 Julia heap 字节，仍以 RSS 返回，混淆口径。Sys.maxrss 的 fallback 又是峰值口径。无来源标签/采样或 HWM 记录，不能作为真实进程峰值认证。
4. 新并发测试 `test/test_memory_concurrency.jl` 测 N=2、同实例并发和 clone 独立性，是有价值的回归；它没有测 O01 原型→生产的 arena 内存减少、TLS 长任务积累、真实端到端峰值和时间。132 项通过不能推出上述优化完成。

## 建议对外报告的准确表述及后续门槛

当前可以报告：小 N 谱反例有所恢复；O5 既有 N4 dense 和 Exact-L 诊断流程生成了 finite-N 微观 OPE 比值及 raw KK 结果；N4 生成元拟合明确不接受；TLS 隔离、原生内存查询与删除 sleep 已有代码改动。

生产发布前至少需要：修 F14 入口；选择同一已认证 solver 接到真实 CFT/OPE/KK 主路径；列明确目标表示和算符通道；用产生实际新增相关态的独立源/目标窗口检查并保存态变换/规范；将已拒绝拟合和投影误差保留为未完成状态；落实 O01/O02/O03/O06 的真实布局和生命周期；在相同物理工作量下测真实进程峰值及总墙钟。O10 仍按研究储备处理。

“932 PASS”只能说明相应测试集合的断言通过，不能推翻上述直接源码/结果证据。`test/runtests_robust.jl` 又包含 `test_f01_f15_regressions.jl`，报告独立列出该文件再与 master 总数相加，有重复计数；这更不等于 932 个独立生产完整性证据。
