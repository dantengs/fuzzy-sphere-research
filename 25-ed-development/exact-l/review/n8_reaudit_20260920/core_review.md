# 新核心独立复审（2026-09-20）

范围：只读审查当前 `kimi-ds-gemini` HEAD `286e2ac906b51473782d7495175ee61068c9872f` 加未提交重构；未改生产代码、未远程执行、未提交 Git。源码哈希见 `core_source_hashes.json`。下面源码行号以本次工作树为准。此次不是 N=8 数值验收。

## 结论

v0.7.0 的完整 Casimir 假认证、H=I80 简并维数误判、单个错误高能 seed 假最低态这三类问题已有实质修复。当前核心没有在本次小矩阵反例中重现旧的假 `converged`。发现两个仍存的公共求解器接口问题（下述 P2）；它们均不在本次 N8 raw240/Atlas/q11 的实数 `cached_lowest!` 使用链上，不能据此判定 N8 谱错。

当前 N8 计算仍需要真实重跑；已有小体系与 admission 公式证据不能替代 N8 谱、峰值 RSS、运行时间或并发扩展的验收。

## 1. 仍存问题：有独立动态证据

### P2：实 Hamiltonian + 复 Hermitian Casimir 未正确提升标量类型

`packages/FuzzySphereCore/src/solvers.jl:841-843` 只按 H 与可选 seed 推导 T，矩阵 C 重载 `:1366-1381` 没把 `eltype(C2)` 纳入推导；投影工作数组也沿用实 Q 的类型。合法可交换输入 `H=I₂`、`C=[1 i;-i 1]`（C 特征值 0,2），不传 seed 时抛 `InexactError: Float64(0.0 - 0.9978765079933587im)`。相同矩阵传 `ComplexF64[1,im]` seed 后返回 `converged`、E≈1、完整 C 残差 0。

复现：`core_counterexamples.jl` 的 `real_H_complex_Hermitian_C` 与紧随其后的 control；实际输出在 `core_counterexamples.log`。建议矩阵重载明确提升 H/C/seed 的计算类型，并保留无 seed 的复 C 回归。当前 N8 使用实 H 的 `lowest_states` 和单独的 C 标签/验证，不调用此重载。

### P2：完整初始 hint 块可挤掉文档承诺的独立搜索方向

`solvers.jl:795-797` 说初始 hints 存在时仍添加独立随机方向，但 `:837-859` 允许 hints 先占满 `width`，随后 `while k < width` 被跳过。用 `H=diag(1:100), C=0, nev=1, window_guard=2`，给 `e97:e100` 四列 hints、`maxspace=24,m_krylov=20`，第一次即返回 E=97、`window_converged_with_guards`。真正最低能为1。

此例**没有**伪造 exhaustive 证明：`window_complete=false`、`global_minimum_certified=false`，因此不同于旧版虚假 `converged`。但它违反起始方向承诺，并使公共“最低态”接口对多列 warm start 产生可避免的完全错误能窗。建议像 `lowest_states` 的 `:189-193` 一样保留未种子化方向，再按证据等级判定。当前 N8 的 `lowest_states` 已有这项保留；单 sector runner 也只接受 `converged`（`experiments/run_dqcp_sector.jl:361,495`），故本次未认定为 N8 阻断。

## 2. 旧反例：当前结果与边界

脚本从旧 `review/v070_reaudit_20260919/solver_counterexamples.jl` 复制到新审查目录，删除假定旧错误必然重现的过期 assert；旧目录未覆盖。日志中的 `EXPECTED` 文本来自历史脚本，不是当前断言或当前事实，脚本现已将其标记为 `HISTORICAL v070 expectation`。

| 反例 | 当前实际输出 | 判定 |
|---|---|---|
| 80维 interior C=2，混合错误种子 | budget_exhausted，1态，完整 C 残差3.30e-16 | 假表示被修复；预算内未获完整窗口 |
| 80维 interior C=2，默认多列错误种子，要求3态但真实仅1态 | budget_exhausted，1态，完整 C 残差1.00e-15 | 未把候选不足冒充已证维数不足 |
| PSD C=0，旧种子有0.001污染 | budget_exhausted，完整 C 残差3.95e-15 | 原0.63级残差假认证消除 |
| H=I80,C=0,nev=6 | converged，6态E≈1，完整 C 残差0 | 原仅返回4态/误报维数不足已修复 |
| diag(1:80),seed=e80,nev=1 | E=1.0000000000000024，H残差1.01e-13，local guards | 单错误种子不再直接当最低态；未声称exhaustive |
| diag(1:120),nev=6默认预算 | budget_exhausted，H残差最大1.91e-6 | 不再把未达tol的输出当成功 |

实现证据：`solvers.jl:923-940` 全基底下由完整 C action 重建投影；`:968-1000` 只有 exhaustive 且 membership cutoff 分离才能证明目标维数不足；`:1003-1032` 检验全部目标态完整 H/C 残差；`:1035-1065` 将有限空间边界+guards 限定为局部证据；`:1277-1350` 独立保留表示、窗口及全局最低证据；`:1366-1381` 矩阵重载确实传完整 action。

## 3. Compact / plan / arena / N8 admission 调用链

- `models/SO5DQCP/src/SO5DQCP.jl:224-282` compact 路线通过 U lift/full C/restrict，结果 `:108-175` 再 lift 回完整 sector，重新计算完整 H 与 C 残差，失败时降级认证。原 seed heuristic 在 `observables.jl:1410-1417` 被禁用。
- `observables.jl:108-155,554-569` DensityTensorPlan 不存 executor 的 inputs/outputs/scratch；ObservableSum action_workspace 按需构造执行器。
- `packages/FuzzySphereCore/src/memory.jl:34,63-81,90-160` 提供任务所有权检查、有界8项 fallback cache、借用中的 workspace 不驱逐、重入改用独立 arena；`:115-135` 在 finally 清理 arena。
- streamed C 的 `observables.jl:1348-1356,1384-1398` 为完整调用和每个 root 设置短期 arena；GC.gc(false) 仍在 root/charge 循环，不应说已经移除了所有强制 GC。此路线的重建代价未做N8计时。
- **N8实际路线有区别**：`experiments/n8_legacy_regression.jl:509-532` 先算 exact-L memory model、admission 后构造 sector/full H/持久 SO5Casimir；`:557-583` 构建 compact family，经 `cached_lowest! -> lowest_states -> labelled`；`:612-620` 再完整 action 验证并标记 guard heuristic。它没有调用 `solve_dqcp_sector` 的 streamed nullspace solver。不可用后者通过替代前者验收。
- admission 模型 `models/SO5DQCP/src/admission.jl:413-620` 分 builder/context/isometry/solver/verification 阶段取高水位；计入 raw+labelled+lifted vectors、H/C action workspace 及 labelling 工作区；其 `complete=true` 是显式 shape 模型完成，非实测RSS保证。
- N8 生命周期确实接线：raw240 在 `n8_legacy_regression.jl:1191-1197` 清 context、fallback workspace、atomic cache、GC；q11 对应 `n8_q11_global_regression.jl:831-833`。不能沿用旧结论“每L永久累积所有Casimir workspace”。

## 4. 本地验证记录

运行环境：Julia1.11.7，`--startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=1`，BLAS=1，depot 指向根工作区 `.julia-depot`；仅本机小矩阵/小物理体系。N8 admission 仅运行 shape model，不构造N8物理 Hamiltonian、不求N8谱。

- `core_counterexamples.jl`：6个旧负例+2个新接口反例/control；进程完成，见 `core_counterexamples.log`。
- `core_small_suite.jl`：W09 compact 求解26/26、矩形矩阵元2/2通过；其后 W07 37个断言通过后因独立 harness 缺少 `Main.DQCPObservableTests` oracle模块停止。此为测试依赖装载遗漏，不能当生产失败或其余套件通过。原日志保留。
- `core_small_suite_resume.jl` 已按主测试约定补入独立 Fock oracle 模块，再运行 W07、memory/concurrency、admission 与独立N3/L0,L1 streamed-vs-plan及异常退栈探针。最终结果将在下方追加，详见独立 resume 日志。

未验证：N8新谱、历史缓存向量从头复核、Clusterseu并发/RSS/wall time、完整CFT/OPE/KK与N10。没有以断言数宣称这些门通过。

### 最终追加：resume 已完成（exit 0）

`core_small_suite_resume.log` 的最终结果：独立 Fock oracle 所在文件4组共115断言（50+5+32+28）；W07 265/265；memory/concurrency治理197/197；exact-L admission shape模型35/35；自行增加的N3 streamed-vs-plan和异常退出生命周期10/10。N3/L0维数8、N3/L1维数12，复向量完整 streamed C 与持久plan输出差均为0；streamed调用前后fallback大小均为1，显式清理后为0。

加上首次完成的W09 28项，本范围共650次完成的通过断言；不计第一次harness失败前重复的37项，不与历史或根任务其他测试累加。`--threads=1` 下任务并发测试通过不等于多线程/mixed-threadpool验证。原harness退出1、修正依赖后的resume退出0均已保留，失败不隐去。
