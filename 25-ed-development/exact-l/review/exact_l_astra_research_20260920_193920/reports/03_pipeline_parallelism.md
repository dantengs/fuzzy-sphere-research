# Exact-L 全流程并行与集群分片研究

研究日期：2026-09-20。依据冻结 `source/` 和 `evidence/`；只读审查与方案设计，没有改生产代码、运行数值或操作集群任务。以下路径均相对于冻结源码。

## 结论与实际入口

最值得优先验证的是“独立 L 作业并发＋每任务适量物理核”，而不是直接把当前单任务从 8 核加到 256 核。三个生产入口都按 L=0:32 串行，再串行处理该 L 允许的离散对称扇区：raw240 的 `experiments/n8_legacy_regression.jl:1359`，Atlas 的 `n8_atlas_regression.jl:701`，q11 的 `n8_q11_global_regression.jl:1033`。同 L 的 context 被复用，完成后清缓存和 GC；不同 L 的谱求解没有相互依赖，最终跨 L 排序、边界簇处理和档案比对才有汇合依赖。

三个 wrapper 均请求 8 个物理核、BLAS=1，而且明确检查 `CORES == 8`。直接覆盖 `--cpus-per-task=16` 会退出，不会自动得到 16 核实验。参考 `cluster_n8/n8_q00_raw240.sbatch:42`、`n8_q00_atlas.sbatch:42`、`n8_q11_two_stage.sbatch:44`。现成扩展测试 wrapper 可参考，但其固定 scalar 小窗口不等同生产 Atlas/q11。

共同求解入口 `solve_legacy_branch`（legacy:791–861）调用 `cached_lowest!`：method=:auto，tol=1e-8，atol=1e-7，maxiter=1200，blocksize=k+2，maxspace=max(128,8k+32)，maxstates=160；小维度≤256走 dense。raw240 初始 k=14，Atlas wrapper 初始80，q11初始42；不足 guard 时加大 k 并在同一分支缓存内 warm start。未传 orthogonalization，故底层默认 `:mgs`，不是 `:auto`。

## 全流程依赖与可并行粒度

| 阶段 | 已接通路径与依赖 | 扩展限制及研究方向 |
|---|---|---|
| 基底与角动量系数 | `channels.jl:25` 按 n1 并行，汇合后排序固定通道次序；`:143` 按 λ 并行 Pandya，随后按 λ 串行归并；还依赖 Tower/RME/CG 缓存 | N=8 时 n1仅9份、λ仅8份，无法靠此填满256核；64片 pair-create cache 每片计算持锁，有竞争风险但未测量，不能断言是热点 |
| H/C² context构造 | `prepare_exact_l_context` 先内存准入，再 build_sector、full H、full C²；`blocks.jl:291` 按 group 分块生成 specs，`:143` 按唯一 transition key 并行构造，最终串行组装只读字典 | 构建必须先于 action；去重共享只读块，线程工作区和并行缓存会增加峰值；同 L 多 tuple共享 context，可避免重复构建 |
| 对称压缩 | `symmetry.jl:120` 按 orbit并行；各 branch获得自己的 compact isometry | 可以扇区并发，但 full_h/full_c2是可变 action，不能直接共享给同时验证的任务 |
| H matvec | `action.jl:134–155` 已有按 owner tile 的动态线程并行；大于阈值的 gather/scatter也并行；compact lift/restrict按orbit并行，阈值2048 | 单个 owner按不重叠行切分避免输出冲突；小块 BLAS、负载长尾、内存带宽和线程屏障会限制扩展，不能把慢求解归因于“matvec没开并行” |
| 多 RHS action | `operators.jl:60–68` 通用 apply!逐列调用mul!；DQCP走此路径，每列内部并行 | block Ritz并不等于DQCP已有批量BLAS3 H×X；直接给列循环加线程会同时写 action内部scratch，必须独立workspace或重新设计批量内核 |
| 正交化 | `solvers.jl:22–34` 两遍MGS，对新列和旧基底逐个dot/axpy；BLAS1时主要串行 | 现成`:block`采用CGS2＋薄SVD，必要时QR校正；`:auto`要求宽度≥32，BLAS1时n≥8192，BLAS≥4时n≥4096。raw240初始宽16不会触发，Atlas/q11更适合评估 |
| Rayleigh–Ritz | `solvers.jl:206–223` Q′AQ、投影本征分解、Ritz回变换和残差计算；本轮依赖已完成正交化与action，下一轮依赖其残差 | 多核BLAS可能帮助大投影及回变换，但小投影调度收益有限；全局BLAS设置若同时作用于已开Julia线程的matvec，会过量并发 |
| 标签及物理验证 | `raw_helpers.jl:4` 先HV/CV、按能量簇对角化C²、同C²块再对角化H；随后lift到完整exact-L基底验证H/C²/Gram | 不能按单本征态任意切断简并簇。action适合内部并行，簇间可并行但通常较小；需独立计时，底层solver时间不含这些后处理 |
| 输出与汇合 | branch原子TOML写入；各tuple跨L合并后再取全局窗口、检查边界簇和执行各自gate | worker独立目录，汇合单写者；不能把各worker summary简单拼接或对PASS取与，必须重做全局排序与完整清单检查 |

这些限制来自实际循环和数据所有权，不是已测强扩展结论。`action.jl:1–2`明确要求并发调用使用独立action；`SpectrumCache`也明确为task-owned。现有 `cluster/n9_campaign.jl:112` 展示outer/batch_inner/inner分工，每worker单独构造H；但它是固定sector的参数点benchmark，未接入这三个生产runner，更不是现成跨节点求解器。

## 最小分片与合并方案（待实施）

第一版按 `(gate,q,L)` 分片，每份顺序完成该L仍缺失的characters，保留当前最有价值的context复用。高L小任务可打包几个L，低L重任务各一份；依据已存wall/RSS或静态维度划分轻中重资源组，不能只按L数字平均分割。仅当单个L尾部占据总工期，才进一步拆characters，并明确承担重复context成本。q00 raw240与Atlas同物理扇区并不代表窗口合同相同：较宽且满足相同物理门槛的记录可覆盖较窄窗口，反向不可；两个gate最终比较仍须独立。

最小代码边界是新增“显式分支清单/选定L”输入，复用原求解函数和原branch记录；从原main抽出读取已完成branch并执行现有全局比较的collector。分片模式不得将partial覆盖误标为全量完成。每份输出使用campaign/array_id/task_id/attempt独立目录，collector按物理键排序并拒绝冲突，不依赖Slurm任务完成顺序。Slurm array支持索引列表、`%K`限制同时运行数和`%A_%a`日志名；同array初始资源规格相同，因此不同内存档适合分开array。[Slurm官方说明](https://slurm.schedmd.com/job_array.html)

为不重复已算分支，先生成冻结的branch ledger：模型、N、q、L、离散characters、参数、源manifest/基底身份、schema、容差、目标窗口、guards/完整性级别、输出hash及原run路径。只有原子写完、来源一致、维度有限性/全空间残差/Gram与窗口证据满足新请求的分支可以复用。失败、运行中、缺guards、目标状态数不足者归入待算；旧源哈希不同不能默认等价。保留原文件，只在新campaign引用。

快照实物 `evidence/n8-central-b/raw240/n8_q00_raw240_2578/results/clusterseu_2578_r0_20260920_152006/exact_L_branches/branch_PH-1_C1-1_C2-1_X-1_Ry-1_L01.toml` 已包含逐态能量、ell、C²、H/C²残差、published标识，以及目标12、已求14、guard2、维度4863、全空间77180、物理门槛和求解方法。因此可以零数值成本重建标量合并输入；它仍标 `guard_heuristic_only`、`window_closed=false`，不能升级完整性。来源身份需要同时绑定父run_manifest，而非仅看branch_status。branch TOML不保存通用本征矢：可以复用标量比较结果，不能从该文件直接warm-start、补做子空间等价/OPE检查；不能把“结果可合并”和“数值可续算”混淆。

## 测量设计和16–256核的边界

先把已有 `info.phase_seconds` 在每次k扩窗调用后累加并落盘，同时保存iterations、matvecs、restarts、实际orthogonalization；否则只记录最后一次solve会遗漏扩窗成本。再独立记录basis/coefficients、context、isometry、label、full-action verification、输出、GC、编译和整体wall。`single_job_bench.jl:155–156`已有持久化示例，但生产branch只摘取method等字段而丢掉phase计时。

建议分两条问题测量，不能混称加速：①固定同一分支和相同数值合同，测强扩展；②固定全部待算清单，测每单位墙时通过门槛的分支数及总core-hours。选择raw窄块、Atlas宽块、q11和高L小维度各一例；固定节点型号、源版本、nev/maxspace、随机种子和tol，记录NUMA绑定、RSS、物理核数。先测1/2/4/8/16/32；只有大任务仍受益才扩至64/128/256，并报告至少3次稳态重复中位数和范围，冷启动/构建单列。已有benchmark可作框架，不可将其缓存DQCP context的时间当完整构建速度。

正交化作为独立变量比较MGS/BLAS1、block/BLAS1、block/适量BLAS；每次必须保持能量、完整H与C²残差、Gram、简并簇计数和边界证据，数值结果不一致则不进入速度排序。Julia官方提醒多线程Julia与BLAS同时开线程可能过度订阅，OpenBLAS=1使用调用线程而更高线程数启用共享线程池；因此不能把Julia线程数乘BLAS线程数当有效核心数。[Julia官方性能建议](https://docs.julialang.org/en/v1/manual/performance-tips/#Multithreading-and-linear-algebra)

在多空闲节点前提下，先比较多个8核array任务与单个32/64核任务的完整清单工期。每节点并发上限同时受核预算和所有任务峰值RSS约束；线程增加导致内存准入模型变化也须记录。即使有256核，MGS串行段、有限Pandya任务数、内存带宽、NUMA远访、同步、GC及重复构建仍能使其持平或更慢。所有推荐在此仅是候选设计；本轮没有测出最佳线程数或任何生产加速比。
