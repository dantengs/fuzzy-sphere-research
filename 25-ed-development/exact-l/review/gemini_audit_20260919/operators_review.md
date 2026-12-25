# SO5DQCP 算符与运行器独立审查

审查对象：`kimi-ds-gemini`，HEAD `a8d5c4c`（v0.5.3）。日期：2026-09-19。
本报告包含静态源码、代数、历史 diff 和下述本机 Julia 1.11.7 动态复现；父任务另行负责小体系 Fock oracle。未修改生产代码。

## 动态复现结果（已运行）

复现脚本：本目录 `operators_dynamic_checks.jl`。Julia 1.11.7，`--compiled-modules=no`，原仓库 project，根工作区 `.julia-depot`；全部输出仅写入审查目录。默认 sandbox 的 longpath 拒绝访问后，以本地提升权限重跑，未连接集群。

| 实验 | 实际结果 | 日志/文件 |
|---|---|---|
| N=2 构造，`--threads=2,1` | `BoundsError`，2 元素缓存访问索引 3；`blocks.jl:133` | `operators_pool.log` |
| Casimir 实例工作区克隆 | `action_workspace(C)` 报 `ObservableSum` 构造 MethodError | `operators_spawn.log` |
| 4 个单独构造的 C，`parallel=false`，分别 @spawn | thread 4/2/3 报 static 不能并发/嵌套；thread 1 成功 | `operators_spawn.log` |
| N=2 的 `generator_candidates` | ObservableSum 两参数构造 MethodError，rank-one local observable API 无法使用 | `operators_constructors.log` |
| Casimir typed terms 构造 | `Vector{Tuple{ObservableSum,ObservableSum}}` 不匹配内部构造器 | `operators_constructors.log` |
| checkpoint 明写旧 N=8、目标 C=5，调用新 N=2、目标 C=0、nev=6 | 跳过 ED，把单个伪造 E=-123.456、dim=999999 写入新参数 summary，标 VALID/SUCCESS，删除 checkpoint | `operators_checkpoint.log`；`checkpoint_wrong_parameters/summary.toml` |
| checkpoint 三个空数组 | 跳过 ED，返回 0 个态仍标 CLEAN_IRREP/VALID/SUCCESS，删除 checkpoint | `operators_checkpoint.log`；`checkpoint_empty/summary.toml` |
| checkpoint 两例指定 `method=:unsupported_method` | 未拒绝，summary 恒写 streaming_nullspace_projection | 同上 |

两例 checkpoint 原始夹具另存 `fixture_checkpoint_preserved.toml`，便于核验。它们是审查人员合成的反例，绝非真实物理谱。

此外，已读取父任务 `original_suite.log:38`：普通四线程原测试套件在 `test/dqcp_exact_l.jl:39` 构造时，`blocks.jl:136` 实际报 `AssertionError: Multiple concurrent writes to Dict detected!`。因此缓存并发问题不再只是理论风险；具体调度迁移/闭包共享触发机制仍可单独定位，错误本身已确定。

父任务 `physical_results.toml` 中 N=2/3/4、多 L/charge 的 H/C 与独立 Fock 对比误差约 1e−14–3e−13，streaming Gram 误差约 1e−14，streamed action 与旧 C 差为 0。N=4,L=1 的 singlet 求解返回 E=8.74212176426、C 偏差≈2，而目标 oracle E=14.05169；这进一步区分了正确算符和错误求解流程。

## 核心判断

1. 新增 streaming Casimir 的 Gram 公式本身正确，复数 flavour 相位也保留了。不能因为最终输出 Float64 就判定丢相位。
2. 新 seed purification 的确存在数学错误：它不是任意指定 Casimir 本征值的投影；默认 singlet 情形也没有“机器精度纯化”保证。
3. 701be54 并行块装配没有改 Hamiltonian 系数、转移方向或交换符号，但 threadid 作为动态任务私有缓存索引的做法存在实际兼容性错误及调度竞态风险。
4. 结果运行器的恢复文件不识别模型参数；质量门槛也不能支撑其“VALID/CLEAN_IRREP”标签。

## 已由源码/代数确定的问题

### P1：目标 Casimir 非最小值时，seed 过滤方向错误

位置：`models/SO5DQCP/src/observables.jl:636-649`；强制调用点 `models/SO5DQCP/src/SO5DQCP.jl:77-81`。

一次迭代是 `v ← [I − τ(C₂−c₀ I)]v` 后归一化。若 `v=Σ a_λ u_λ`，经过 p 次之后系数正比 `a_λ [1−τ(λ−c₀)]^p`。对任何 λ<c₀，因子大于 1；而目标 λ=c₀ 因子为 1。所以有较低 Casimir 分量的输入会向较低 irrep 偏移，不会选择目标。例：含 λ=0 和 λ=2 的等权向量，目标 c₀=2；每一步 singlet 相对目标的振幅增加 `1+2τ`。

即使 c₀=0，25 步线性低通过滤也不是精确投影。若 N=8，代码 τ=1.8/44；最低非零 λ=2 分量的单步因子约 0.91818，25 步后的振幅仍约为初值的 0.118，概率相对量约 0.014。实际纯度取决于输入和谱组成，不能预先承诺机器精度。

同时，停止条件 `abs(dot(v,Cv)−c₀)<1e−4`（641 行）只测期望。对于目标 c₀=2，λ=0 与 λ=5 按权重 3/5、2/5 混合，期望恰为 2，但 `||(C−2)v||=sqrt(6)`；会立即假报收敛。

修复方向：若只支持 singlet，明确限制 c₀=0，把它作为可选预条件启发式并用全空间 Casimir residual 验收。若要支持任意目标，用保证谱界的 `(C−c₀)²` 过滤、精确对称投影或可靠迭代方案；不得仅移位 C 后重复归一化。

### P1：checkpoint 能将旧模型能谱标为新模型结果

位置：`experiments/run_dqcp_sector.jl:9-19, 50-61`。

恢复文件只存 values/residuals/c2_dev/ed_seconds/sector_dim，不存 N、two_L、q1、q2、u1、v1、target_casimir、nev、算法版本或代码版本。只要同一 outdir 有该文件，运行器将跳过 ED；summary 先写本次输入参数（32-40 行），随后贴上旧值。换耦合、换 Casimir 甚至换 N 均可发生。读取时连 `status` 字段也不检查。

修复方向：写入完整请求指纹、schema/solver version，加载前严格匹配；参数不符拒绝恢复。恢复 checkpoint 只是已求解数值的后处理恢复，不是 Krylov 算法进度恢复。

### P1/P2：质量门槛允许缺少证据的成功标签

位置：`experiments/run_dqcp_sector.jl:107-129`。

- residuals 与 c2_dev 为空时都设成 0，因而可得到 VALID；也没有验证它们长度与 values 相等，或实际返回数满足 nev。
- `c2_dev` 是期望偏差，不能用于非最小目标的 irrep purity 证明。具体反例见上。应计算 `||(C−c₀)ψ||` 或二阶矩，并报告归一化与 Gram 检查。
- 求解调用 tol=1e−10（85 行），输出却以 1e−4 验收（117 行）；允许使用更宽阈值，但必须公开为请求精度未满足，不能称严格收敛。
- 即使所有 residual 很小，也不能由此证明最低 nev 态无遗漏、无重复或正交。该问题与父任务对 two-pass Lanczos 的审查相关。

建议拒绝空/长度不一致/非有限数组，验证实际目标维度与 returned count，存储每态归一化/full residual/Casimir residual；没有向量的恢复文件无法重新验证这些证据。

### P2：失败结果仍删恢复文件，且 method 参数无效

位置：`experiments/run_dqcp_sector.jl:158-168, 26, 85, 199-200`。

无论 is_physically_valid 是真是假，只要后处理未抛异常都会删除 checkpoint 并打印“successfully completed”；函数也正常返回，批处理退出码不能体现质量失败。并且用户传入的 method 不传给 solver、没有校验，summary 恒写 streaming_nullspace_projection。应保留失败证据、显式返回失败状态或退出非零；不支持的 method 应拒绝。

### P1：动态线程任务的缓存发生实际并发写错误；多 pool 另有越界

位置：`models/SO5DQCP/src/blocks.jl:124-136,160,172`。

`Threads.nthreads()` 按 default pool 数量分配，而 `Threads.threadid()` 是全局线程编号。启用 interactive pool 时，default 线程编号可能不从 1 开始，因此会访问数组界外。已在 Julia 1.11.7 下以 `--threads=2,1` 构造 N=2 sector 复现 2 元素缓存访问索引 3。

另一个问题独立于上述越界：`:dynamic` 不保证 task 始终留在读到 tid 的线程。构造循环调用 `scalar_coef→sixj→_cached`，后者有 ReentrantLock（`packages/FuzzySphereCore/src/angular_momentum.jl:13-14,57-77`），锁竞争允许任务让出执行。在迁移/新任务重用旧线程时，同一个 tid 对应的 Dict 和 Vector 不再保证单写者。普通四线程已在原测试套件实际触发上述 Dict 并发写错误；不需要 interactive pool，也不能再将该实现作为已验证安全优化。

修复方向：先确定有限 chunk/batch 数，各 chunk 独占缓存和队列，动态调度 chunk 下标；不按 threadid 选缓存。固定顺序合并，提高复现性。仅增加数组长度只能解决 pool offset，不能解决迁移。

### P2：Casimir 的 static loop 破坏任务可组合性

位置：`models/SO5DQCP/src/observables.jl:281`；streaming 投影间接触发 `packages/FuzzySphereCore/src/solvers.jl:606`。

SO5Casimir 实数 mul! 的累加无条件使用 `Threads.@threads :static`，构造时 parallel=false 也不会禁用。Julia 对 static 调度限制从非主线程/嵌套 threaded loop 调用。已绕开下述克隆构造器错误，分别重建四个独立 C 验证：三个非主线程任务报错、主线程成功。`parallel_matrix_inner_product` 也有相同限制。应避免 static 限制或提供真正串行路径。

### P1/P2：工作区构造器过度限制 Vector 类型，破坏多个原 API

位置：`models/SO5DQCP/src/observables.jl:100-103,196,239-240,305,472-474`。

新增内部构造器仅接受 `Vector{Tuple{ComplexF64,Any}}`，而 `action_workspace(ObservableSum)` 的推导式产生 `Vector{Tuple{ComplexF64,DensityTensor}}`。Julia 容器类型不协变，因此 MethodError；同一限制让 `generator_candidates(s,target)` 在构造 ObservableSum 时直接失败。SO5Casimir 的内部构造器也仅收 `Vector{Tuple{Any,Any}}`，其 workspace 推导式的元素却是 `Tuple{ObservableSum,ObservableSum}`，修复底层 ObservableSum 后仍需同时修复它。

两层构造器错误均在本机直接复现，见 `operators_constructors.log` 与 `operators_spawn.log`。修复可采用通用外部构造器做显式类型转换，或在全部调用点使用定型 `Tuple{...,Any}[...]`。workspace 私有化的设计可提取，但当前 API 实现不能原样移植。

## 明确不是已证物理 bug 的部分

### Streaming Casimir 与旧 Casimir 的等价性

位置：`observables.jl:314-335,511-589,596-625`。

对每个 charge shift，原构造从十个 generator 的 flavour Gram 矩阵分解得到 F_a，并构造正向 B_a 和反向 B_a†。原 Casimir 是 Σ B_a†B_a。新投影对实 V 求 U_a=B_a V，并累加 `real(U_a)'real(U_a)+imag(U_a)'imag(U_a)`，恰是 Re(V†CV)。它没有丢掉 imaginary contribution，也没有重复平方 generator 权重。

本 gamma 约定中各 generator 是纯实或纯虚矩阵，orbital CG/RME 与 fermion routing 是实数；完整 Casimir 在实 coupled basis 中为实矩阵。因此对任意复输入，将 x 的实虚两部分分别作实 Casimir，再合成是合法的。应检验“未取 real 的完整 ΣB†B 的虚部为零”作为不依赖新实现的验收。

`ObservableSum` 的 mixed real→complex mul!（142-161 行）和 complex→complex mul!（164-200 行）保留系数 c 的相位。real→real 路径（113-139 行）遇非零 imag(c) 会报错，不是静默去相位。这个断言可能拒绝总和相消后的实算符，但属于保守 API 限制。

### Hamiltonian 没有发现新增的符号/系数更改

对比 `5477942..HEAD`，action.jl、tensors.jl 没有改动；blocks.jl 的 701be54 将原串行收集改为 local queues/caches，以下内容保持相同：pair scalar 的 hden 系数 2、hpair 系数 1；Pandya 系数与 scalar_coef；forward 转移 occupation；`phase(K÷2)`；BlockAction 中同时加入 forward 和 reverse transpose。

可以怀疑线程执行正确性与性能，不应因此宣布 Hamiltonian 物理公式已被改错。需要跨线程数矩阵/随机 action 对比及独立 Fock oracle。

### 算符 workspace 分离合理

`action.jl:94-111` 的 owner/row tile 写者互斥成立：同一 owner 各 tile rows 不重叠；scratch 虽按尺寸复用，各 tile 也只写自己的 rows。`DensityTensor` 每个 owner 一个 writer。workspace 设计为 inputs、outputs、scratch 和 observable buffers 分配独立对象，left/right matrices 只读共享，原则可保留；但 ObservableSum/SO5Casimir 实际 clone API 目前被上述构造器 MethodError 阻断。

同一个 action 对象并发 mul! 仍不安全，这是既有 contract，而不是新数据竞态。Casimir 顶层 global Dict buffer 改为实例 ws 是正确修复；但 static 调度限制需另修。

## 可提取的合理优化及必要验收

| 优化 | 判断 | 最低验收 |
|---|---|---|
| 删除构造完成后不再需要的 LazyTransitionTables，保留 strip_transients=false 回滚 | 可保留 | stripped/unstripped H action、observable action 相同；可达对象内存下降 |
| 共享只读 identity/block 矩阵 | 可保留 | identity 无后续写入；克隆 action 不互改 |
| 实例私有 ObservableSum/SO5Casimir workspace | 修构造器后保留 | 复数 flavour oracle；独立 workspace 并发；热调用分配量 |
| owner/row tile Hamiltonian 并行 | 可保留既有路线 | forced row tiles + serial oracle + workspace 并发 |
| streaming Σ(BV)†(BV) | 可保留数学核心 | N2/N3 多 charge/多个 L，正交及非正交实 V，对比未截虚完整 Casimir |
| streaming Cx | 可保留为低内存 action | 多 charge/L 随机 x 与旧 C、Fock C 一致；全空间 residual |
| 多线程 row-chunk Gram | 条件保留 | 对比 V'W；修 static 可组合性；测实际速度，不能引用“100x”注释当数据 |
| 并行块装配 | 修正后再提取 | chunk-owned 存储；1/2/4 threads + interactive pool；反复矩阵一致与 N6/N8 RSS |
| 固定 25 步 shifted-C seed purification | 不原样保留 | 如修成 heuristic，必须报告真实 residual，并测试非零目标反例 |

## 性能和内存限制：不应冒充物理错误

- streaming 投影同时持有 `U_real` 与 `U_imag`，存储为 `16*k_dim*m` 字节，另有复列与算符 workspace；“只一个 companion”不等于全流程常数内存，更不等于固定 15–20 GiB。
- `.nothing` 与 `GC.gc(false)` 不证明 RSS 立即归还；source 持有 Tower caches，root 操作会向它增加缓存。应单独记录 reachable objects 与 RSS，不能只读日志文案。
- 每次 streamed Cx 都重新构造各 companion/root action，25 次 seed filter 可能非常昂贵；这是可量化的重建成本。
- thread-local caches 会跨线程重复保存同一 transition block，任务仍持有 matrix 引用，所以 `empty!(cache)` 不消除重复矩阵。新装配的峰值与最终驻留内存可能上升。
- complex ObservableSum 仍分配 real.(x)、imag.(x)；“zero allocation”注释只适用于部分实输入路径，不能用于完整 Casimir 性能结论。

## 建议父任务的小体系断言

1. N∈{2,3}、two_L∈{0,2}、中性/非零 charge：独立 Fock Casimir、旧原始 complex term sum、新 `Matrix(C)`、streamed Cx 和 streamed V'CV 一致。
2. 显式检查 full complex Casimir 虚部 norm、Hermitian defect、[H,C]、允许 Casimir 谱。
3. c₀=2 输入 exact λ=0/2 等权混合，验证当前 purifier 向 λ=0 偏移；λ=0/5 按 3/5:2/5 构造期望 2，验证假早停。
4. singlet purification 报前后 expectation 与 `norm(Cv)`，禁止只看 expectation。
5. `--threads=2,1` 构造 sector；独立 Casimir clone 从 @spawn 调用，覆盖 static 调度失败。
6. checkpoint 参数错配、空数组、长度错配、无目标态、返回少于 nev、质量失败后恢复等负例。
