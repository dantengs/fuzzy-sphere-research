# ordinary 六味 O(5) vector：代码、分支与性能证据审计

日期：2026-09-14  
性质：只读静态审计；未运行数值任务，未修改任何数值代码  
定位：本文为代码证据附录；最终实施顺序、检查精简与公共包边界以同目录《fuzzy_sphere_双项目代码审查与重构规划_20260914.md》为准。历史 release profile 的检查不自动成为所有计算的常驻门槛。  
旧提交仓库：`X:/research/fuzzy sphere技术学习`  
干净目标仓库：`X:/research/O5 vector model fuzzy sphere`

## 1. 审计口径与结论

本文只审 ordinary 六味 O(5) vector fuzzy-sphere 线。引用格式为
`提交:path:L起-L止`；对历史代码一律用 `git show`/`git grep` 读取提交对象，不把工作树中
未提交文件当作证据。

结论如下。

1. `ac27cbe` 是 O(5) Hamiltonian、填充、sector 和 C2 约定的最小权威来源；
   `84e4050` 是 Fitzpatrick/KK 物理条件的主要来源；`7e0a637` 是目前最完整的 KK 与
   exact-L 正确性 oracle，但不是适合作为新项目父线的整洁实现。
2. `7e0a637` 已把 exact-L 的维护实现迁入 `lib/O5ExactLAdapter`；
   `o5_run/exact_l` 下三个同名文件是 4 行兼容壳。这里存在旧 API/路径负担，但不应误报成
   两份仍在维护的数值实现。
3. 现有单作业内的成熟并行集中在 legacy m-scheme 的 C++ SpMV、Confs 和部分 Basis
   构造。exact-L triplet assembly 明确为单线程；整条 runner 又把若干独立阶段和三个
   O(5) 通道串行执行。N=6/7 的完整 solve 已有实测表明 setup/ARPACK/label 等阶段主导，
   仅加速 matvec 没有带来相应端到端收益。
4. `job2297` 证明指定环境中优化 DSO 能正确激活并通过数值比较，不能证明普遍加速；
   其 bounded direct matvec 反而变慢。`job1466` 给出真实的 N=6、25-query RB online
   加速，但适用范围只到 protected dimensions/tuning cost，不能外推到高态或 OPE。
5. 新实现应先把物理约定集中成一个 O(5) model adapter，再把 affine/RBM、eigensolver、
   lowering/K2/projector、artifact 和调度做成模型无关包。不能靠删掉 4.5 cutoff、
   multiplicity、简并簇或 holdout 门来换速度；应把重复 oracle 与重复矩阵分解移到
   qualification/debug 边界。
6. 性能准入应按具体 workload 报告 wall time、CPU time、core-seconds、内存、冷/热缓存、
   线程/亲和设置和重复试验，不沿用任意 CPU 利用率百分比作为跨算法硬门。

## 2. 仓库、refs 与工作树事实

- 独立 O(5) 仓库当前分支是 `codex/o5-cpu-exactl-benchmark`，为 unborn branch，没有
  HEAD commit；目录中的 `dqcp_reproduction`、两个旧 worktree、Julia depot/runtime 和
  tar 均未跟踪。
- 该独立仓库保存 13 个 `archive/o5/*` refs；下表的 tip 由
  `git for-each-ref refs/heads/archive/o5` 读取。
- `X:/research/O5 vector model fuzzy sphere/.kk-exactl-integration-worktree` 实际由
  study repo 管理，位于 `7e0a637`，审计时 clean。
- `.n10-resume-worktree` 实际也由 study repo 管理，位于 `469eb7e`，审计时包含已修改的
  plan/paper bundle 及多份未跟踪 N10 文件。因此本文对 `469eb7e` 只采用 commit object。
- study repo 主 worktree 位于 `6cf69dc` 且有大量未提交/未跟踪内容；这也是不能根据目录
  外观判断分支内容的原因。

拓扑主干为：

```text
ac27cbe
├─ f662663
└─ … ─ 84e4050
          ├─ … ─ ddc7ea6  (= 两个 archive ref)
          └─ … ─ c8f83d4 ─ fd11b62 ─ 64e817c ─ 469eb7e ─ 6a43364 ─ 7e0a637
```

`ddc7ea6` 的最终 grouped-atomic commit 不是 `c8f83d4` 的祖先；后续 `7e0a637` 是语义
带回候选，不是两条分支的自然合并。

## 3. 分支表与迁移判断

| archive ref | tip | 相对 `ac27cbe` 提交数 | 可核实内容 | 新项目取舍 |
|---|---:|---:|---|---|
| `o5-published-scale` | `ac27cbe` | 0 | 六味 ordinary O(5) 最小基线 | 迁移 Hamiltonian、sector/C2/OPE 约定和小 N 锚点 |
| `o5-paper-scale` | `f662663` | 9 | N=4…9 固定共同耦合、分 sector 任务、外推 | 只作回归数据与恢复思路；不是代码父线 |
| `o5-rbm-pilot` | `6cf69dc` | 9 | tip 已转为 DQCP K/OPE，名称与内容不符 | 从 O(5) RBM 来源中排除 |
| `o5-fitzpatrick-improvement` | `84e4050` | 17 | O(5) generator fit、`3Kz†Kz`、primary/descendant 门 | 迁移物理候选、fit/holdout 与 fail-closed 条件 |
| `o5-n10-coarse-point-fix` | `66be72f` | 21 | N10 shard、merge receipt、调度修复 | 只参考运行合同 |
| `o5-n67-numerical-optimization` | `ddc7ea6` | 40 | balanced/grouped/atomic SpMV、Confs/Basis 并行 | 作为 m-scheme 内核算法与 benchmark 来源，重新实现和复测 |
| `o5-row-owner-spmv-optimization` | `ddc7ea6` | 40 | 与上一 ref 完全相同 | 不是独立实现 |
| `o5-n10-optimized-continuation` | `c8f83d4` | 48 | retry、continuation、暂停恢复 | 只参考 checkpoint/restart |
| `o5-n10-cluster-example-resume` | `fd11b62` | 54 | cluster-example 恢复、telemetry | 只参考 scheduler/telemetry |
| `o5-rbm-common-coupling` | `64e817c` | 68 | 固定 snapshot+SVD 的 N=6 RB 与 holdout | 保留 O(5) 问题、点集和 acceptance；不复用 monolithic RB engine |
| `o5-2d-common-coupling-test` | `469eb7e` | 77 | 2D common-coupling grid、bridge/tuning 判据 | 保留物理点集和非循环判据；工作树内容不采信 |
| `o5-kk-exactl-integration` | `6a43364` | 78 | 首版 O(5) KK + exact-L hybrid | 数学实现历史来源；由 `7e0a637` 的包化版本替代 |
| `fuzzy-sphere-extensions` | `7e0a637` | 81 | direct K、4.5 gate、包化 exact-L、DSO qualification | 正确性 oracle/接口参考；不继承 450-file 工程树 |

提交树中文件数从 `ac27cbe` 的 22 增至 `7e0a637` 的 450。增长包含源码、测试、作业脚本、
receipt 和结果包，不能把文件数直接解释为算法复杂度；它只说明迁移时必须按来源挑选，
不能把 `dqcp_reproduction` 整体复制到新仓库。

## 4. 物理定义的权威锚点

### 4.1 ordinary 六味 O(5)

`ac27cbe:dqcp_reproduction/o5_run/o5_vector_scan.jl:L102-L151` 是最小模型锚点：

- `build_workspace` 在 L102 定义；`nf=6`、`no=nm*nf`、`ne=nm` 位于 L104-L106，含义是
  五个 flavour 组成 O(5) vector，另一个为 singlet，并取 `Ne=Norb`。
- density、gradient、field 三个作用量在 L143-L147 构造；O(5) C2 约定在 L150-L151。
- `solve_point` 在 L334-L336 使用
  `density - u1*gradient + h1*field`，即
  `H(U1,h1)=H_density+U1*(-H_gradient)+h1*H_field`。

`ac27cbe:dqcp_reproduction/o5_run/o5_ope.jl:L41-L63` 重复设置 `nf=6` 并按同一符号组合
Hamiltonian；L107 固定共同耦合 `(0.197,-0.0985)`。新项目应把这些量集中成一个
`O5ModelSpec`/`affine_terms` 定义，扫描、OPE、KK 和 RBM 只能引用它，不能各自再写一次。

### 4.2 KK 物理门

- `84e4050:dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl:L160` 定义
  `diagonalize_sector`；`compute_size` 位于 L726，内部直接改
  `FuzzifiED.NumThreads`（L747）；artifact 写出在 L1208；`main` 位于 L1333。
- `7e0a637:dqcp_reproduction/o5_run/baseline_kk_guard_results/README.md:L13-L25`
  记录 N=6 `48/48/64`、K2 threshold 0.8，以及 finite scalar ceiling 从 4.2 改为
  4.5 的独立选择；L31-L43 记录 vector 窗同时含 retained primary/level-2 candidate 和
  一个被丢弃的 control，间隙约 1.9214；L114-L121 记录旧 4.2 必须 fail-closed。
- `7e0a637:dqcp_reproduction/o5_run/run_kk_exactl_pipeline.jl:L355-L380` 实现这组 release
  gate；不能通过删掉 discarded-mode/cutoff guard 来节省计算。
- `7e0a637:dqcp_reproduction/o5_run/integration_results/n6_three_line_release_20260914/
  integration_summary.toml:L121-L130` 明示
  `coefficient_fit_is_native_exact_l=false`、
  `c2_resolved_mscheme_projector_comparison_claimed=false`、
  `cross_coordinate_scope="none; ..."`。因此正确标签是 `hybrid_exactl_crosscheck`，
  不能写成完全原生 N=6 exact-L+KK。

## 5. 重复、巨型文件与耦合

### 5.1 已消除和仍存在的重复要分开

在 `7e0a637`，下列旧路径只是兼容壳：

```text
dqcp_reproduction/o5_run/exact_l/O5ExactLAngular.jl
dqcp_reproduction/o5_run/exact_l/O5NativeExactLFullCPU.jl
dqcp_reproduction/o5_run/exact_l/O5NativeExactLRecoupled.jl
```

例如第一个文件只有注释、`import O5ExactLAdapter` 和 `const JScheme=...` 四行，明确写着
“maintained implementation lives in O5ExactLAdapter”。实际实现位于
`7e0a637:dqcp_reproduction/lib/O5ExactLAdapter/src/`。迁移时删除旧兼容路径并改调用者即可；
这里不是要合并两套算法。

仍需要拆解的巨型入口包括：

| 文件（`7e0a637`） | 约行数 | 混合职责 |
|---|---:|---|
| `o5_fitzpatrick_generator.jl` | 1360 | sector 构造、求解、fit、projection、验证、I/O、CLI |
| `rbm_common_coupling_n6_20260912/o5_n6_common_coupling_rbm.jl` | 1110 | affine 构造、exact/RB 求解、SVD、timing、holdout、CSV |
| `run_kk_exactl_pipeline.jl` | 839 | backend 激活、exact-L、KK、rank-one、direct-K、gate、artifact |
| `lib/O5ExactLAdapter/src/O5NativeExactLFullCPU.jl` | 983 | direct-CG oracle、dense 装配、FuzzifiED bridge |
| `native/fuzzified_vecprod_balanced.cpp` | 919 | VecProd、Basis/Confs ABI 拦截和多个实验内核 |

文件长不是单独的缺陷；问题在于物理定义、backend mutable state、算法和发布验证在同一
入口中，导致任何一处改变都需重跑整条资格链。

### 5.2 RBM 内的重复装配

`7e0a637:dqcp_reproduction/o5_run/rbm_common_coupling_n6_20260912/o5_n6_common_coupling_rbm.jl:L195-L274`
的 `build_affine_model`
已经构造三个 `OpMat` 分量；L276-L285 的 `hamiltonian` 却在每个 exact query 又从物理项
重建 FuzzifiED `Operator`，而 L288-L290 已可由 affine 矩阵进行线性作用。这里应收束为
backend 的 `affine_operator(theta)`/`mul!` 合同，并用数值 action 等价测试确认是否能直接
复用；在没有专项 profile 前，只能称为代码/装配重复候选，不能宣称已测得性能损失。

`eigensystem_exact`（L292-L342）、`solve_exact_point`（L595-L605）、
`solve_rb_point`（L608-L618）把各 sector 串行串在脚本中。CSV/JSON 写出还分别存在于
baseline scan、RB pilot 和 tuning2d 脚本，应收敛到通用 artifact schema。

`7e0a637:dqcp_reproduction/o5_run/tuning2d_wave_20260913/rbm_tuning2d.jl:L3-L6`
从环境变量读任意源码路径并 `include` 整个已审 RBM 脚本；L56-L68 串行跑 41×41 grid，
且每行重写增长中的 CSV；L76-L79 再改 FuzzifiED 全局量。新项目应用正常 package import、
批量 query 和原子 checkpoint。

### 5.3 exact-L oracle 中的重复分解

`7e0a637:dqcp_reproduction/lib/ExactLKKCore/src/numerics.jl:L109-L115` 的 `_dense_solve`
已经做完整 dense Hermitian eigendecomposition。`solve_lowest`（L119-L188）随后又进入
`_rayleigh_ritz`（L58-L78）：排序、对完整向量矩阵做 SVD、逐列再次作用 H、再对投影矩阵
做一次 eigen。对已经完整且正交的 dense eigenbasis，这条链看起来重复。

这是一条静态性能推断，不是计时结论。重构时应保留 residual 和 multiplicity 语义：
dense-complete 路径直接检查正交性/残差；只有 iterative、截断或病态子空间路径才做
Rayleigh–Ritz/秩修复，并用原链作 qualification oracle。

## 6. 全局 mutable state、符号拦截与可组合性

### 6.1 backend singleton

`7e0a637:dqcp_reproduction/lib/FuzzifiEDNumericsBackend/src/
FuzzifiEDNumericsBackend.jl:L30-L31` 定义 `_ACTIVE_SESSION::Ref` 和锁定的 baseline path。
`activate_runtime!`（L336-L413）会修改：

- `FuzzifiED.NumThreads`（L355）；
- BLAS threads（L356）；
- `FuzzifiED.Libpath`（L358）；
- kernel/group 等 `ENV`（L359-L367）；
- runtime fingerprint 环境量及 `_ACTIVE_SESSION`（L409-L411）。

`assert_runtime`（L419-L432）使它在既有架构内 fail-closed，这是正确的防误用措施；但
单进程只能安全激活一个 runtime，阻碍 A/B、不同模型 backend 和 task-level 并行组合。
新项目应把 legacy FuzzifiED backend 放进进程隔离 worker，由不可变 `BackendConfig` 和
artifact identity 驱动；不应试图在同一 Julia 进程里“恢复”动态库状态。

### 6.2 C++ ABI interposition

`7e0a637:dqcp_reproduction/o5_run/native/fuzzified_vecprod_balanced.cpp:L23-L29`
要求并拦截 VecProd、Basis `cfgr/grel`、Confs `count/generate` 五类符号。它不是 Julia
层 `@eval FuzzifiED` monkey patch；实际风险来自共享库符号替换加上述全局配置。

- `balanced_private` 在 L44-L139，OpenMP region L66、barrier L122、SIMD reduction L131。
- `grouped_atomic` 在 L140-L270，OpenMP L208、atomic L243、barrier L254。
- `atomic_split` 在 L273-L327，atomic update L324。
- Basis/Confs ABI 的 OpenMP loops 在 L568-L899；`schedule(dynamic,256)` 出现在
  L760-L763 和 L864-L867。

应把这些候选作为一个明确版本的 native backend，而不是让任意 O(5) 代码通过 `ENV` 和
`Libpath` 隐式改变全局行为。

### 6.3 exact-L 的 mutable caches

- `O5ExactLAngular.jl:L37-L49` 有可增长 `_LOGFACT`；L80-L105 有 shared/per-thread CG
  caches；L195-L213 的 mutable `Orbit` 和 `_ORBITS`；L560、L614 还有 Pandya/pair-hop
  cache。
- `O5NativeExactLRecoupled.jl:L47-L69` 定义 mutable `_Triplets`、`_NODE_CACHE`、
  `_ANGULAR_CACHE`，L72-L78 用 `get!` 修改 node cache。
- `O5NativeExactLFullCPU.jl:L33` 和 `O5NativeRankOne.jl:L29` 各自有
  `_PROJECTION_CACHE`；前者 L137-L138、后者 L90-L91 直接改 FuzzifiED 全局量。

Angular 的 CG/6j cache 已有 thread 分区意图，但其余 cache 仍应变成 context-owned，或在
进入并行 build 前预热并冻结。模型无关包不应依赖模块级缓存的隐含生命周期。

## 7. 单作业多核缺口与串行链

### 7.1 m-scheme：局部优化真实，端到端仍有缺口

`7e0a637:dqcp_reproduction/o5_run/O5_CPU_MEMORY_OPTIMIZATION_RESULTS_20260907.md`
给出的实际边界是：

- L112-L124：N=8/24 balanced matvec 从 6.611 ms 到 4.367 ms（1.51×），有效核约
  7.75→19.42；atomic-split 反而 0.67×。
- L141-L143：Basis 改动只让 workspace 约快 1.9%，其余 Confs/terms 仍串行；
  L157-L162：N=6/7 full solve setup 主导，端到端约 1.00×/1.035×。
- L171-L184：N=8 使用 32/48 cores 不比 24 cores 更短，额外核心更适合并发 sector。
- L195-L214：N=9 大 sector matvec 约 1.733–1.760×，但 workspace 122–144 s、约 1.72
  effective cores。
- L230-L243：N=10/48 matvec 2.099→1.167 s（1.798×）。
- L245-L309：dynamic Confs 在 N8/N9/N10 有 7.76×、9.09×、40.34× 等 phase-level
  加速；N10/64 baseline/exact 当时未完成，不能资格化该配置。

这说明 SpMV 和 Confs 各有实测加速，也说明单个 production job 的 build、terms、
eigensolver/label/postprocess 仍需 phase profile。不得把某阶段有效核数外推成完整求解加速。

### 7.2 exact-L build/solve

- `O5ExactLAdapter.jl:L202-L230` 的 `build_block` 元数据明确写
  `assembly_threads=1`（L227）；`basis_fingerprint`（L191-L200）逐 basis state 遍历。
- `O5ExactLAngular.jl:L47-L49,L75-L79` 的注释明确说明 assembly 仍 sequential。
- `O5NativeExactLRecoupled.jl:L476-L586` 依次遍历 basis/channel，在 `_finalize`
  （L459-L468）统一 sparse 化、检查 Hermiticity、再对称化；整个 exact-L source 未发现
  `Threads.@threads/@spawn`。
- full-CPU oracle `O5NativeExactLFullCPU.jl:L898-L975` 在 L916-L918 分配 dense matrices，
  L919-L938 串行装配，再于 L882-L888 sparse 化。它应保留为小 N oracle，不作生产 builder。

优先优化是 thread-local triplets/caches + deterministic merge，并对 assembly、finalize、
solve 分别计时。若求解仍走 dense LAPACK，应单独比较 BLAS 并行与 sector/pair 并行，避免
Julia threads、BLAS 和 OpenMP 同时无界运行。

### 7.3 runner 内可拆的串行链

`run_kk_exactl_pipeline.jl` 的 main 在 L776-L820 按 exact-L → KK → rank-one → direct
exact-L 顺序运行；exact-L 和 m-scheme KK 直到 L801 的 ground-energy comparison 才发生
依赖。由于 backend 有全局状态，最稳妥的并行方式是两个进程独立生成带 hash 的 artifact，
再 join 比较，而不是同进程 threads。

`run_native_rank_one_crosscheck`（L435-L485）串行处理三对 channel；
`run_native_direct_exact_l`（L676-L714，核心循环 L682-L692）又串行处理 singlet/vector/T2。
`_native_direct_pair_report`（L487-L667）每对重新建 source/target block（L499-L504），
再做完整 dense solve（L509-L517）、重复 certify（L529-L537）和 coordinate/core K2
eigen/projector（L552-L573）。三个 channel 可并发进程执行；同一 channel 的 blocks、
eigensystems 和 transition 应按 fingerprint 缓存，供 rank-one 与 direct-K 共用。

脚本级动态装载也妨碍并发与可追踪性：`run_kk` 在 L296-L316 动态 `include`
`o5_fitzpatrick_generator.jl` 并用 `Base.invokelatest`，会向当前进程注入方法。应改成正常包
API，或继续进程隔离。

### 7.4 集群依赖要区分“数据依赖”和“资源排队”

- `fd11b62:dqcp_reproduction/o5_run/submit_fitzpatrick_n10_scale.sh:L78-L89` 提交
  `00m/10p/10m/20p/20m` 等独立 sector；`11m` 用 `afterok:$job_10p` 主要是同节点/资源
  安排，而非代码中的数据输入依赖。适合改为 job array、单 allocation 内 packing 或显式
  resource fence，不应伪装为算法串行依赖。merge 在 L91-L100 等待全部 sector，属于真实
  artifact 依赖。
- `7e0a637:dqcp_reproduction/o5_run/common_coupling_wave_20260912/submit_wave.sh:L89-L146`
  中 exact arrays、
  protected 与 RBM 可独立；merge 等 array、endpoint bundle 等 merge、final aggregate 等
  bundle/protected/RBM 都是真实的数据依赖，不应为提高并发而删除。
- `f662663:dqcp_reproduction/o5_run/o5_block_task.jl:L3-L5,L109+` 在一个 task 中串行跑两个
  Ry sector 以共享 Confs。这是内存/吞吐折衷；只有内存测量允许时才拆成并行 task。

## 8. 验证成本：哪些必须常驻，哪些移到 qualification

### 8.1 所需物理检查保留，历史回归与运行元数据分开

- 模型、basis 次序、source/target 和算符定义在构建或导入边界核对一次；运行版本和来源记录一次，重复 schema/hash、可选 metadata 不作为物理成功的统一门槛；
- source/target window coverage、state count、multiplicity/简并簇完整性；
- strict lowering `E_target < E_source - energy_atol`；
- build 完成时一次 Hermiticity 检查，求解后的 residual/orthogonality；
- K2 的 PSD、threshold distance、projector rank/idempotency；
- N=6 历史 profile 的 4.5 vector retained+discarded control，以及旧 4.2 反例，保留为迁移/截断回归，不要求每次生产查询重跑，也不把具体数值推广到其他尺寸；
- RBM snapshot/candidate/holdout 不重叠、affine action、独立 exact holdout、publication
  cutoff 不截断 multiplet。

其中实际决定当前 observable 含义的检查不能以“验证开销”为理由删除；历史回归和资格测试在实现变更时执行，流程性检查按主规划降为诊断。

### 8.2 可从每次 production query/build 移到 qualification/debug

- direct-CG/full-CPU dense oracle：只在小 N、实现变更或 release qualification 运行；
- coordinate/core 两条由同一 exact-L algebra 导出的 K2 eigen/projector 全量重算：保留成
  单元/资格 oracle，不将它表述为跨 backend 验证；
- `_finalize`、adapter checked block 和 runner 各自重复的 Hermiticity 全矩阵扫描：build
  只保留一次，artifact consumer 仅在导入边界检查必要物理身份与可读取性；
- dense-complete eigensolver 后的 full SVD + Rayleigh–Ritz + 第二次 projected eigen：按第
  5.3 节分流，只在截断/迭代/病态情形保留；
- `_rank_one_pair_summary`（`run_kk_exactl_pipeline.jl:L383-L431`）构造 dense
  `operator'operator` 并求 `eigmin`，可在 artifact 发布资格阶段做一次，不应在每个 query
  重复；
- native symbol/hash/runtime identity：worker/session 激活时一次，并把 receipt 绑定输出；
  不在每个 matvec 重做。

### 8.3 当前不能移除、但应改进实现的门

N=6 C2-resolved 跨坐标比较尚未建立，generator coefficients 又来自 m-scheme fit；这两个
限制不能靠同 algebra 的 coordinate/core 比较绕过。iterative exact-L 若扩到 N≥7，也必须
有 block/multistart multiplicity certificate，单向量 residual 小不能证明简并空间完整。

## 9. “正确性合格”与“测得加速”分栏

| 证据 | 正确性结论 | 性能结论 | 不能声称 |
|---|---|---|---|
| `job2297_delta4p5/README.md:L68-L77` | synthetic、closed-subspace、full KK baseline/candidate 比较通过 | full KK compute `32.89396→32.35284 s`，约 `1.0167×`；direct matvec `0.0061566→0.0071574 s`，ratio `0.8602`，候选更慢 | 普遍 SpMV 加速、扩展性或持续高利用率；README 自己也明确否认这些声明 |
| 同文件 L91-L92 | 冷启动六 sector 与 packaged runner 均完成 | eigensolve total 1.204 s，internal six-sector 31.703 s，packaged KK 35.869 s，process wall 59.19 s，RSS 1.177 GB | 把局部 compute ratio 当全进程 wall speedup |
| `RESULTS_JOB1466.md:L10-L12,L36-L44` | 5 snapshots、25 queries、12 holdouts；protected dimension/tuning cost/affine action 在既定门内 | direct queries 30.785 s，RB 2.210 s，online `13.927×`；offline 7.957 s；break-even 6.962 queries | certified greedy、任意参数 residual certificate、endpoint OPE 加速 |
| 同文件 L56-L60,L71-L72 | high-state aggregate diagnostic 失败；无简并态匹配时不发布 OPE | 无高态/OPE 合格加速数据 | 把 protected-observable success 推广到全部态 |
| `O5_CPU_MEMORY_OPTIMIZATION_RESULTS_20260907.md` | 多组 phase numerical gates 通过；atomic 候选被拒 | balanced SpMV、dynamic Confs 在指定 N/threads 有上述实测加速 | 跨 N/节点普遍加速；N10/64 未完成 baseline 的配置不能资格化 |

因此，新项目的 performance receipt 应描述具体 workload 和适用域。CPU utilization 是解释
瓶颈的观测量，不是脱离 wall time、core-seconds、内存和物理正确性的单一准入阈值。

## 10. 物理优先的迁移来源

| 新模块 | 首选历史来源 | 迁移内容 | 不迁移 |
|---|---|---|---|
| `model/O5Hamiltonian` | `ac27cbe:dqcp_reproduction/o5_run/o5_vector_scan.jl:L102-L151,L334-L336` | nf/filling、三项 affine 分解、sector/C2 conventions | 脚本 globals、目录布局、重复 OPE 构造 |
| `model/O5Observables` | `ac27cbe:dqcp_reproduction/o5_run/o5_ope.jl:L41-L63,L107`；`469eb7e` 的 2D problem specs | OPE normalization、protected/tuning observables、点集 | monolithic runner、脏工作树结果 |
| `kk/O5GeneratorFit` | `84e4050:dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl:L160,L726-L747,L1208,L1333` | 三候选、fit/holdout、K2 factor、window/cutoff 门 | CLI、动态 include、全局 threads |
| generic lowering/projector | `7e0a637:ExactLKKCore` 与 `O5NativeDirectK.jl:L183-L292` | rectangular target-by-source K、strict mask、K2/PSD/projector invariants | O5 sector hardcode、重复全谱分解 |
| O5 exact-L adapter | `7e0a637:lib/O5ExactLAdapter/src` | angular/basis convention、recoupled sparse builder、rank-one channels、小 N oracle | `o5_run/exact_l` 兼容壳、FullCPU 生产化、模块级 caches |
| legacy m-scheme CPU backend | `ddc7ea6:fuzzified_vecprod_balanced.cpp` | balanced/grouped/dynamic-Confs 算法与 ABI tests | 预编译 shared library、旧绝对路径、未经新 receipt 的默认启用 |
| RBM problem/acceptance | `64e817c:dqcp_reproduction/o5_run/rbm_common_coupling_n6_20260912/o5_n6_common_coupling_rbm.jl` 与 job1466 | O5 affine terms、query/holdout、protected acceptance、break-even 口径 | 固定 snapshot+SVD engine、`real.(states)`、高态/OPE 发布 |
| operations/artifacts | `66be72f/c8f83d4/fd11b62` | job identity、atomic complete marker、merge receipt、restart | 历史 Slurm 参数和串行资源链 |

`6a43364` 是 exact-L 数学实现的早期来源，但同一逻辑在 `7e0a637` 已包化并修正；迁移应以
后者为源码基线，同时在 provenance 中保留前者的历史来源。`6cf69dc` 不进入 ordinary O(5)
RBM 迁移清单。

## 11. 建议的“通用包 + 模型文件”边界

模型无关包只接收协议，不知道 O(5) 的 `00p/10p/20p` 名称：

```text
GenericFuzzySphereNumerics/
  affine.jl          # AffineOperator、mul!、参数与 action fingerprint
  eigensolver.jl     # dense/iterative protocol、residual、multiplicity certificate
  rbm.jl             # incremental/greedy basis、Aq/Bqq、任意点 residual
  lowering.jl        # rectangular lowering mask、K†K、projector invariants
  assembly.jl        # thread-local triplets、deterministic merge、cache context
  artifacts.jl       # 结果数组、必要物理身份、一次性来源记录
  scheduler.jl       # process workers、resource config、phase telemetry
```

ordinary O(5) 只放模型物理：

```text
O5VectorModel/
  model.jl           # nf=6、filling、H0/HU/Hh、normalization
  sectors.jl         # O(5) irrep/sector keys、L/C2 labels、window policy
  observables.jl     # protected dimensions、tuning、OPE policy
  generator_fit.jl   # density/gradient/field candidates 与 O5 fit/holdout
  exactl_adapter.jl  # O5 basis、pair transfer、rank-one channels
  release_profiles/  # N6 4.5 gate、4.2 fail-closed、小 N oracle specs
```

legacy FuzzifiED DSO 作为 extension/worker backend 存在。backend 通过不可变 config 选择，
worker 启动后不切换动态库；generic package 不读取 `ENV` 来猜内核。

## 12. 实施顺序与新的性能判据

1. 先建立单一 O(5) model spec，以 `ac27cbe` 小 N energy/C2/OPE 和 4.5/4.2 KK 两组门
   证明物理定义未漂移。
2. 把通用 solver/lowering/artifact 接口与 O(5) adapter 分离；保留 `7e0a637` 作为外部
   oracle，不把旧 evidence tree 放进生产包。
3. 将 exact-L build 改为 thread-local triplets + deterministic merge；缓存按 model/basis/
   operator fingerprint 所有，不使用模块 globals。三通道、exact-L 与 m-scheme KK 用进程
   并行并在 artifact 层 join。
4. 实现模型无关 certified-greedy RBM，保存 `B^(q,q')` 或等价残差信息、支持复数态和任意 query
   residual；按内存/查询量选择 Gram、分块 action 或直接残差。O(5) 文件只提供 affine actions、exact snapshot solver 与 observables。
5. 对每个候选先过数值等价，再在同一节点、相同输入/容差/状态数、明确冷/热 cache 下做
   至少多次重复；报告 median/range、wall、CPU time、core-seconds、RSS/HWM、affinity、
   Julia/BLAS/OpenMP threads、源码/动态库 hash。
6. 性能判断按目标选择：单个大 sector 看 time-to-solution；多个独立 sector/snapshot 看
   node throughput 和 core-seconds；RB online 看 latency、offline amortization 与 break-even。
   CPU utilization 只用于定位 idle/setup/oversubscription，不设跨 workload 的任意硬门。

## 13. 重要限制

- 本审计没有运行 Julia、编译 C++、启动 Slurm 或做新的 benchmark；所有速度数字来自已
  提交 receipt，关于重复分解、装配和并行潜力的判断均标注为静态推断。
- 脏 worktree 的未提交内容未纳入结论；`469eb7e`、`6cf69dc` 等均以 commit object 为准。
- `7e0a637` 的 N=6 只跨 backend 比较共同 ground energy；direct-K spectrum/projector 是
  exact-L 内部 coordinate/core 比较。独立 lifted FuzzifiED operator oracle 只到 N=4。
- exact-L threaded assembly、N≥7 iterative multiplicity、N=6 native coefficient fit 和
  C2-resolved m-scheme/exact-L isometry 尚无完成证据。
- 本文不做跨项目同名包/hash 漂移总表；该部分由总审计统一处理。这里的迁移建议仅针对
  ordinary 六味 O(5) 源码与证据边界。

---

审计过程中除本 Markdown 外未写入文件；没有 checkout、merge、rebase、cherry-pick 或
修改任何 branch/ref。
