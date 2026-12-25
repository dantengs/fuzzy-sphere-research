# SO(5) DQCP fuzzy-sphere 分支、架构与并行证据审计

日期：2026-09-14  
审计方式：只读代码、Git 引用和已保存回执检查；没有修改科学代码，没有运行大规模计算。  
定位：本文为代码证据附录；最终实施顺序和包边界以同目录《fuzzy_sphere_双项目代码审查与重构规划_20260914.md》为准。下文多个 Core 名称可对应同一个公共包内的模块，并不要求另建多套包。  
主仓库：`X:\research\SO5 DQCP fuzzy sphere`（下文简称 `DQCP`）  
源/学习仓库：`X:\research\fuzzy sphere技术学习`（下文简称 `study`）  
O(5) 对照工作树：`X:\research\O5 vector model fuzzy sphere\.kk-exactl-integration-worktree`（下文简称 `O5`）

## 1. 结论

SO(5) DQCP 的主要问题不是“五个快照代表五套同等活跃的代码”。其中相当大一部分是有意保存的 Git 快照、tar 包、部署副本和计算回执。真正仍在活跃设计中分裂的部分有四处：

1. `ExactLKKCore` 在 DQCP 与 O5 仓库使用相同 package UUID/version，却已经出现源码漂移；
2. DQCP 的生产 N=9 `BlockLazy/compact/RBM` 路径绕过新建的 `ExactLKKCore` 协议，而通用 adapter 只认证 N=4 dense；
3. RBM、K 投影/OPE、cache contraction 各自有可复用核心，但分散为 include 文件或局部 module，没有一个单一模型无关包边界；
4. 当前性能优化只实现了“五个独立 exact solve 的外层并发”。exact-L 后端构造、BlockLazy action、compact lift/restrict 和单个 Lanczos solve 内部仍为单线程且大量分配。

当前可工作的科学基线应保留：四味半填充模型、`H=Hden+V0*Hpair`、固定 sector/basis 映射、signed complex K 投影、相位/归一化、必要的残差与 multiplet closure。需要移出科学成功判据的是 CPU affinity、cgroup 字段完备、固定 Julia patch 版本、内存/时间余量、精确文件集合、重复 receipt/hash 和资源超配等运行审计。

推荐目标是一个 canonical 模型无关数值包，加一组清晰的 SO(5) DQCP 模型文件；在此基础上同时实现单任务 CPU 并行、独立科学任务并行和可选的 reduced-basis 扫描。不要从归档目录原地继续开发。

## 2. 证据边界与分支表

| 标识 | 当前可核验身份 | 科学/工程作用 | 迁移处置 |
|---|---|---|---|
| `6cf69dc` | `study` 中 `codex/so5-dqcp-k-projection` 与 `codex/o5-rbm-pilot` 同指一个 commit | 四味 DQCP 原生 Hamiltonian、K†K、projected OPE 的低 N 基线 | 保留物理定义与独立低 N 回归；别把分支别名当两份设计 |
| `a25da0f` | 只存在于 `DQCP/SO5DQCP_branches/..._a25da0f` 的抽取快照/文件名；在已检查的 `DQCP` 和 `study` Git object store 中均 `Not a valid object name` | cache-aware external OPE、N=6--10 adapters、F/G tensor 路径 | 作为“归档 donor tree”导入新 commit；恢复 commit 对象前不可宣称它是当前 live branch tip |
| `270683c` | `study` 当前 `codex/so5-dqcp-n11-census-scale` 的真实 branch ref 和 worktree HEAD | science-first policy 后的源仓库 census/external-OPE 分支 | live branch 身份以此为准；和 `a25da0f` 内容的关系目前不能由本地 Git ancestry 证明 |
| `92f52fb` | `DQCP` Git 中可达的历史 commit | N=9 m-scheme RBM/EC 认证、exact-L oracle；当时 FourTower 扩展未提交 | 保留 oracle/基准；`working_tree_extensions` 已被后续提交取代，不作生产源 |
| `aa4c77d` | `DQCP` 中 `codex/rbm-exact-l-j-scheme-n9` 的 branch ref | 完整 N=9 FourTower exact-L、compact C×D8、RBM/EC、初版外层并行 | 作为 `e55410c` 的功能基线和回归对照，不建立第二条活跃实现 |
| `e55410c` | `DQCP` 当前 HEAD，父线来自 `aa4c77d` | 当前 N=9 内存/并发主线；新增 generic core、DQCP adapter、bounded solve concurrency 和 c1/c2/c4/c5 回执 | 当前实现 donor；先消除分配和协议旁路，再扩展物理范围 |

`SO5DQCP_BRANCHES.md` 把 `a25da0f` 描述成比 `270683c` 超前 24 commits，但本次现场检查无法在任一相关 Git object store 中解析 `a25da0f`。因此正确措辞是：`a25da0f` 是带 tar SHA-256 和 extracted tree 的归档快照；`270683c` 是现场可解析的 live ref。除非重新导入原对象或取得完整 bundle，否则不能用 `git diff 270683c..a25da0f` 验证“24 commits”及其 ancestry。

## 3. 归档重复与活跃设计碎片必须分开

### 3.1 属于归档重复，不应计作独立架构

- 每个 `SO5DQCP_branches/<name>/git_snapshot/` 与相邻 `git_snapshot_<sha>.tar` 是同一历史状态的两种保存形式。
- `92f52fb/working_tree_extensions` 是当时未提交的 FourTower 路径；其主要能力已在 `aa4c77d`/`e55410c` 固化。
- `legacy_worktree_snapshot...` 是旧脏工作树恢复材料；`shared_artifacts`、`optimization/**/results` 是科学输出或回执。
- `results/n9_cluster_receipts*/deployment_*` 保存执行时源码副本；它们是可复现证据，不应成为代码修改入口。
- `e55410c` 相对 `aa4c77d` 的 186-file diff 中，大量文件是 12 个作业的 stdout、sacct/scontrol/sstat、environment、SHA256SUMS、TOML/CSV 回执。文件数增加不能解释成 186 处活跃算法分叉。

迁移时只从每个能力的最高可信源码 donor 取一次代码，把快照、tar、回执放入只读 archive/artifacts 区；不要把这些副本一起复制进新 `src/`。

### 3.2 确实存在的活跃设计碎片

1. **同 UUID 的 shared core 已漂移。** DQCP 与 O5 的 `ExactLKKCore/Project.toml` 完全相同，`protocol.jl`、`generator_fit.jl`、`small_k.jl` 相同；但 DQCP `src/numerics.jl` 只有 dense complete-spectrum 路线，而 O5 `src/numerics.jl:190-319` 已增加 rectangular transition windows。继续以同 UUID/version 分发两份不同源码会导致环境解析和复现实验歧义。
2. **协议层与生产层分离。** `DQCP/optimization/rbm_exact_l_j_scheme_n9_20260913/lib/DQCPExactLAdapter/src/DQCPExactLAdapter.jl:90-100` 只声明 N=4、`q1=q2=0`、`two_L=0`；`:170-182` 明确说 N=6/N=8/N=9 路径在 generic protocol 之外。生产 N=9 则从 `rbm/FourTowerCompactRBMAdapter.jl:10-32` 直接构造 `BlockLazySector`、C×D8 isometry 和两个 component operator。
3. **模型依赖通过相对 include 穿透 package。** `DQCPExactLAdapter.jl:7-15` 从 package 外部 include `exact_l_backend/FourTowerDQCP.jl`；`FourTowerCompactRBMAdapter.jl:3-6` 又 include RBM adapter 与 `FourTowerCD8.jl`。这会把 package 身份与仓库布局绑死。
4. **三个潜在通用核心没有统一发布边界。** `rbm/RBMCore.jl:1-171` 是模型无关 affine reduced basis；`external_ope_cache_core.jl:1-20` 是不依赖 FuzzifiED 的 contraction 核心；`ExactLKKCore` 是 exact-L/K 数值协议。但它们分别是局部 module/package，接口没有连成 production path。
5. **external-OPE core 并非完全模型无关。** `external_ope_cache_core.jl:25-63` 的投影态/响应数据结构可复用，但 `:76-80` 的 contract 检查硬编码 `dqcp-vst-blind-comparison/v1` 和 `so5_dqcp_sp4_half_filled`。应把通用 signed-state contraction 与 DQCP policy 分开。

## 4. 模型物理和通用数值的正确边界

### 4.1 必须留在 SO(5) DQCP 模型层

- 四味、半填充、Sp 配对形式与 Hamiltonian：`6cf69dc` 快照的 `dqcp_k_projection.jl:19-22,110-137,196-209`。
- 两个 Cartan charge、离散 sector 标签与 FuzzifiED basis 映射：同文件 `:144-193`。
- `mom_incr=false` 的 pairing observable 约定及 microscopic affine match：同文件 `:304-322,652-666`。
- `(1,3)|(2,4)` four-tower coupling tree、Pandya density reconstruction、pair transfer、DQCP `Hden/Hpair`：`FourTowerDQCP.jl` 与 `DQCPExactLAdapter.jl:22-27,124-157`。
- C×D8 的 DQCP 离散生成元和目标 `C+ W+++` sector：`FourTowerCD8.jl`。
- F/G tensor 具体矩阵、SO(5) Wigner--Eckart tie、禁止通道：`n6_n9_action_factory.jl:21-46`、`charged_fg_contractions.jl:18-36`。
- source/target sector、signed complex K coefficients、态序号与 phase convention：`n6_n9_cached_scientific_adapter.jl:31-59,70-80`。

这些内容不能从六味 O(5) vector model 继承，也不应藏进名为 generic 的核心包。

### 4.2 应进入单一模型无关数值包

- checked block/transition、target-by-source orientation 和 capability protocol：`ExactLKKCore/src/protocol.jl:1-184`；
- multiplicity-complete spectrum/window、residual、Hermiticity 和小 K subspace 数值：以 O5 `ExactLKKCore/src/numerics.jl:118-319` 为当前较完整 donor，并用 DQCP dense 回归补齐；
- phase-fixed real generator fit 与 small-K algebra：两仓库当前相同的 `generator_fit.jl`、`small_k.jl`；
- affine reduced basis、Ritz、direct full-space residual 和 subspace fidelity：`RBMCore.jl:10-149`；
- signed projected leg、projected contraction、singlet isolation 的纯线性代数部分：`external_ope_cache_core.jl:35-63,91-200`。

`RBMCore.online_timing`（`:152-170`）、SHA/receipt writer、Slurm telemetry 应放到 benchmark/runtime 工具，不要进入科学算子 API。

## 5. 当前 N=9 单任务并行和内存瓶颈

### 5.1 已实现：独立 solve 的外层并发

`rbm/exact_l_n9_minimal_ec.jl:187-192` 明确限定：只有 job layer 并发，每个 Lanczos solve 和每次 BlockLazy matvec 都是串行的。`:201-209` 固定四个 snapshot 加一个独立 query，`:220-239` 按固定 wave `Threads.@spawn`，wave 结束后才能进入下一 wave，并在 wave 间 GC。

这意味着：

- c1：`1+1+1+1+1`；
- c2：`2+2+1`，最后一个 wave 有一个 CPU 空闲；
- c4：`4+1`，第二个 wave 有三个 CPU 空闲；
- c5：五个 solve 同时启动，是这个固定 benchmark 的外层并发上限；
- “五核有用上限”只是当前五任务 harness 的结论，不是 exact-L 算法的一般上限。

### 5.2 未实现：backend assembly 与单次 action 的多核

- backend build 在 `exact_l_n9_minimal_ec.jl:343-346` 串行调用 `build_four_tower_compact_backend`。
- `FourTowerDQCP.jl:939-996` 串行构造 lazy sector、block cache 和三个 task 列表；`assemble_transition_block` 在 `:919-936` 也是串行。
- `BlockLazyOperator.mul!` 在 `:1025-1051` 串行遍历 `hden_tasks`、`hpair_base_tasks` 和 forward/adjoint transfer tasks。
- `summary.toml` 的写入代码显式记录 `inner_block_lazy_threading=false`：`exact_l_n9_minimal_ec.jl:545-563`。
- Slurm scaling 入口把 OMP/OpenBLAS 固定为 1：`rbm/clusterseu_exact_l_n9_scaling.slurm.sh:126-127`。这是避免多层超订阅的合理基线，但也证明当前没有 BLAS 内层并行。

### 5.3 当前每次 matvec 的可见分配链

1. `FourTowerCD8.lift`/`restrict` 每次创建 full/compact vector 和每 orbit buffer：`FourTowerCD8.jl:175-201`；`CompactOperator` 只有 allocating `*`：`:204-209`。
2. `FourTowerRBMAdapter.product_component` 调用 `native_operator * x` 后再 `copyto!`：`FourTowerRBMAdapter.jl:81-86`。
3. `BlockLazyOperator.mul!` 每次创建所有 group 的 `X`、`Y` matrix：`FourTowerDQCP.jl:999-1029`；每个 task 的 `R24*X*R13'` 还会创建中间矩阵：`:1033-1049`。
4. 顶层 affine operator 虽有一个 `temporary`，仍分别执行 Hden 与 Hpair 两次完整 action，再做向量线性组合：`FourTowerRBMAdapter.jl:33-49,168-172`。

这条链与回执中的“warmed affine matvec 分配约 0.975 GiB”一致。不过现有回执没有 line-level allocation profile，所以不能断言每一层的精确占比；占比是待测的，分配存在本身由代码直接证明。

### 5.4 推荐的 CPU kernel 改造顺序

1. 增加 `CompactWorkspace` 和 `BlockLazyWorkspace`，实现 `lift!`、`restrict!`、`gather_groups!`、`scatter_groups!`。
2. 实现 `mul_affine!(y, sector, V0, x, workspace)`：compact lift 一次、group gather 一次、Hden/Hpair 同一遍累加、restrict 一次。不要在生产路径分别调用两个 allocating component。
3. 用两次 `mul!` 替代 `R24*X*R13'` 临时矩阵表达式；workspace 按矩阵 shape 或线程持有 scratch。
4. 预先按 `out_group` 重排 tasks；每个线程独占一个或一组 `Y[out_group]`，避免原子写。forward transfer 的正向/伴随贡献要展开成两个 owner task，保持 Hermiticity。
5. assembly 先生成唯一 block-key 列表，再并行计算 block；不要在多个线程中直接并发 `get!` 当前 `Dict`。task 列表可在 block 完成后确定性串行拼接。
6. kernel 无分配后，再测 `(outer solves, inner action threads)` 的二维资源网格。总约束为 `active_solves * threads_per_action <= allocated_cpus`，每个 solve 必须有独立 workspace。

验收必须比较同一随机向量上的 affine action、Hermiticity、前五能量、normalized residual、C×D8 leakage 和 N=6/8/9 回归。任务遍历顺序变化可能产生浮点末位差异，应比较数值 tolerance，不要求 bitwise 相等。

## 6. c1/c2/c4/c5 回执能说明什么

来源：`rbm/results/n9_scaling_20260914_v1/scaling_summary.csv:2-13` 与 `SCALING_REPORT.md:7-19`。所有 12 个作业为相同 14,238 维 `C+ W+++`, `q1=q2=0`, `L=0` 问题；每档 3 个独立进程，全部通过已保存物理门。

| 并发 | runner wall 中位数 | runner speedup | exact phase 中位数 | exact phase speedup | peak RSS | whole-workload CPU allocation use |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 700.165 s | 1.000× | 397.351 s | 1.000× | 3.033 GiB | 99.4% |
| 2 | 554.916 s | 1.262× | 256.684 s | 1.548× | 3.913 GiB | 65.0% |
| 4 | 461.755 s | 1.516× | 178.197 s | 2.230× | 5.638 GiB | 40.0% |
| 5 | 419.459 s | 1.669× | 126.693 s | 3.136× | 6.170 GiB | 39.3% |

可直接支持的结论：

- 外层并发有效：c5 exact phase 比 c1 快 3.136×，runner 总时间快 1.669×。
- c5 exact phase 的 process CPU/wall 为 3.986，即 5 CPU 的 79.7%；不是 100%，但不是“只有单核工作”。
- whole-workload 利用率降到 39.3% 的主要结构原因是所有进程都必须先走约 219 s 的串行 backend build；回执给出的 build 范围为 213.550--236.115 s。
- peak RSS 从 3.033 GiB 上升到 6.170 GiB，约 2.034×，说明多个 solve 的临时 workspace 有明显但非线性叠加。
- 物理输出保持：最大 energy error `2.309e-14`，最大 EC residual `5.350e-13`，最小 four-state fidelity `0.9999999999999971`。

不能从这组回执推出的结论：

- 不能证明 BlockLazy kernel 本身比 `aa4c77d` 快；报告明确说这 12 个作业是同节点并发压力测试，不是旧/新 kernel 的 isolated A/B。
- 不能外推到更多 coupling、sector、其他 L、OPE/K†K 或 N>9。
- 不能说 5 CPU 是最佳通用配置；它只是当前五个 solve 与 12 GiB 申请下的最佳已测总 wall。
- 每档只有 3 次，且都在 `example-node-256-0`；c5 exact phase 范围 100.860--143.667 s，表明共享节点压力/尾延迟不可忽略。
- 不能用 0.975 GiB 直接估计所有并发峰值；它是一次 warmed affine matvec 的 Julia allocation measurement，RSS 还包含 backend 与同时存活的 Krylov basis。

## 7. 认证 harness 与生产科学路径混在一起

`exact_l_n9_minimal_ec.jl` 是很好的认证程序，但不应直接成为新科学扫描的唯一入口：

- fixed batch 总含一个 exact five-state query：`:201-209`；
- main 先得到这个 exact query，再用它计算 EC energy error/fidelity：`:392-425`；
- runtime gates 强制要求外部 `known_energies` 并匹配已知四态谱：`:467-476`；
- EC 的 query energy、state fidelity 和 residual certificate 又全部成为同一次 pass 的硬门：`:477-505`。

这在 benchmark/certification 中正确，但在未知 coupling 的生产查询中会先做 exact query，抵消 RBM/EC 的在线收益。建议拆成：

- `benchmark_exact_l_n9.jl`：保留 known spectrum、exact holdout、fidelity 和资源测量；
- `solve_exact_l_snapshots.jl`：只生成可复用 exact snapshots；
- `query_rbm_ec.jl`：未知耦合只做 reduced solve 加 full-space direct residual；必要时因 residual/gap 失败而升级到 exact solve；
- `scan_tasks.toml/csv`：将 N/sector/L/coupling/operator 作为独立任务描述，不把 benchmark 回执格式带入算子核心。

## 8. 非物理验证路径与不必要的 DAG 依赖

### 8.1 必须保留为 hard failure 的科学门

- 模型、粒子数、耦合符号与 sector/basis identity；
- source→target operator 方向；
- signed complex K coefficients、态归一化和相位；
- F/G 能量/归一化/相位 tie 与用到的 Wigner--Eckart identity；
- Hamiltonian Hermiticity、有限数、eigensolver/direct residual；
- K2 projection closure、selected-state identity、必要的 fourth/fifth gap；
- 用于论文结论的 forbidden symmetry identities。

例如 charged F/G producer 在 `charged_fg_minimal_worker.jl:142-188` 做了真实 ED、K reconstruction、source identity、closure/nested projector 和 signed-mode 检查；这些会影响态是谁，应保留。

### 8.2 应降为 warning/diagnostic 的运行门

`validate_charged_fg_shard.py:218-252` 会因以下条件直接拒绝：固定 Julia/FuzzifiED patch 版本、hostname/job id、cgroup/affinity 字段缺失、swap 非零、内存或 wall 余量低于 15%、CPU 使用超过估计上界、cgroup events 不完整。它们影响资源规划和可复现审计，但在输出已保存、物理残差/态身份有效时，不会自动使 OPE/K2 数值错误。

同理，精确文件集合、重复 SHA 清单、部署源码 hash、producer/finalizer/validator 各自的 readiness marker 只需一套最小 content-addressed input manifest 与一个结果 digest。`external_ope_cache_worker.jl:253-262` 强制 scientific staging 后还需 finalizer；`finalize_external_ope_shard.py:134-150` 再复制、hash、rename；`validate_external_ope_shard.py:52-106` 又复核 exact file set、receipt、telemetry 和 admission 后才创建 `SUCCESS`。这条链应改成：科学 worker 原子写结果和 `physics_status`；telemetry/archival validator异步附加诊断，不得删除或遮蔽可解释数值。

### 8.3 当前 DAG 中可删除的串行依赖

- external-OPE README `:38-58` 规定 `scientific staging → telemetry finalizer → independent validator → SUCCESS`；charged campaign 又规定 `N6-F/N9-F pilots → 两份 validator + scheduler terminal receipts → admission table → 六个 production tasks → transfer audit`。除真正缺输入 cache 外，这些是运行政策依赖，不是物理数据依赖。
- N=10 threshold scan README `:16-19` 要求 array 完成后用 `afterok` 提交 merge，且 merge 再独立重算全部 counts。更简单的做法是每个 channel 写不可变 shard，idempotent aggregator 扫描齐全的九个 shard；缺失就报告 pending，失败 shard 可单独重跑。无需 scheduler dependency，也无需重复全量计算。
- 固定 wave `solve_exact_batch` 在 c2/c4 引入尾部空闲。对多 coupling 扫描，应使用动态 worker queue；对恰好五个任务的 c5，当前同时启动即可。

建议的任务图只有真实数据边：

```text
model/basis inputs
  ├─ exact snapshot tasks (N, sector, L, coupling)
  ├─ cache/K-projection tasks (N, source-target channel)
  └─ direct validation oracle tasks (small N / selected holdouts)
          ↓ when required inputs exist
RBM/EC queries or OPE contractions
          ↓
idempotent aggregation + physics-status table
          └─ optional telemetry/provenance enrichment
```

## 9. 目标 package 结构与迁移来源

建议名称仅表示边界，最终命名可调整：

| 目标 | canonical donor | 应迁入 | 不应迁入 |
|---|---|---|---|
| `FuzzySphereExactLCore` | O5 `7e0a637` 的 `ExactLKKCore` 为 numerics 较完整 donor；DQCP `e55410c` 做回归 | protocol、checked block/transition、complete window、residual、small K、generator fit | 任何 O5/DQCP Hamiltonian、sector label、Slurm/receipt |
| `ReducedBasisCore` | DQCP `e55410c`/`aa4c77d` 的 `RBMCore.jl` | affine reduced model、Ritz、direct residual、subspace fidelity | `online_timing` 和 benchmark 输出格式 |
| `ProjectedObservableCore` | `a25da0f` archived `external_ope_cache_core.jl` | signed projected state、basis fingerprint slot、contractions、generic phase/normalization algebra | 硬编码 DQCP protocol/model、cache 路径、SHA writer |
| `SO5DQCPModel` | `6cf69dc` K-projection + `e55410c` FourTower/DQCP adapter | nf=4、half filling、omega、charges、Hden/Hpair、coupling tree、F/G definitions、operator adapters | O5 六味模型常数、generic solver |
| `SO5DQCPExactL` | `aa4c77d` 功能 + `e55410c` 内存分支 | N=4/6/8/9 backends、C×D8、matrix-free component、new workspaces | 历史 `92f52fb/working_tree_extensions` 副本 |
| `SO5DQCPKProjection` | `6cf69dc` | generator candidate、K2 state classification、projected OPE physics | 通用 eigensolver/RBM、archive bookkeeping |
| `SO5DQCPExternalOPE` | `a25da0f` archived adapters | N6--9/N10 cache reconstruction、microscopic operator、F/G and singlet policy | pilot admission、cgroup hard gates、multiple finalizers |
| `ScientificTaskRunner` | 当前 Slurm array/scaling scripts 的最小部分 | task table、dynamic local worker pool、atomic output、resume by task id | afterok chains、exact file-set success semantics |

特别处理：

1. 给 canonical `ExactLKKCore` 升版本；相同 UUID 只能有一份源码。合并 O5 transition-window 扩展后运行两模型回归。
2. 将 N=9 `BlockLazyOperator` 通过 generic `build_block`/matrix-free interface 暴露，删除 `noncore_capabilities()` 所代表的长期旁路；N=4 dense 仍作 oracle。
3. `a25da0f` 先按 extracted tree + tar SHA 导入一个新、可解析 commit，提交说明明确“原始 commit 对象现场不可用”；不要伪造 ancestry。
4. 归档结果引用 source artifact digest 和新 migration commit 两个身份；不要把旧 `a25da0f` 字符串当成已解析 Git 证明。

## 10. 分阶段执行计划

### P0：一条可运行的 science-first 主线

1. 建立 canonical shared-core repository/package，解决同 UUID 源码漂移。
2. 把 DQCP 模型定义、FourTower exact-L、K projection 和 external-OPE adapters 放入模型包；保留 N=4/6/8/9 已有回归。
3. 拆分 certification harness 与 production solver，使未知 coupling 不再强制 known spectrum/exact query。
4. 只保留一份 input manifest、physics result 与可选 diagnostics；失败 diagnostics 仍保留数值并标状态。

### P1：先消除分配，再做单任务多核

1. 完成 fused compact affine `mul!` 和 per-solve workspace；目标是 warmed matvec allocation 从约 0.975 GiB 降至与向量/固定 scratch 同阶。
2. profile N=9 backend build 与 action，记录真实热点；当前只能由代码推断，不能跳过 profile 直接宣称某循环占主导。
3. 实现 output-group owner threading 和 parallel block-key assembly。
4. 重测 `(outer, inner)`：例如 `(5,1),(2,2),(1,4),(1,8)`，同时记录 wall、CPU、RSS、energy/residual。

### P2：任务并行与科学扩展

1. 用独立 task table 并发 N/sector/L/coupling/operator；aggregator 由文件存在性和 physics status 驱动。
2. 将 RBM/EC snapshot pool 跨多个 query 重用；只在 residual/gap 失败处提交 exact repair。
3. 依物理优先级扩展 rectangular observable、OPE、direct K†K、重复 SO(5) copy resolution 和其他 L/sector。

## 11. 验收指标

最小完成条件：

- canonical core 只有一个 UUID/version/source tree，DQCP 和 O5 环境解析到同一份；
- DQCP N=4 literal/FuzzifiED oracle、N=6 dense、N=8 packed、N=9 compact 前五谱与 residual 回归通过；
- production query 不要求已知答案或同点 exact solve，但保存 direct full-space residual；
- fused action 相对现有 action 的随机 probe mismatch 在既有 `ACTION_TOL` 内；
- c1 单任务 build/action 出现可测多核加速，且 c1/c2/c4/c5 的物理 envelope 不退化；
- telemetry 缺失或资源余量不足不会删除科学结果，只会把运行状态标为 warning；
- OPE path 仍严格检查 source-target、signed coefficient、phase、normalization、state identity 与必要 group-theory factor。

以上结论遵循 archived `AGENTS.md` 的 science-first 规则：真实可解释输出与物理正确门优先，资源遥测、bundle bookkeeping、重复 schema/hash 和次级敏感性默认是诊断，而不是自动 blocker。
