# 自动核数选择（auto thread-count selection）设计文档

日期：2026-09-15。分支：`codex/fuzzy-sphere-physics-core-kimi`。状态：**仅设计，不实现**。
本文档不改写 `src` 下任何代码；文末“改动文件清单”是后续实现阶段的施工单。

## 0. 术语与目标

- **核数**一律指物理核（SMT 关闭，`--hint=nomultithread`）。
- 目标：调用方写 `threads=:auto`（或在提交脚本写 `--cpus auto`），系统根据 sector 维数、action 非零元规模、可用物理核数与 NUMA 拓扑，自动给出**装配阶段**与**求解阶段**各自的安全核数，并在调度层把 CPU 亲和性与内存绑定同步缩窄。
- 非目标：修复 128/256 核回退的根因（调度/带宽/锁争用未剖析）。本设计是**规避**回退区间的工程护栏，不是性能修复。

## 1. 现状：核数如何从 sbatch 传到 Julia 热循环

### 1.1 传递链（实测代码路径）

```
submit_raw.py --cpus / --<stage>-cpus / --julia-threads / --blas-threads
  └─ 生成 sbatch 选项 --cpus-per-task=<cpus>            (submit_raw.py L198-205)
     └─ raw_stage.sbatch / run.sbatch / single_job_scaling.sbatch
        └─ srun --cpus-per-task=$CPUS --cpu-bind=cores
           └─ python3 cluster/measure.py --bind-physical --cpus=$CPUS
              │   └─ bind_physical(): 读 /sys topology，按 (socket, numa_node, core)
              │      排序、去 SMT，取前 CPUS 个物理核，sched_setaffinity 缩窄
              └─ julia --threads=$JULIA_THREADS --gcthreads=1
                 └─ experiments/single_job_bench.jl / raw_pipeline.jl
                    ├─ BLAS.set_num_threads(BENCH_BLAS, 默认 1)
                    ├─ SO5DQCP.hamiltonian(...; parallel, tiles_per_worker,
                    │    layout_parallel_dim, orbit_parallel_work)
                    │    └─ action_bins(costs, count=Threads.nthreads())  ← 构造时固化
                    ├─ O5Vector.prepare_exact_l(...; num_th=Threads.nthreads())
                    │    └─ NativeO5.assemble_parallel(...; num_th)
                    ├─ RowSparseAction(A; workers=Threads.nthreads())     ← 构造时固化
                    └─ lowest_states(...; orthogonalization=:auto)        ← 已有的 :auto 风格参考
```

### 1.2 关键约束

1. **Julia 线程数进程启动后不可变**（`--threads` 是启动参数）。因此“不同阶段不同核数”只能通过两条路实现：
   (a) 进程内 worker 数缩放（`num_th`/`workers`/bins count 参数化，线程池保持大、只提交 k 个任务）；
   (b) 多进程拆分（装配进程与求解进程各自启动）。本设计默认 (a)，把 (b) 列为后续选项。
2. 多处并行结构在**构造时**用 `Threads.nthreads()` 固化分块：`RowSparseAction(workers=...)`（operators.jl L85）、`action_bins(count=Threads.nthreads())` 与 tile target（action.jl L25/L51）、`assemble_parallel(num_th)`（exact_l.jl L823）。这些就是运行时缩核的注入点。
3. `measure.py --bind-physical` 已保证：选定 K ≤ 128 时全部核落在 socket 0（排序键 socket 优先）、不碰 SMT 兄弟、绝不扩张 affinity。调度层“缩窄”能力已经存在，缺的只是“K 从哪来”。

### 1.3 需要改动的注入点清单

| # | 位置 | 现状 | 注入内容 |
|---|---|---|---|
| J1 | `packages/FuzzySphereCore/src/solvers.jl` `lowest_states` | 无核数概念；`_select_orthogonalization` 已示范“求解开头一次性解析 :auto” | 新增 `threads=:auto` kwarg，解析为 plan 并透传 |
| J2 | `packages/FuzzySphereCore/src/operators.jl` `RowSparseAction` | `workers=Threads.nthreads()` | `workers=:auto` → plan.action_threads |
| J3 | `models/SO5DQCP/src/action.jl` `hamiltonian`/`BlockAction` | bins/tile 用 `Threads.nthreads()` | `threads=:auto` → bins count 用 plan 值 |
| J4 | `models/O5Vector/src/exact_l.jl` `exact_operator`/`prepare_exact_l` | `num_th=Threads.nthreads()` | `num_th=:auto` → plan.assembly_threads |
| E1 | `experiments/single_job_bench.jl` | 核数完全由启动参数决定 | `run ... auto` 模式：构建 sector 后先出 plan，摘要写入 summary.toml |
| E2 | `experiments/raw_pipeline.jl` | 同上 | 每个 stage 开头解析 plan |
| C1 | `cluster/submit_raw.py` | `--cpus` 必为整数 | 接受 `auto`：提交前跑 plan-only 小步骤得到 per-stage 核数 |
| C2 | `cluster/single_job_scaling.sbatch` / `raw_stage.sbatch` | `run_case` 显式 CORES | AUTO 分支：从 plan JSON 读 K |
| C3 | `cluster/measure.py` | `--cpus` 整数；无内存绑定选项 | `--cpus auto`（读 plan 文件）+ `--membind local` 选项 |
| C4 | `cluster/numa_interleave.py` | 仅 interleave | 可并入 measure.py 的 `--membind`；保留 interleave 供跨 socket 情形 |

## 2. 实测依据（启发式锚点）

来源：`fuzzy_sphere_重构优化阶段总结与测试报告_20260915.md`、`docs/resume-dev-round1-20260915.md`（v1 基线，同型号双路 EPYC 9755 节点）。

| 模型/尺寸 | 8c | 16c | 32c | 64c | 128c | 256c |
|---|---|---|---|---|---|---|
| DQCP N9（compact dim=14238）三态 ED/s | 6.97 | 5.76 | 4.47 | **3.84（v2: 3.25）** | 23.5–25.0 | 151–162 |
| DQCP N9 单次 action/s | 2.73e-2 | 2.25e-2 | 1.74e-2 | **1.46e-2** | 1.05e-1 | 6.12e-1 |
| O5 N8 L=0（dim=10442）完整 ED/s | 0.206 | 0.166 | 0.155 | **0.147** | 1.19 | 6.61 |
| O5 N8 单 vec action/s | **1.53e-4** | **1.28e-4** | 2.51e-4 | 6.92e-4 | 6.38e-2 | 3.94e-1 |
| O5 N8 求解循环内 matvec/s（含块作用） | — | 0.0341 | — | **0.0195** | — | 6.37 |

结论性事实：

- **DQCP 甜点 = 64 核**（块收缩 action 随核数单调改善到 64）；128/256 严重回退，且回退集中在矩阵作用阶段，NUMA interleave 与 GC8 对照均未消除。
- **O5 装配/完整进程甜点 = 16 核**（四 sector 准备占程序时间 79%，装配是主成本）；O5 **求解阶段**（块作用驱动）64 核最优；O5 单 vec action 8–16 核最优。
- 正交化与 Rayleigh–Ritz 阶段对核数不敏感（0.05–0.09s 量级，各配置几乎不动）。
- **硬约束：不超过单 socket 物理核数 128**。双路 9755 = 128+128，跨 socket 即进入已观测的回退区；epyc7j13-256 机型同理按“单 socket”理解（该机型为单路 256 核时此约束由 topology 探测自动放宽——见 §3.2 注）。

## 3. API 设计

新文件 `packages/FuzzySphereCore/src/threadplan.jl`（新增，模型无关），风格对齐 `_select_orthogonalization`：**每次任务开头一次性解析，热循环零开销，解析结果写入 info/summary 可复核**。

```julia
"""机器拓扑。探测失败时退化为保守单路假设。"""
struct MachineTopology
    physical_cores::Int      # 去 SMT 后的可用物理核
    cores_per_socket::Int
    sockets::Int
    numa_nodes::Int
end
detect_topology() :: MachineTopology   # Linux /sys/devices/system/cpu 解析；
                                       # 非 Linux 或读取失败 → physical_cores=Sys.CPU_THREADS() 的保守下限

"""一次任务的核数决议。source 记录取值来源，reason 记录命中的规则，供审计。"""
struct ThreadPlan
    julia_threads::Int       # 启动参数建议值 = max(assembly, action, blas)
    assembly_threads::Int    # O5 装配 / DQCP sector+action 构建
    action_threads::Int      # 单 vec 与块作用（matvec 热循环）
    solve_blas_threads::Int  # 正交化/RR 的 BLAS 线程（实测不敏感，默认小）
    gc_threads::Int          # 默认 1（GC8 对照无收益）
    source::Symbol           # :explicit | :env | :probe | :static | :fallback
    reason::String
end

"""静态启发式。纯函数，可单测。phase ∈ (:assembly, :action, :solve)。"""
recommend_threads(model::Symbol, phase::Symbol;
                  dim::Int, nnz::Union{Int,Nothing}=nothing,
                  topology::MachineTopology=detect_topology(),
                  allow_probe_ceiling::Bool=false) :: Int

"""完整决议。strategy=:auto 时静态先出值，probe=true 再做微型校准修正。"""
plan_threads(model::Symbol; dim::Int, nnz=nothing, topology=detect_topology(),
             strategy::Symbol=:auto, probe::Bool=false,
             explicit::Union{Int,Nothing}=nothing) :: ThreadPlan
```

调用侧 kwarg（全部向后兼容，默认行为不变）：

```julia
lowest_states(H; threads=:auto, ...)                 # J1：内部解析，仅影响本求解
SO5DQCP.hamiltonian(s, V0; parallel=true, threads=:auto, ...)
O5Vector.prepare_exact_l(N; num_th=:auto, ...)
RowSparseAction(A; workers=:auto)
```

环境变量后门（集群作业用，不改代码即可覆盖）：`FUZZYSPHERE_THREADS=auto|<int>`、`FUZZYSPHERE_THREADS_PROBE=0|1`。**优先级：显式参数 > 环境变量 > probe > 静态 > fallback；:auto 永不覆盖用户显式值。**

### 3.1 静态启发式规则（伪代码）

```
function recommend_threads(model, phase; dim, nnz, topology, ...)
    cap = min(topology.physical_cores, topology.cores_per_socket)   # 硬约束：不跨 socket
    cap = min(cap, 128)                                             # 双保险：静态路径永不过 128

    # (a) 小维数降核：工作量配不上调度开销时降核
    dimcap = dim <  1024 ?  4 :
             dim <  4096 ?  8 :
             dim <  8192 ? 16 :
             dim < 16384 ? 32 : 64
    # nnz 已知时按每核最少工作量再收紧（每核至少 ~2e5 非零元才值得一个核）
    nnz !== nothing && (dimcap = min(dimcap, max(1, nnz ÷ 200_000)))

    # (b) 模型/阶段甜点（实测锚点，见 §2）
    sweet = (model, phase) == (:dqcp, :solve)    ? 64 :
            (model, phase) == (:dqcp, :action)   ? 64 :
            (model, phase) == (:dqcp, :assembly) ? 32 :   # sector 构建串行占比高，保守值，待测
            (model, phase) == (:o5,   :assembly) ? 16 :
            (model, phase) == (:o5,   :action)   ? 16 :   # 单 vec action 8–16 核最优
            (model, phase) == (:o5,   :solve)    ? 64 :   # 求解循环块作用 64 核最优
            32                                            # 未知模型/阶段：保守默认

    return min(cap, dimcap, sweet)
end
```

设计要点：

- **静态路径输出永不超过 64**（sweet 上限 64）且永不超过 128（cap）；128 只允许出现在“恰好 dimcap/sweet 都大且 cap=128”的 future 情形——当前规则表下不可达。>64 的任何值未来只能由 probe 显式测量放行（§4），静态规则永不主动选 128/256。
- O5 的 `:action` 与 `:solve` 分开，因为实测两者甜点不同（单 vec 16 vs 块作用 64）；plan 里 `action_threads` 取 `:action`，求解循环内的块作用线程数取 `:solve`，二者都写进 ThreadPlan 由调用侧各取所需。
- BLAS 线程与 Julia 核数解耦：求解阶段 BLAS 固定小值（1–8，沿用现有 `BENCH_BLAS` 口径），大核数收益全部来自 Julia 线程调度。

### 3.2 拓扑探测与 NUMA 语义

`detect_topology()` 读取 `/sys/devices/system/cpu/cpu*/topology/{physical_package_id,core_id}`（与 measure.py 同源），去重 (socket, core) 得物理核数，按 socket 分组得 cores_per_socket，读 `/sys/devices/system/node/node*` 得 numa_nodes。

> 注：`cap = min(physical, cores_per_socket)` 在双路 9755 上得 128；在单路 256 核机型（epyc7j13-256 若实际为单路）上自动放宽为 256。但前轮 7J13 的 N9 数据（32 核内单调改善）不足以证明 256 可用，因此 dimcap/sweet 的 64 上限仍然生效——**单路 256 核机型上静态输出依然 ≤64**，放宽只能由 probe 证据驱动。

## 4. 校准机制：静态 + 可选微型 probe（混合）

### 4.1 为什么不纯静态 / 不纯 probe

- 纯静态：零成本，但甜点随 N、sector、机器代次漂移；规则表需要有人维护。
- 纯 probe（每任务都实测）：最准，但装配阶段无法 probe（装配本身就是全部成本，测一遍等于做一遍）；且 probe 本身在大核数有踩进回退区的风险。
- **混合**：静态给出初始值 T0 与候选集合，probe 只在候选集合内微调，候选集合本身不含危险值。

### 4.2 probe 协议（仅作用于 :action/:solve，装配纯静态）

```
T0 = recommend_threads(...)                      # 静态初值，≤64
C = sort(unique([T0÷2, T0, min(2*T0, 64)]))      # 候选集，硬过滤 ≤64；永不包含 128/256
for k in C: 用 num_th=k（进程内 worker 缩放，不重启 Julia）计时：
    - 9 次单 vec mul! + 3 次 12 列块 apply（复用 bench 现有计时口径）
T* = argmin 时间；采纳门槛：核数翻倍须带来 ≥15% 改善，否则取较小值（防噪声过拟合）
```

### 4.3 代价分析

| 项 | 代价 | 结论 |
|---|---|---|
| DQCP N9 probe | 单 action 0.015–0.1s ×3 候选 ×12 次 ≈ 1–4s | 相对 3.25s ED 不可忽略 → **预计求解时长 < 阈值（如 30s）时默认关 probe**，用静态 64 |
| O5 N8 action probe | 单 action ~1e-4s，全套 < 0.1s | 几乎免费，可默认开 |
| O5 装配 probe | 等于一次完整装配（N8 四 sector 数千秒） | **禁止**；装配永远纯静态 |
| 进程内缩放与真实 `--threads` 的差异 | @spawn 只提交 k 任务、线程池仍大；128/256 回退区不在候选集内 | 候选 ≤64 时差异预期小，但**必须在集群做一轮 probe 选中值 vs 显式 `--threads` 值的对照**（验收 T5）后才能默认信任 |

### 4.4 probe 结果缓存

probe 结果按键 `(model, dim 所在 2 的幂桶, nnz 桶, 机器指纹=型号+拓扑哈希)` 写入 `$OUT/plan.json`；同一节点同一尺寸的后续 stage/参数点直接复用（submit_raw.py 的四 sector 任务共享一次 probe）。probe 是**每机器每尺寸一次**的成本，不是每任务一次。

## 5. 与现有调度的兼容方案

选定核数 K 后，逐层缩窄（全部复用现有机制，只新增“K 的来源”）：

1. **sbatch 层**：维持整机独占申请（`--cpus-per-task=256 --exclusive`）。不改分区/排队行为；省核不是靠少申请，而是靠绑定缩窄 + 缩短墙钟时间。
2. **srun 层**：`srun --exact --ntasks=1 --cpus-per-task=K --cpu-bind=cores`（现成模式，CORES 换成 plan 值）。
3. **measure.py 层**：`--bind-physical --cpus=K` 已有语义即满足：K ≤ 128 时选中核全在 socket 0、不碰 SMT 兄弟、只缩不扩。新增 `--cpus auto` 从 plan JSON 读取；新增 `--membind local`：K ≤ cores_per_socket 时对 affinity 覆盖的 NUMA 节点设置 `MPOL_BIND`（libnuma，与 numa_interleave.py 同机制），把内存页锁在本节点，消除跨节点首次触页。
4. **跨 socket 例外**：未来 probe 放行 K > 128 的情形，改用现有 `numa_interleave.py`（MPOL_INTERLEAVE），与 single_job_memory.sbatch 的 interleave 分支一致。
5. **Julia 启动**：`--threads=K --gcthreads=1`（GC8 对照无收益，保持 1）；`OPENBLAS_NUM_THREADS=1` 不变，求解阶段 BLAS 由 plan.solve_blas_threads 在进程内 `BLAS.set_num_threads` 设置。
6. **submit_raw.py**：`--cpus auto` 时，先提交一个 plan-only 依赖小作业（只建 sector 元数据、读维数/nnz、可选 probe，输出 plan.json），后续各 stage 作业用 Slurm 依赖拿到各自核数（装配 stage 用 assembly_threads，谱 stage 用 solve/action 值），仍满足现有 `threads ≤ cpus` 校验。

## 6. 改动文件清单（实现阶段施工单，本文档不执行）

| 文件 | 改动类型 | 内容 |
|---|---|---|
| `packages/FuzzySphereCore/src/threadplan.jl` | 新增 | MachineTopology / ThreadPlan / detect_topology / recommend_threads / plan_threads / probe |
| `packages/FuzzySphereCore/src/FuzzySphereCore.jl` | 修改 | include + export |
| `packages/FuzzySphereCore/src/solvers.jl` | 修改 | `lowest_states(threads=:auto)` kwarg，解析记录进 info |
| `packages/FuzzySphereCore/src/operators.jl` | 修改 | `RowSparseAction(workers=:auto)` |
| `models/SO5DQCP/src/action.jl` | 修改 | `hamiltonian/BlockAction(threads=:auto)`，bins/tile 用 plan 值 |
| `models/O5Vector/src/exact_l.jl` | 修改 | `num_th=:auto` 透传到 assemble_parallel |
| `experiments/single_job_bench.jl` | 修改 | `run ... auto` 模式；summary.toml 记录完整 ThreadPlan 与 probe 曲线 |
| `experiments/raw_pipeline.jl` | 修改 | 每个 stage 开头解析 plan |
| `cluster/submit_raw.py` | 修改 | `--cpus auto` + plan-only 前置作业 |
| `cluster/single_job_scaling.sbatch`、`raw_stage.sbatch` | 修改 | AUTO 分支读 plan JSON |
| `cluster/measure.py` | 修改 | `--cpus auto`、`--membind local` |
| `test/test_threadplan.jl` | 新增 | §7 单元与回归守卫 |

## 7. 验收测试

### 7.1 单元测试（mock topology，离线可跑）

| # | 输入 | 必须输出 |
|---|---|---|
| U1 | dqcp, :solve, dim=14238（N9 compact），双路 128+128 | 64 |
| U2 | dqcp, :solve, dim=14238，单路 256 核探测拓扑 | 64（静态上限，不被拓扑放宽） |
| U3 | o5, :assembly, dim=10442（N8 L=0） | 16 |
| U4 | o5, :solve, dim=10442 | 64 |
| U5 | o5, :action, dim=10442 | 16 |
| U6 | 任意模型, dim=556（DQCP N6 compact=75 / full=556 量级） | ≤8 |
| U7 | 任意模型, dim=26（N4） | ≤4 |
| U8 | 任意输入，64 核单路机器 | ≤64 且 ≤ physical_cores |
| U9 | 任意输入，双路 128+128 | **输出永不等于 128 或 256**（当前规则表下 ≤64） |
| U10 | nnz=1e6, dim=16384 | 受 nnz÷2e5=5 收紧 → ≤5 |
| U11 | 显式 threads=32 与 :auto 并存 | 显式优先，:auto 不覆盖 |
| U12 | probe 注入伪造计时（64c 比 32c 仅快 5%） | 门槛拒绝，取 32 |
| U13 | probe 候选集生成 | 任意 T0 下候选集 ∩ {128,256} = ∅ |

### 7.2 集群集成验收

| # | 内容 | 通过判据 |
|---|---|---|
| T1 | DQCP N9 `auto` 完整作业 | summary.toml 记录 plan.action/solve=64；ED 中位 ≤ 1.3× 显式 64 核基线（v2: 3.25s） |
| T2 | O5 N8 `auto` 完整作业 | plan.assembly=16；进程总时间 ≤ 1.3× 16 核基线 |
| T3 | 数值一致性 | auto vs 显式同核数：能量差 ≤1e-12，action 探针相对差 ≤1e-11（沿用现有 probe_error 门槛） |
| T4 | 亲和性 | resources.json 的 selected_cpus 数量 == K；K ≤ 128 时全部属 socket 0；`--membind local` 时 numa_maps 页分布集中于绑定节点 |
| T5 | probe 可信度 | 同一任务分别以 probe 选中值做进程内缩放、以显式 `--threads` 重跑，两者 ED 时间差 ≤20%；不达标则 probe 默认关闭，仅静态 |
| T6 | 误选回归守卫 | auto 模式全程日志中不得出现 128/256 核的运行配置（扫描 summary.toml 的 threads 字段断言） |

### 7.3 文档与审计

- 每次 auto 决议的 `source` 与 `reason` 必须出现在 summary.toml / plan.json，可回答“为什么是 64”。
- 启发式规则表任何修改必须同步更新本文档 §3.1 与 U 系列测试。

## 8. 风险与开放问题

1. **128/256 回退根因未定位**（调度开销、内存带宽、锁争用未剖析）。若根因日后修复，甜点可能右移，规则表与 probe 候选上限需重估。
2. **进程内 worker 缩放 ≠ 真实 `--threads=K`**：线程池、GC 线程、任务窃取的空转成本仍在。T5 是对这个近似的定量验收。
3. **装配/求解不同核数在一进程内共存**需要 J3/J4 的逐构造点参数化；若近似不达标，退路是多进程拆分（装配进程 16 核 + 求解进程 64 核），调度层已支持。
4. DQCP `:assembly`=32 是保守猜测（sector 构建串行占比高），无实测锚点，标注“待测”，首次实现后必须用 N9 实测修正。
5. 本设计不预测内存接近 384GB 上限的更大 N 行为；dim/nnz 规则只覆盖已观测尺寸区间，超出区间时 dimcap 封顶 64 不变，风险敞口在“更大 N 是否值得 128”——只能由 probe 回答。
