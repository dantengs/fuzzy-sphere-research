# 128/256 核性能回退根因分析与治理方案

- 日期：2026-09-15
- 数据：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/single_job_20260915{,_v2}/{dqcp,o5}/`（resources.json / samples.csv / process.log / summary.toml）
- 代码：`X:\research\fuzzy-sphere-physics-core-kimi`（分支 codex/fuzzy-sphere-physics-core-kimi，未改动任何 src）
- 硬件：双路 EPYC 9755（每路 128 物理核），node0 = cpu 0-127，node1 = cpu 128-255，SMT 关，物理核绑定

---

## 1. 现象复核（v2 数据，v1 数值几乎相同）

### 1.1 DQCP N9 三态 ED（solve_median_seconds / 单次 run cpu 时间 / matvec 阶段）

| 线程数 | solve 墙钟 (s) | 单 run CPU (core-s) | matvec 阶段 (s) | orthogonal (s) | rayleigh_ritz (s) | ED 内平均占用核数 |
|---|---|---|---|---|---|---|
| 1   | 57.70 | 57.7  | ~57.2 | 0.09* | 0.15* | ~1 |
| 8   | 7.41  | 56.4  | 7.19  | 0.081 | 0.134 | 7.6 |
| 16  | 4.87  | 66.0  | 4.65  | 0.083 | 0.139 | 13.5 |
| 32  | 3.84  | 97.5  | 3.59  | 0.095 | 0.151 | 25.4 |
| 64  | **3.25** | 157 | 3.01 | 0.087 | 0.147 | 48 |
| 128 | 23.50 | **1916** | 23.2 | 0.098 | 0.151 | 82 |
| 256 | 161.88 | **9730** | 161.7 | 0.090 | 0.143 | 60 |

（* 1 线程行取近似值。matvecs≈248-249、iterations=57、能量本征值在所有核数下完全一致——并行结果正确，纯粹是性能问题。）

三个关键事实：

1. **退化 100% 集中在 matvec 阶段**。orthogonal / rayleigh_ritz 在所有核数下恒定（0.09 / 0.15 s），串行 BLAS1 路径完全不受影响。
2. **CPU 功随核数超线性爆炸**。每次 matvec 的 CPU 功：64t 0.63 core-s → 128t 7.7 core-s（12 倍）→ 256t 39 core-s（62 倍）。墙钟 64→128→256 每翻倍恶化约 7.0-7.7 倍，即 wall ∝ T^2.8~2.9，远超任何线性调度开销模型。
3. **是 userspace 燃烧，不是内核**。dqcp/new_256 rusage：user=30722 s vs sys=989 s（sys 占 3%）。排除 futex 风暴/页错误/TLB shootdown 主导。

samples.csv（1 Hz 采样）显示 128t ED 全程恒定约 80/128 核占用（63%）、256t 恒定约 60/256 核（25%），无振荡——线程"在跑但不出活"，符合自旋或停顿特征，而非周期性饿死。

### 1.2 O5 N8 装配（preparation 阶段）与 ED

| 线程数 | 装配墙钟 (s) | 装配 CPU (core-s) | 装配 GC (s) | ED solve (s) | ED matvec 阶段 (s) |
|---|---|---|---|---|---|
| 1   | 239.7 | 238.6 | 13.9 | 0.459 | — |
| 8   | 60.7  | 294   | 17.1 | 0.190 | 0.057 |
| 16  | **55.3** | 418 | 23.4 | **0.166** | — |
| 32  | 59.9  | 817   | 30.0 | 0.155 | — |
| 64  | 74.9  | 2069  | 39.8 | 0.186 | 0.0205 |
| 128 | 104.9 | 5955  | 55.7 | 1.239 | **1.05** |
| 256 | 195.9 | 24051 | 97.7 | 6.706 | **6.55** |
| 256(gc8) | 184.8 | 23474 | 90.3 | 6.159 | 6.00 |
| 256(numa) | 196.2 | 23797 | 100.0 | 6.169 | — |

关键事实：

1. **装配分配量恒定 ≈ 266-272 GB**（1 线程也是 235 GB），即并行不增加分配，只增加 GC 代价与自旋放大。
2. **GC 墙钟随线程数近似线性增长**（13.9 → 97.7 s），且 CPU 总量定量吻合"自旋放大"模型：`cpu ≈ 有用功(~240 core-s) + T × gc_seconds`：
   - 64t：240 + 64×39.8 = 2787（实测 2069，系数 0.74）
   - 128t：240 + 128×55.7 = 7370（实测 5955，系数 0.81）
   - 256t：240 + 256×97.7 = 25251（实测 24051，系数 0.95）
   线程数越高吻合越好（低线程时等待线程会较快 park 而非全程自旋）。**证据强度：强（定量吻合）**。
3. gc8 对照几乎无效（GC 90.3 s vs 97.7 s）：瓶颈是分配总量与 STW 会合，不是标记并行度。
4. O5 ED matvec：64t 0.0205 s → 128t 1.05 s（51 倍）→ 256t 6.55 s，比 DQCP 更陡（单次 matvec 串行仅 0.9 ms，任务粒度灾难性过细）。

### 1.3 NUMA 与 GC 对照（排除项）

- dqcp/new_256_numa（页交错）：158.9 s vs 默认 151.4-161.9 s，**无改善甚至更差**。
- o5/new_256_gc8：仅 ~5% 改善。
- numa_pages：dqcp 256t 默认策略下 N0=565k / N1=202k（26% 页落在 node1，first-touch 自然分布），交错后 N0=411k/N1=352k。**跨 NUMA 访问存在但不是主因**。

---

## 2. 根因定位

### 2.1 主因（DQCP ED、O5 ED）：fork-join 任务链在高线程数下的超线性开销

证据强度：**中-强**（行为指纹一致 + 代码结构吻合；"自旋 vs 内存停顿"的最终分辨留待 §4 实验 E2/E3）。

代码路径：

- DQCP：`experiments/single_job_bench.jl:79` 用 `hamiltonian(...;compact=true, parallel=true)` → `models/SO5DQCP/src/action.jl` 的 `CompactAction` 包裹 `BlockAction`。每次 matvec 顺序执行 **5 个 fork-join 区域**：orbit lift（`@threads :dynamic` over `orbit_bins`）→ gather（layout bins）→ contract（contraction bins）→ scatter（layout bins）→ orbit restrict。每个区域的任务数 = `min(Threads.nthreads(), bins)`，即 128t/256t 时每次 matvec 派发 ~128-256×5 个任务、5 个全局屏障；249 次 matvec → 每解一次 ~32-64 万个任务、~1250 个屏障。
- O5 ED：`packages/FuzzySphereCore/src/operators.jl` 的 `RowSparseAction`。构造时 `workers=Threads.nthreads()` 直接决定 `ranges` 数量；每次 matvec `@sync for rows in A.ranges; Threads.@spawn ...` —— **每次 matvec 派发 nthreads 个 task**。O5 单次 matvec 串行仅 0.9 ms，128t 时每 range 有效功 ~7 µs，而 128-256 线程下 PARTR 多队列竞争使单任务派发/唤醒有效成本达数十 µs（由 28 ms/matvec @ 256t 反推 ~110 µs/任务），开销比有效功大一个数量级以上。

行为指纹全部吻合：CPU 功随 T 超线性（T^2.8+）、sys 时间占比 <4%（userspace 自旋/停顿）、占用核数恒定 ~60-80 无振荡（稳态竞争而非饿死）、串行阶段（orthogonal/ritz）零影响、NUMA/GC 对照无效。

任务数随线程数线性增长、单任务派发成本在高竞争下也随线程数增长，二者相乘给出观测到的超二次曲线。bins/ranges 数量在构造期被 `Threads.nthreads()` 锁定，是**调度参数错误地跟随核数无界增长**的设计缺陷。

### 2.2 主因（O5 装配）：GC 停顿世界（STW）自旋放大 + 270 GB 分配churn

证据强度：**强（定量吻合，见 1.2 表与模型）**。

`models/O5Vector/src/exact_l.jl` 的 `assemble_columns` 对每个非零矩阵元 `push!` 到逐列三元组数组，加上 `_private_parallel_fill!` 的 per-worker Dict 与事后 `merge!`，整个装配分配 ≈ 270 GB。`--gcthreads=1` 时：

1. 分配速率达数 GB/s → GC 频繁触发；
2. 每次 STW 需会合全部 T 个线程并扫描 T 个线程栈，单次停顿成本随 T 增长（GC 墙钟 13.9→97.7 s）；
3. STW 期间其余 T-1 个线程在 safepoint **自旋**（计 user CPU），把每秒 GC 墙钟放大成 ~T core-s 的 CPU 燃烧——这就是 24051 core-s 的来源。

samples.csv 中 o5/new_256 装配期可见 150-212 核持续高占用（自旋）与 5-7 核的低谷段（长 STW/串行 merge），与模型一致。

### 2.3 128 核与 256 核：同一主导机制，256 叠加次要 NUMA 成分

- **128 核全在 socket0（cpu 0-127）**，页几乎全在 node0（dqcp 128t：N0=626882 / N1=39），却已从 3.25 s 退化到 23.5 s。**128 核回退与 NUMA 无关**，证明主因（§2.1/§2.2）不需要跨 socket 即可触发。
- 256 核额外叠加：(a) 26% 页在 node1 → socket1 线程一半访问为远端；(b) 任务数与竞争参与者再翻倍。但 numa 交错实验无效，说明 (a) 是次要的。结论：**两档回退是同一机制的连续放大，不存在"128 是 NUMA 前问题、256 是 NUMA 问题"的分界**。
- 已排除：BLAS 线程交互（blas_threads=1 恒定）、GC 线程数（gc8 无效）、NUMA 页策略、内核态开销（sys<4%）、并行正确性（能量完全一致）。

### 2.4 残余不确定项（证据弱，待实验）

- DQCP 128t 的 ~80 核"忙"中，自旋（PARTR 偷取循环/safepoint）与内存停顿（gather/scatter 标量流 + 每 tile 重读整个输入矩阵导致的带宽/一致性压力）各占多少，现有 1 Hz 采样无法分辨。`contract_tile!` 中每个 tile 对 `A.inputs[t.input]` 全量重读，tile 数 ∝ T，读流量 ∝ T，可能构成二级放大（证据：弱-中）。
- Julia 工作线程空转时的 spin/park 阈值在该负载下的具体行为未实测。

---

## 3. 治理方案（按预期收益排序）

| # | 方案 | 改哪里 | 预期解决 | 风险 |
|---|---|---|---|---|
| 1 | **任务数与核数解耦，加并发上限**：`action_bins(costs, count)` 的默认 count 改为 `min(Threads.nthreads(), 64)`；`RowSparseAction` 构造默认 `workers=min(Threads.nthreads(), 64)`；`assemble_parallel`/`assembly_inputs` 的 `workers=min(num_th, Threads.nthreads(), ...)` 同样 cap | `models/SO5DQCP/src/action.jl`（`action_bins`、`BlockAction`/`CompactAction` 构造）、`packages/FuzzySphereCore/src/operators.jl`（`RowSparseAction`）、`models/O5Vector/src/exact_l.jl`（`assemble_parallel` L823、`assembly_inputs` L671、`_private_parallel_fill!` L656） | DQCP ED 128t/256t 从 23.5/161.9 s 回到 ~3-5 s 量级；O5 ED 回到 ~0.2-0.5 s。直接消除 T^2.8 项 | 低：纯调度参数，bench 已有并行/串行数值一致性 probe（`action_probe_error`）。上限 64 需用 E1 扫描标定 |
| 2 | **O5 装配分配治理**：三元组数组预分配（`sizehint!` 按估计 nnz）、复用 per-block 缓冲、减少 `_private_parallel_fill!` 的 Dict 中间层（直接 per-worker 预分配数组 + 一次合并）；目标把 270 GB 分配降 1-2 个量级 | `models/O5Vector/src/exact_l.jl`：`assemble_columns`（L762 起）、`assemble_parallel`（L823 起）、`_private_parallel_fill!`（L656） | GC 墙钟 97.7 s → 个位数；STW 自旋放大同步消失（24051 → <1000 core-s）；装配 256t 回到接近 16t 的 ~55 s 甚至更低 | 中：触及最热内循环，需逐项数值回归；预分配估计错误会回退到 push! 增长，行为不变 |
| 3 | **生产配置核数上限（立即可做，零代码风险）**：DQCP ED cap 64、O5 装配 cap 16、O5 ED cap 32-64；在 measure.py/bench 层加核数扫描自动选优 | `cluster/single_job_scaling.sbatch`、`docs/design_auto_core_selection_20260915.md` 既定方案落地 | 立即避免生产作业踩进回退区 | 低 |
| 4 | **合并 DQCP matvec 的 5 个 fork-join 区域为 1 个**：每线程按 bin 顺序执行自己的 lift→gather→contract→scatter→restrict 切片，屏障数 5→1，并消除区域间唤醒车队 | `models/SO5DQCP/src/action.jl` `mul!(::CompactAction)` 与 `mul!(::BlockAction)` | 屏障/唤醒成本降 ~5 倍；与方案 1 叠加后高核段进一步改善 | 中-高：lift/restrict 经共享 `A.input`/`A.output` 的 full-range 写集需证明与 contraction tile 划分兼容；工作量大 |
| 5 | **256 核 NUMA 缓解（仅在做完 1-4 后仍有需求时）**：action workspace 按 socket 复制只读输入、first-touch 初始化由将消费该页的线程执行；或干脆双进程（每 socket 一个 rank）分治参数点 | `action.jl` workspace 构造 + 实验层 | 消除 26% 远端页访问 | 中：内存占用翻倍； Krylov 基共享使单解分治不可行，只适合多参数点 |
| 6 | 辅助：`--gcthreads` 提到 8-16（已实测仅 ~5%，作为方案 2 的补充）；线程钉扎（ThreadPinning.jl 或 `JULIA_EXCLUSIVE=1`）减少迁移噪声 | 启动脚本 | 边际改善 | 低 |

不建议的方向：继续调 NUMA 页策略（已证无效）、加 GC 线程作为主线（已证 ~5%）、BLAS 线程（已是 1）。

---

## 4. 补充实验设计（按信息量排序）

### E1：中间核数扫描，定位 cliff 形状（判别"阈值型调度"vs"渐变型内存"）

- 命令：复用现有 bench，线程数取 72/96/112/160/192（每点 3 次重复）：
  `sbatch --cpus-per-task=<T>` 后 `julia --threads=T --gcthreads=1 --project=<deploy> experiments/single_job_bench.jl run dqcp 9 <dataset.jls> <out> scan_T scalar mgs`
- 预期观测与判读：若 96/112 仍 ~3-4 s 而 128 突变 → 存在硬阈值（如任务数/队列竞争相变），方案 1 上限取 96；若从 96 起平滑恶化 → 内存成分占比高，需先做 E2。

### E2：perf 硬计数，分辨自旋 vs 内存停顿（DQCP 128t ED）

- 命令：`perf stat -d -p <julia_pid> sleep 30` 在 ED 阶段采样，看 IPC、 stalled-cycles-frontend/backend、cache-misses。
- 判读：IPC < 0.5 且 backend-stall 主导 → 内存/一致性停顿，优先做 E4 消融与方案 4；IPC ≥ 1 且指令流含大量 pause/偷取循环 → 自旋主导，方案 1 直接生效。（也可 `perf record -g` 看热点落在 jl 调度器还是 gather/contract。）

### E3：线程休眠阈值对照（确认自旋成分）

- 命令：同一 dqcp 128t 作业加环境变量 `JULIA_THREAD_SLEEP_THRESHOLD=0`（强制尽快睡眠）跑 3 次。
- 判读：CPU 效率从 0.37 降到 <0.1 且墙钟改善 → 自旋确认；墙钟不变/更差 → 唤醒延迟或内存主导。风险：该环境变量为内部旋钮，仅用于诊断。

### E4：DQCP 区域消融（不改 src，bench 已暴露旋钮）

- 命令组（均 128t）：
  a) `hamiltonian(...; tiles_per_worker=8)`（经 bench 传参或临时 experiment 脚本）→ tile 数降 8 倍，若显著恢复 → contract 任务粒度/输入重读是主放大器；
  b) `layout_parallel_dim=10^18` → gather/scatter 走串行，分离 layout 贡献；
  c) `parallel=false`（128 线程进程内跑串行 action）→ 确认 ED 其余阶段在 128 线程下无异常（基线对照，预期 ~58 s）。
- 判读：a 有效 → 方案 1 的 cap 要落在 tile 数而非仅线程数；b 有效 → 把 layout 并入方案 4 的合并区域。

### E5：O5 ED 任务数消融（零 src 改动）

- 命令：临时 experiment 脚本用 `RowSparseAction(A; workers=32)` 构造后走同一 lowest_states，128/256 线程进程各跑一次。
- 预期：ED 从 1.24/6.71 s 回到 ≤0.3 s → 直接验证方案 1 对 RowSparseAction 的收益上限。

### E6：O5 装配 GC 归因确认

- 命令：128t 装配加 GC 日志（`GC.enable_logging(true)` 或 `--trace-gc` 等价物）+ 记录每次停顿时长分布。
- 判读：停顿次数 × 平均时长 ≈ gc_seconds，且单次停顿 ~0.2-0.5 s → 确认"少量超长 STW + 自旋放大"，方案 2 优先级锁定。

---

## 5. 结论

1. 回退全部集中在 **matvec（两模型 ED）与 O5 装配** 两处并行热点；串行阶段、数值结果完全正常。
2. DQCP/O5 ED 的 128/256 核回退主因是**任务数跟随线程数无界增长 + 每 matvec 多达 5 个 fork-join 屏障**，调度/等待成本经验标度 ~T^2.8（证据中-强）。
3. O5 装配回退主因是 **270 GB 分配 churn 下的 STW GC 自旋放大**，`cpu ≈ T × gc_seconds` 定量吻合（证据强）。
4. 128 核（单 socket）即退化 ⇒ 主因与 NUMA 无关；256 核仅叠加次要跨 socket 成分；NUMA 交错与 gc8 对照均已证无效。
5. 最高收益治理：给 `action_bins`/`RowSparseAction`/`assemble_parallel` 加并发上限（~64），再做 O5 分配治理；生产侧立即用核数上限规避。
