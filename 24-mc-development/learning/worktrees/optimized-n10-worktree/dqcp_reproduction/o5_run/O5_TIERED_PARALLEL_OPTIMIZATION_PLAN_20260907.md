# O(5) vector model 分层核心与子模块并行优化方案

状态：独立方案复核通过；GO for S0 only，S1 需在 S0 验收后另行 release review
日期：2026-09-07
计划版本：`o5-tiered-parallel-v1`
实现分支：`codex/o5-n67-numerical-optimization`

本文件修订并取代
`O5_NUMERICAL_OPTIMIZATION_PLAN_20260906.md` 中第 6 节和第 11 节所列的核心数
选择；旧文件中的数值合同、失败记录和历史作业号继续有效。核心原则是：小矩阵
不再用单个 128/256-core worker 占满节点，而是在适合矩阵规模的 native pool 上
同时运行多个独立子模块。

## 1. 固定优先级与不可破坏条件

优先级保持不变：

1. 降低单 worker 和整个作业波次的峰值内存。
2. 提高有效 CPU 利用率并缩短 time-to-solution。
3. 用更多核心时，通过短生命周期、内存分波和复用构造降低聚合峰值内存。
4. 只有窄热点实测不能在 Julia/FuzzifiED 路径解决时才迁移语言。
5. 真正的单-sector 跨节点 MPI 最后考虑。

所有执行继续满足：Julia threads=1、BLAS threads=1，仅 FuzzifiED/native pool 使用
多核；`--cpus-per-task`、CPU affinity、`OMP_NUM_THREADS`、`--num-th` 四者一致；
每个 writer 使用独立 immutable run/cache root；所有合并与发布均 fail closed。
集群运行时固定使用：

```bash
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
julia --startup-file=no --threads=1 script.jl
```

FuzzifiED 1.3 的 `dim x (nev+1)` 安全缓冲、`GC.@preserve` 和
`nev+2 <= ncv <= dim` 不得作为性能优化删除。

## 2. 修订后的核心测试矩阵

| N 范围 | 必测 native pool | ED 路径 | 说明 |
|---|---|---|---|
| `N <= 7` | `16, 24, 32` | 是 | 小 N 完整调优层；不再测试 48/128/256 单任务扩展 |
| `N = 8,9` | `24, 32, 48, 64, 128` | 是 | 先 24/32/48，再受门控地释放 64/128 |
| `N = 10` | `48, 64, 128, 256` | 是 | 从已知 48-core 基线出发，128/256 只用于足够大的 sector |
| `N >= 11` | `48, 64, 128, 256`（DMRG/MPI×threads） | 当前 ED 否 | 六 flavour 需要 `6N` bits；当前 Int64 ED 在 `N>=11` 不合法 |

“必测”不等于每个配置都进入生产。所有核心数至少得到一次隔离诊断；只有通过
速度、CPU-hours、内存和数值门的配置才进入重复样本与生产波次。这样既覆盖用户
指定矩阵，又不把明显反向扩展的高核配置重复运行。

## 3. 两级并行结构

### 3.1 Level 1：单 sector 的 native pool

每个 sector worker 只有一个 Julia 进程：

```text
Julia=1, BLAS=1
  -> workspace/basis（大部分串行或低并行）
  -> OpMat 构造
  -> native eigensolve（16/24/32... cores）
  -> degeneracy repair + H/L2/C2 labels
  -> 独立 cache + receipt
```

Level 2A 按 sector 独立选择核心数，不强迫七个 sector 使用同一个值。若 32 核只
增加空闲线程，则该 sector 回退 24 或 16 核，把释放出的核心交给另一个 worker。
Level 2B 的两个 `Ry` solve 共用一个 Slurm worker，因此按整个 charge block 的联合
makespan、CPU-hours 和 peak 选择一个固定 pool，不能混用两个 sector 各自的最优值。

### 3.2 Level 2A：七 sector 吞吐模式

`00p, 00m, 10p, 10m, 20p, 20m, 11m` 可作为七个独立 worker 并发。
该模式优先缩短 cold-cache makespan，也是当前代码最容易实现的第一版。双路
256 物理核心节点上的 CPU packing 上限为：

| pool | 同时 worker 上限 | 七 sector 单 N 占用 | N6+N7 的推荐分波 |
|---:|---:|---:|---|
| 16 | 16 | 112 cores | 14 workers 同时运行，224 cores |
| 24 | 10 | 168 cores | 10 + 4 workers 两波 |
| 32 | 8 | 224 cores | 7 + 7 或 8 + 6 workers 两波 |

实现时申请一个父 node-pack，再同时启动多个 `srun --exclusive` step；或提交
允许 Slurm backfill 的非独占 job-array element。禁止让一个只申请 16/24/32 核的
子任务单独 `--exclusive` 独占整机，也不得再用依赖链逐个 sector 串行提交。
基准波次使用固定 CPU 集和实际 `lscpu --extended` 拓扑，避免不同 worker 共享
物理核心。

### 3.3 Level 2B：charge-block 内存模式

同一最高权重的两个 `Ry` sector 共享一个短生命周期 worker：

- `00`: `00p -> 00m`；
- `10`: `10p -> 10m`；
- `20`: `20p -> 20m`；
- `11`: `11m`。

源码中的 `build_workspace` 已经证明同一 `(q1,q2,parity)` 的一个 `Confs` 可用于
两个 `Ry` basis，但当前 `compute_sector_stage` 每个 tag 都重新调用
`build_workspace`，尚未实现这种复用；而当前 `build_workspace` 会让两个 basis
同时驻留，不能预设它一定降低峰值。专用 charge-block stage 的目标生命周期是：

```text
Confs once
  -> construct/solve/write/drop Ry+
  -> construct/solve/write/drop Ry-
  -> publish two receipts and exit
```

只有新 stage 通过正确性与实测 peak 门后，才能声称把每个 N 从七次 workspace
构造降到四次，并将其作为内存优化。
在一台 256-core 节点上同时计算 N6 和 N7 时共有八个 charge-block worker：

| pool | 八 worker CPU | 适用性 |
|---:|---:|---|
| 16 | 128 | 内存最低、可并发更多参数点或重复样本 |
| 24 | 192 | 默认候选 |
| 32 | 256 | 恰好占满 256 个物理核心 |

Level 2B 目前是“更多核心同时减少内存”的候选假设；Level 2A 是最大 sector
吞吐上界。两者必须以相同输出、相同输入 SHA 和相同数值门直接比较，不能仅凭
理论构造次数选择。

### 3.4 derived 子模块并行

exact-seven cache 通过后按依赖图逐层拆分只读 bundle：

```text
A scale:       00p + 11m
  -> B generator fit: 00p + 00m + A
       -> C00 action/K2: 00p + 00m + A + B
       -> C10 action/K2: 10p + 10m + A + B
       -> C20 action/K2: 20p + 20m + A + B
            -> D01 OPE: C00 + C10
            -> D12 OPE: C10 + C20
                 -> E coordinator/validation
```

每个 C worker 只读取对应 pair，写系数、Gram、必要 operator contraction 和完整
provenance，不发布长期驻留的 full-state 副本。该拆分目前也是待验证设计；在确认
输出 schema 足以复现 direct validation 之前，不能假定 E 只处理小矩阵。每个 bundle
有独立 peak 预算并受第 5 节的 memory token 控制；任何上游失败时不运行下游合并。

## 4. 提高核心利用率的具体措施

2026-09-07 的源码审计和 live thread sampling 已把主要 eigensolve 热点定位到
FuzzifiED Fortran `vec_prod_re`：按列数静态切分、每线程 `dim_f` scratch、最后在
`critical` 内逐线程归并整向量。opt-in C++ ABI shim 的 N=8/24-core 干净对照把
matvec 有效忙核从 7.75 提高到 19.42，wall 从 6.611 ms 降到 4.367 ms；候选进程
HWM 增加约 9.17%，仍须通过大 N HWM 门。完整证据、SHA 和未关闭数值门见
`O5_CPU_MEMORY_OPTIMIZATION_RESULTS_20260907.md`。

同一阶段测得 workspace 仅约 1.72 个有效核，下一步使用无 dimension-sized 新
scratch 的并行 `generate_bs_grel`，并以逐数组 SHA 验证原有轨道顺序。`atomic-split`
虽把 matvec scratch 从 `threads*dim` 降为 `O(dim)`，但 N=8 反向加速，暂不晋级。

此前 128/256-core 诊断中整段进程平均 busy cores 仅约 1.6--4.6，256 核还比
128 核慢 8.8%--17.1%。这说明“大 pool 单 worker”不是当前小 N 的有效并行层。
新方案同时处理测量误差和真实串行瓶颈：

1. 在 `workspace/basis`、`OpMat`、`eigensolve`、degeneracy repair、H residual、
   L2、C2、cache write、generator、K2/projector、OPE 前后写 phase event。
2. 资源采样器按 phase 计算进程树 CPU tick 增量、线程数、RSS、I/O 和 cgroup
   `cpu.stat`/`memory.current`/`memory.peak`，不再用整个 Julia 生命周期平均值代替
   eigensolve 利用率。
3. `--threads-per-core=1`，优先 `OMP_PLACES=cores`；在一个实际 NUMA 域内比较
   `OMP_PROC_BIND=close` 与 `spread`，再把胜者固定下来。跨 socket 只在 pool 超过
   单 socket 可用核心或内存必须跨域时发生。
4. 低并行 phase 不扩 pool，而是与其他 sector/charge-block 的 native phase 重叠。
5. NFS hash/merge 进入限流 lane，避免多个 CPU worker 同时因写盘进入假性低利用率。

定义：

```text
U_phase = phase_cpu_seconds / (phase_wall_seconds * worker_allocated_cores)
U_alloc = sum(worker_cpu_seconds) / sum(worker_wall_seconds * worker_allocated_cores)
packing_occupancy = time_average(allocated_cores_on_node / node_physical_cores)
U_owned_node = sum(worker_cpu_seconds) / (node_physical_cores * owned_node_makespan)
throughput = accepted_sector_caches / batch_makespan
```

`U_owned_node` 仅用于确实独占整节点且 ready work 足够的 node-pack；非独占作业没有
申请的空闲核心仍可被调度器使用，不算本项目浪费，也不用 256 核作它的分母。

保留门：

- 每个 case 首轮一次；晋级的两个配置再补到三次，交错运行顺序，wall-time CV
  目标不超过 5%；
- 增加核心后，中位 wall-time 至少改善 10%，或完整模块波次 throughput 至少改善
  10%；否则选择较小 pool；
- CPU-hours 不得恶化超过 15%；
- native phase 的 `U_phase` 目标至少 50%，端到端 `U_alloc` 目标至少 50%；只有
  `packing_occupancy >= 90%` 的整节点 node-pack 才要求 `U_owned_node >= 65%`；
  若达不到，继续减小单 worker pool、增加独立 worker 数，而不是继续加核；
- 所有性能结论同时报告 wall、CPU-hours、phase utilization、node utilization、
  RSS/cgroup peak 和 cache I/O。

## 5. 内存准入与并发 packing

每个 `N/sector/pool` 先做三个 cold pilot。三个样本不能估计 P95，初期按
`max-of-3 + headroom` 计算资源请求；累计至少 20 个同类样本后才报告 P95：

```text
pilot_request_i = max(1.20 * max_of_3_peak_i, max_of_3_peak_i + 2 GiB)
k_cpu = floor(node_physical_cores / cpus_per_worker)
k_run = largest k satisfying sum(pilot_request_i, i=1..k)
                              <= 0.75 * node_real_memory
```

首次飞行不循环依赖尚不存在的 pilot。若 source、Manifest、Julia/FuzzifiED、N、
sector 和态数 provenance 全部一致，使用同节点族历史 cgroup peak 的最大值
`historical_max`：

```text
bootstrap_request = round_up(max(1.50 * historical_max,
                                 historical_max + 4 GiB))
```

现有 Julia 1.11.7 EPYC N6/N7 `00m` 诊断的历史最大 cgroup peak 为约 1.2 GiB，
因此 S0 采用向上取整的 8 GiB/worker bootstrap request；六个并发 worker 合计
48 GiB，仍须在提交前验证不超过节点 `0.75*RealMemory`。若 provenance 不能复用，
先运行一个保守 request 的单 pilot，再按同一公式计算剩余 S0 case。取得三个同配置
样本后，必须切换到 `max-of-3 + headroom`，不得继续沿用 bootstrap 常数。

实际提交还必须满足所有 Slurm memory request 之和不超过节点 RealMemory。保留至少
25% 给 OS、page cache 和峰值误差；出现 swap、OOM、major-fault storm 或 memory
pressure 时立即降低并发，而不是提高 memory request 后继续挤压。异构 sector 使用
first-fit-decreasing 装箱，并显式验证 `sum(memory_request_i) <= 0.75*RealMemory`。

静态装箱之外增加 phase-aware weighted memory token。worker 进入
Confs/Basis/OpMat/eigensolver/L2/C2 等实测高峰前必须取得相应 token，父 node-pack
只有在全部活动 phase 的预测 resident peak 之和低于预算时才放行。初版保守地让
token 覆盖 workspace 到 cache publish；phase telemetry 证明对象已经释放后，才能
缩短 token 生命周期并用交错启动把一个 worker 的 CPU-heavy phase 与另一个 worker
的低内存 phase 重叠。验收同时读取 worker peak 和父 cgroup aggregate peak。

内存优化按下列顺序实施：

1. charge-block 短生命周期与 workspace 复用；
2. 及时释放 H、L2、C2，一次只保留一个大 observable；
3. `scalar_k_projection` 删除重复 `hcat`，改为有界 panel/可复用 scratch；
4. 后处理只交换系数、小矩阵和 provenance-bound bundle；
5. 只有仍不满足节点预算时才做 streaming importer 或分布式 backend。

放行目标：分别报告单 worker peak 与节点 aggregate peak。charge-block/sidecar 路径
相对未拆分整点路径的单 worker 实际 cgroup peak 目标至少下降 30%；requirement 3
只有在 aggregate peak 也不高于基线，或在同一 aggregate peak 下安全并发数至少
增加 1 时才通过。projection panel PoC 峰值目标至少下降 25%。任何较大 pool 导致
per-worker peak 上升超过 10% 时，除非 wall 和 aggregate peak 同时达标，否则拒绝
该 pool。

## 6. N<=7 的执行顺序

### S0：phase telemetry 预检

在 `example-node-384-3` 上并发运行 N6/N7 的 `00m x {16,24,32}` 六个独立 cold
case；每个 case 独立 root。六个 case 总申请 144 cores，父作业只申请实际需要的
144 cores，不为预检独占整机。预检必须确认 Julia 1.11.7、FuzzifiED 1.3.0、CPU
mask、线程合同、phase event、资源采样和 cache self-hash。混合 pool 的 S0 只用于
telemetry smoke，不作为扩展性能证据。还必须诊断并关闭当前 subspace failure：先按
能量容差形成完整简并簇，确认两次运行都没有在 `nev` 边界截断；若截断则增加
`nev/ncv`，完整后再比较 projector/principal angles、residual 和 L2/C2。只有证据
确认实现错误时才修改 comparator。

### S1：七 sector screening

首轮提交 `N={6,7} x sector=7 x pool={16,24,32}` 共 42 个一次样本。正式性能
比较只在同构 pool 波次内进行，并交错三个 pool 的执行顺序。ready task 不足以填满
整节点时使用非独占 job-array 或只申请实际 CPU，不保留空闲整机。每个 sector 按
“wall、CPU-hours、U_phase、peak”选择两个候选。

### S2：重复与数值门

每个 `N/sector` 的两个候选各补两次，最多新增 56 个 case；S1+S2 screening
总数最多 98，不是把全部三个 pool 都机械重复三次。对三样本计算中位数和 MAD/CV。
比较能量、residual、完整简并簇 projector/principal angles、L2/C2 标签和输入/模型
identity。每个 cache 的 self-checksum 必须有效，但简并空间允许基旋转，不要求
不同核心数的 cache 字节 SHA 相同。当前 subspace failure 未关闭前，性能数据只标记
diagnostic，不能进入 production cache。

### S3：两种并发拓扑对照

分别运行七 sector 吞吐模式和四 charge-block 内存模式，各三次；比较完成 N6+N7
全部 accepted cache 的 makespan、U_alloc/U_owned_node、packing occupancy、
CPU-hours 和节点 cgroup peak。优先选
满足数值门且 peak 更低的方案；若 peak 相近，则选 throughput 更高者。

### S4：derived sidecar

用只读 accepted cache 并发运行六个 derived bundle，验证输出与串行整点路径等价。
随后实现 `scalar_k_projection` panel 化并重复 peak/正确性比较。

## 7. 向 N8、N9、N10 推广

| 阶段 | 首轮 | 高核诊断 | 完整推广条件 |
|---|---|---|---|
| N8 | 24/32/48 并发 screening | 64/128 各至少一次 | N<=7 数值、利用率、内存门全通过 |
| N9 | 24/32/48 并发 screening | 64/128 各至少一次 | N8 同构 sector 通过，且实测 peak 可装箱 |
| N10 | 48/64 并发 screening | 128/256 各至少一次 | 最大 sector 的 c64/c128 有正扩展，256 仅在证据支持时补重复 |

N8/9 在 256-core 节点上的理论 CPU worker 上限依次为：24 核 10 个、32 核 8 个、
48 核 5 个、64 核 4 个、128 核 2 个；实际值必须再受第 5 节 weighted `k_run`
和 aggregate memory packing 限制。N10 同理：
48 核 5 个、64 核 4 个、128 核 2 个、256 核 1 个。高核诊断如果反向扩展，仍
保留一次结果满足测试覆盖，但不做三重复、不进入生产。

推广采用 sector-by-sector 决策，而不是从 N6 得到一个全局核心数后机械复制。
每一级都保存 dimension、`nev/ncv`、phase profile 和内存 peak：样本少于 20 时
使用 max-of-3，达到 20 后才报告 P95。用这些数据拟合成本与内存增长；预测误差
超过 20% 时停止下一 N，重新校准 packing。

`N>=11` 不推广当前 Int64 ED。应转入 DMRG/新表示层，并仍测试用户指定的
48/64/128/256 核或等价 MPI×threads 配置。先在 `N<=10` 的重叠区间做 ED--DMRG
交叉验证，再验证守恒量、有限尺寸能谱和 O(5) multiplet，并定义 bond-dimension、
截断误差和内存/通信基线。

## 8. 语言迁移与 MPI 触发器

Julia 保留模型、sector、cache 和验收层；Python 保留编排、telemetry 和报告。
仅当 phase telemetry 表明某个串行热点占 wall 或 peak 至少 20%，才将该窄热点
迁移到 C++/Rust/OpenMP。PoC 必须端到端加速至少 1.5 倍或 peak 下降至少 25%，
并计入跨语言复制成本；否则撤回。

跨节点并发不同 sector 属于 workflow parallelism，可以在上述阶段直接使用。
真正单-sector MPI 只有在以下任一条件出现后启动：单 sector peak 超过节点内存的
80%，或所有可并发模块均已占满而最大 sector 仍主导 makespan。MPI 原型必须先在
小 N 验证分布式 matvec、全局 dot/norm、Hermitian 存储、完整简并子空间和 rank 0
不持有全量矩阵；最后才用于 N9/N10。

## 9. 提交前 go/no-go 清单

- [ ] phase telemetry 能区分 setup、OpMat、eigensolve、labels、cache 和 derived。
- [ ] 所有 worker 的 CPU mask 不重叠，且无 SMT/Julia/BLAS oversubscription。
- [ ] 每个 writer 的 run/cache root 唯一且源、Manifest、数据 SHA 完整。
- [ ] S0 bootstrap 使用 provenance-matched 历史 peak 或保守单 pilot，并验证六个
      request 的总和不超过 `0.75*RealMemory`。
- [ ] 后续 `k_run` 同时通过 CPU 与 max-of-3 memory packing，节点余量不少于
      25%；样本达到 20 后才切换 P95。
- [ ] weighted memory token 可阻止多个 worker 同时进入超预算高峰 phase。
- [ ] 六个 S0 case 作为一个并发事务提交，不退化为逐个测试。
- [ ] 完整简并簇 subspace failure 已按 cutoff/comparator 两条路径诊断并关闭。
- [ ] 失败只隔离当前 case，merge 仅依赖全部 required sector 的 `afterok`。
- [ ] 下游任务使用经 `sbatch --test-only` 验证的 `--kill-on-invalid-dep=yes`；若集群
      Slurm 不支持该选项，controller 在任一上游终态失败后精确 `scancel` 本波次
      尚未运行的下游，禁止遗留永久 `DependencyNeverSatisfied` 任务。
- [ ] N<=7 release review 为 go 后，才释放 N8/9；N8/9 为 go 后，才释放 N10。
- [ ] N>=11 明确走 DMRG/backend handoff，不调用当前 Int64 ED。
