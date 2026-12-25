# O(5) fuzzy-sphere CPU/内存优化完整开发日志

- 日期：2026-09-07（Asia/Shanghai）
- 文档性质：后续开发用、可复现、证据索引型检查点
- 实现分支：`codex/o5-n67-numerical-optimization`
- 实现基线检查点：`d266b1d76717c36322edbfb70600a8bc51898e32`
- 集群入口：`ResearchCluster`
- 当前生产策略：所有优化均为 opt-in，不原地替换 FuzzifiED JLL，不触碰已有正式 N=10 作业

`d266b1d` 共修改/新增 32 个文件、增加 2777 行、删除 19 行。本文编写前没有已跟踪文件
脏改动；工作树中的 `.fuzzified-fortran-inspect/`、`O5_VECTOR_MODEL_COMPUTATION_NOTES.md`
和 `__pycache__/` 为未跟踪内容，没有纳入该代码检查点，也没有在本轮改写或删除。

## 0. 阅读约定与当前结论

本文把信息分成四类：

- **已实现**：代码已经在上述 Git 检查点中；
- **已验证**：存在集群 stdout、`/usr/bin/time`、SHA 或子空间报告作为证据；
- **诊断保留**：实现正确，但性能或内存不够好，不能成为默认路径；
- **待开发**：只有设计或触发条件，不得写成已实现。

截至本文快照，能够稳定保留的结论是：

1. 原始低 CPU 不是“换了 Julia 内核”、EPYC 故障、swap 或 NFS I/O 所致；主要由
   FuzzifiED 1.3.0 的 `vec_prod_re` 静态列分工、每线程整向量 scratch、串行
   `critical` 归并，以及 `Confs` 不规则递归的静态调度共同造成。
2. `balanced-private` 已把 N=10/48 核 matvec 利用率从 38.3% 提高到 80.2%，
   同矩阵加速 1.798x；相邻首次调用 HWM 只增加约 0.34%。
3. 动态小块 Confs 候选在 N=10/48 核把 configuration phase 从 1656.847 s 降到
   41.069 s，加速 40.34x，利用率从 4.19% 提高到 94.24%；独立进程 HWM 只增加
   26,560 KiB，即 **0.1498%**，全部 exact hashes 与索引不变量通过。
4. N<=7 的正确性结论是“128-state oversolve 保护下的完整 96-state 安全前缀通过”，
   不是“高能尾部全部 128 states 均稳定”。这是后续比较器必须保留的语义。
5. 小 N 不应给单个任务堆 128/256 核；正确做法是单 worker 使用 16/24/32 核，同时
   运行多个相互独立的 sector/module。大 N 也必须先逐档证明正扩展，再增加核心。
6. `atomic-split` 和 `balanced-flat` 都保留为诊断路径：前者显著省 scratch 但变慢，
   后者正确但没有稳定优于 `balanced-private`。
7. 真正跨节点的单-sector MPI 尚未实现，仍是最后优先级。

## 1. 用户约束、优先级与核心矩阵

优化优先级固定如下，后续开发不得颠倒：

1. 减少单 worker 峰值内存；
2. 让更多 CPU 核心做有效工作并缩短 time-to-solution；
3. 在更多核心/更多并行 worker 下控制整个节点的聚合峰值；
4. 如果 Julia 路径无法满足目标，可把实测窄热点迁移到其他语言；
5. 真正跨节点 MPI 最后考虑；
6. 对指定 N，优先并行其独立 sector、charge block 或 derived module，而不是串行执行。

用户修订后的单任务 native pool 测试矩阵：

| N 范围 | 必测核心数 | 使用原则 |
|---|---|---|
| `N <= 7` | `16, 24, 32` | setup/小矩阵主导；用多任务并发填节点 |
| `N = 8,9` | `24, 32, 48, 64, 128` | 24/32/48 先测；64/128 受门控 |
| `N >= 10` | `48, 64, 128, 256` | 每一档通过 wall、CPU-hours、内存门后才放下一档 |

当前 ED 用一个 Int64 configuration 编码六种 flavour，共需 `6N` bits；因此
`N>=11` 不能直接沿用现有表示。该范围需要新的表示、DMRG 或分布式 backend，并在
`N<=10` 重叠区做物理交叉验证。

## 2. 固定运行合同与不可删除的数值保护

### 2.1 Julia、BLAS 和 OpenMP 的职责边界

每个 sector worker 只有一个 Julia 进程：

```text
Julia threads = 1
BLAS threads  = 1
OpenMP/native = --cpus-per-task = --num-th
```

理由：当前真正可扩展的并行区在 FuzzifiED/native 层。若同时打开 Julia、BLAS 和
OpenMP 多线程，会形成嵌套 oversubscription，使 CPU 利用率数字失真并增加内存。

集群运行时固定为：

```bash
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
julia --compiled-modules=no --startup-file=no --threads=1 script.jl
```

OpenMP 固定环境：

```bash
export OMP_NUM_THREADS="$threads"
export OMP_DYNAMIC=FALSE
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_WAIT_POLICY=PASSIVE
```

Slurm step 使用 `--threads-per-core=1 --cpu-bind=cores`；N=10 scaling 还使用
`--mem-bind=local`。Slurm 在启用 SMT 的节点上可能报告两倍 logical CPU；例如 job 1052
是三任务 × 48 physical cores，但 controller 显示 288 logical CPUs。报告利用率时的
分母必须用请求的 physical cores，不可误用 logical CPU 数。

### 2.2 不可作为“优化”删除的保护

- FuzzifiED 的 `dim x (nev+1)` eigensolver 安全缓冲；
- Julia `GC.@preserve`；
- `nev + 2 <= ncv <= dim`；
- Hamiltonian、L2、C2 residual 门；
- 完整简并簇的 projector/principal-angle 比较；
- cache/source/model provenance SHA；
- writer 独立 run/cache root 和 fail-closed publish。

任何方案若依靠删除这些保护获得速度或节省内存，视为无效优化。

## 3. 原实现为何 CPU 很低、内存又高

### 3.1 `vec_prod_re` 的三个耦合问题

部署版本为 FuzzifiED 1.3.0，对应
`FuzzifiED_Fortran@19f21799fd34a2685ab766dd7af40babf1889f36`。原生实数 CSC
matvec 的行为是：

1. 每个 OpenMP worker 分配一个长度为 `dim_f` 的完整输出向量；
2. 按列编号静态均分，而不是按每列 nnz 工作量均分；
3. 每个 worker 完成后进入同一个 OpenMP `critical`，串行归并整条输出向量。

因此总 scratch 约为：

```text
M_vecprod_scratch = 8 bytes * threads * dim_f
```

N=10 已观测最大 `dim≈47,451,204`。单条 Float64 向量约 0.354 GiB，48/64/128/256
threads 对应约 16.97/22.6/45.3/90.5 GiB scratch。增加核心会线性增加 scratch，
但静态列分配和串行归并又让新增核心在尾部等待，因此同时违反“低内存”和“高利用率”。

现场线程采样表现为：先有 29--47 个忙线程的短 burst，随后降到 16--25 个，最后数秒
只剩一个线程工作，其余在 `futex_do_wait`。这与负载尾巴和 `critical` 归并机制一致。

### 3.2 整节点 `%CPU` 低的另一个原因

早期 48-core 任务曾用 `--exclusive` 独占 256 physical/512 logical CPU 整节点。
即使申请的 48 个物理核全部忙，按 512 logical CPU 展示的节点利用率也只有 9.375%。
这是调度/packing 浪费，不是 matvec 内核本身的利用率。

因此必须同时报告：

```text
U_phase = phase_cpu_seconds / (phase_wall_seconds * worker_physical_cores)
U_alloc = sum(worker_cpu_seconds) / sum(worker_wall_seconds * worker_physical_cores)
U_owned_node = sum(worker_cpu_seconds) /
               (node_physical_cores * node_pack_makespan)
```

单 phase 的 `U_phase` 与整个节点的 `U_owned_node` 是不同指标，不能互相替代。

### 3.3 workspace 的真正热点后来被定位为 `Confs`

第一次看到 workspace 只有约 1.72 个有效核时，先尝试了 Basis 并行；但 N=8 总
workspace 只快约 1.9%。于是新增分阶段 profiler，将 workspace 分成：

- quantum numbers；
- terms；
- configurations；
- 两个 `Ry` Basis。

N=9 job 1033 的结果：

| sector | configurations wall | configurations 有效核 | 两个 Basis wall 合计 |
|---|---:|---:|---:|
| 00m | 121.414 s | 1.728 | 0.221 s |
| 10p | 142.825 s | 1.708 | 0.188 s |

quantum numbers 约 0.007 s，terms 约 0.60--0.66 s。由此确认 workspace 的低利用率
几乎全来自 `Confs`，不再继续猜测性修改 Basis。

## 4. 代码结构与入口索引

| 文件 | 关键入口 | 用途 |
|---|---|---|
| `native/fuzzified_vecprod_balanced.cpp` | `__diag_re_MOD_vec_prod_re` | balanced/private、flat、atomic matvec |
| 同上 | `__bs_MOD_generate_bs_grel` | 并行 orbit membership 填充并恢复顺序 |
| 同上 | `__bs_MOD_generate_bs_cfgr` | 按需 orbit 变换、确定性 basis ID |
| 同上 | `__cfs_MOD_count_cfs` | dynamic prefix count 与确定性 `lid` prefix |
| 同上 | `__cfs_MOD_generate_cfs` | dynamic generation 与 canonical `rid` 重建 |
| `native/build_fuzzified_vecprod_shim.sh` | build + ABI + synthetic gate | 构建后验证导出符号、依赖和 flat 合成用例 |
| `run_fitzpatrick_with_lib.jl` | `FITZPATRICK_SHIM` | opt-in 切换 `FuzzifiED.Libpath` |
| `benchmark_fuzzified_vecprod.jl` | `--kernel`, `--reference-repeats` | 同矩阵 AB/BA benchmark、直接 L2/对称门 |
| `profile_fuzzified_workspace.jl` | `phase(callable,name,threads)` | workspace 子阶段 wall/CPU/RSS/HWM |
| `validate_fuzzified_basis_shim.jl` | array SHA | `cfgr/cffac/grel/grsz` bitwise 对照 |
| `validate_fuzzified_confs_shim.jl` | hashes + lookup invariant | `lid/rid/conf/Basis` exact 对照 |
| `compare_fitzpatrick_n67_cache_subspaces.jl` | safe-prefix comparator | 能谱、完整简并簇、principal sine、residual |
| `o5_fitzpatrick_generator.jl` | phase telemetry + residual gate | 完整物理 solve、cache 写入与 fail-closed 验证 |
| `native/run_vecopt_urgent_pack.sh` | 多个 exclusive/exact steps | 单 allocation 内并行多个独立子模块 |
| `native/run_fuzzified_confs_triplet.sh` | baseline/candidate/compare | Confs 三路同机门与可选 `time -v` |

当前本地关键文件 SHA256：

| 文件 | SHA256 |
|---|---|
| `native/fuzzified_vecprod_balanced.cpp` | `61e798ab1fe09a9e30a3a66f2a1689200dff6396479bcffcb25c66eaaf4fffab` |
| `benchmark_fuzzified_vecprod.jl` | `18635e3950a64181e13ab8ba23cbf5eee553c22b7a84c3c4d0350b3e433231d9` |
| `profile_fuzzified_workspace.jl` | `fd21e5c151aac83b86bc04f6f0b6ac26a99f4e64323552ccc0e101c4cb6deeed` |
| `validate_fuzzified_basis_shim.jl` | `abaadb85d89323ccd9f36b8d9928a2f7c5a14ad47bec058db1bb3382d32f7ca6` |
| `validate_fuzzified_confs_shim.jl` | `2c7868e9a4978b61282c0eb5926eddaffc5568effadbaa329f6b269828c94452` |
| `run_fitzpatrick_with_lib.jl` | `1c19ff0a910daa5988f96c84eab27bc6ba8a190e009854df719a1adb60e63249` |

注意：本地 HEAD 的 C++ 文件已经包含 `balanced-flat`；N=10 Confs 的放行证据绑定到更早
的 immutable `fitz_vecopt_cfs-20260907d`，不能因为路径相似而自动把证据转移到任何新库。

## 5. 已实现优化的算法细节

### 5.1 `balanced-private`：当前默认候选 matvec

目标：不增加渐近 scratch 的前提下，消除按列数静态分配和串行完整向量归并。

步骤：

1. 由 `colptr` 得到累计 nnz；对第 `t` 个 worker 计算目标边界
   `floor(nel*t/T)` 和 `floor(nel*(t+1)/T)`；
2. 用 `lower_bound(colptr, target)` 找到连续完整列区间；
3. 每个 worker 仍写自己的 `dim_f` 私有向量，避免 forward/reverse scatter 竞态；
4. 所有 worker barrier 后，把输出 row range 均分给所有线程；
5. 每个输出线程按固定 `source=0..T-1` 顺序读取私有向量并归并自己的 row range。

内存模型：

```text
scratch = T * dim_f * sizeof(Float64)
```

这与原实现同阶，但删除了归并 `critical`；不会新增 `O(nel)` 或 `O(dim^2)` 数组。

确定性：候选自身的 source 顺序固定，因此相同输入和线程数重复运行可复现；它与原实现的
浮点求和顺序不同，所以正确门是机器精度级 relative L2/Hermitian defect 和完整物理
子空间门，而不是要求 matvec 输出逐 bit 等于原实现。

### 5.2 `atomic-split`：最低 scratch 研究路径

步骤：

1. forward scatter 直接原子累加到共享 `st_f[row]`；
2. 对 `sym_q != 0` 的 reverse contribution，由拥有该 column 的 worker 累加到长度
   `dim_d` 的 `backward[col]`；
3. barrier 后按输出 row 区间把 `backward` 加回 `st_f`。

额外内存从 `O(T*dim_f)` 降为 `O(dim_f+dim_d)`；在 N=10/48 的粗略估算中，matvec
scratch 可从约 16.97 GiB 降到约一条向量量级。但 forward atomic 加法代价高，而且
浮点原子交错顺序不具 bitwise deterministic 性。

N=8/24 核实测 9.805 ms，慢于 baseline 6.611 ms；因此不进入默认路径。只有当
`T*dim` scratch 成为硬容量瓶颈时，才允许重新比较它与 row-owner/transpose 方案。

### 5.3 Basis `generate_bs_grel`

原串行语义要求每个 orbit 内 configuration ID 升序。并行实现：

1. 静态并行扫描全部 configurations；
2. 由 `cfgr[index]` 找到 group；
3. 对调用方已有 `grsz[group]` 做 atomic capture，获得写入 slot；
4. 写入调用方已有 `grel`；
5. 每个 orbit 至多 `szz` 个元素，最后并行逐 orbit 排序，恢复原串行升序。

没有新的 dimension-sized scratch；排序步骤是保证 bitwise SHA 一致的关键，不能删除。

### 5.4 Basis `generate_bs_cfgr`

原实现构造 `ncf*nqnz` 的 Int64 transformation 矩阵和同规模 ComplexF64 phase
矩阵。当前实现按需计算 orbit，采用三阶段：

1. 每个 configuration 并行构建小 orbit，找到最小 configuration；只有最小者能成为
   representative，并用 orbit weight 判断是否接受；
2. 每个线程统计自己连续输入块中的 representatives；对长度仅 `T+1` 的计数向量做
   确定性 prefix，使全局 basis ID 保持升序；
3. 只对接受的 representative 重新构建 orbit，各 orbit 写互不相交的 `cfgr/cffac`。

新增的大对象仅是长度 `dim` 的 Int64 representatives；每线程只保留 `O(szz)` ids 和
factors。当前 `szz=2`，删除的两个 `ncf*nqnz` transformation/phase 矩阵远大于新增表，
因此这个优化主要贡献是峰值辅助内存下降，而不是 workspace wall 大幅下降。

### 5.5 Confs `count_cfs`：dynamic prefix + exact integer prefix

Confs 的递归树对不同高位 configuration prefix 的工作量高度不均。原静态连续分块让
少数线程承担深递归，其他线程提前空闲。当前实现：

1. 设 `high_bits=no-nor`，遍历 `0 .. 2^high_bits-1`；
2. 使用 `schedule(dynamic,256)` 把小批 prefix 动态发给线程；
3. 每线程只复制一个长度 `nqnu` 的量子数工作向量；
4. 对每个 prefix 保留原递归、模约束和 `modul==1 && qnu<0` 剪枝语义；
5. 将局部 count 写到 `lid[prefix+1]`；
6. 按连续块做线程内整数 prefix，再对 `T` 个 totals 做小型 prefix，最后并行加 offset。

整数加法精确，因此 `lid` 与串行 canonical 结果逐字节一致。新增内存是
`O(T*nqnu + T)`，没有 `O(ncf)` 新 scratch。

为什么 chunk 选 256：早期 guided/static 试验暴露仍有明显尾部；256 是当前在 N=8/9
达到高利用率的经验点。它还不是全局最优常数，后续只允许在独立 benchmark 中调参，
并要求 exact hashes 不变。

### 5.6 Confs `generate_cfs`：固定写区间 + canonical `rid`

步骤：

1. 同样用 `schedule(dynamic,256)` 发放 prefix；
2. 每个 prefix 的 `conf` 写区间由已完成的
   `[lid[prefix], lid[prefix+1])` 唯一确定；
3. 动态调度只改变谁计算该区间，不改变数组位置；
4. 运行时检查最终 count 必须等于 `lid[prefix+1]`，不相等立即 abort；
5. 全部 `conf` 完成后先清零 `rid`；
6. 按 canonical `conf` 顺序串行首次命中重建 `rid`。

原并行 generator 的 `rid` 写入依赖“哪个线程先命中”，存在 schedule-dependent race。
重建步骤牺牲很小的串行扫描，换取稳定的 canonical lookup。验证器还逐 configuration
检查：

```text
lid[left] + rid[right] == canonical_index
```

### 5.7 64-bit configuration 边界 guard

两个 CFS ABI entry 均拒绝：`no<0`、`no>63`、`nor<0`、`nor>no`、`nor>=63` 或
`high_bits>=63`。这是为了避免 `1ULL << bits` 和 configuration 编码越界。后续若支持
N>=11，必须替换表示层，不能删除 guard 强行运行。

### 5.8 `balanced-flat`：精确 nnz 列内切分实验

`balanced-private` 的 nnz 目标边界最终会移动到完整列边界；若存在极长列仍可能留下
尾巴。`balanced-flat` 允许切点位于列内部：

1. 精确划分扁平 CSC entry 区间
   `[floor(nel*t/T), floor(nel*(t+1)/T))`；
2. 用 `upper_bound(colptr,e+1)-1` 定位包含起点的列；
3. 用 `max/min` 限制每个 column fragment；
4. fragment 仍写 thread-private output，最后使用与 balanced 相同的固定顺序归并。

它不增加额外 scratch。合成门覆盖空列、长列跨线程、`sym_q=0/1`、threads>nnz 和
重复 bitwise 可复现。N=6/7 的 16/24/32 核均数值通过，但 N=7 相对 balanced 的性能
仅为 `+3.7%/-0.5%/-2.1%`，没有稳定收益，因此拒绝晋级，也没有消耗 N=10 大矩阵门。

### 5.9 多子模块 node-pack

`run_vecopt_urgent_pack.sh` 在一个父 allocation 内使用多个
`srun --exclusive --exact` step，并为每个 step 分配不重叠的 physical-core mask 与
独立 result/cache root。已有验证 pack 包含：

- N=8 三种 matvec：`3 x 24` cores；
- N=8 Basis exact validation：`1 x 24` cores；
- N=6/7 三种 kernel 完整 `00m` solve：`6 x 16` cores。

“组内并发”已经实现；不同组是否同时重叠仍由 Slurm 剩余 CPU/内存决定，不能写成十个
进程从头到尾必然同时运行。这个结构的目标是用其他独立任务覆盖某 worker 的串行/低并行
阶段，从而提高节点吞吐，而不是伪造单内核利用率。

## 6. 测量、验证与放行门

### 6.1 phase telemetry

生成器输出以下 phase 的 wall、process CPU、effective cores、申请核利用率、RSS、HWM：

- workspace；
- operator；
- eigensolve；
- degeneracy repair；
- labels/residual；
- cache write。

workspace profiler 进一步拆成 quantum numbers、terms、configurations、各 Basis。
`clock_gettime(CLOCK_PROCESS_CPUTIME_ID)` 用于 process CPU；它比从整个 Julia 生命周期
平均 `%CPU` 更能定位 native hotspot。

### 6.2 direct matvec 门

同一矩阵、同一输入向量比较 baseline/candidate：

- relative L2；
- Hermitian symmetry defect；
- AB/BA 交错运行，减少热缓存和执行顺序偏差；
- 独立进程测 HWM，避免先运行另一个 kernel 污染峰值；
- 晋级配置补重复，中位数作为性能结论。

### 6.3 Basis/Confs exact 门

Basis 比较 `cfgr/cffac/grel/grsz`。Confs 比较：

- `ncf`、`dim`；
- `lid/rid/conf` SHA；
- `cfgr/grel/grsz` SHA；
- 仅对 active entries 的 `cffac` SHA；
- `lid` 起点/终点/单调性；
- 每个 configuration 的 canonical lookup invariant。

未使用的 `cffac` 元素可能未初始化，所以只能哈希 active entries；全数组哈希会产生伪失败。

### 6.4 完整物理门与简并簇处理

完整 solve 检查 H、L2、C2 residual、有限性、归一化与 cache provenance。跨 kernel
比较不能逐列比较简并本征向量，而要：

1. 以能量容差形成联合完整简并 cluster；
2. 检查两侧 cluster dimension；
3. 比较能谱、量子数标签、projector/principal angles；
4. 排除 `nev` 截断的不完整尾部 cluster；
5. oversolve 128 states，只判定预先定义的完整 96-state 安全前缀。

最初 96-state 全范围失败，后来证明是 cutoff 切穿高能简并簇。修复不是放宽阈值，而是
oversolve 并只比较完整前缀。N=6/7 四个 `{balanced,atomic} x {N6,N7}` 128→96
报告均通过；全 128-state 高能尾仍不作为已放行范围。

### 6.5 性能和内存门

- 相邻核心档中位 wall 至少改善 10%，否则保留较小 pool；
- CPU-hours/core-seconds 不得恶化超过 15%；
- candidate HWM 相对 baseline 增量不得超过 10%；
- native hotspot `U_phase` 目标至少 50%；
- 整节点且 ready work 足够时，node-pack `U_owned_node` 目标至少 65%；
- 出现 swap、OOM、major-fault storm 或 memory pressure 立即降低并发；
- 少于 20 个样本时不得声称 P95，使用 `max-of-3 + headroom`。

## 7. 按时间排列的关键步骤、失败和修复

### 7.1 早期大核诊断与调度依赖问题

| 作业 | 动作 | 结果/教训 |
|---|---|---|
| 964--979 | N=6/7、112/128 states、128/256 physical-core 诊断 | solve 成功，但平均忙核仅约 1.6--4.6；256 核比 128 核慢 8.8%--17.1% |
| 980 | 终端 index/汇总任务 | 上游严格子空间 compare 失败，`afterok` 永不满足，状态为 `DependencyNeverSatisfied` |

job 980 是本优化波次提交的终端依赖任务。它没有做数值计算；问题不是计算节点或内核，
而是所有必需上游 compare 非零退出后，Slurm 正确地不运行 `afterok` 下游。之后提交
`16aaa41 Prevent orphaned O5 dependency jobs`：下游使用
`--kill-on-invalid-dep=yes`；若集群不支持，则 controller 在上游终态失败后精确取消尚未
运行的本波次下游，禁止再次遗留永久 pending。

### 7.2 matvec、Basis 与小 N 物理门

| 作业 | 目的 | 关键结果 |
|---|---|---|
| 1011 | N=8 direct matvec correctness | balanced/atomic 均为机器精度误差 |
| 1012 | N=6/7 六路 16-core full solve | 全部 exit 0；小 N 端到端 setup 主导 |
| 1014 | N=8/24 干净独立进程对照 | balanced 1.51x；利用率 32.3%→80.9%；HWM +9.17% |
| 1015/1016 | Basis exact + urgent node-pack | Basis arrays bitwise；十任务成功；workspace 只快约 1.9% |
| 1017 | N=6/7 128-state oversolve | 六个 solve exit 0 |
| 1019 | 第一次 oversolve compare | generator provenance SHA 不一致，比较器正确拒载 |
| 1020 | N=8 的 24/32/48 screening | 24 核 wall 最低；高核用来并发其他模块更合理 |
| 1021 | 同一 generator 的 128→96 safe-prefix compare | 四个报告全部通过 |
| 1022 | N=9 两 sector 大维度门 | balanced 1.73--1.76x，利用率约 86--88%，HWM 门通过 |

### 7.3 profiler 失败、修复和热点转移

| 作业 | 状态 | 根因与处理 |
|---|---|---|
| 1027 | 数值入口前失败 | Julia do-block 会把 callable 作为首参；helper 参数顺序写反 |
| 1028 | 未运行后取消 | 依赖 1027，不能绕过失败依赖继续 |
| 1032 | smoke 通过 | 修复为 `phase(callable,name,threads)` 后先用 N=6 验证 |
| 1033 | N=9 profiler 通过 | 明确 Confs 是 workspace 主热点，Basis 已不是主因 |
| 1034 | N=10/48 same-matrix 通过 | balanced matvec 1.798x，利用率 38.3%→80.2%，HWM +0.34% |

### 7.4 Confs 原型迭代

| 作业 | 状态 | 作用 |
|---|---|---|
| 1036 | Julia 前失败 | 小节点没有 `/usr/bin/time`；数值代码未运行 |
| 1038 | N=6 CFS smoke | 验证初版调度与 exact arrays |
| 1040 | N=8 guided 调度 | 加速仍不够，表明尾部没有消除 |
| 1042 | N=8 dynamic/256 | 19.952→2.572 s，7.76x；利用率 88.4%；exact |
| 1044 | N=9/8 cores | 287.387→31.626 s，9.09x；利用率 98.4%；exact |
| 1047 | N=6/7 full solve | 六个 128-state solve 完成 |
| 1048 | 128→96 subspace compare | 四个完整安全前缀全部通过 |
| 1051 | N=9/24 cores | 143.714→6.761 s，21.26x；exact；HWM -0.26% |
| 1052 | N=10/48 cores | 1656.847→41.069 s，40.34x；exact；HWM +0.1498% |
| 1060 | N=9/32 cores | 124.543→4.808 s，25.90x；exact；HWM +0.10% |
| 1062 | N=9/48 cores | 122.880→3.671 s，33.47x；exact；HWM -1.55% |
| 1064 | N=10/64 cores | 快照时 candidate 32.120 s 已完成；baseline/compare 正在运行 |

`/usr/bin/time` 缺失的修复目前只覆盖
`run_fuzzified_confs_triplet.sh`、`run_fitzpatrick_vecopt_sextet.sh` 和
`run_fuzzified_vecprod_flat_quartet.sh`：这些 runner 先检查
`[[ -x /usr/bin/time ]]`，存在才加 `time_prefix`，否则直接运行 Julia。
`run_fuzzified_n10_same_matrix.sh`、`run_fuzzified_workspace_profile_pair.sh`、
`run_fuzzified_vecprod_clean_{pair,triplet}.sh`、`run_fuzzified_n9_gate_sextet.sh`、
`run_fuzzified_basis_validation.sh` 等仍硬依赖 `/usr/bin/time`。这些路径在再次投到不带
该程序的节点前必须补同样 fallback；当前不能宣称全局修复完成。监控工具不应成为数值
任务的硬依赖。

### 7.5 `balanced-flat` 构建失败与 fail-closed 发布

flat 版本在发布前有两次构建失败：

1. 合成测试 executable 只写文件名、未用 `./` 或绝对路径，shell 报 `not found`；
   修复为将 output 解析成绝对路径；
2. 在登录环境对完整 shim 做 `dlopen` 时，原始 FuzzifiED 依赖的 `libarpack.so.2`
   不可见；这不是 flat 算法错误。修复为从同一 C++ source 另建无 FuzzifiED 依赖的
   temporary synthetic library，只用于合成 kernel gate；production shim 的链接与
   `libfuzzified.so` 依赖保持不变。

两次失败均发生在 `mv output.tmp -> final output` 之前，因此没有发布半成品库。修复后
合成门通过，才生成 immutable `fitz_vecopt_flat-20260907f`。

| 作业 | 目的 | 结果 |
|---|---|---|
| 1056 | N=6/7 flat/balanced，16 cores | numerical gate pass |
| 1057 | 同上，24 cores | pass |
| 1058 | 同上，32 cores | pass；flat 无稳定性能优势，拒绝晋级 |

## 8. 性能与内存结果总表

### 8.1 matvec

N=8/10p/24 cores，job 1014：

| kernel | median matvec | 有效核 | 利用率 | HWM | 相对 baseline |
|---|---:|---:|---:|---:|---:|
| baseline | 6.611 ms | 7.75 | 32.3% | 1,140,356 KiB | 1.00x |
| balanced-private | 4.367 ms | 19.42 | 80.9% | 1,244,916 KiB | 1.51x |
| atomic-split | 9.805 ms | 21.14 | 88.1% | 1,165,884 KiB | 0.67x |

N=8/10p balanced scaling，job 1020：

| cores | baseline | balanced | speedup | baseline/balanced 有效核 | HWM 增量 |
|---:|---:|---:|---:|---:|---:|
| 24 | 6.150 ms | 4.372 ms | 1.41x | 8.41 / 18.95 | +2.10% |
| 32 | 6.446 ms | 4.625 ms | 1.39x | 8.97 / 25.98 | +3.68% |
| 48 | 6.956 ms | 4.511 ms | 1.54x | 8.16 / 34.94 | +4.50% |

N=9/24 cores，job 1022：

| sector | dim | stored nnz | baseline | balanced | speedup | candidate 利用率 | HWM 增量 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 00m | 4,289,407 | 344,268,370 | 157.109 ms | 89.264 ms | 1.760x | 88.18% | +0.10% |
| 10p | 3,633,125 | 284,181,042 | 136.370 ms | 78.674 ms | 1.733x | 85.83% | +8.27% |

N=10/10p/48 cores same-matrix，job 1034：

| kernel | median | 有效核 | 利用率 | 相邻首次调用 HWM |
|---|---:|---:|---:|---:|
| baseline | 2.098561 s | 18.373 | 38.28% | 107,669,960 KiB |
| balanced-private | 1.167051 s | 38.495 | 80.20% | 108,036,112 KiB |

`dim=40,153,765`、stored nnz `4,360,915,611`；speedup 1.798x；relative L2
`1.850e-16`；Hermitian defect `8.523e-15`；HWM +366,152 KiB，约 +0.34%。整个
进程最终 HWM 108,997,224 KiB、无 swap、exit 0。

### 8.2 Confs

| N/sector | cores | baseline phase | candidate phase | speedup | candidate 有效核/利用率 | baseline→candidate HWM |
|---|---:|---:|---:|---:|---:|---:|
| N8/10p | 8 | 19.952 s | 2.572 s | 7.76x | 7.072 / 88.4% | RSS -1.70% |
| N9/10p | 8 | 287.387 s | 31.626 s | 9.09x | 7.872 / 98.4% | RSS -0.71% |
| N9/10p | 24 | 143.714 s | 6.761 s | 21.26x | 22.290 / 92.88% | 2,524,052→2,517,388 KiB (-0.26%) |
| N9/10p | 32 | 124.543 s | 4.808 s | 25.90x | 27.560 / 86.12% | 2,537,088→2,539,740 KiB (+0.10%) |
| N9/10p | 48 | 122.880 s | 3.671 s | 33.47x | 37.436 / 77.99% | 2,533,512→2,494,324 KiB (-1.55%) |
| N10/10p | 48 | 1656.847 s | 41.069 s | 40.34x | 45.237 / 94.24% | 17,732,880→17,759,440 KiB (+0.1498%) |
| N10/10p | 64 | — | 32.120 s | 待完整对照 | 57.958 / 90.56% | candidate 17,778,128 KiB |

N9 candidate 的相邻 scaling：24→32 wall 加速 1.406x，core-seconds 下降约 4.7%；
32→48 wall 加速 1.310x，但 core-seconds 增加约 14.54%，已经接近 15% 拒绝线。因此
N9/64、128 最多先各做一次诊断；若 CPU-hours 越线就停止给单 worker 加核。

N10 candidate 48→64 的当前单样本 wall 加速为 1.279x；按请求物理核估算 core-seconds
增加约 4.28%，candidate HWM 增加约 0.105%。由于 job 1064 的同核 baseline 和 exact
compare 在快照时尚未结束，这些数字只能用于观察，不能把 64 核标为 release pass。

### 8.3 N=6/7 完整物理结果

最终 CFS full solve jobs 1047/1048：

- N=6 最大 H residual：baseline `1.832e-11`、balanced `3.757e-12`、
  atomic `4.828e-12`；
- N=7：baseline `6.787e-15`、balanced `2.320e-9`、atomic `6.541e-15`；
- 128→96 最大能谱差 `9.992e-16`；
- 最大 principal sine `4.470e-8`；
- 四个比较全部 `passed=true`。

N=7 balanced 的单次 residual 虽比另外两条路径大，但仍远低于 `1e-6` acceptance line，
且完整安全子空间一致。它反映不同浮点归并顺序触发的迭代收敛差异，不是 Confs exact
数组不一致。

## 9. N=10/48 Confs 的原始可复核证据

结果根：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/
  fitzpatrick_continuation_20260904/vecopt-cfs-scale-20260907e/n10-c48
```

作业 1052：`COMPLETED exit 0`；节点 `example-node-384-3`；开始
`2026-09-07T19:32:55`，结束 `20:30:27`，总 elapsed `57:32`；三任务 × 48 physical
cores，180 GiB，`--threads-per-core=1 --cpu-bind=cores --mem-bind=local`。

原始文件：

- `slurm-1052.out`；
- `slurm-1052.err`（0 bytes）；
- `time.baseline.txt`；
- `time.candidate.txt`；
- `time.compare.txt`。

exact 输出：`ncf=80,307,530`、`dim=40,153,765`，哈希如下：

| 数组 | SHA256 |
|---|---|
| `lid` | `6f4c8fb71f2abc69f37733263cc709afc299d0e477293c07554e4886a8d07518` |
| `rid` | `48ae64398da8ff0c4d99ed950c3130f7d2dd323d6c45bfa09c009870e71f35e5` |
| `conf` | `b98ca3717c22f35161a6f0f47b73e85a3404281671bec2b95919e4bb8dd2bcbe` |
| `cfgr` | `f5c7da063fa758d5ce815271be85a912a81dbfa32c6a3bc54e9658ff2cd8ca07` |
| `grel` | `2e5d416d3580c7ca6ca8cbc24d0b3eac594c5797244050b98d7c0c88d775ca2a` |
| `grsz` | `0be962ece6dbc7bae480e9d03aab4850f8c7c86af27177823fa8d360f62e6cec` |
| active `cffac` | `c924e9872139d18bd1fd3aab76f41de72f19a08f3efe3136dda9a28ce9e5e032` |

`time.compare.txt` 的 HWM 为 22,487,552 KiB，因为 comparison task 同时构造两条
路径；不能将其当作 candidate HWM。candidate 的正确 HWM 是 17,759,440 KiB。

## 10. Immutable 集群版本与 provenance

固定项目快照：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/
  fitz_f7e1013/dqcp_reproduction
```

原 FuzzifiED 库：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot/artifacts/
  a849932363d2f9cdc214eb0b1bd5ba496f12e0bf/lib/libfuzzified.so
```

原库 SHA256：
`85d82ca6134a2a887dbe74233c17d4b48acbe54b58272cd93c12f7a50c589098`。

关键 opt-in versions：

| version | 用途 | C++ source SHA | library SHA |
|---|---|---|---|
| `fitz_vecopt_bpf-20260907c` | profiler、N10 same-matrix matvec | `85b837ee15d89d4dc69c829608e7637146d9c65a0c4a1088a80953ec492b113d` | `0919c5ec0af732dd05c12725f0eae6efe7309937ade7580bbc5de9a173d45e3a` |
| `fitz_vecopt_cfs-20260907d` | 最终 CFS guards、N6/7 full、N9/N10 scaling | `fd6fd4fd5737a76705ff4ef8155000c20f59bfb887fceda456a7bb8c1c0fc415` | `b629d728a76f9cc638b03ebe035f6178cf0a557f79549a3b5445341486c8f1ea` |
| `fitz_vecopt_flat-20260907f` | flat synthetic 与 N6/7 16/24/32 | `61e798ab1fe09a9e30a3a66f2a1689200dff6396479bcffcb25c66eaaf4fffab` | `8faf4e4c49a29e0e02de6779d004f2de96a1ff83e4660149fe1440c18f3608e8` |

flat synthetic source SHA：
`769ec49ee3f406331c919f256aabb448c375846179508ab5f82c662cc8e252e4`。

使用规则：

1. 只从 immutable version 运行；
2. 每次运行保存 source/library/original-library SHA；
3. `run_fitzpatrick_with_lib.jl` 仅在 `FITZPATRICK_SHIM` 非空时改
   `FuzzifiED.Libpath`；
4. 不覆盖 site JLL；原库仍是 shim 链接依赖和回退；
5. 新版本必须重新执行 ABI/synthetic/exact/physics gates，不能继承旧 SHA 的 release。

## 11. 集群结果目录索引

统一父目录：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/
  fitzpatrick_continuation_20260904
```

| 内容 | 子目录 |
|---|---|
| N8/24 干净 matvec | `vecopt-n8-c24-clean-20260907a` |
| urgent pack/Basis/full solve | `vecopt-urgent-pack-20260907a`, `...07b` |
| N6/7 128-state/safe prefix | `vecopt-n67-s128-20260907a` |
| N8 24/32/48 scaling | `vecopt-n8-scaling-20260907a` |
| N9 direct matvec/Basis | `vecopt-n9-gate-20260907a` |
| workspace profile | `vecopt-workspace-profile-20260907b`, `...07c` |
| N10 same-matrix | `vecopt-n10-same-matrix-20260907c` |
| N8/N9 CFS exact | `vecopt-cfs-gate-n8-20260907c`, `vecopt-cfs-gate-n9-20260907c` |
| N6/7 CFS full | `vecopt-cfs-n67-full-20260907d` |
| N9/N10 CFS scaling | `vecopt-cfs-scale-20260907e` |
| flat small-N | `vecopt-flat-small-20260907f` |

### 11.1 本分支的关键 Git 节点

| commit | 作用 |
|---|---|
| `1ec2a1f` | 增加 N=6/7 oversolve 诊断波次 |
| `8fa0164` | 让 N=6/7 诊断在独立 lanes 并发执行 |
| `9a28f0b` | 集群统一改用全局 Julia 1.11.7 module |
| `670ac93` | 记录 N=6/7 oversolve 结果 |
| `c396dcd` | 增加 EPYC 9755、128/256-core 诊断 |
| `9603149` / `e415833` | 诊断期间保留并随后恢复 `example-node-384-3` |
| `cde5b12` | 记录 EPYC 9755 N=6/7 大核诊断结果 |
| `9686f4e` | 按 16/24/32、24--128、48--256 修订分层并行方案 |
| `16aaa41` | 防止失败依赖留下永久 orphaned jobs |
| `d266b1d` | 合入 matvec、Basis、Confs、telemetry、validators 和运行记录 |

这些 commit 说明了决策演化，但性能/数值结论仍必须回到 immutable result roots 和 SHA，
不能只凭 commit message 判定通过。

## 12. 当前队列快照

快照时间约 2026-09-07 20:39 CST：

- job 1062（N9/48）已于 `20:35:29` 完成，不能继续写成 pending；
- job 1064（N10/64）于 `20:35:55` 在 `example-node-384-3` 启动；无 dependency，
  `Reason=None`；三任务 × 64 physical cores、180 GiB、limit 3 h；
- 1064 的 candidate 已完成：32.120421 s、57.958 effective cores、90.56% 利用率；
  baseline 和 exact compare 仍在运行；
- 历史 accounting 在该集群关闭，已被 controller 清理的作业应以 immutable stdout、
  time 文件和 result receipt 为证据，不要依赖 `sacct` 反查。

## 13. 当前放行/拒绝/保留决策

| 项目 | 决策 | 理由 |
|---|---|---|
| `balanced-private` | 保留为主 matvec 候选 | N8/N9/N10 direct 门、N<=7 safe-prefix 物理门通过；1.4--1.8x |
| `atomic-split` | 诊断保留 | scratch 最低，但 N8 比 baseline 慢；浮点顺序非确定 |
| Basis `grel/cfgr` | 保留 | exact，减少大 transformation/phase scratch；wall 收益小但内存设计正确 |
| dynamic Confs | 主优化候选 | N8/N9 exact、N6/7 physics、N10/48 exact/HWM/性能均通过 |
| `balanced-flat` | 拒绝默认、诊断保留 | 数值正确但 N7 16/24/32 无稳定收益 |
| 小 N 128/256 单 worker | 拒绝 | 平均忙核极低且 256 反向扩展 |
| node-pack | 允许诊断使用 | 可提高节点吞吐；生产仍需 aggregate memory token |
| 原地替换 JLL | 禁止 | 证据与 SHA 必须绑定；需保留原库回退 |
| MPI | 尚未启动 | 单节点热点与 workflow parallelism 尚未耗尽 |

## 14. 下一阶段开发路线

### P0：完成正在运行的 N10/64 门

1. 等待 job 1064 baseline 和 compare 自然结束；
2. 验证 exit code、stderr、swap、HWM、全部 hashes 与 lookup invariant；
3. 比较 48→64 的 phase wall、whole-process wall、core-seconds 和 HWM；
4. 若 wall 改善不足 10%、CPU-hours 恶化超过 15% 或 HWM 增加超过 10%，停止 N10
   单 worker 向 128/256 扩展；
5. 只有完整通过，才允许 N10/128 单次诊断；128 通过后才允许 256。

### P1：N<=7 的正式多模块吞吐

1. 用 `N={6,7} x sector=7 x cores={16,24,32}` 做首轮同构 screening；
2. 同一 pool 的 sector 并发，避免跨 pool 同时争夺同一节点内存带宽；
3. 每个 sector 只保留两个候选，再补到三样本；
4. 选择依据是 accepted caches / batch makespan、U_alloc、core-hours、worker peak 和
   parent cgroup aggregate peak；
5. 不再测试 N<=7 单任务 48/128/256。

### P2：charge-block 短生命周期复用

当前 `build_workspace` 已能让同一 `(q1,q2,parity)` 的两个 `Ry` Basis 共用 Confs，
但 `compute_sector_stage` 仍逐 tag 重建。待实现专用 stage：

```text
Confs once
  -> build/solve/write/drop Ry+
  -> build/solve/write/drop Ry-
  -> publish two receipts
```

必须与当前七 sector 独立 worker 路径做同输入、同 SHA、同数值门直接对照。不能仅因构造
次数从七次理论上降到四次就宣称峰值下降；两个 Basis 同时驻留可能反而抬高 peak。

验收：单 worker peak 目标至少下降 30%，并且 aggregate peak 不高于基线，或在同一
aggregate peak 下安全并发 worker 数至少增加 1。

### P3：phase-aware memory token

父 node-pack 为 Confs/Basis/OpMat/eigensolver/L2/C2 等高峰 phase 发 weighted token。
初版让 token 覆盖 workspace 到 cache publish；只有 telemetry 证明大对象已释放，才缩短
生命周期并交错两个 worker 的 CPU-heavy 与 low-memory phase。

装箱规则：

```text
pilot_request = max(1.20 * max_of_3_peak, max_of_3_peak + 2 GiB)
k_cpu = floor(node_physical_cores / cores_per_worker)
k_run = largest k with sum(request_i) <= 0.75 * node_real_memory
```

同时记录 worker RSS/HWM 和父 cgroup `memory.current/memory.peak/events`。只看单进程
HWM 无法证明多任务并发安全。

### P4：更低内存 matvec

只有当 N10/128 或 256 的 `T*dim` scratch 成为实际容量瓶颈时再投入：

1. 预构建 transpose/CSR，做 row-owner gather，完全避免 forward atomics；
2. 或对 CSC 分块，使用有界 row panels 和可复用 scratch；
3. 把预处理矩阵常驻成本、跨语言复制和多次 ARPACK matvec 的摊销一起计入；
4. PoC 要求 peak 至少下降 25% 或端到端至少 1.5x，且 direct/physics gates 全过。

`atomic-split` 可作为内存下界参考，但不是默认性能基线。

### P5：derived submodule 并行

exact-seven cache 通过后按只读依赖图拆分 scale、generator fit、各 charge action/K2、
OPE 和最终 coordinator。每个 worker 只交换系数、小矩阵和 provenance-bound bundle，
不复制全量 states。实现前先证明 bundle schema 足以复现 direct validation。

### P6：语言边界

当前已经采用最小语言迁移：Julia 保留物理模型、cache 和验收；C++/OpenMP 只替换 ABI
热点；Shell 管 Slurm；Python 管审计与报告。该方式已证明有效，不需要为“换语言”重写
整个项目。

以后只有某个串行 phase 占 wall 或 peak 至少 20% 时，才考虑把该窄热点迁移到
C++/Rust。必须计入 FFI、复制和构建维护成本；未达到 1.5x 端到端或 25% peak 下降就撤回。

### P7：MPI 触发条件

真正单-sector MPI 只有满足其一才启动：

- 单 sector peak 超过单节点真实内存 80%；
- 所有可并发 sector/module 已填满节点，而最大 sector 仍主导总 makespan。

原型顺序：小 N 分布式 matvec → global dot/norm → Hermitian storage → 完整简并子空间
→ rank 0 不保留全矩阵 → N9/N10。跨节点并发不同 sector 不等于单-sector MPI，前者可先做。

## 15. 后续开发的提交前/发布前清单

### 15.1 提交前

- [ ] branch 和 Git SHA 已记录；工作树无未知 tracked 修改；
- [ ] source/library/original-library SHA 已生成；
- [ ] `source /etc/profile.d/modules.sh; module purge; module load julia/1.11.7`；
- [ ] Julia=1、BLAS=1、OpenMP=`cpus-per-task`=`num_th`；
- [ ] `OMP_DYNAMIC=FALSE`、physical core binding、无 SMT oversubscription；
- [ ] 每个 writer 的 result/cache root 唯一；
- [ ] `sbatch --test-only` 通过；
- [ ] CPU packing 与 memory packing 都不超过预算；
- [ ] 逐一检查本次实际调用的 runner；若节点无 `/usr/bin/time`，该 runner 已实现
      optional fallback（当前并非所有 runner 都覆盖）；
- [ ] 下游无永久 `DependencyNeverSatisfied` 风险；
- [ ] 不与生产 job 争用或修改其 cache/library。

### 15.2 发布前

- [ ] build ABI symbols 与 `libfuzzified.so` dependency gate；
- [ ] synthetic CSC edge cases；
- [ ] direct matvec relative L2/Hermitian defect；
- [ ] Basis/Confs exact SHA 和 lookup invariant；
- [ ] N<=7 residual + 128→96 complete-safe-prefix；
- [ ] N9/N10 同节点性能与 HWM；
- [ ] 无 swap/OOM/memory event；
- [ ] 三样本中位数/MAD；未满 20 样本不报告 P95；
- [ ] immutable version、operations manifest、result receipt 已封存；
- [ ] 仍通过 `FITZPATRICK_SHIM` opt-in，不覆盖生产 JLL。

## 16. 已知限制与禁止外推

1. 现有性能多为单样本或少量重复；可用于 gate，不足以估计长期 P95。
2. N=10/48 的 Confs exact gate 已通过，但“完整 N=10 七 sector 端到端生产波次”尚未用
   新 shim 全部重跑；不能把 phase speedup直接等同于完整项目同倍率加速。
3. N=10/64 Confs baseline/candidate/exact compare 已完成并通过；这仍是 phase gate，不是
   完整七-sector 端到端 release。
4. N9/48 虽 wall 改善，core-seconds 已增加约 14.54%，64/128 可能很快反向扩展。
5. `balanced-private` 的 scratch 仍为 `O(T*dim)`；它解决利用率和 critical，但没有解决
   极高 T 下的线性 scratch 根因。
6. charge-block reuse、weighted memory token、derived sidecar、row-owner/CSR、MPI 均未实现。
7. 当前 configuration 编码限制 `no<=63`；N>=11 必须换表示/backend。
8. 历史 Slurm accounting disabled；未来必须让 receipt 自包含资源合同和开始/结束时间。
9. `/usr/bin/time` fallback 只在 Confs triplet、full sextet 和 flat quartet 等部分
   runner 中实现；其余脚本仍可能在缺少该程序的节点上于 Julia 启动前失败。

## 17. 推荐的下一位开发者接手顺序

1. 先读本文、`O5_CPU_MEMORY_OPTIMIZATION_RESULTS_20260907.md` 和
   `O5_TIERED_PARALLEL_OPTIMIZATION_PLAN_20260907.md`；
2. 核对 branch=`codex/o5-n67-numerical-optimization`，确认历史实现基线包含
   `d266b1d...`，并使用包含本文与结果摘要修订的后续文档提交作为实际 HEAD；
3. 复用本文已经整理的 job 1064 收据，不要重提交已完成的 1051/1052/1060/1062/1064；
4. 继续区分 candidate HWM 与 compare-task HWM，不把 Confs phase gate 写成完整求解；
5. 按 P0 判据决定是否只释放一次 N10/128 诊断；
6. 同时开始 P1/P2 的多 sector 与 charge-block 生命周期实现，因为它比给小 N 加核更有价值；
7. 任何新 C++ 改动创建新的 immutable version 和 SHA，不复用 `...07d`/`...07f` 名称；
8. 未通过 exact + physical gates 前，始终保持 `diagnostic_only=true`。

---

本检查点的核心工程结论是：CPU 利用率低不是一个单点问题。matvec 的负载分配/归并、
Confs 的不规则递归调度、Slurm 整节点独占、以及小 N 的任务粒度必须分别处理。当前最成功
的单内核改动是 dynamic Confs，最成功的系统级方向是“适量核心的单 worker + 多独立模块
并发 + 聚合内存门”。下一阶段应把这一结构推广到完整多 sector 波次，而不是再次让单个
小任务占用 128/256 核。

## 18. 目标审计增补（2026-09-07）

用户目标的独立判定与数值计算理论路线已整理到
[`O5_NUMERICAL_OPTIMIZATION_AUDIT_20260907.md`](O5_NUMERICAL_OPTIMIZATION_AUDIT_20260907.md)。
必须保留以下三条边界：

1. 峰值内存只在 Confs/Basis 和局部 matvec 路径取得改善；`balanced-private` 的 scratch
   仍为 `O(threads * dim)`，不能把 `N=10/48` matvec 的 `+0.34%` HWM 外推成完整作业
   峰值下降。
2. CPU 利用率的强证据来自 matvec/Confs phase；完整端到端生产波次、CPU-hours 和节点
   aggregate peak 仍需独立验收。N=6/7 的 256-core 单 worker 已经反向扩展，应继续采用
   小 pool + 多独立 worker。
3. 现有跨节点能力是 Slurm workflow parallelism，不是单 sector MPI。MPI 仍需按“分布式
   row-owned SpMV → global dot/norm → 节点内 shared window → 完整简并簇 → N9/N10”的
   顺序开发；跨节点 MPI 不应称为跨节点共享内存。

下一次性能审查以审计文档的 Go/No-Go 为准，不以 phase speedup 或作业提交成功替代
端到端、内存 aggregate 和数值可靠性证据。

## 19. `grouped-atomic` 有界 scratch 实施记录（2026-09-07）

新增候选把 48 个 thread-private dense 输出向量替换为每个线程组一个 forward 向量和
一个 column-owned reverse 向量，scratch 从 `O(T*dim)` 改为
`O(ceil(T/g)*dim + dim)`。默认 group=8；N=8/48 sweep 的最优点是 group=16，而
N=9/48 sweep 的 grouped 最优点回到 group=8，因此必须按规模/NUMA 校准。

- synthetic 6/6 通过，相对 L2 不超过 `1.329e-16`；
- N=8 direct：相对 L2 `3.762e-16`，Hermitian defect `3.364e-14`；
- N=8 clean：group=16 为 `3.997 ms`、`43.78/48` 有效核、`1,347,752 KiB` HWM；
- 对照 balanced 为 `7.573 ms`、`39.85/48`、`1,484,212 KiB`，故 grouped 快
  `1.895x` 且 HWM 低 `9.19%`；
- N=9/00m、group=8 direct 相对 L2 `4.336e-16`、Hermitian defect `9.117e-15`，
  配对 speedup `1.996x`；
- N=9 clean 的 g8 matvec 为 `103.492 ms`、`39.08/48` 有效核、`9,946,892 KiB` HWM，
  相对 baseline 快 `2.061x` 且 HWM 低 `1.04%`；组合优化 probe 总 wall 为
  `152.07 -> 38.92 s`（`3.907x`）；
- N=6/7 都 oversolve 128、比较安全前 96 态，最大谱差 `5.551e-16`，最大 principal
  sine `6.664e-8`，最大 grouped H residual `4.378e-9`，全部 passed。

端到端 N=6/7 wall 只从 `30.81/46.24 s` 变为 `30.76/44.69 s`，说明小 N 已由其他
阶段主导；N=7 HWM 从 `885,980` 降到 `823,064 KiB`（`-7.10%`）。因此 grouped 可以
作为新的 opt-in 低内存/高利用率候选，但在 N=9/10 完整本征求解、父 cgroup aggregate
peak 和重复样本完成前不替换默认生产内核。

job 1064 的 N=10/64 Confs 门也已最终完成：baseline `1478.369 s`、candidate
`32.120 s`，加速 `46.03x`；candidate `57.96/64` 有效核（`90.56%`），数组 SHA 与
索引不变量 exact compare 全过。`/usr/bin/time` HWM 为 `17,753,272 -> 17,778,128 KiB`
（`+0.140%`），compare 进程为 `22,496,388 KiB`，后者不能当作 candidate peak。

缓存纪律按项目技能执行：失败的 identity-mismatch 比较输出在修正计算前删除；成功比较
后删除本轮四个缓存和历史六个已完成测试缓存，共 `241,280,009` 字节，仅保留轻量收据。
N=9 clean 首次提交（job 1074）因 Julia 项目路径少了 `dmrg_env` 而在载入前失败；读取
六份错误日志确认原因后，在修正作业 1075 开始前删除精确失败目录。1075 和 g8 direct
验证 1076 均成功，且都不生成矩阵/本征缓存。
