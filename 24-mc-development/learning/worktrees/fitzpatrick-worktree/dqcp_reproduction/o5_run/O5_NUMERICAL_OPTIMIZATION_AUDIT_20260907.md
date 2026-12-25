# O(5) fuzzy-sphere 数值优化目标审计与下一阶段路线

日期：2026-09-07
审计对象：`codex/o5-n67-numerical-optimization` 及其 immutable 运行记录
主要依据：

- `O5_CPU_MEMORY_OPTIMIZATION_RESULTS_20260907.md`
- `O5_CPU_MEMORY_OPTIMIZATION_DEVELOPMENT_LOG_20260907.md`
- `O5_TIERED_PARALLEL_OPTIMIZATION_PLAN_20260907.md`
- `native/fuzzified_vecprod_balanced.cpp`
- `EPYC256_DIAGNOSTIC_RESULTS_dual256-20260907a.md`

本文是“目标是否已经达成”的独立审计，不把设计计划、phase benchmark 或 Slurm
作业提交成功误写成端到端生产性能结论。

## 1. 最终判定

| 优化目标 | 判定 | 已有证据 | 尚未闭合的条件 |
|---|---|---|---|
| 减少峰值内存 | **部分达到** | 新 `grouped-atomic(g=16)` 把 N=8/48 的进程 HWM 从 `balanced-private` 的 `1,484,212 KiB` 降到 `1,347,752 KiB`（`-9.19%`），N=9/48 的已验证 `g=8` 路径相对原始 baseline 降 `1.04%`、相对 balanced 降 `1.09%`，且 N=7 完整求解 HWM 从 `885,980 KiB` 降到 `823,064 KiB`（`-7.10%`）；dynamic Confs 和 Basis 生命周期也已局部改善 | 相对原始 baseline，N=8 grouped HWM 仍高约 `1.33%`；尚无 N=9/10 grouped 完整求解、七-sector 父 cgroup aggregate peak 和 25% 级总峰值下降证据 |
| 提高 CPU 核心利用率 | **phase 层面达到，端到端部分达到** | N=8/48 grouped matvec：`30.7% -> 91.2%`、`2.93x`；N=9/48 grouped-g8 matvec：`40.8% -> 81.3%`、`2.00x`，完整无缓存 probe 的优化路径总 wall 为基线的 `1/3.91`；N=10/48 matvec：`38.3% -> 80.2%`、`1.798x`；N=10/64 Confs：`3.55% -> 90.56%`、`46.03x`，并通过 exact gate | N=6/7 完整求解只得到约 `1.00x/1.035x`，说明 setup/ARPACK 其他阶段主导；完整七-sector、labels、cache、generator/OPE 尚未组成新的端到端生产波次 |
| 跨节点 MPI 共享内存、大规模快速计算 | **未达到** | 已实现的是跨节点/跨 sector 的 Slurm workflow parallelism；独立 cache shard、依赖和 merge 机制已具备 | 没有单-sector MPI 分布式 matvec、halo exchange、全局 dot/norm、分布式 Hermitian 存储，也没有 MPI strong/weak scaling 结果 |

因此目前不能对外宣称“三项目标全部完成”。准确表述应是：

> 已经完成了单节点稀疏内核负载均衡、Confs 动态调度和安全的跨 sector 波次编排；
> 峰值内存已在 grouped matvec 和 N=7 完整求解取得可测改善，CPU 利用率仍以 phase 级强证据为主；真正的单 sector
> 跨节点 MPI 尚未开始。

## 2. 必须纠正的术语

“跨节点 MPI 共享内存”在物理内存意义上并不存在：不同节点之间是 distributed memory，
MPI 负责消息传递；MPI-3 `MPI_Win_allocate_shared` 或共享内存 transport 只适用于同一
节点内的 ranks。正确的目标应拆成两层：

1. **节点内**：NUMA/socket-local shared memory、first-touch、shared window 或共享只读
   matrix metadata；
2. **节点间**：MPI distributed sparse matvec、halo exchange、`MPI_Iallreduce` 和
   节点间的非阻塞通信。

NFS、mmap 一个共享文件或把 cache 放在共享文件系统上，都不能替代跨节点共享 RAM；它们
只解决持久化/发布，不解决低延迟一致的矩阵向量乘。

## 3. 从数值计算理论看当前瓶颈

### 3.1 SpMV 是内存带宽问题，不是“CPU 百分比越高越好”

稀疏矩阵向量乘的算术强度很低，近似满足

\[
I \simeq \frac{2\,\mathrm{nnz}}
 {\text{value/row-index/column-pointer bytes}+\text{vector traffic}},
\]

通常落在 memory-bound 区域。`balanced-private` 删除了 `critical` 并按 nnz 平衡，
所以有效忙核和 wall time 显著改善；但在 24、32、48 核之间出现平台，说明已经开始
接近内存带宽/NUMA 屋顶，而不是还有同等比例的 CPU 算力可用。后续 benchmark 必须同时
报告：内存带宽、bytes per matvec、CPU-hours、socket 利用率和 phase wall，不能只报告
`%CPU`。

### 3.2 目前主内存项仍是 `T*n`

`balanced_private()` 在 `native/fuzzified_vecprod_balanced.cpp` 中按
`requested_threads * dim_f` 分配 `double` scratch。它解决了负载尾巴和串行归并，但
没有改变峰值内存的渐近阶：

\[
M_{\rm scratch}\approx 8Tn\ \text{bytes}.
\]

本轮新增的 `grouped-atomic` 把线程分为大小 `g` 的组，每组共享一个 forward-scatter
向量，并用一个 column-owned reverse 向量保存对称项：

\[
M_{\rm grouped}\approx 8\left(\left\lceil T/g\right\rceil n+n_d\right)
\ \text{bytes}.
\]

在 N=8、T=48、g=16 时，matvec 中位数 `3.997 ms`、有效核 `43.78/48`，而
`balanced-private` 为 `7.573 ms`、`39.85/48`；进程 HWM 同时下降 `9.19%`。这关闭了
“低内存路径必然显著变慢”的旧结论，但 grouped 仍使用原子 forward scatter，尚不能
替代后续 row-owner/blocked-CSR 研究。

分组大小不是跨规模常数：N=9/48 的 clean sweep 中 `g=8` 比 `g=16` 更快
（`103.492 ms` 对 `109.010 ms`），并把 HWM 从 baseline 的 `10,051,036 KiB` 降到
`9,946,892 KiB`。因此默认值 8 保持不变；生产化前应按维数、线程数和 NUMA 拓扑做小型
校准，而不能把 N=8 的 `g=16` 硬编码到所有 sector。

因此 48 核、N=10 的一次 matvec 看到约 `+0.34%` HWM，并不能推出 128/256 核或完整
eigensolve 的峰值安全；向量维数和线程数进一步增长时，scratch 仍会线性增长。

### 3.3 Confs 优化是成功的调度优化，但不等于所有阶段都被并行化

`dynamic,256` 加上确定性 `lid/rid` 重建已经解决了 configuration prefix 的严重负载
不均衡，N=10/48 phase 从 `1656.847 s` 降到 `41.069 s`。不过完整 `build_workspace`
还包含对象生命周期、算符、labels 和 I/O；必须以端到端 phase DAG 重新测量，不能把
Confs 的 `40.34x` 外推到整个求解器。

## 4. 建议的下一阶段：按收益/风险排序

### P0：先建立可比较的端到端基线

对每个候选配置至少交错运行 3 次，并记录：

- `workspace / OpMat / eigensolve / degeneracy / labels / cache / derived` 各 phase wall；
- process CPU seconds、effective cores、CPU-hours；
- worker RSS/HWM、父 cgroup `memory.peak/events`、swap/major faults；
- NUMA 读写带宽、跨 socket 流量和 matrix/cache I/O；
- `max Ritz residual`、`||V^*V-I||`、Hermitian defect、完整简并簇 projector/principal angle。

用

\[
S(p)=T(1)/T(p),\qquad E(p)=S(p)/p
\]

分别报告单 worker strong scaling 和“accepted caches / batch makespan”的 workflow
throughput。只有 phase speedup 而没有 end-to-end wall/CPU-hours 的结果，标记为
`diagnostic`。

### P1：真正降低 matvec 峰值内存

优先做一个不依赖原子浮点加法的 row-owner/CSR PoC：

1. 一次性构建 transpose 或 row-owned CSR/blocked-CSR；
2. 每个线程负责互不重叠的输出行，避免 `T*n` private vector 和 forward atomics；
3. 对长行使用 row panel/tiling，保持有界 scratch；
4. 对同一矩阵重复 matvec 时摊销预处理成本；只做一次 matvec 时必须拒绝该方案。

存储层同时评估混合索引：向量维度适合 32-bit row index，但全局 `nnz` 已可能超过
`2^32`，所以更合理的是 `uint32 row index + uint64 column pointer`，而不是把所有
索引盲目改成 32-bit。任何索引宽度改动都必须重跑 cache identity、Hermitian defect、
residual 和 N=6/7 简并子空间门。

若矩阵常驻仍是第一内存项，再做 matrix-free Hamiltonian application；但要把
operator fusion、重复构造、FFI copy 和 ARPACK 多次 matvec 的总成本一起计入，不能只
比较单次 `H*v`。

### P2：改进低能本征求解的数值稳健性

当前高能尾部的问题不是简单“把 `nev` 再加大”就结束。建议：

- 用 residual 和 Ritz value gap 自动检测完整简并簇，必要时自适应增加 `nev/ncv`；
- 对简并/近简并低能态使用 block Krylov、thick-restart Lanczos 或 LOBPCG/Davidson
  原型，显式保留 block start vectors；
- 对已收敛的 Ritz vectors 做 locking，对剩余空间做 selective reorthogonalization；
- 将“返回了多少列”与“完整包含了多少简并簇”分开记录；比较 projector，不比较简并
  空间内的逐列向量；
- 用 FP32 matvec + FP64 Rayleigh/Ritz/residual 做 mixed-precision PoC，只有在 residual、
  eigenvalue drift 和 OPE drift 都通过时才考虑生产化。

不建议通过放宽 principal-angle 阈值或把截断簇排除出报告来“修复”数值不稳定。

### P3：把 NUMA 和任务粒度作为一等公民

- 先做单 socket、双 socket 的 `OMP_PROC_BIND=close/spread` A/B，并用 first-touch
  初始化 scratch；
- 对 memory-bound SpMV，优先在一个 NUMA 域内达到带宽屋顶，再跨 socket；
- 保持 `Julia=1, BLAS=1, SMT off`，由 `OMP_PLACES=cores` 和实际 CPU mask 保证无重叠；
- 对 `dynamic,256` 做 `64/128/256/512/1024` chunk sweep，按“尾部不均衡、调度开销、
  cache locality、CPU-hours”选择，而不是固定沿用 256；
- 对小 N 使用 16/24/32-core worker + 多 sector/node-pack，不再给一个小 worker
  申请 128/256 核；
- 实现 phase-aware weighted memory token 后，再允许多个 workspace/eigensolve phase
  重叠。

### P4：只有触发条件满足后才做真正的 MPI

MPI 的最小可验证原型应严格按以下顺序：

1. N=6/7 单 sector、2 ranks：分布式 row-owned SpMV；
2. local dot/norm + `MPI_Iallreduce`，验证通信与下一次 matvec 重叠；
3. 节点内用 `MPI_Comm_split_type(MPI_COMM_TYPE_SHARED)` 管理 shared window，节点间只
   交换 halo；
4. rank 0 不保留全量矩阵或全量 eigenvector；
5. 完整简并簇、residual、L2/C2、cache provenance 通过后，再扩到 N=9/10。

推荐的第一版分解是 1-D row ownership + sparse halo；如果通信量随边界增长过快，再评估
2-D partition。通信模型应显式记录

\[
T_{\rm step}=\max(T_{\rm local\ SpMV},T_{\rm halo})
 +T_{\rm reduction}+T_{\rm synchronization},
\]

并优先用 nonblocking neighborhood collectives、持久通信和 rank/node 分层归约减少
同步。MPI release gate 至少应包括：2 节点相对 1 节点有明确内存下降；2、4 节点 strong
scaling efficiency 分别达到预先声明的门；数值门不劣于单节点基线；rank 0 无全量矩阵。

## 5. 不应再做的优化

1. 不再把 256-core 小 N 诊断当作 CPU 扩展成功；已有数据明确显示反向扩展。
2. 不把 Slurm 的跨 sector 并行称为单-sector MPI。
3. 不把 `balanced-private` 的 phase HWM 小增量称为完整作业峰值内存下降。
4. 不在没有三次交错样本和 cgroup aggregate peak 的情况下放行 node-pack 生产波次。
5. 不原地替换 FuzzifiED JLL；所有 shim 保持 opt-in、immutable、可回退。
6. 不用单次 wall speedup 推断大规模收益；必须同时看 CPU-hours、带宽、NUMA 和通信。

## 6. 下一次 release review 的 Go/No-Go

### Go

- N=10/64 baseline、candidate、exact compare 全部完成，且同核 end-to-end wall 至少
  改善 10%，CPU-hours 不恶化超过 15%；
- N<=7 多 sector 波次的 aggregate peak 通过 25% headroom 和 weighted token；
- row-owner/CSR 或 panelized scratch PoC 在 direct + physics gates 下至少降低 25% peak，
  或在同一 peak 下增加安全并发数；
- MPI PoC 先通过 N=6/7 的分布式 matvec、global reduction 和完整简并簇验证。

### No-Go

- 只拿单次 phase speedup，没有完整作业 wall/CPU-hours；
- 仍无法区分 worker peak 与 parent aggregate peak；
- 简并簇在 `nev` 边界被截断；
- MPI 需要 rank 0 收集全矩阵，或数值结果依赖 rank/线程排列；
- 为提高“利用率”而牺牲 residual、正交性、物理标签或 cache provenance。

结论：现阶段最值得投入的顺序是 **row-owner/blocked SpMV → eigensolver 完整简并簇
与 mixed precision → charge-block 生命周期/aggregate memory token → MPI 原型**。这
比继续给单个小 sector 增加核心数更可能同时改善峰值内存、总时间和可扩展性。

## 7. 2026-09-07 实施与数值一致性复验

### 7.1 `grouped-atomic` 实现

候选保持 ABI opt-in，不替换站点 JLL。每个线程仍按 nnz 平衡获得完整列区间；组内
forward scatter 使用原子加法，对称 reverse 项由列所有者写入单一向量，最后按输出行
并行、按固定 group 顺序归并。`FUZZIFIED_VEC_GROUP_SIZE` 默认 8；本轮 N=8 实测选择 16，
N=9 实测选择 8，表明该参数需要按规模校准。

Linux/OpenMP 构建、导出符号和 6 个 synthetic CSC 边界用例全部通过；合成相对 L2
为 `0` 到 `1.329e-16`。封存库 SHA-256 为
`f27dec8514ffdc4428a0a4d4c067cd93feb0555a6ea93feba782a23367335a5b`。

### 7.2 N=8 direct gate

同矩阵 AB/BA、48 核、group=16 的相对 L2 为 `3.762e-16`，Hermitian defect 为
`3.364e-14`；7 次配对中位 speedup 为 `2.957x`。独立进程 clean gate 的结果为：

| kernel | matvec 中位数 | 有效核/48 | `/usr/bin/time` HWM |
|---|---:|---:|---:|
| baseline | 11.730 ms | 14.75 | 1,330,080 KiB |
| balanced-private | 7.573 ms | 39.85 | 1,484,212 KiB |
| grouped, g=4 | 5.208 ms | 39.44 | 1,351,936 KiB |
| grouped, g=8 | 4.304 ms | 41.70 | 1,382,912 KiB |
| grouped, g=16 | 3.997 ms | 43.78 | 1,347,752 KiB |

### 7.3 N=9 大维数 direct 与 clean gate

N=9/00m 的矩阵维数为 `4,289,407`、`nnz=344,268,370`。已选 `g=8` 的独立同矩阵
AB/BA 验证得到相对 L2 `4.336e-16`、Hermitian defect `9.117e-15` 和 `1.996x` 配对
speedup。六配置独立进程、无缓存 clean gate 均为 exit 0、零 swap：

| kernel | matvec 中位数 | 有效核/48 | `/usr/bin/time` HWM | 总 wall |
|---|---:|---:|---:|---:|
| baseline | 213.269 ms | 19.56 | 10,051,036 KiB | 152.07 s |
| balanced-private | 142.096 ms | 41.74 | 10,056,980 KiB | 40.05 s |
| atomic-split | 115.761 ms | 41.32 | 9,934,904 KiB | 38.49 s |
| grouped, g=4 | 142.720 ms | 37.71 | 9,953,608 KiB | 39.95 s |
| grouped, g=8 | 103.492 ms | 39.08 | 9,946,892 KiB | 38.92 s |
| grouped, g=16 | 109.010 ms | 36.85 | 9,946,332 KiB | 39.50 s |

`g=8` 的 matvec 相对 baseline 快 `2.061x`；包含 dynamic Confs/Basis shim 的完整 probe
总 wall 快 `3.907x`，HWM 相对 baseline/balanced 分别低 `1.04%/1.09%`。总 wall 的
3.907x 不能单独归因于 grouped matvec：workspace 同时受动态 Confs 等已验证优化影响。

### 7.4 N=6/7 本征态门

baseline 与 grouped 都用同一当前 generator identity 求 128 态，只发布完整的前 96 态。
逐列本征矢不作为比较对象；比较能谱、标签、简并簇 projector/principal angle 和 Ritz
残差：

| N | 最大谱差 | 最大 principal sine | grouped 最大 H residual | 判定 |
|---:|---:|---:|---:|---|
| 6 | `2.220e-16` | `2.980e-8` | `7.638e-13` | passed |
| 7 | `5.551e-16` | `6.664e-8` | `4.378e-9` | passed |

全部数值门均远低于 `spectrum=1e-9`、`principal sine=1e-6`、`residual=1e-6`。因此在
已经验证的 N=6/7 安全低能子空间与 N=8 direct matvec 范围内，新优化与原高精度结果
一致；N=9 direct matvec 也保持机器精度一致。没有证据支持把结论外推到被排除的
97--128 高能 oversolve tail 或未测试的 N=9/10 完整 grouped 本征求解。

### 7.5 缓存生命周期

成功比较后删除本轮 baseline/grouped 四个 `.fitzec` 缓存 `96,511,992` 字节，并删除
历史已通过比较、且不再使用的六个 N=6/7 测试缓存 `144,768,017` 字节；合计
`241,280,009` 字节。失败的首次比较只因 generator identity 不匹配；诊断后在修正重算
前已删除失败输出。N=9 direct/clean probe 不生成数值缓存；一次 Julia 环境路径错误也在
完成诊断后、修正重跑前删除。保留的是 comparison TOML、完成标记、时间/资源收据和不可变
操作清单。
