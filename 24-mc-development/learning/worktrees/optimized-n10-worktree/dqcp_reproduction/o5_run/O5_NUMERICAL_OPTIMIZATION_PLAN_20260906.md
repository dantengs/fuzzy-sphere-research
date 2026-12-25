# O(5) vector model 数值优化与 N=6,7 测试计划

> 2026-09-07 修订：核心分层、同 N 子模块并发和向 N8--N10 的推广以
> `O5_TIERED_PARALLEL_OPTIMIZATION_PLAN_20260907.md` 为准。该新方案取代本文
> 第 6 节和第 11 节的旧核心矩阵；本文的固定数值合同和历史执行记录继续有效。

状态：N6-oversolve-diagnostic-required；N7-production-blocked
日期：2026-09-06
项目状态版本：`o5-opt-n67-20260906-v1`

- 实现分支：`codex/o5-n67-numerical-optimization`。
- 执行边界：数值求解、比较器和资源验收全部在集群运行；本地只维护代码、
  计划、不可变部署清单和提交控制。

## 1. 固定计算合同

- 模型：ordinary O(5) vector model，六个 flavour。
- 填充：`Ne = Norb = N`。
- Hamiltonian：`density - U1*gradient + h1*field`。
- 固定参数：`U1=0.197`，`h1=-0.0985`。
- 能标：`scale=current`，current gap 归一化到 `Delta_J=2`。
- 分析窗：`scalar_delta_max=4.2`。
- 求解器：`eig_tol=1e-8`，`ncv=0`，并记录实际 `ncv`。
- 本轮只允许 `N=6,7` 的工程测试。
- 所有输出均为 benchmark / numerical diagnostic，必须保持
  `physical_accepted=false`，不得自动进入物理外推。

## 2. 不可破坏的输入与边界

当前 N10 eigencache 身份绑定下列数值源。N=6,7 优化测试不得修改它们：

- `o5_fitzpatrick_generator.jl`
- `o5_fitzpatrick_eigencache.jl`
- `o5_fitzpatrick_hotstart.jl`
- `o5_vector_scan.jl`

本地工作树可包含这些文件的后续版本，但本轮计算必须执行 immutable
`fitz_f7e1013` 内的字节，并以该 snapshot 自身的 `snapshot.sha256` 和文件 SHA
为准；不得把本地 HEAD 的 SHA 当作远端 immutable snapshot 的 SHA。

优化实现使用独立 sidecar driver、新 run root、新 schema/provenance。不得修改、
覆盖、迁移或弱化现有 N10 cache identity、marker、receipt 或 payload。

## 3. 优先级

1. 降低峰值内存。
2. 提高单节点物理核心利用率和端到端速度。
3. 在更多核心和同一 N 多模块并行时仍降低聚合峰值内存。
4. 若现有语言/后端无法达到资源门槛，先迁移窄热点，再考虑分布式后端。
5. 真正跨节点、单-sector MPI 最后实施。

## 4. G0：基线与测量合同

所有优化必须与未修改的参考路径比较。至少记录：

- source/runtime/Manifest/cache identity 和完整数据 SHA-256；
- node、CPU mask、socket/NUMA 拓扑；
- allocated CPUs、Julia/BLAS/native/OpenMP 线程；
- phase wall time、user/system CPU time；
- cgroup `memory.current`、`memory.peak`、swap/OOM 事件；
- process `VmHWM` 或等价值；
- cache read/write bytes、NFS throughput 和 major faults；
- basis dimension、请求/返回态数、实际 `ncv`、H/L2/C2 residual；
- K2/projector、generator、OPE 与现有接受标志。

cache-only point 与 cold eigensolve 必须分开报告。cache hit 路径跳过 H/ARPACK，
不能用于推断冷求解线程缩放或 Krylov 内存。

## 5. M：峰值内存优化

### M1：sector-pair 生命周期拆分

新增独立 sidecar 后处理器；每个大步骤使用短生命周期进程：

1. `11m` current：只保留能量、标签和诊断。
2. `00p/00m`：generator 候选矩阵、singlet 投影与必要 anchors。
3. `10p/10m`：vector 通道矩阵。
4. `20p/20m`：tensor-2 通道矩阵。
5. `00p->10p`、`10p->20p`：OPE transition matrices。
6. 小型 coordinator 在系数空间完成 generator fit、K2 投影和 OPE。

每个 pair worker 发布 provenance-bound derived bundle 后退出，由操作系统释放
Julia/native 内存。不得先加载全部七个 sector 再声称完成 pair-wise 优化。

当前 raw-state accounting：六个长期驻留 sector 约 `97.345 GiB`，加临时
`11m` 后约 `103.485 GiB`；最大 `00` pair 约 `50.900 GiB`。这些只是态向量
下界，不是 RSS 预测。M1 的初始工程目标是在相同线程设置下使实际 cgroup peak
下降至少 30%。

### M2：删除复制与稠密 projected-state 常驻

- 消除 `scalar_k_projection` 的重复 `hcat`。
- 使用有界 panel 或复用连续 scratch 计算线性组合。
- 只为必要的 direct validation 暂时构造完整 projected vector。
- 常规 OPE 使用复系数与小矩阵 contraction。
- bundle 保存 source overlap Gram 和 full-space action norm 所需 image Gram，
  不能只保存 `X_target' O X_source`。

### M3：streaming/importer

只有 M1/M2 仍不能满足内存门槛时，才实现独立、版本化的 cache streaming
importer。它必须保留完整文件前后 hash、canonical basis 映射、所有态的 finite/
norm/label 检查和 block-Gram 正交验证。不得把 `mmap` 或只读 receipt 当作完整
consumer-side validation。

### M4：cold solver 内存

最后再处理 eigensolver 输出所有权和 `levels` 列复制。FuzzifiED 1.3 的
`dim x (nev+1)` 安全缓冲、`GC.@preserve` 与 `nev+2 <= ncv <= dim` 必须保留。
降低 `ncv` 或态数属于新的求解器身份，不是无条件内存优化。

## 6. C：多核 CPU 与 NUMA 优化

初期保持 Julia=1、BLAS=1，只有 native/OpenMP 使用多核，避免嵌套超额订阅。
对同一输入至少比较：

- 24 个物理核心，单 socket；
- 48 个物理核心，单 socket；
- 48 个物理核心，24+24 跨 socket；
- 96 个物理核心，48+48；
- 跨 socket 的 local/first-touch 与 interleave 内存策略。

每个 case 的 Slurm CPU 数、CPU mask、`OMP_NUM_THREADS`、`--num-th` 必须一致。
禁止只修改 `sbatch -c` 或只修改 OMP。先在 N=6 重复至少三次，再把最有希望
的两个配置用于 N=7。

建议放行门：

- affinity/placement 改动端到端稳定加速至少 10%；
- 48 到 96 核的目标 speedup 至少 1.4；
- 无 swap、OOM；若节点内核提供 PSI，则还要求无 full memory-pressure stall。
  若 PSI 接口在整个节点上不可用，结果必须显式记录
  `memory_pressure_gate=unavailable-kernel-interface`，不得声称已验证 pressure stall；
- residual、简并子空间和最终 observable 通过相同数值门；
- 同时报告墙钟、平均 busy cores 与 CPU-hours。

## 7. MC：同一 N 的多模块并行

### MC1：cold sector 并行

`00p/00m/10p/10m/20p/20m/11m` 是独立求解块，可作为不同 Slurm 作业分配
到当前空闲节点。每个 writer 必须使用独立 cache/output root：

```text
N 的七个 sector jobs
  -> per-sector hash/identity/numerical validator
  -> exact-seven accepted manifest
  -> read-only atomic merge
  -> point/postprocess
```

大型 cache write、完整 SHA 和 merge 使用受控 NFS lane。不得让并发 writer 共享
目录级 cache lock，也不得用 `afterany` 发布部分结果。

### MC2：derived pair/channel 并行

在串行 sidecar 通过后，可并行生成：

- `00`、`10`、`20` generator candidate bundles；
- `00->10`、`10->20` OPE bundles；
- current reduction。

第一步比较单进程 96 核与两个 socket-local `1 process x 48 cores`。两个进程
必须各自绑定独立 socket，并在绑定后创建 basis/加载数据，避免中央进程 first-touch
后复制。

并发由聚合资源模型控制：

```text
M_job = M_coordinator + sum(M_worker) + M_pagecache + M_margin
```

并发从 1 增到 2 的放行条件：

- 整个 job cgroup peak 至少保留 25% 内存余量；
- makespan 有可重复改善；
- NFS throughput、major faults、remote NUMA traffic 无不可接受恶化；
- 输出矩阵、Gram、K2、OPE 与串行路径等价。

失败时依次回退：并发 1、更小 panel、最佳低核配置、串行 NFS lane。

## 8. L：换语言/后端触发条件

只在测量表明现有路径无法达到目标时触发：

1. 保留 Julia 物理、sector、cache 和验收层；先把单个实测热点迁移到
   C/C++/OpenMP。
2. 热点必须占端到端时间或峰值至少 20%。
3. PoC 至少实现峰值下降 25%，或端到端加速 1.5 倍，且接口复制成本已计入。
4. 如果单-sector 的不可约 basis/H/Krylov/retained-state 内存仍超过节点预算的
   80%，再实现真正的分布式 ED backend。
5. 完整重写是最后选择。`N>=11` 时当前六-flavour 63-bit configuration 编码是
   独立的表示层迁移触发器。

## 9. MPI：最后阶段

跨节点同时运行不同 sector 是 workflow-level 并行，不是单-sector MPI。当前
Basis、OpMat 和 native ARPACK ABI 都是单进程全量对象；简单增加 `--ntasks`
会重复计算。

真正 MPI 必须依次通过：

1. N=4/6、同节点 2-rank matvec/eigensolver 正确性原型；
2. Hermitian 下三角存储、全局 dot/norm、residual、简并子空间验收；
3. 每 rank 与节点聚合内存实测下降，rank 0 不持有全量矩阵；
4. 双节点通信量、collective 开销和失败发布协议；
5. 最后才扩展到 N=9/10 最大 sector。

## 10. 数值与发布硬门

- 完整 model/sector/basis/source/runtime/cache identity 一致。
- cache-only replay 必须全部 hit 且 eigensolve 为零。
- H residual 满足 `max(100*eig_tol,1e-9)`；同时保留现有 norm、Gram、L2/C2、
  generator conjugacy、window、projection 与 threshold 门。
- 简并态比较 projector/principal angles，不比较任意 solver columns。
- 复 OPE 同时保存 direct amplitude 与 coefficient contraction，并做相位不变性验证。
- 任意 hash、identity、marker、ordering 或 threshold decision 不一致均 fail closed。
- 失败产物隔离保留，不覆盖已验证结果。
- 所有 N=6,7 输出最高只能标记到相应 numerical diagnostic 等级，始终保持
  `physical_accepted=false`。

## 11. N=6,7 第一测试波

### 11.0 基础设施 shakedown

独立提交复核要求完整 fanout 在增强 cgroup/NUMA 遥测、重复样本和跨核心
子空间比较后再放行。因此第一次集群执行只提交两个有依赖的冷求解：

1. N=6、`00m`、48 native threads、fresh cache；
2. N=7、`00m`、48 native threads、fresh cache，依赖 N=6 的作业内置 sector gate
   成功。

这两个 shakedown 只验证 runtime、冷 eigensolve、cache identity/hash、资源日志、
`afterok` 和 fail-closed 发布路径。它们不构成核心缩放、内存优化或同 N 多模块
并行结论。完整第一波只有在 shakedown 通过且遥测/比较 gate 补齐后才提交。

2026-09-06 的 `shake-20260906b` 已通过：

| N | 作业 | cores | cold | max H residual | process max RSS |
|---:|---:|---:|---|---:|---:|
| 6 | 537 | 48 | 是 | `2.05e-10` | `686956 KiB` |
| 7 | 538 | 48 | 是 | `1.21e-11` | `766820 KiB` |

两项均为 scheduler `COMPLETED`、`exit_code=0`，sector gate 与 cache/JSON SHA
有效，且保持 `physical_accepted=false`。第一轮 `shake-20260906a` 因操作脚本把
本地源 SHA 误用于远端 immutable snapshot，在 source-verification 阶段提前失败；
未进入数值子进程、未产生可用 cache，失败目录保留用于审计。

### 11.1 完整基线矩阵

完整矩阵固定为 57 个 held-transaction Slurm 作业、50 个独立 numerical case：

- 每个 N 先运行一个 48-core `00m` pilot，再经独立资源/数值 gate 放行；
- `00m` cold 对 `24/48/96` cores 各运行 3 个 fresh-cache repeats；
- 其余六个 sector 在 48 cores 各运行一次；预先指定 `00m/c48/r1` 参与
  exact-seven merge；
- merge 后的只读 cache-only point 对 `24/48/96` cores 各运行 3 次；
- 每个 N 的 matrix gate 比较能谱簇和 principal angles、point/Gram/K2/OPE
  等价性、资源门和重复统计；N=7 的任何数值作业都以 N=6 matrix gate 为祖先；
- 最后运行 cross-N final gate。若三次 wall-time 的 CV 超过 5%，数值结果可保留，
  但不得形成性能选择；48→96 cold speedup 目标为至少 1.4。

cold writer 和 merge 通过 `afterok` 构成全局单 NFS 重型写入链。每个 writer
使用独立 root；point reader 只在 merge 完成后读取只读 merged cache，可在相同
AMD 9755 节点族上并行。所有作业先 held 提交；只有 57 个 job 的节点、CPU、
依赖和禁用目标复核通过后才整体 release。任一中途提交错误都会写
`submission_incomplete` receipt 并只取消本波次仍 held 的新 job。

第一波只包含能区分主要瓶颈的有限 case：

1. 未修改参考路径的 N=6 cold/cache replay 与 point baseline。
2. N=6 的 24/48/96-core 三重复基线和 exact-seven cache。
3. N=6 matrix gate 通过后，运行同构的 N=7 三重复基线和 exact-seven cache。
4. 基线确定后，再进入 M1 内存 sidecar 串行 pair prototype 与 MC1/MC2 模块并行；
   这些优化使用独立后续波次，不与基线作业混写结果目录。

本波不运行 N10、不释放 fine、不自动扩展 sweep、不启动真正 MPI。

## 12. 集群执行记录

- `shake-20260906g` 的 N=6/N=7 48-core cold pilot（jobs 646/647）均通过
  sector 和资源门；无 swap/OOM，物理核心数、单 socket affinity 与 32 GiB
  cgroup 限额均经收据验证。节点内核不提供 memory PSI 接口，已显式记录为
  `unavailable-kernel-interface`。
- `full-20260906c` 完成了 N=6 pilot/resource gate、九个 `00m` cold repeats、
  六个 production sector、exact-seven merge 和九个 cache-only point 数值计算；
  point 均为 seven-cache hit、zero eigensolve，实际产物位于各自 `point/` 根。
- 该波九个 point 的作业级 receipt 最初被集群 Python 3.9 缺少标准库
  `tomllib` 阻断，N=7 未启动。旧波次依赖阻塞作业 764--793 已精确取消，
  已完成的 N=6 数值产物保留为审计证据。
- operations 现包含受限、fail-closed 的 Python 3.9 TOML 子集解析器；它已在
  集群上对九份真实 N=6 projection TOML、projected-state CSV 和 generator/OPE
  CSV 完成回归。比较跳过纯性能字段，并以 projector、谱和 projected-state
  不变量代替有任意整体符号/相位的 projected-eigenvector 坐标。
- `full-20260907d` 再次完成全部 N=6 数值 case，但 matrix gate 的 Julia
  子空间比较进程未继承共享 `JULIA_DEPOT_PATH`，因而在加载 FuzzifiED 前失败；
  N=7 仍未启动。该环境失败与数值、内存、OOM 无关，失败根与日志继续保留。
  gate 运行时现已显式固定共享 depot、Julia=1 和 BLAS=1。
- 对同一批 N=6 cold cache 补做真实动态比较后，c48/r1 与 c24/r1 在能量
  `0.5426779303569496--0.5426779303569497` 的第 80--83 个态出现四维子空间
  `sin(theta_max)=0.627647892286146`。两侧四态均标为
  `(ell=3,L2≈12,C2≈10)`，H/L2/C2 residual 合格；比较器已先做 QR 并比较
  projector，因此这不是任意相位、列置换或同一四维空间内部旋转。
- 该结果必须登记为 `cold_cache_subspace_reproducibility=false`，而不是 cache
  corruption。旧比较器的相邻-gap `1e-7` 聚类也与 solver repair 的
  cluster-minimum/full-diameter `1e-9` 规则不一致；新比较合同将用两份 cache
  的联合能量分区，并在每个能量块内按 `(ell,L2,C2)` 再分块，保存全部主角
  奇异值、projector 范数、union rank、相邻能隙以及单线程 canonical H/L2/C2
  复核。`principal_sine<=1e-6` 不得放宽。
- 下一步不再重放 57-job full wave。先运行隔离的 oversolve 诊断：N=6 的
  `00m` only，`c24/c48 × nstates=112/128`，fresh roots、三条独占节点 lane，
  禁止 merge/point，并交叉检查 112↔128 与 c24↔c48 下完整 joint-label
  projector 是否稳定。三条 lane 固定到 `example-node-384-1/2/3`，每个节点最多
  一个独占任务，因此最多三个 N=6/N=7 任务并行；求解请求内存聚合上限为
  96 GiB，同时仍禁止使用 `example-node-384-4`。只有这个 gate 通过，才能重新
  考虑生产缓存与 N=7 正式链。
- N=7 仅允许同构、隔离的 `00m` diagnostic（新 label/root，明确
  `diagnostic_only=true`、`optimization_approved=false`、
  `physical_accepted=false`）；不得接入 merge 或 point。任何正式下一波仍须
  使用新的不可变 operations digest、held transaction 和逐项资源复核。
- 隔离诊断 DAG 固定为 17 jobs：8 个 cold solve（每个 N 各 4 个）、8 个
  subspace compare（每个 N 的 c24:s112↔c48:s112、c24:s128↔c48:s128、
  c24:s112↔c24:s128、c48:s112↔c48:s128）和 1 个只读 index。solve 与
  compare 都在集群运行；8 个 solve 无相互依赖并以 N=6/N=7 交错顺序提交，
  每个 compare 只以本边的两个 solve 为 `afterok` 前置，index 精确依赖全部
  8 个 compare。所有 job 先 held，资源、节点、依赖和 fresh roots 精确复核后
  整体 release。任一 compare 失败必须阻止 index，且不会转入任何生产链。
- 此波 oversolve 的唯一实际 Julia runtime 固定为集群全局 module
  `julia/1.11.7`：每个 job 先执行 `source /etc/profile.d/modules.sh`、
  `module purge`、`module load julia/1.11.7`，然后只通过 PATH 中的 `julia`
  运行 preflight、solve 与 compare。保持共享 `JULIA_DEPOT_PATH`、Julia threads=1、
  BLAS threads=1、FuzzifiED=1.3.0。fresh cache identity 因此明确要求
  `julia_version=1.11.7`；任何 Julia 1.10.12 cache 都不属于本波身份。

### 12.1 N=6 诊断性能基线（`full-20260907d`）

这些完成 case 的 individual receipt 有效，但由于 science gate 失败，只能用于
定位瓶颈，不能宣布优化通过。三重复中位数如下：

| case | cores | wall (s) | user (s) | system (s) | max RSS (MiB) | cgroup peak (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| cold 00m | 24 | 23.862777 | 26.789327 | 0.651521 | 669.102 | 613.211 |
| cold 00m | 48 | 23.874080 | 26.913373 | 1.947169 | 659.445 | 603.504 |
| cold 00m | 96 | 24.102314 | 28.195261 | 7.199065 | 661.645 | 627.133 |
| cache-only point | 24 | 50.769423 | 51.284708 | 1.116418 | 1015.184 | 1091.859 |
| cache-only point | 48 | 50.660612 | 51.231422 | 1.244166 | 983.656 | 1040.078 |
| cache-only point | 96 | 50.632064 | 51.319684 | 1.781337 | 992.262 | 1200.070 |

这组小 N 端到端数据没有多核收益：cold 的 48→96 中位加速比仅 0.9905×，
point 的 48→96 约 1.0006×；96 核 cold 的 system time 还明显上升。平均忙碌
CPU 仅约 1.15/1.21/1.45（cold 24/48/96），说明当前端到端 wall 主要受串行
初始化、I/O 和后处理控制，而非这约 0.8--1.1 s 的 eigensolve。该结论不能
外推 N=10，但直接支持“先拆分阶段和模块，再增加核心数”的优化顺序。

### 12.2 N=6,7 并行 oversolve 诊断（`parwave-20260907a`）

2026-09-07 使用 operations
`fitz_f7e1013_n67over_c2be705e7ab0de1a`（manifest SHA-256
`c2be705e7ab0de1a291e0f200b83e919c0a189d936ad5dcb6f2244684a13acb0d`）
提交了一次、且仅一次 17-job held transaction。实际 job ID 为 885--901；
8 个 solve、8 个 pairwise compare 和 1 个 index。所有作业使用全局
Julia 1.11.7 module、共享 depot、Julia threads=1、BLAS=1、FuzzifiED=1.3.0。
求解只使用 `example-node-384-1/2/3`，每个作业独占节点，最多三个同时运行；
首批 885/886/887 在同一时刻分别运行 N=6、N=7、N=6，证明本波实际执行了
跨 N 并行，而不是串行排队。solve 请求 32 GiB，三并发总请求上限 96 GiB。

8 个 cold solve 均为 `exit_code=0`，oversolve/resource gate 全部通过，swap peak
和 OOM-kill delta 都为 0。内核不提供 memory PSI，因此该项仍记为
`unavailable-kernel-interface`。RSS 与 cgroup peak 是不同记账口径，分别保留：

| N | cores | states | eigensolve (s) | wall (s) | average busy CPU | max RSS (MiB) | cgroup peak (MiB) | max H residual |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 24 | 112 | 0.924042 | 29.276021 | 1.143 | 656.56 | 854.39 | `1.51e-11` |
| 6 | 48 | 112 | 0.994643 | 29.291082 | 1.199 | 654.38 | 620.85 | `1.97e-10` |
| 6 | 24 | 128 | 1.628654 | 30.078659 | 1.160 | 666.51 | 862.25 | `9.92e-13` |
| 6 | 48 | 128 | 1.930468 | 30.099319 | 1.230 | 652.76 | 612.32 | `2.19e-11` |
| 7 | 24 | 112 | 8.929550 | 40.936232 | 2.151 | 835.22 | 1093.71 | `1.08e-14` |
| 7 | 48 | 112 | 9.182857 | 40.369922 | 2.262 | 796.04 | 850.32 | `6.53e-15` |
| 7 | 24 | 128 | 12.761860 | 45.143211 | 2.200 | 809.17 | 848.18 | `7.10e-15` |
| 7 | 48 | 128 | 13.115666 | 44.615053 | 2.305 | 857.23 | 895.77 | `5.88e-15` |

这些单样本不支持把 24 核增加到 48 核。N=6 的 112/128-state eigensolve
分别慢约 7.6%/18.5%，端到端 wall 基本不变；N=7 eigensolve 分别慢约
2.8%/2.8%，端到端只快约 1.4%/1.2%。平均忙碌 CPU 仅为约 1.14--2.30，
说明增加的核大部分仍未被有效利用。内存也没有随核心数稳定单调下降：部分
cgroup peak 下降，但 N=7/128 的 RSS 和 cgroup peak 均上升；在重复样本与
阶段化遥测完成前，不把这一波解释为内存优化。

8 条严格子空间比较全部 `exit_code=1`，index 901 因 `afterok` 保持
`DependencyNeverSatisfied`；没有 merge、point 或 physical acceptance：

| N | comparison | decisive failure |
|---:|---|---|
| 6 | c24:s112 ↔ c48:s112 | cluster 49 `sin(theta_max)=0.982613`, union rank 5 vs expected 3；cluster 52 `0.0009955`, rank 3 vs 2 |
| 6 | c24:s128 ↔ c48:s128 | joint cluster 49 dimension 4 vs 5，且不在短 cache cutoff |
| 6 | c24:s112 ↔ c24:s128 | joint cluster 49 dimension 3 vs 4，且不在短 cache cutoff |
| 6 | c48:s112 ↔ c48:s128 | joint cluster 49 dimension 3 vs 5，且不在短 cache cutoff |
| 7 | c24:s112 ↔ c48:s112 | cluster 46 `sin(theta_max)=0.364506`, union rank 5 vs expected 3 |
| 7 | c24:s128 ↔ c48:s128 | cluster 61 `sin(theta_max)=0.555399`, union rank 5 vs expected 3 |
| 7 | c24:s112 ↔ c24:s128 | joint cluster 46 dimension 3 vs 5，且不在短 cache cutoff |
| 7 | c48:s112 ↔ c48:s128 | joint cluster 46 dimension 3 vs 5，且不在短 cache cutoff |

因此 oversolve 没有消除 truncation/reproducibility 问题；相反，同核心
112↔128 states 仍在非 cutoff 簇发生维数变化，跨核心同深度也出现远超
`1e-6` 门限的 principal angle 或簇维数变化。单份 cache 的 H residual 合格
不能替代跨运行子空间稳定性。当前结论是 `cold_cache_subspace_reproducibility=false`，
所有产物继续保持 `diagnostic_only=true`、`optimization_approved=false`、
`physical_accepted=false`。

独立数值复核给出整体 FAIL（资源/solve PASS、数值复现与优化批准 FAIL，
置信度 0.98）。它进一步指出，名义 target=48 自身切穿简并簇：N=6 涉及
states 48--49，N=7 涉及 states 47--49；因此不能用“前 48 个 solver columns”
作为闭合物理窗口。

下一步停止盲目增加 core/state 数，也暂不重算。先复用现有 8 份 cache 做
target-scoped 比较，比较到包含第 48 态的最后一个完整联合能簇（至少到
state 49），并让比较器累计全部失败而不是在第一个维数失配处中止，同时把
目标窗口以外的尾部失败单独报告。若低能完整窗口仍失败，再只用当前更经济的
24 核，对同一 core/state 做至少三次固定初始子空间/seed 与三次受控变 seed
重复；同时落盘不稳定 cluster 的能量间距、ARPACK 收敛信息、`ncv` 和简并
修复前后 projector，以区分随机初值、Krylov 收敛和简并分类。只有稳定子空间
gate 通过后，才继续 M1 流式/分组内存原型和 MC1/MC2 多 sector 并行；真正
跨节点 MPI 仍维持最低优先级。
