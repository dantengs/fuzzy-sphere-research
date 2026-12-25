# xnode v0.0.2：本地数据、本地计算的分布式求解原型

2026-10-15。接续 `../xnode_v0.0.1`，实现对象是 Tcc v0.2.7 的两段复合算符。生产 Tcc 源码未修改。

已经实现 owner-computes：每个进程仅存自己的 Krylov 向量片段和所需段算符切片，由这个进程的线程计算自己的输出。不是把其他节点仅当作内存存储。当前通过本机两个独立操作系统进程的端到端测试；集群 MPI/UCX/IB 尚未实测，本版本不能直接标为 N12 生产可用。

## 执行路径

1. 一次性准备：读取/构建 Tcc 算符，分别估算 `row1`、`row2` 的逐 rank 内存；拒绝不符合预算的方案，在可行方案中选择最大 rank payload 较小者。
2. 按 rank 顺序写出独立 `.jls` 分片；一次只额外构建一个 rank 的副本。分片含所需矩阵的实际副本、通道/切片描述，不含原始算符、完整段基底或视图引用。manifest 最后写出，附分片 SHA-256、源代码摘要、Julia 版本与物理参数。
3. 在全新求解进程里，每个 rank 只读取自己的分片。建议每 CPU socket 一个 rank，CPU 绑定后以 localalloc 放置内存；各 socket 内如有多个 NUMA 域仍需测量，不能假设一个 socket 就是一个 NUMA 域。
4. 每次作用先 Allgatherv 收集一份输入向量，再重排为原通道顺序；本地线程只计算自己的 tile。没有完整输出向量，也没有输出向量的跨节点求和。
5. KrylovKit 使用 `DistVector`：dot/norm 做集合归约，scale/add 只操作本地片段。所有迭代向量都沿用同一份分区。正交化会产生随 Krylov 维数增长的标量归约，不能理解为整轮正交化只有一次通信。
6. 本征向量也按 rank 保存，避免在根进程集中存储结果。MPI runner 检查 residual 与正交性，任一 rank 遇到致命错误会 Abort，避免其他 rank 留在 collective 中。

完整输入缓冲在每次作用中复用，不是给每个 Krylov 向量都分配一份全局副本。

## 两种精确切法

通道按列主序表示为 `m2 × m1` 矩阵，原作用为 `A2 * X * transpose(A1)`。

| 方向 | 本地输出 | 本地收缩 | scratch 元素数 |
|---|---|---|---|
| row1 | `Y[:,J]` | `A2 * (X * transpose(A1[J,:]))` | `n2 * length(J)` |
| row2 | `Y[I,:]` | `(A2[I,:] * X) * transpose(A1)` | `length(I) * n1` |

row2 的计算代价按新收缩顺序重新计算。布局使用矩形描述，不构造长度为 D 的索引表。零代价通道仍有完整所有权；允许某个 rank 没有输出元素。原核使用普通 transpose，这里保持相同约定，包括复数情形。

算符按“同一个原始矩阵对象 + 完全相同的行区间”去重；重叠但不相同的区间尚不合并。划分启发式均衡工作量和向量长度，随后检查实际切片 payload；这不是最优内存分区算法，也不保证任意模型均能完美均衡。

## 内存预算

`prepare.jl` 以 `3*krylovdim + 2*nev + 8` 预留本地向量槽，并另计一个输出向量。3 倍 Krylov 留量用于覆盖重启等额外副本，是保守建模而非证明的 RSS 上界。每 rank 显式计入：

- 去重后的算符切片；
- 两个完整输入缓冲：rank 顺序收集缓冲 + 原始通道顺序缓冲；
- 每个本地 worker 的 GEMM scratch；
- 本地 Krylov、Ritz、残差和工作向量留量。

默认仅将 rank 内存额度的 80% 用作规划上限，再扣除 runtime reserve。运行时再加上实际分片对象 `summarysize` 检查。Julia GC、MPI 注册缓存、BLAS、操作系统等开销仍须通过目标节点 RSS 实测校准；预算不是操作系统强制限额。

**准备阶段仍需完整算符。** 本版解决的是迭代求解时的分布式驻留，尚未实现从段基底直接分布式构建算符。准备时至少有完整库/基底 + 一个 shard + 序列化开销，不能把每 rank 预算误当成准备峰值限制。大 N 应在容量足够的准备节点完成这一步，随后启动全新的 shard-only 求解进程。

当前使用完整空间，未实现交换宇称约化；不能套用 v0.0.1 的 `(s,s)` 半空间估计，也不能直接沿用“2 台够 N12”这一旧估计。需要对本实现、实际 k、线程数和预算重新算表。

## 已完成验证

| 验证 | 结果 |
|---|---|
| 分区/内核单测 | 1,677 项通过；实数/复数、两种切法、1/2/5/40 rank、空 rank、去重、预算与源对象独立性 |
| 分布式向量/KrylovKit | 88 项通过；包含不均匀与空 rank 的并发 collective 求解 |
| 真实双 OS 进程 | 51 项通过；只加载各自 shard，运行 DistributedAction 和未修改的 eigsolve |
| 双进程 row1 | 本地维数 `[15,15]`，总维数 30，残差 `1.8742e-14` |
| 双进程 row2 | 本地维数 `[18,12]`，残差 `1.6458e-14`；两种切法正交误差均 `<1e-14` |
| 真实 Tcc N=4 | 3 个 pair、L=0/1、两种切法、1/2/3 rank；最坏相对作用误差 `1.391e-16` |
| 真实 Tcc N=5 | 相同覆盖，最坏误差 `2.409e-16`；12 维块 eigsolve 残差 `6.801e-15` |
| prepare CLI | N=5 `(0,1) L1`、D=62、2 rank，各 31 元素，成功生成分片 |

双进程测试用 Julia Distributed/RemoteChannel 测试传输层，**不是 MPI 或 IB 性能测试**。N4/N5 的多 rank matvec 比对在单进程中逐 rank 重组；它们与双 OS 进程测试是不同证据。原始测试结果与运行命令见 `results/validation_20261015.md`。

## 本地复现

本地 `env/Manifest.toml` 是 Windows 工作区验证环境，含现有 FuzzifiED 和 KrylovKit 的绝对路径，不可直接作为集群环境复制。使用 Julia 1.10.12、已有 `.julia-depot`，`--compiled-modules=no` 可避免不同版本预编译缓存干扰。

```powershell
$env:JULIA_DEPOT_PATH='E:\CodeXFiles\fuzzy sphere计算优化\.julia-depot'
$jl='E:\CodeXFiles\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
# 以下命令在 xnode_v0.0.2 目录执行
& $jl --startup-file=no --compiled-modules=no --threads=4 --project=env test/runtests.jl
& $jl --startup-file=no --compiled-modules=no --threads=2 --project=env test/tcc_integration.jl 5
& $jl --startup-file=no --compiled-modules=no --threads=1 --project=env test/process_tests.jl
$env:TCC_SRC='E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\Tcc_v021\Tcc_v0.0.1\src\Tcc.jl'
& $jl --startup-file=no --compiled-modules=no --threads=2 --project=env bin/prepare.jl example_N5.toml
```

prepare 拒绝覆盖现有输出目录；再次运行应在配置中指定新的目录。多进程测试会启动并清理自己创建的两个本机进程，需要允许 localhost socket。

## 集群对接（文件已准备，未执行）

指定对话“梳理集群 InfiniBand 信息”的最新完成记录显示：12 个节点基础软件验收通过，公共模块为 `mpi/ib-base-20261014`（OpenMPI 4.1.1 + UCX 1.19.1），新登录会话 memlock 为 unlimited；尚未做跨节点测试，NFS 仍走 1 GbE。Slurm 作业内限制仍需再次验证。

MPI 数据可以直接走 UCX/verbs，NFS 是否已迁移到 IPoIB 是另一条路径。启动器限制 `UCX_TLS=rc,sm,self` 并指定健康 HCA，避免用 TCP 数据路径掩盖 IB 失败；这仍不等于已证明吞吐达到 95.5 Gb/s。NFS 读取分片仍会受千兆网络限制，可后续将分片预置到各节点本地存储。

`mpi_env/Project.toml` 是独立求解环境，无 FuzzifiED 依赖；在目标集群安装并固定 Manifest 后，加载公共 MPI module，配置 MPI.jl 使用同一系统 OpenMPI：

```bash
source /etc/profile.d/modules.sh
module use /cluster/addons/ib-base-20261014/modulefiles
module load mpi/ib-base-20261014 julia/1.11.7
julia --project=mpi_env -e 'using Pkg; Pkg.instantiate()'
julia --project=mpi_env -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
# 重新启动 Julia，确认实际链接的实现
julia --project=mpi_env -e 'using MPI; println(MPI.Get_library_version())'
```

系统 MPI 配置依照 [MPI.jl 官方配置说明](https://juliaparallel.org/MPI.jl/stable/configuration/)；UCX transport/device 环境变量见 [UCX FAQ](https://openucx.readthedocs.io/en/master/faq.html)。集群 prepare 端需在已有 Tcc 环境增加 VectorInterface，并用同一 Julia 版本生成分片；Windows 1.10.12 的演示分片不会被 1.11.7 runner 接受。

已有 Slurm allocation 必须明确请求每节点 2 个 task 和每 task 的 CPU、内存。设置并导出 `XNODE_ROOT`、`XNODE_ENV`、`XNODE_SHARDS`、`XNODE_OUTPUT`、`XNODE_THREADS`，再执行 `bash bin/launch_allocated.sh`。脚本只使用现有 allocation，不提交任务。每 socket 一个 rank；rank_entry 在每个节点检查历史健康口当前仍是 ACTIVE/4X EDR、作业 memlock 为 unlimited，然后 localalloc 启动 Julia。未知节点必须显式指定已验证的 HCA。

## 尚待完成的生产验收

1. 同节点 MPI 两 rank，再做跨节点 MPI 小 N：比较单机结果、残差、正交性与空 rank 行为，验证 libmpi/PMIx/UCX 配套。
2. 测实际 Allgatherv 和 Hψ 用时、HCA 计数器、RSS 与 NUMA 布局，再算 N12 新的容量/通信表。点对点 95.5 Gb/s 不能当作 Allgatherv 实测。
3. 实现交换宇称约化，并接入 C2 标签、简并子空间处理、targets/KK/OPE 及生产 checkpoint。当前只输出 H 的已验证 eigenpairs，不认证谱完整性或简并重数。
4. 分布式/流式算符准备、重叠切片合并与更强的内存感知分区，进一步降低准备峰值和重复算符。

这轮没有连接集群、改系统配置或提交作业；没有恢复以前被要求暂停的集群诊断。
