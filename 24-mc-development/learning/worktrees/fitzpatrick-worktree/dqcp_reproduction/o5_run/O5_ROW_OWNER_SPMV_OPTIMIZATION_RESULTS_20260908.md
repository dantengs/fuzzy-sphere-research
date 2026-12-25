# O(5) grouped-reuse 非 MPI 优化结果

日期：2026-09-08

## 1. 结论

本轮 `grouped-reuse` 已通过本地实现门、集群 N=8/N=9 direct-matvec 高精度门、
48 物理核三路 clean-process 性能门，以及独立 cold N=6/N=7 完整本征求解等价门。
它是可选的单节点 OpenMP 路径，不替换站点 FuzzifiED JLL，也不包含 MPI/InfiniBand。

- **数值精度：direct matvec 通过。** N=8/N=9 相对 L2 误差为
  `2.1286110840775545e-16`/`2.2998980550813869e-16`，对称性缺陷为
  `6.6657777436359094e-18`/`2.8355744176549812e-18`，远低于
  `1e-12`/`1e-11` 硬门。
- **CPU 热内核：达到目标。** 48 核 matvec 利用率从 N=8 baseline 的 `16.56%`
  提高到 `83.25%`，从 N=9 的 `32.60%` 提高到 `87.44%`。
- **速度：达到目标。** clean median matvec 在 N=8 加速 `1.448x`，N=9 加速
  `2.714x`；相对 `grouped-atomic` 仍快 `1.058x`/`1.074x`。
- **完整本征求解数值等价：通过。** baseline/candidate 各自 fresh oversolve 128 态；
  N=6 比较完整 96 态，N=7 因第 96 态切断简并簇而自动扩展到完整 98 态。能谱最大
  绝对差为 `3.331e-16`/`4.441e-16`，简并子空间最大 principal-angle sine 为
  `2.581e-8`/`4.470e-8`，逐态 H/L2/C2 canonical residual 均通过 `1e-6` 门。
- **NUMA 结论：固定 one-socket close。** N=9 one-close 为 `60.292 ms`；one-spread、
  two-close、two-spread 分别慢 `36.395%`、`73.720%`、`81.986%`，即更高 STREAM
  带宽没有转化为更快的 scatter-atomic matvec。
- **热点行大缓存：校正后仍被门控否决。** v3 画像在与现有 scratch 等大的
  `240,206,792` bytes 上限内只能
  覆盖 `26.143%` 投影冲突，低于 60% 门；因此只保留默认关闭的 profiler，不实现
  hot-row privatization。
- **峰值内存：混合且边际，不能宣称普遍达到。** N=9 的 `/usr/bin/time` HWM
  相对 baseline 低 `0.994%`，相对 grouped-atomic 低 `0.115%`；N=8 则相对
  baseline 高 `1.84%`。复用并未缩小 grouped scratch，理论阶仍为
  `O((ceil(T/g)+1) dim)`。
- **跨节点 MPI：未实施、未测试。** 按本轮约束延期到 IB 可用后。跨节点是
  distributed memory；MPI shared-memory window 只能用于节点内。

当前晋级范围是“单节点、普通 O(5) six-flavour `Ne=Norb` 下的 opt-in 数值等价候选”。
这证明实现等价与可复现性，不是新的物理接受结论；比较报告仍显式保留
`physical_accepted=false`。

## 2. 不可变身份与资源

- 本地分支：`codex/o5-row-owner-spmv-optimization`
- 基线提交：`ddc7ea61226eb64b5bacf1536cefff6947728f98`
- Julia 快照：`fitz_f7e1013`，提交 `f7e1013eaf1b36450f4eb0c657a36cae3d7b4491`
- 最终 operations：`fitz_vecopt_reusefix-c2b5873779535fda`
- source id：`c2b5873779535fdaaf38b0216a96d43314addfc52eb934f0ff2ab4d526e8dec7`
- candidate library SHA-256：`bd717c230d15ef25e2c38041cf2c3569b4c59d42c5d8cdee8ed4517a1ede1a66`
- operations manifest SHA-256：`572937ac5bca2b00534e201fa00f4d21995f204a4ecd19834a86626c484bed82`
- 节点：`example-node-384-1`（N=8）和 `example-node-384-2`（N=9），每节点
  2 sockets × 128 physical cores，SMT2。
- clean topology：单节点 3 个独立 Slurm task × 48 physical cores，
  `--threads-per-core=1`、整节点独占；无 MPI、无 IB。
- 完整本征求解 operations：`fitz_vecopt_reusephys-9d5edc8bb2fe13f4`；最终 comparator：
  `fitz_vecopt_reusecompfix2-6042d59ff137d430`；确定性 auditor 所在快照：
  `fitz_vecopt_reusenumameasure-7f85a488e71ad862`。

独占分配记录为 512 logical CPUs，但 `ReqTRES=cpu=144`，srun step 是 3 tasks、每 task
48 CPUs。整节点独占用于隔离干扰，不表示每个进程使用 512 核。

## 3. 数值门

| job | N/sector | dim | nnz | relative L2 | symmetry defect | 结果 |
|---:|---|---:|---:|---:|---:|---|
| 1101 | 8/10p | 331,825 | 18,224,679 | 2.129e-16 | 6.666e-18 | COMPLETED 0:0 |
| 1100 | 9/00m | 4,289,407 | 344,268,370 | 2.300e-16 | 2.836e-18 | COMPLETED 0:0 |

两项都比较同一个输入向量上的原始 FuzzifiED real CSC matvec 与 `grouped-reuse`，并执行
有限性、相对 L2 和实对称 bilinear defect 硬门。验证 stderr 均为 0 bytes。clean
三路 checksum 也一致，但 checksum 只作完整性哨兵，精度结论以上述向量差为准。

## 4. 完整本征求解数值门

作业 1137/1138 分别以 baseline/grouped-reuse 对 N=6、N=7 各做 fresh 128-state
oversolve；最终 comparator 作业 1143 完成。比较器不逐列比较简并本征向量，而是在
共同完整能级簇上比较能谱、L2/C2 标签块、子空间 principal angles 和逐态 canonical
residual。请求前缀为至少 96 态，并用第 97 态以后证明边界：N=6 的第 96 态已是完整
边界；N=7 的 96→97 gap 仅 `1.11e-16`，故扩展到第一个共同完整边界 98 态。

| N | 加载态 | 接受完整态 | 能级簇 | max |ΔE| | max L2 label | max C2 label | max sin θ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 128 | 96 | 45 | 3.331e-16 | 1.066e-14 | 1.776e-15 | 2.581e-8 |
| 7 | 128 | 98 | 47 | 4.441e-16 | 2.487e-14 | 3.553e-15 | 4.470e-8 |

candidate 最大 canonical residual：N=6 为 H `5.007e-11`、L2 `9.212e-9`、C2
`2.385e-8`；N=7 为 H `5.713e-15`、L2 `1.350e-9`、C2 `4.812e-10`，均低于
`1e-6`。两侧 cache key 对 N=6/N=7 分别完全相同。确定性 fail-closed auditor 逐项检查
所有状态、簇覆盖、维数和标签块后得到 `passed=true`；独立复核结论为 PASS。

父 job cgroup peak baseline/reuse 为 `1,407,344,640`/`1,448,239,104` bytes，reuse
高 `2.906%`；进程 HWM 在 N=6 为 `678,296`/`681,816` KiB，在 N=7 为
`835,076`/`861,056` KiB。因此完整求解同样不支持“峰值内存普遍下降”。审计 JSON
SHA-256 为 `cb222f9ff3ae555c0de4253eb2b37b11a0f537caacae136cc38fa97bdca5cd40`。

## 5. clean-process 性能与内存

每路为 fresh Julia process，warmup=3、repeats=31；三个 kernel 同节点同时运行。N=8
用 group=16，N=9 用 group=8。

| N | kernel | median matvec (ms) | effective cores | 48-core util. | process VmHWM (KiB) | time HWM (KiB) | process wall |
|---:|---|---:|---:|---:|---:|---:|---:|
| 8 | baseline | 7.004 | 7.95 | 16.56% | 1,276,920 | 1,217,044 | 31.38 s |
| 8 | grouped-atomic | 5.119 | 40.50 | 84.37% | 1,245,948 | 1,217,836 | 23.05 s |
| 8 | grouped-reuse | 4.838 | 39.96 | 83.25% | 1,274,156 | 1,239,424 | 23.03 s |
| 9 | baseline | 162.267 | 15.65 | 32.60% | 10,034,464 | 10,034,464 | 144.31 s |
| 9 | grouped-atomic | 64.200 | 41.13 | 85.68% | 9,946,172 | 9,946,172 | 41.07 s |
| 9 | grouped-reuse | 59.781 | 41.97 | 87.44% | 9,934,740 | 9,934,740 | 41.21 s |

| 比较 | N=8 | N=9 |
|---|---:|---:|
| reuse / baseline matvec speedup | 1.448x | 2.714x |
| reuse / grouped-atomic speedup | 1.058x | 1.074x |
| baseline -> reuse matvec time reduction | 30.93% | 63.16% |
| baseline -> reuse utilization | 16.56% -> 83.25% | 32.60% -> 87.44% |
| baseline -> reuse `time` HWM | +1.84% | -0.994% |
| baseline / reuse whole-process wall ratio | 1.36x | 3.50x |

N=8 self VmHWM 与 `/usr/bin/time` HWM 相差约 2--5%，N=9 则一致，因此 N=8 的小幅
内存差异不用于正向结论。whole-process 平均 CPU 仍只有 baseline/reuse N=8 的
1.88/2.44 cores、N=9 的 4.71/14.67 cores，说明 workspace、operator build、Julia
startup 和其他串行段仍限制端到端利用率。热 matvec 的 83--87% 不能替代完整工作流
利用率。

## 6. NUMA/带宽门

在 `example-node-384-1` 上固定 N=9/00m、group=8、48 个物理线程，分别测单/双 socket
与 close/spread。runner 从 `lscpu` 生成显式物理核 `OMP_PLACES`，STREAM 和内核都硬
检查 48 个唯一 CPU 及预期 socket 数。正式作业为 1158--1161；每格 1 次 warmup、3 次
计时。two-spread STREAM 首轮 sample CV 为 4.43%，按上限只追加作业 1163 的 2 次，
合并 5 次后 CV 仍为 3.40%，不再追加。

| placement | STREAM median (GB/s) | matvec median (ms) | matvec sample CV | effective cores | parent cgroup peak (bytes) |
|---|---:|---:|---:|---:|---:|
| one-close | 216.364 | 60.292 | 0.365% | 41.824 | 10,215,235,584 |
| one-spread | 373.209 | 82.235 | 0.347% | 39.858 | 10,219,585,536 |
| two-close | 260.049 | 104.739 | 0.956% | 41.786 | 10,217,459,712 |
| two-spread | 643.009 | 109.723 | 0.368% | 40.206 | 10,223,939,584 |

相对 one-close，另外三格分别慢 `36.395%`、`73.720%`、`81.986%`。更高 STREAM
带宽对应更慢的 matvec，说明当前限制不是单纯可持续 DRAM 流带宽，而更符合 scatter
atomic、cache coherence、CCD/socket 局部性与矩阵 first-touch 的组合限制。集群没有
可用 perf/LIKWID/PCM；`236.94/173.71/136.39/130.20 GB/s` 只是按算法访存量除以
时间得到的模型值，报告显式标记 `hardware_counter_measured=false`，不能称作实测
DRAM traffic。四格 cgroup peak 最大差仅 `0.0852%`，NUMA placement 没有解决峰值内存。

因此当前部署建议是 **one socket + close + socket-local first touch**；不把线程 spread
到 CCD 或第二 socket。不可变 measurement source id 为
`a77305576ed29d1584ff6f092127237bbd2e299ef1f10d32dfb38a3606b99207`，两次扩展 source id
为 `decfc8e2523ec1666cc6fe13ddff47d40bffbff7b9077fa9ae98f7dca260d62a`。

## 7. 热点行画像与 no-go

独立 B2 复核只选择“先画像、后决定”一个代码方向。最终 opt-in
`fuzzified_vecprod_profile_hot_rows` 使用 `whole-column-group-aware-v2`：按生产内核完整
CSC 列区间确定 writer，只在共享同一 `group_forward` 的线程组内累计
`group_updates * (group_writers - 1)`，排除对角旁路和跨组伪冲突。生产
`grouped_reuse` 先记录实际 OpenMP team；画像请求线程数与实际 team 不一致时 fail
closed。它只分配画像 metadata，`arithmetic_changed=false`，默认关闭，也没有实现
hot-row privatization。

最终真实 N=9/00m one-close 作业 1215 使用 48 个物理核、group=8。实际矩阵为
`dim=4,289,407`、`nel=344,268,370`；`requested_threads=threads=actual_threads=48`，
`team_match=true`。计数满足
`diagonal_entries + atomic_updates = 4,289,407 + 339,978,963 = nel`。在
`240,206,792` bytes 上限下选择 580,857 行，投影 scratch 为 `240,206,716` bytes，
但校正后的 score coverage 仅 `26.1425348%`，update coverage 为 `17.2609162%`，
低于 60% 资格门。因此正式结论仍为
`decision=do-not-implement-hot-row-privatization`，没有申请或分配大 hot buffer。画像
metadata 为 `205,891,536` bytes，只在显式 profiling 作业中存在。

画像代码通过严格 GCC、全 synthetic、focused、ASan/UBSan、本地 112-test 回归和
集群 Valgrind Memcheck。作业 1197 验证 cpuset-aware 48-physical-core one-socket
绑定；作业 1211 的 Valgrind 为 0 errors、0 definite/possible loss。最终 DSO 又以
作业 1217 通过真实 N=9 direct 门：relative L2 `2.279e-16`、symmetry defect
`2.879e-18`，门限分别为 `1e-12`/`1e-11`。不可变 source id 为
`f876aa12e43a44af106bcd8b74effbde811d9a54675b19d9feabb4bae0594cc9`，library SHA-256
为 `67f8c51dc4e331d5266958f538332ecb66f730f2b13069adf6d2753ae4a1d6e8`。

作业 1213 因 `example-node-384-3` 缺少 `julia/1.11.7` modulefile，在 STREAM/probe 前
退出；诊断凭据保存于 `hotprofile-v3-job1213-module-diagnosis`，失败结果根在修正重跑
前按规则删除。成功证据保留在 `hotprofile-v3-n9-profile-f876aa12-20260909-r2` 和
`hotprofile-v3-n9-accuracy-f876aa12-20260909`。

最终独立只读复核为 **APPROVE**，没有 P0/P1。复核确认 profiler 与生产列分区、
组共享 buffer、对角旁路和实际 team provenance 一致，并确认 direct matvec 机器精度
一致不能外推为逐位一致、任意输入一致或新的物理接受。

## 8. 编排修正与清理

首轮 clean job 1102/1103 暴露 `sbatch --ntasks=3` 不会自动把 batch script 启动三次；
它们只生成 baseline，诊断后删除精确的 10 个错误输出。第一版修正 1108/1109 又暴露
本站 batch step id 为 `-5`，两项在数值程序启动前 exit 2；诊断后删除精确的 4 个调度
错误输出。最终 runner 由 `-5` batch step 显式执行 `srun --exact --ntasks=3 ...`，
job 1111/1121 均 COMPLETED 0:0，所有 kernel stderr 和 Slurm stderr 为 0 bytes。

本地最终完整 `o5_run` 回归 112/112 通过、6 skipped；成功后 `.full-test-tmp` 已删除。失败
回归留下的 5 个 `o5_run/tmp*` 在诊断后、修正重跑前删除。远端无 `.staging` 或
`*.tmp`，build synthetic 临时库已在成功构建后删除。本轮 probe 不生成矩阵或本征
cache。跨工作树审计另删除了主工作树和 N11 census 工作树中两处可再生
`dqcp_analysis/__pycache__`；不可变部署和成功结果属于复现实验链，不按缓存删除。

最终独立只读复核为 **APPROVE**：speedup、耗时下降、HWM 百分比和整进程 wall 比均
重算一致，并确认“内存改善混合且边际、不可普遍宣称”的结论没有夸大。

完整本征门中，1139 首版 comparator 误把 128 态切片为 N=6/N=7 的 94/95 态；1141
修正为恰好 96 态后又正确发现 N=7 在简并簇内部截断。两次都先形成带哈希诊断收据，
再在下一次修正运行前删除各自 13 个错误输出；缓存保留给修正 comparator 重用。最终
1143 通过确定性 auditor 和独立复核后，四个成功 eigencache 共 `96,512,027` bytes 已
精确删除；报告、complete marker、cgroup、计时、日志和诊断收据保留。远端 auditor
第一次因系统 Python 3.9 无 `tomllib` 失败，诊断后删除零字节临时输出，改载
`python/3.13.15` 后通过。本地审计副本随后删除。

NUMA 首次正式波次 1148 因本站 `--exclusive` 使 step 的 `--cpu-bind=cores` 全落在
socket 0 而在计时前 fail closed；1152 smoke 又因 Julia project 路径错误在矩阵构建前
退出。两次均先保存文件哈希和诊断收据，再取消无效依赖/删除失败目录后修正。1153
corrected smoke 通过后封存摘要并删除整个 smoke 目录。正式 NUMA、CV 扩展、画像和 direct
validation 都不生成 cache；成功结果只保留小型可复核证据。构建和 Valgrind 临时 DSO、
测试二进制与日志均在相应成功门后删除。

## 9. 数值优化理论下的下一步

1. **保留完整簇门为后续回归。** 新内核必须 cold baseline/candidate 分别 oversolve，
   按首个共同完整简并簇边界比较谱、principal angles、H/L2/C2 residual 和 cache
   identity；不能退回逐列比较简并本征向量。
2. **把内存目标改成所有权问题。** 当前 ABI 必须保留 CSC，完整 CSR 副本在 N=9 会
   净增至少 3.66 GiB。真正降低渐近峰值需要 operator owner 在构建 canonical
   row-oriented/blocked format 后释放 CSC；此前 full CSR 和每 owner 扫全 CSC 均 no-go。
3. **固定 NUMA 部署契约。** 当前证据只支持 one-socket close；后续性能回归必须显式
   记录物理 CPU/socket 集合和 first-touch，不能用 STREAM 带宽替代内核局部性证据。
4. **热点行大缓存暂不实施。** 校正后的当前 scratch 上限仅覆盖 26.143% 投影冲突，
   未达 60%；除非新的矩阵分区或更强压缩映射改变覆盖率，不应增加 hot-row private buffer。
5. **提高可复现性与生命周期。** 若未来修改 ABI，把 workspace 从 DSO-static 迁到显式 operator/context
   owner，提供释放和有界 pool；严格可复现模式用 deterministic pairwise reduction，
   保留高精度 direct gate，不以混合精度换速度。
6. **优化 eigensolver。** 对高度简并谱评估 block Lanczos/LOBPCG、thick restart、稳定
   重正交和完整簇自适应 oversolve；端到端成本还包括 global reductions 和正交化。
7. **IB 就绪后再做 hybrid MPI。** 节点间分布 row-owned matrix/vector，节点内用
   OpenMP 或 MPI-3 shared window；评估 halo/allgather、2-D partition 和
   communication-avoiding Krylov，分别报告 per-node/aggregate HWM 与通信时间。
