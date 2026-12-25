# O(5) fuzzy-sphere 高内存/低 CPU 紧急优化记录

日期：2026-09-07  
分支：`codex/o5-n67-numerical-optimization`  
状态：`balanced-private` 与动态 Confs/Basis PoC 已通过本文所列数值门；其中 N<=7
采用 128-state oversolve 保护下的完整 96-state 安全前缀门。实现仍是 opt-in shim，
不得原地替换生产 JLL；N=10/64 Confs 扩展门已经完成并通过，但不等于完整七-sector
端到端 release。

## 1. 结论

问题不是 EPYC 9755 内核故障，也不是 swap、NFS I/O 或跨 NUMA 远端访存造成的。
部署的 FuzzifiED 1.3.0 对应
`FuzzifiED_Fortran@19f21799fd34a2685ab766dd7af40babf1889f36`，其实数稀疏
matvec 有三个相互放大的缺陷：

1. 每个 OpenMP 线程分配一个完整的 `dim_f` 输出向量；
2. 工作按列数静态切分，而不是按每列非零元数切分；
3. 每个线程最后进入同一个 `critical`，串行执行完整向量归并。

N=10 最大已观测维数约 47,451,204。一个 Float64 向量约 0.354 GiB，48 个
线程的 matvec 临时区约 16.97 GiB；64、128、256 线程分别约 22.6、45.3、
90.5 GiB。现场采样同时观测到 29--47 个忙线程的短暂 burst、随后 16--25 个，
再退化成数秒只有一个忙核，其余线程停在 `futex_do_wait`。这与上述静态负载不均和
串行归并完全一致。

另一个独立问题是 Slurm `--exclusive`：当前 48-core N=10 作业实际独占整台节点，
因此在 512 逻辑 CPU 的 EPYC 节点上，即使 48 个申请核全忙，节点表面利用率上限也
只有 9.375%。这不是数值内核问题，但同样会浪费机器。

## 2. 已实现的优化

### 2.1 `balanced-private` matvec

`native/fuzzified_vecprod_balanced.cpp` 的 matvec 路径 interpose
`__diag_re_MOD_vec_prod_re`，保留 Julia、ARPACK、物理模型和安全缓冲不变。后续同一
shim 还明确 interpose 两个 Basis 和两个 Confs ABI 入口，因此完整 ABI 回归面共五个
symbol；这里的“matvec 路径”不表示整个 shared library 只导出一个替换 symbol：

- 用 `colptr` 的累计非零元划分连续列区间；
- 保留与原实现相同的 `threads * dim` 渐近临时区，不增加大数组；
- 删除 `critical`；按输出行把归并分给全部线程；
- 归并顺序固定，结果可重复。

### 2.2 `atomic-split` 低内存备选

该模式把临时区从 `threads * dim` 降为 `O(dim)`。按 N=10/48 核估算，matvec
临时区可从 16.97 GiB 降到约 0.354 GiB，但前向 scatter 需要原子加法。N=8
实测虽然能使用约 21.14/24 核，却比基线慢，因此仅保留为内存压力下的研究备选，
当前不晋级。

### 2.3 Basis `cfgr/grel` 并行构造

同一 opt-in shim 新增 `__bs_MOD_generate_bs_grel`：线程并行扫描 configuration，
以 atomic slot 填入调用方已有的 `grel/grsz`，再对每个至多 `szz` 长度的轨道排序。
排序恢复原串行实现的 configuration 升序，因此可做逐字节 SHA 对照；实现不分配新的
dimension-sized scratch。它针对 N=8 预检中 workspace 仅约 1.72 个有效核的第二个
瓶颈。随后增加 `__bs_MOD_generate_bs_cfgr`：

1. 并行计算每个轨道的最小 configuration；原串行算法遇到的第一个元素正是该最小值；
2. 只对每线程的少量计数做确定性 prefix，保持 basis ID 的全局升序；
3. 按互不相交的代表轨道并行回填 `cfgr/cffac`。

该实现按需计算 transformation，删除原生实现的 `ncf*nqnz` Int64 transformation
矩阵和 ComplexF64 phase 矩阵；只新增长度 `dim` 的 Int64 代表元表。当前 `szz=2`，
所以峰值辅助内存净下降。

### 2.4 多子模块 node-pack

新增 `run_vecopt_urgent_pack.sh`。一个 Slurm 整节点 allocation 内同时启动互不共享
writer/cache 的多个 `srun --exclusive --exact` step；每个 step 绑定不同物理核。
当前验证 pack 在一个 allocation 中按三个并行 step 组调度：

- N=8 三种 matvec，`3 x 24` cores；
- N=8 Basis bitwise 校验，`1 x 24` cores；
- N=6/7 三种内核的完整 `00m` solve，`6 x 16` cores。

每个 step 组内部并发；异构 step 组是否重叠由 Slurm 的剩余 CPU/内存决定，不能把它们
误写成十个进程始终同时运行。满配时合计 192 个物理核、32 GiB 作业内存上限。它用
独立子模块填补串行/低并行阶段，
而不是给单个小矩阵盲目增加线程；也避免十个小任务分别独占十台节点。

### 2.5 阶段级 telemetry

生成器现在对 `workspace`、`operator`、`eigensolve`、`degeneracy`、`labels` 和
`cache_write` 输出 wall time、进程 CPU time、有效忙核数、申请核利用率、RSS 与 HWM。
判断依据从整个 Julia 进程的平均 `%CPU` 改为相应 native phase。

### 2.6 `balanced-flat` 精确 nnz 分割实验

N=10/48 核的 `balanced-private` 已把利用率从 38.3% 提高到 80.2%，但整列分配仍会
把目标 nnz 边界推到下一列，长列可能留下负载尾巴。opt-in 的 `balanced-flat` 允许
分割点落在列内部；跨线程部分仍写各自私有向量，并按固定线程顺序归并，因此没有竞态。
相对 `balanced-private` 新增的分区 metadata 为 O(1)，但 flat 内核自身的绝对 scratch
仍是 O(threads * dim)，与 `balanced-private` 相同；不能把它误读成 O(1) 总内存。

该模式不替换默认路径。独立源码审查认定 CSC 边界算法正确，但要求先补运行门。封存
版本 `fitz_vecopt_flat-20260907f` 的构建已执行三个合成 CSC case：空列/长列非对称
误差 0，对称误差 `2.740e-16`，16 线程大于 12 nnz 时误差 0；重复均逐 bit 可复现。
源码/库 SHA 分别为 `61e798ab1fe09a9e30a3a66f2a1689200dff6396479bcffcb25c66eaaf4fffab`
和 `8faf4e4c49a29e0e02de6779d004f2de96a1ff83e4660149fe1440c18f3608e8`。
N=6/7 的 16/24/32 核四路运行门（jobs 1056--1058）全部通过：相对 L2 误差
`1.157e-16`--`1.620e-16`，对称缺陷不超过 `3.676e-14`，候选相对
`balanced-private` 的 HWM 增量不超过约 5.9%。但 N=7 matvec 的 16/24/32 核
相对性能约为 `+3.7%/-0.5%/-2.1%`，没有稳定收益。因此该实验路径保留为诊断，
不晋级默认实现，也不进入昂贵的 N=10 大矩阵门。

## 3. 已完成实测

Cluster 结果根：
`/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904`

### 3.1 N=8、10p、24 cores 的干净候选对照（job 1014）

每个进程不先运行另一内核，避免验证调用污染 HWM；三任务同时运行 31 次 matvec。

| kernel | median matvec | 有效忙核 | 24 核利用率 | `/usr/bin/time` HWM | 相对基线 |
|---|---:|---:|---:|---:|---:|
| baseline | 6.611 ms | 7.75 | 32.3% | 1,140,356 KiB | 1.00x |
| balanced-private | 4.367 ms | 19.42 | 80.9% | 1,244,916 KiB | 1.51x |
| atomic-split | 9.805 ms | 21.14 | 88.1% | 1,165,884 KiB | 0.67x |

`balanced-private` 把内核利用率提高约 2.51 倍，wall time 缩短 34.0%。该小 N
整进程 HWM 增加 104,560 KiB（约 9.17%）；渐近 scratch 与原实现相同，但仍需在
更大维数上复测绝对增量。它低于当前 10% 拒绝线，但尚不能据此宣称 N=10 峰值不变。

同一测试还显示：workspace 约 10.6--11.0 s，只使用 1.72 个有效核；OpMat 构造
使用约 21.9--23.0 个有效核。因此下一优化目标是 Basis，而不是继续给 matvec 加核。

### 3.2 并行 `cfgr/grel` 复测（jobs 1015/1016）

N=8/10p 的 baseline 与新 Basis 路径得到完全相同的 `dim=331825, szz=2`，且
`cfgr/cffac/grel/grsz` 四个数组 SHA 全部逐字节相同。最终候选 SHA：

- C++ source：`85b837ee15d89d4dc69c829608e7637146d9c65a0c4a1088a80953ec492b113d`；
- shared library：`0919c5ec0af732dd05c12725f0eae6efe7309937ade7580bbc5de9a173d45e3a`。

第二次干净对照中，baseline/balanced matvec 为 6.525/4.378 ms，约 1.49x；有效忙核
7.77/19.44。整进程 HWM 为 1,185,184/1,228,108 KiB，增量降到 42,924 KiB，
即约 3.62%。`atomic-split` HWM 为 1,164,124 KiB，但 matvec 仍较慢（9.410 ms）。

新 Basis 路径也暴露了边界：workspace 从 10.805 s 降到 10.596 s，仅约 1.9%，
有效忙核仍约 1.74。也就是说 `cfgr/grel` 已无大串行归并，但整个 workspace 还包含
其他 Confs/terms 串行工作；当前最有效的系统级手段仍是同时运行独立 sector/module。

job 1016 的十个独立任务全部 exit 0；新 Basis 下 N=6/7 六个完整 solve 的最大 H
residual 分别不超过 `3.028e-10` 和 `2.245e-11`。

### 3.3 内核数值对照（job 1011）

同一 N=8 算子和输入向量：

- `balanced-private` 相对 L2 误差 `1.529e-16`，Hermitian 对称缺陷 `3.387e-15`；
- `atomic-split` 相对 L2 误差 `3.886e-16`，Hermitian 对称缺陷 `1.255e-16`。

这是机器精度级 direct matvec 证据，但不是完整物理 release gate。

### 3.4 N=6/7 完整 solve（job 1012）

六个 16-core `00m` solve 全部 exit 0、无 swap；最大 H residual 在
`4.09e-12` 到 `3.63e-10`。小 N 的 eigensolve 仅约 0.6--6.6 s，setup 主导，
所以三种 matvec 的端到端 wall 基本不变。这正是必须同时运行多个子模块、而不是
给单个 N<=7 作业配置 128/256 核的原因。

### 3.5 当时尚未通过、现已由 3.7 关闭的门

96-state 完整子空间比较仍 fail closed。N=6 是靠近高能尾部的联合簇维数不一致；
N=7 的能谱和量子数标签达到约 `1e-14`，但最后几个欠收敛/截断附近简并簇的最大
principal sine 约 0.23。现有证据符合 `nev=96` 截断简并簇，而不是已证实的内核
物理错误。必须 oversolve 112/128 states，只比较完整安全前缀后，才能晋级生产。

### 3.6 N=8 的 24/32/48-core screening（job 1020）

每一档 baseline 与 balanced 同时运行；三档顺序执行，避免不同核心档同时争抢同一
节点的内存带宽。结果如下：

| cores | baseline matvec | balanced matvec | balanced speedup | baseline/balanced 有效核 | balanced HWM 增量 |
|---:|---:|---:|---:|---:|---:|
| 24 | 6.150 ms | 4.372 ms | 1.41x | 8.41 / 18.95 | +2.10% |
| 32 | 6.446 ms | 4.625 ms | 1.39x | 8.97 / 25.98 | +3.68% |
| 48 | 6.956 ms | 4.511 ms | 1.54x | 8.16 / 34.94 | +4.50% |

候选虽然能让更多核同时做有效工作，但 32/48 核没有比 24 核缩短 matvec；24 核同时
拥有最低 wall 和最低 HWM 增量。因此 N=8/10p 当前选择 24-core worker，其余物理核
应用于并发其他 sector/module。32/48 仅保留为扩展证据，不进入该 sector 的生产配置。

### 3.7 128-state oversolve 门（jobs 1017/1019/1021）

六个 128-state solve 全部 exit 0。第一次比较因 generator provenance SHA 不一致而
正确拒载；绑定同一封存 generator 后，全 128-state 范围仍在高能尾部出现不稳定简并
块（N=6 clusters 49/59；N=7 cluster 61）。这不会被当作通过。按既定方案，用 128
states 保护并只判定 96-state 安全完整前缀；job 1021 的四个前缀报告是最终 release
依据，而不是全尾部报告。四个 `N={6,7} x {balanced,atomic-split}` 的
128→96 安全完整前缀门均已通过；因此 balanced 已关闭 N<=7 的数值 release gate。

### 3.8 N=9 大维数门（job 1022）

六个任务在 `example-node-384-3` 上同一波并行运行：`10p/00m` 各一组
baseline、balanced 和 Basis bitwise 检查，全部 exit 0。两种 Basis 均得到
`cfgr/cffac/grel/grsz` 逐字节一致。

| sector | dim | stored nnz | baseline | balanced | speedup | baseline/balanced 有效核 | HWM 增量 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 00m | 4,289,407 | 344,268,370 | 157.109 ms | 89.264 ms | 1.760x | 11.13 / 21.16 | +0.10% |
| 10p | 3,633,125 | 284,181,042 | 136.370 ms | 78.674 ms | 1.733x | 10.52 / 20.60 | +8.27% |

balanced 的 24-core 任务内利用率分别为 88.18% 和 85.83%，而 baseline 为
46.36% 和 43.83%。这已经在比 N=8 大约十倍的 basis dimension 上确认：去除
`critical` 串行归并与按 nnz 均衡分工能够显著提高 CPU 使用率，且两个 sector 的
整进程 HWM 增量均低于 10% 门。

但 workspace 仍需约 122--144 s，平均仅约 1.72 个有效核；Operator 构造约
13--15 s，使用 22.4--22.9 个有效核。因此下一剩余热点必须先把 workspace 拆成
`quantum_numbers/terms/configurations/basis` 后再决定是否改 Confs 内核，不能继续
猜测性修改 Basis。

### 3.9 Workspace 分解与追加任务

首次 profiler 1027 因新增 Julia helper 的 `do` 参数顺序写反而在数值入口前失败；其
依赖任务 1028 未启动并已取消。修复版先由 N=6 smoke 1032 验证接口，再运行 N=9
profiler 1033。N=9 结果为：

| sector | configurations wall | configurations 有效核 | 两个 Basis wall 合计 |
|---|---:|---:|---:|
| 00m | 121.414 s | 1.728 | 0.221 s |
| 10p | 142.825 s | 1.708 | 0.188 s |

`quantum_numbers` 约 0.007 s，`terms` 约 0.60--0.66 s。因此 workspace 低利用率几乎
全部来自 `Confs`，而不是已经优化过的 Basis。

job 1034 随后完成：N=10/10p 单进程只构造一次矩阵，交替 AB/BA 测量原始与
balanced matvec，48 物理核、300 GiB，不执行 eigensolve。矩阵维数为 40,153,765，
stored nnz 为 4,360,915,611。9 对交替测量的结果为：

| kernel | matvec 中位数 | 有效忙核 | 48 核利用率 | 验证后 HWM |
|---|---:|---:|---:|---:|
| baseline | 2.099 s | 18.37 | 38.3% | 107,669,960 KiB |
| balanced-private | 1.167 s | 38.50 | 80.2% | 108,036,112 KiB |

同矩阵 speedup 为 `1.798x`，相对 L2 误差 `1.850e-16`，对称缺陷
`8.523e-15`。紧邻首次调用的公平 HWM 增量为 366,152 KiB，即约 0.34%；整个进程
最终 HWM 为 108,997,224 KiB，无 swap、exit 0。因此 N=10 的 48-core matvec
数值、性能和 10% 内存门全部通过。workspace 仍耗时 1,669.7 s、仅 2.02 个有效核，
进一步证明下一目标必须是 Confs。

### 3.10 Confs 动态小块调度候选

原 `count_cfs/generate_cfs` 的 OpenMP 默认静态分块把高度不均匀的 configuration
prefix 连续分给各线程。新 opt-in C++ ABI 候选使用 `schedule(dynamic,256)`；每个
prefix 的 `conf` 写入区间仍由原 `lid` 固定，不发生交叉写。`lid` 使用确定性的并行
整数 prefix；`rid` 在 configuration 完成后按 canonical `conf` 顺序重建，消除原生
并行代码中“首个线程写入”的顺序依赖。额外大数组为零，只有 O(threads) 的计数和
offset。

N=6/00m 四线程 smoke 的 Confs 与 Basis 数组逐字节一致。N=8/10p 八线程门的结果：

| 路径 | Confs wall | 有效核 | 8 核利用率 | RSS |
|---|---:|---:|---:|---:|
| baseline | 19.952 s | 1.546 | 19.3% | 687,236 KiB |
| dynamic candidate | 2.572 s | 7.072 | 88.4% | 675,536 KiB |

即 Confs 加速 `7.76x`，有效忙核增加 `4.58x`，同时 RSS 下降约 1.7%。N=9/10p
八线程门（job 1044）进一步得到：

| 路径 | Confs wall | 有效核 | 8 核利用率 | RSS |
|---|---:|---:|---:|---:|
| baseline | 287.387 s | 1.510 | 18.9% | 2,589,120 KiB |
| dynamic candidate | 31.626 s | 7.872 | 98.4% | 2,570,752 KiB |

N=9 speedup 为 `9.09x`，RSS 下降约 0.71%。两档的 `lid/rid/conf` 以及 Basis 的
`cfgr/grel/grsz/active cffac` SHA 全部逐字节一致；逐 configuration 验证还确认
`lid[left] + rid[right] == canonical index`。

同一 EPYC 9755 节点上的 N=9/10p、24 核扩展门（job 1051）得到更直接的同机
对照：baseline 为 143.714 s、1.75 个有效核（7.3%），candidate 为 6.761 s、
22.29 个有效核（92.9%），加速 `21.26x`。独立进程 HWM 从 2,524,052 KiB 降至
2,517,388 KiB（约 -0.26%）；exact compare 再次通过全部数组哈希和索引不变量。

相邻的 32 核门（job 1060）也通过 exact compare：baseline 124.543 s、candidate
4.808 s，同核加速 `25.90x`；candidate 使用 27.56 个有效核（86.1%），HWM
2,537,088→2,539,740 KiB（约 +0.10%）。candidate 的 24→32 核壁钟加速为
`1.406x`，CPU-core-seconds 还下降约 4.7%，故允许继续测试 48 核档。

最终带边界 guard 的封存版本 `fitz_vecopt_cfs-20260907d` 又完成了 N=6/7 六路
128-state solve（job 1047）与四路 128→96 子空间比较（job 1048）。四个比较全部
`passed=true`；最大能谱差不超过 `9.992e-16`，最大主角正弦不超过
`4.470e-8`。N=7 balanced 的单次最大 H residual 为 `2.320e-9`，仍远低于
`1e-6` 接受线，且其安全子空间与基线一致；atomic-split 的相应 residual 为
`6.541e-15`。因此这不是 Confs 数值不一致，而是不同归并顺序触发的迭代收敛差异。

N=9/24、32、48 核三路门均已完成。新增的 48 核结果（job 1062）为：baseline
`122.880 s`、candidate `3.671 s`，同核加速 `33.47x`；candidate 使用 `37.44`
个有效核（77.99%）。独立进程 HWM 为 `2,533,512 -> 2,494,324 KiB`，下降
约 1.55%，exact comparison 再次通过。32→48 核 candidate wall 改善 `1.310x`，
但按申请核计算的 core-seconds 增加约 14.54%，已经接近 15% 的拒绝线；因此 64/128
核只应各做一次受控诊断，不能预设继续扩展。

N=10/48 核三路门（job 1052）也已完成且全部 exit 0：

| 路径 | Confs wall | 有效核 | 48 核利用率 | `/usr/bin/time` HWM |
|---|---:|---:|---:|---:|
| baseline | 1656.847 s | 2.012 | 4.19% | 17,732,880 KiB |
| dynamic candidate | 41.069 s | 45.237 | 94.24% | 17,759,440 KiB |

Confs phase 加速 `40.34x`；candidate HWM 仅增加 `26,560 KiB`，即 **+0.1498%**，
且没有 swap。exact comparison 对 `ncf=80,307,530`、`dim=40,153,765` 的全部
要求数组与索引不变量均通过。第三个 compare 进程的 HWM 为 `22,487,552 KiB`；它同时
构造两条路径，只是验证任务内存，不能误报为 candidate HWM。job 1064 的 N=10/64
门已最终完成：baseline `1478.369 s`，candidate `32.120 s`，同核加速 `46.03x`；
candidate 使用 `57.96/64` 有效核（90.56%）。exact compare 的全部数组 SHA 与索引
不变量通过。`/usr/bin/time` HWM 为 `17,753,272 -> 17,778,128 KiB`（`+0.140%`），
无 swap、exit 0；独立 compare 进程 HWM 为 `22,496,388 KiB`，不能误报为 candidate
peak。64 核 Confs phase 已放行，但这不是 N=10 七-sector 端到端 release。

## 4. 当前放行判断

- `balanced-private`：已通过 direct matvec、Basis bitwise、完整 solve residual、
  128→96 完整子空间门、N=9 大维数门和 N=10/48 核同矩阵数值/HWM/性能门。
- `atomic-split`：内存研究备选；因 N=8 反向加速，不进入默认路径。
- `generate_bs_cfgr/grel` 并行版：N=8/N=9 Basis bitwise、N=6/7 residual 和
  128→96 完整子空间门已过；但只令总 workspace 快约 2%，不是剩余主瓶颈。
- `count_cfs/generate_cfs` 动态小块版：N=8/N=9 exact gate、N=6/7 完整物理门、
  N=9/24/32/48 扩展门和 N=10/48/64 exact/HWM/性能门已过；已观测 7.76--46.03x
  Confs phase 加速。不能把 Confs phase 放行外推成完整七-sector release。
- node-pack：可用于互相独立的诊断任务；生产 packing 必须使用聚合内存硬门和独立
  immutable roots。
- 所有现有正式 N=10 作业保持不动，不热替换库、不取消。

## 5. 接下来的执行门

1. 复用已通过的 N=10/64 Confs baseline/exact/HWM 门；在完整端到端门未建立前，不释放
   128/256 单 worker 扩展。
2. N=9 的 24/32/48 曲线已齐；48 核只改善 wall、同时使 core-seconds 增加约
   14.54%。64/128 各至多先做一次诊断，若越过 15% CPU-hours 拒绝线则停止扩展，
   把核心用于并发 sector/module。
3. 实现并验证 charge-block 短生命周期复用和 phase-aware memory token；同时报告
   单 worker 与父 cgroup 聚合峰值，不能仅凭理论复用次数宣称降内存。
4. 若 N=10 `balanced-private` 仍被 `threads * dim` scratch 限制，再开发无原子、
   预构建 transpose/row-owner 的低内存内核；MPI 保持最后优先级。

## 6. `grouped-atomic` 有界 scratch 候选

新路径按线程组共享 forward-scatter 向量，并保留一个 column-owned reverse 向量；
scratch 为 `O(ceil(T/g)*dim + dim)`，比 `balanced-private` 的 `O(T*dim)` 有界。N=8/48
clean sweep：

| kernel | matvec 中位数 | 有效核 | HWM |
|---|---:|---:|---:|
| baseline | 11.730 ms | 14.75 | 1,330,080 KiB |
| balanced-private | 7.573 ms | 39.85 | 1,484,212 KiB |
| grouped g=4 | 5.208 ms | 39.44 | 1,351,936 KiB |
| grouped g=8 | 4.304 ms | 41.70 | 1,382,912 KiB |
| grouped g=16 | 3.997 ms | 43.78 | 1,347,752 KiB |

group=16 相对 baseline 加速 `2.93x`，相对 balanced 加速 `1.89x` 且 HWM 下降
`9.19%`。独立同矩阵验证的相对 L2 为 `3.762e-16`、Hermitian defect 为
`3.364e-14`。

N=9/00m（`dim=4,289,407`、`nnz=344,268,370`）显示分组最优点随规模变化。六配置
clean sweep 均 exit 0、零 swap：

| kernel | matvec 中位数 | 有效核 | HWM | 总 wall |
|---|---:|---:|---:|---:|
| baseline | 213.269 ms | 19.56 | 10,051,036 KiB | 152.07 s |
| balanced-private | 142.096 ms | 41.74 | 10,056,980 KiB | 40.05 s |
| atomic-split | 115.761 ms | 41.32 | 9,934,904 KiB | 38.49 s |
| grouped g=4 | 142.720 ms | 37.71 | 9,953,608 KiB | 39.95 s |
| grouped g=8 | 103.492 ms | 39.08 | 9,946,892 KiB | 38.92 s |
| grouped g=16 | 109.010 ms | 36.85 | 9,946,332 KiB | 39.50 s |

所以 N=9 的 grouped 选择 `g=8`：matvec 相对 baseline 快 `2.061x`，HWM 低
`1.04%`；包含动态 Confs/Basis 优化的 probe 总 wall 快 `3.907x`。后一个数字是组合
优化收益，不能只归因于 matvec。g8 同矩阵验证给出相对 L2 `4.336e-16`、Hermitian
defect `9.117e-15` 和 `1.996x` 配对 speedup。默认 group=8 因而保留，N=8 的 g16
最优点不应硬编码到更大规模。

N=6/7 都求 128 态并只比较前 96 个完整安全态：最大谱差分别 `2.220e-16`、
`5.551e-16`，最大 principal sine 分别 `2.980e-8`、`6.664e-8`，grouped 最大 H
residual 分别 `7.638e-13`、`4.378e-9`；两份报告均 `passed=true`。因此该候选在已测
低能子空间以及 N=8/9 direct matvec 上保持原高精度结果，但高能 oversolve tail、
N=9/10 完整本征求解和节点 aggregate peak 尚未验证。

成功比较后已删除原始 `.fitzec` 测试缓存；本轮与历史完成缓存合计清理
`241,280,009` 字节。N=9 probe 不生成数值缓存；保留 TOML、完成标记、时间和资源收据。
