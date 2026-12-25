# n=10 内存口径与求谱范围审计

审计日期：2026-10-04。只读检查源码、运行收据、Windows ctypes 布局和 Julia 可执行文件 PE 头；未启动 Julia 或重新求谱。实际监控脚本名是 `o5_v0.0.4/supervise.py`。

## 结论

**7.33 GiB 的驻留工作集峰值有一致证据，但不能称为全部提交内存；本轮仅求一个目标块的最低 12 个本征态，不是全谱。**

| 口径 | 字节数 | GiB |
|---|---:|---:|
| OS 高水位 PeakWorkingSetSize | 7,868,313,600 | 7.32793808 |
| 一秒采样的当前 WorkingSet 最大值 | 7,868,309,504 | 7.32793427 |
| 一秒采样的 PrivateUsage 最大值 | 9,206,063,104 | 8.57381439 |
| OS 高水位 PeakPagefileUsage，提交内存峰值 | 9,250,758,656 | 8.61544037 |

WorkingSet 是物理驻留页口径；PrivateUsage 和 PeakPagefileUsage 是进程私有提交内存及其高水位，不是“实际写入交换文件的字节数”。不能把两种峰值相加。字段语义见 [Microsoft 的 PROCESS_MEMORY_COUNTERS_EX 定义](https://learn.microsoft.com/en-us/windows/win32/api/psapi/ns-psapi-process_memory_counters_ex)。

Python 收据有 **1413** 个样本；其 OS peak-RSS 字段与 Julia finally/checkpoint 的最终 `peak_rss_bytes` **逐字节一致**。这里使用的是 OS 累积峰值，不只是每秒当前 RSS 的最大值，因此计算过程中的短暂驻留峰值可由后续样本捕获。PrivateUsage 只采样当前值；其采样最大值比 OS 提交峰值少 44,695,552 字节，不能把 8.5738 GiB 当提交内存的精确峰值。

## Windows64 结构布局

本机 Python 指针与 SIZE_T 均为 8 字节，DWORD 为 4 字节。所启动 Julia.exe 的 PE Machine 为 `0x8664`、OptionalHeader 为 `0x20b`，即 x64/PE32+。

Python 实际 `ProcessMemory` 对应 PROCESS_MEMORY_COUNTERS_EX：大小 **80**、对齐 **8**。Julia 的 `WinMemoryCounters` 少最后一个 PrivateUsage 字段，对应基础 PROCESS_MEMORY_COUNTERS：按字段定义推导大小 **72**、对齐 **8**。下列前十项的偏移完全一致：

| Python 字段 | Win64 字节偏移 | 字段字节数 |
|---|---:|---:|
| cb | 0 | 4 |
| faults | 4 | 4 |
| peak_rss | 8 | 8 |
| rss | 16 | 8 |
| peak_paged | 24 | 8 |
| paged | 32 | 8 |
| peak_nonpaged | 40 | 8 |
| nonpaged | 48 | 8 |
| pagefile | 56 | 8 |
| peak_pagefile | 64 | 8 |
| private | 72 | 8 |

Julia `UInt32, UInt32, UInt×8` 与该基础布局匹配；`Ref`、`Ptr{Cvoid}`、返回 Cint 与 cb=UInt32 的 ccall 签名也匹配。此项为静态 ABI 核对，未运行 Julia `fieldoffset`。API 明确接受基础和扩展两种结构及相应字节大小：[结构定义](https://learn.microsoft.com/en-us/windows/win32/api/psapi/ns-psapi-process_memory_counters)、[GetProcessMemoryInfo](https://learn.microsoft.com/en-us/windows/win32/api/psapi/nf-psapi-getprocessmemoryinfo)。未发现错位读取或 32 位截断的证据。用于主机空闲内存保护的 SystemMemory 结构另外核对为64字节，available字段偏移16字节；它未被误用为进程RSS。

## 监测进程范围

监控器直接 `Popen(julia.exe, ...)`，随后把该 child 的进程 HANDLE 传入 GetProcessMemoryInfo；没有先启动 PowerShell 再误测启动器。Julia `memory()` 通过 GetCurrentProcess 查询自身。两路查询的是同一个计算进程的内存。

`--threads=8`、FuzzifiED native 8 线程及 ThreadedAction 的 8 个 worker 都是该进程内的线程；BLAS=1，环境 OMP_NUM_THREADS=2。检查的求谱路径使用 Threads.@spawn，没有 Distributed/addprocs/MPI 或外部子计算进程调用。因此没有“只统计一个线程、漏掉其余七线程”的问题。

**边界：**监控器没有递归汇总进程树，收据也未记录 PID/进程树；Python 监控进程、系统整体和潜在第三方额外子进程不在该数字内。源码证据支持当前计算为单 Julia 进程多线程，但不能把它升级为历史进程树的实测证明。8 个线程的内存不能再乘以 8。

该次运行以 24 GiB、7200 秒与至少 8 GiB 主机空闲内存作软保护，正常退出码为 0；保护不是 OS 硬分配上限。源码及 worker TOML 校验文件的当前哈希一致性：**True**。

## 实际求了什么

完整构造的目标空间为 `Ne=Norb=10, L=0, Q1=Q2=0, Nv偶数`，维数 **619,436**；它包含多个 O(5) irreps，未预分解完整 O(5) R。`scale_run.jl` 的实际调用是 `eigsolve(..., 12, :SR, BlockLanczos(...))`。

- 第一轮 blocksize=16、ncv=128、seed=20261004：返回/收敛 12 态，最大直接 H 残差 4.847e-11。
- 第二轮 blocksize=24、ncv=192、seed=20261005：返回/收敛 12 态，最大直接 H 残差 8.494e-11。
- 两轮最低 12 个数值差 4.330e-15；是同一批低态的重复核验，不能相加称为 24 个独立能级。
- 子空间重合仅检查前 **10** 态，避开末尾边界简并簇。收据自己注明没有独立的全谱/简并完备性证明。

所以“完整目标块”指基底与 H 作用完整，**不等于求出了 619,436 个本征值，更不等于所有 L/Q/P 的完整物理谱**。没有覆盖 L=1 current、L=2 stress 等其他块，也没有完成旧流程的七 sector generator/OPE bundle。

作为量级说明，一条 Float64 向量仅需 4,955,488 字节，192 条向量的裸数据约 0.886 GiB；一个假想的稠密 H 则需 3,069,607,664,768 字节，约 2.792 TiB。当前采用约化段算符和迭代 matvec，没有分配该稠密 H。此量级说明不替代实测进程内存。

## 与旧 m-scheme 七 sector 的比较限制

旧生产手册列出 `00p,00m,10p,10m,20p,20m,11m`；p/m 是 Ry(pi) 的正负号，不能当作当前 Nv 内部反演奇偶。旧 m-scheme sector 可包含不同 L，paper bundle 还涉及多个 charge/Ry sector、较多本征态及生成元/OPE 后处理；旧并行方案也允许七个独立 worker 并行。此处新结果只是一份 exact-L0/Cartan0/Nv偶数块的最低12态，因此不同任务的进程峰值、作业并发总峰值与内存申请量不可直接相除。

旧任务范围依据本地 `migration/o5_legacy_20260914/wip_snapshots/o5-2d-common-coupling-test-469eb7e/dqcp_reproduction/o5_run/O5_VECTOR_MODEL_COMPUTATION_PLAYBOOK_20260912.md` 第2.3、4节，以及 `artifacts/integrated_release_o5_run_7e0a637/O5_TIERED_PARALLEL_OPTIMIZATION_PLAN_20260907.md` 第3.2节。本审计没有重新鉴定某个旧作业的实际 MaxRSS，因此不报告跨任务内存加速比。

最后，Julia `@timed allocated_bytes` 是阶段内累计分配流量，不是同时存活内存。例如 frozen_action_check 累计分配约119GB与进程驻留峰值7.33GiB可以同时成立；不能用前者作为峰值，也不能据此否定后者。
