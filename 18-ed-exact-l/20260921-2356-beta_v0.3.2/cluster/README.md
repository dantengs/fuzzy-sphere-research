# N9 CPU 集群脚本归档

本目录保存 2026-09-14 本轮编写并运行的 N9 集群入口。`cluster/measure.py` 是当前仓库唯一的资源监测运行源码；N8 的 `cluster_n8/run.sbatch`、`followup.sbatch` 也引用它。此次归档只修改本地源码，集群上已有部署保持冻结。

## 历史运行身份

以下记录来自原始 `CAMPAIGN.md`，描述已运行的历史部署，不代表当前通用包已重新执行同一计算。

- 源代码提交：`86a32c1`，分支 `codex/fuzzy-sphere-physics-core`。
- 部署源包 SHA256：`4b8b30a1f265c8b7564b28a1b2a8cb4e80b88a586eea8758823f9c1ef98f428c`。
- 冻结部署：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n9_scaling_20260914T145641Z`。
- 历史结果：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n9_scaling_20260914T145641Z`。
- ResearchCluster：`normal` 分区，节点 `epyc7j13-256-0`，Julia 1.11.7。
- 生产作业：2355–2365；汇总作业：2366。N4 冒烟作业 2354 通过 24/24；2353 因 GNU time 缺失在物理计算前失败，包装器随后改为可选使用它。

## 固定物理与资源配置

四味 SO(5) DQCP，N=9、Ne=18、L=0、q1=q2=0、C+ W+++，紧致空间维数 14238。每点求三个低能态，归一化残差阈值 1e-8、绝对残差阈值 1e-7，maxspace=96，每次任务随机种子为 42；V0=-0.915 与已知谱对照。每个任务先保存显式 E/V/残差数组，再生成附加报告。

- `inner`：1/2/4/8/16/32 个物理核，同一点 V0=-0.915，重复三次。
- `outer`：1/2/4/8 个独立 worker，内部 action 串行；每次重复执行 V0=[-1.02,-0.99,-0.96,-0.945,-0.915,-0.90,-0.87,-0.84] 全部八点，共三次。
- `batch_inner`：8 核内部 action，依次求相同八点，共三次，用于与 outer8 比较相同工作量。

各配置启动独立 Julia 进程，在进程内共享已构造 sector/isometry；正式测量前用 N4 预热求解器及相同任务执行路径。BLAS/OMP/MKL/GC 线程均为 1。作业在同一节点依次执行，避免本轮配置互相争用；节点仍可能有其他用户任务。单作业限时两小时，内存 16 GiB，outer8 为 32 GiB。

## 当前包关系与入口

`Project.toml`、`setup.jl` 通过相对路径使用当前唯一的 `../packages/FuzzySphereCore` 和 `../models/SO5DQCP`，不包含另一份模型实现。当前包后来扩展了一般 Exact-L 和可观测量功能，因此用当前源码重新运行时必须记录新的源码版本；不能把历史源包 SHA 当作当前源码身份。

`n9_campaign.jl` 是计算入口；`run.sbatch` 配置单个作业；`submit.py` 提交整个序列；`collect.sbatch` 与 `summarize.py` 汇总。`submit.py` 会实际调用 sbatch，归档和静态检查不执行它。GPU 不在本轮范围。

## 指标口径与 accounting 限制

Python 包装器记录完整子进程 wall、user+system CPU、分配核秒、CPU 效率、约一秒 RSS 采样及 Linux 子进程峰值 RSS。Julia 的 `post_load_total_*` 从加载包后、预热前开始；它与完整进程时间不同。并发批次只计算一次进程 CPU 差值，不相加各任务重叠的进程时钟。任务级时间是 wall，批次时间包含 action 准备、求解和结果写入。

**本次集群 sacct accounting 已确认关闭，因此没有可用的 Slurm MaxRSS。** `collect.sbatch` 保留失败信息到 `sacct.error`，汇总继续处理实际生成的数据。不能写成“已保留 Slurm MaxRSS”，也不能把不可用值填为零。可用内存证据来自包装器采样、Linux `ru_maxrss` 及 Julia 的累计进程峰值（各自口径须保留）；采样可能漏掉短暂峰值。GNU time 可用时另保存 `time-v.txt`。

加速比仅比较同模式的一核基线；batch_inner 与 outer 的直接比较使用相同八点工作量。缺失或失败的配置不宣称加速。