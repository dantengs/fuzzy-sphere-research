# 单根对照的原始证据

[物理与计时判定](../../docs/真空与S单根对照.md)、[按工作进程汇总](summary.csv)、[Slurm 资源](resources.csv)。每次用优化双根先跑，之后在新进程执行对照，不共享求解器实例。

| 目录 | 固定提交 | 作业 | 说明 |
|---|---|---|---|
| s1（原附件 receipts.sha256） | e63213c | 44625、44628、44631、44646 | 401 份证据，双根与真空后排除求 S |
| s2（原附件 receipts.sha256） | c0f014d | 44641、44645、44649、44658 | 337 份证据，每刀顺序两次单根，另含 N=8 全路径单核 |
| s3（原附件 receipts.sha256） | 632ff4d | 44697 | 9 份证据，直接收缩两方案完整链的重叠 |

集群原件位于 /work/example/dqcp_dmrg/v0.4.0/splitroots-1223。每级保留 commit、pin.commit、原始输入清单、源包摘要、Slurm 终态和输出。s1、s2 的每一代均归档 manifest.json 与 COMPLETE，态张量只留在集群。s3 通过显式代号重载，核对态文件摘要和实验身份。CPU 亲和性包装器均取 73fcbad 的 scripts/cal14/pin.py，从每组硬件线程只选一个，子进程再限制为指定物理核子集。BLAS 固定一线程，OpenMP 绑定物理核。6 或 8 的单核测量使用同一数值配置，Slurm 仍按实际申请计费。

在 v0.4.0 中执行下列标准库检查，无需集群、求解器或态张量。核对收据、物理核、退出码、逐代历史、局部残差、两态根序、归一、三项差异、末态重叠与配置；不重算波函数。默认输出按工作进程的 CSV，第二条输出各作业合计。

~~~bash
python -I -S -B experiments/split_roots/audit/split_roots/audit.py results_cluster/split_roots
python -I -S -B experiments/split_roots/audit/split_roots/audit.py results_cluster/split_roots --resources
~~~

[独立仓库导出说明](../../experiments/split_roots/README.md) 以原清单从本仓库组装，不依赖历史分支或旧集群目录。原始 sbatch 和重叠核验脚本作为只读文本保存。下列日程仅用来解释既有数据。

参数依次为 N、单向扫描次数、M 和一个或多个升序物理核数。先 N=6、10 扫、M=256、1/4/16 核，再 N=8、10 扫、M=2400，最后 N=10、8 扫、M=3000。s1 固定比较分开整扫。s2 的 local 只加每刀单根，both 增加两种完整对照。先行 N=6 作业 44625 只做六扫并保留未过斜率条件的记录。s3 的 identity.py 明确绑定表中六项 16 核作业和代号，迁移或复跑后必须先替换为新一轮已完成且经核对的作业号。不得在原目录重写收据。

summary.csv 中 matched 指与同作业双根的读数一致，原基准行只作自身对照。speedup 与 efficiency 要求待比两行均通过一致性条件并有同方法单核记录。只有 16 核行列出独立末态核验作业和重叠摘要。resources.csv 的 observed_cpu_h 不含启动外层脚本的 CPU 开销；s3 仅计时读入与收缩。Slurm 时间按秒记录，短作业可能有一秒量级舍入差。
