# 历史 J 与 T 验证器对照

原始目录为 `research-cluster:/work/example/dqcp_dmrg/v0.4.0/verify-jt-1223`。所有作业固定 `epyc7j13-256-2`。本目录不含可执行库、波函数二进制分片或求解临时文件。核验方法、效果和边界分别见[报告](../../docs/JT独立核验.md)及[重放入口](../../scripts/verify_jt/README.md)。

| 文件或目录 | 内容 |
|---|---|
| submissions（原附件 submissions）、[jobs.csv](jobs.csv)、logs（原附件 ） | 全部实际分配的作业，按提交顺序保留启动时可用的配置、终态和原始输出。Slurm 时间为当地时间 UTC+8 |
| receipts.sha256（原附件 receipts.sha256） | 导出时计算的各原始文件散列。生成表和说明不在此清单内 |
| [mixed.csv](mixed.csv) | N=4 随机混合态和占据数基底的交叉检验，保留两种目标和不同切口 |
| [results.csv](results.csv)、replay（原附件 ） | 每种方法一个独立进程。`job` 和 `method` 定位到 `replay/<job>/<method>.json`。`source` 对应同名 `.sha256` 输入清单。早期运行没有 CPU 秒，空格不代表零 |
| [performance.csv](performance.csv) | 同尺寸和角色的所有重复，报告次数、作业号、平均和极值、峰值最大值。`speedup` 为基准平均秒数除以本方法平均秒数，`rss_reduction` 为相对基准最大峰值的降幅。`timed_count` 统计同时具备两种计时的进程数 |
| [spectrum.csv](spectrum.csv) | 用[既有真空和 S](../../../../../main/v0.4.0/results_cluster/n10_jt/levels.csv) 重新归一 J、T 核验能量，按同方法出现顺序配对 |
| N6-current（原附件 ）、N6-stress（原附件 ）、N8-current（原附件 ）、N8-stress（原附件 ） | 本次小尺寸原始配置、末态检查结果和检查点清单。N=8 仅用于检验非零残差 |
| public/copy.sha256（原附件 copy.sha256） | 原公开 g=0.9437 第五代快照的十项清单。本地报告复用已有归档（原附件 ），恢复核验在集群复制后的目录开展 |

inputs（原附件 inputs.sha256）、fixture（原附件 fixture.sha256） 对应原版求解和小尺寸夹具。重放依次引入 `ad5da51` 的NumPy/SciPy（原附件 pilot.sha256）和原生末站（原附件 native.sha256），`d46ca6e` 的N=10 身份校验和 CPU 计时（原附件 paired.sha256），`fabd267` 的半链（原附件 half.sha256），`7bcceb2` 的固定量子数（原附件 fixed.sha256），`757f8f3` 的混合态（原附件 random.sha256），`dabc058` 的移动切口（原附件 cuts.sha256）。这些散列针对当时专属工作目录的相对路径，不能在只含归档结果的本目录直接运行。同样，首轮构建失败与处理过程在 44283（原附件 qr-build-44283.out） 和[报告](../../docs/JT独立核验.md)保留。

## 耗时和归档范围

44 个作业中 43 个完成，一次构建预检 44283 失败。44 个作业的 Slurm 运行时间之和为 3,611 秒，按每次分配的物理核数计 50,161 核秒，约 13.93 物理核时。首个作业于 16:56:56 启动，最后一个于 18:01:37 完成，实际跨度 1 小时 4 分 41 秒。安排工作、少量重叠、依赖和等待均会影响跨度。N=10 的十个串行核验作业合计 2,756 秒，约 12.25 物理核时，包含多种基准、反序复测、解释器启动和预检，不含原有波函数的求解成本。配置为每任务一进程、每物理核一线程，Slurm 对开启超线程的节点还记录了分配的逻辑 CPU 数。

本次共保留 76 份独立重放结果、24 条随机态检查与 8 对 N=10 归一化对比。导出文件 `all-report.tgz` 的 SHA-256 为 `d8ab425693766f335cdf3b4379c0a753c3e32cf5285320e3756f8048289e1cff`。原始导出 261 个文件加一份散列清单，已经逐个核对。总量、数值差、峰值内存和时间汇总表由 [summarize.py](../../scripts/verify_jt/summarize.py) 读取这些原始文件和本项目已公开的历史输入生成。
