# 合并前后的 N=6 DMRG 验收

用同一台 EPYC 计算节点，先后检查两个提交的真空、标量 S、守恒流 J 和应力张量 T。只读指定的 Git 提交，工作区的未提交文件不会进入求解器。每次另建集群目录，不在 Git 工作区运行求解、写检查点或存放新回执。非集群环境可以审查现有收据。此小试检验实现的一致性，不认证较大尺寸的收敛、加速或峰值上限。

## 1　怎样复跑

从仓库根目录运行，需要 Python 3.9 或更新版本及 Git。提交和取回还需要可用的 research-cluster SSH 别名与 Slurm 账号。以下以 PowerShell 为例，$evidence 指向仓库外的结果目录。合并前和合并后各执行一次，分别指定提交与新标签。标签以小写英文字母开头，总长 2 至 36 个字符，允许小写英文字母、数字、下划线和连字符。请先检查集群余量，按顺序运行。

~~~powershell
$sha = git rev-parse HEAD
$tag = "merge-" + $sha.Substring(0,12)
$evidence = Join-Path (Split-Path -Parent (Get-Location).Path) "dqcp_dmrg_qa_runs"
python -B qa/n6/submit.py . $sha $tag
python -B qa/n6/submit.py . $sha $tag --submit
~~~

第一条 Python 命令只在内存检查归档和语法。第二条打印 Slurm 作业号。把作业号赋给 $job，立即收取回执，以免 Slurm 清理短期记录。collect.py 按十秒间隔查询直至结束，终态和相应日志一起保存，失败作业也保留。重复运行应换标签和输出文件，脚本拒绝覆盖。

~~~powershell
$job = "替换为上一步返回的数字"
python -B qa/n6/collect.py $tag $job $evidence --wait
$receipt = Join-Path $evidence "$tag-$job.tar.gz"
$base = "7d81baeb1df786645fdc7c6615828abc5cb3fdd8"
python -B qa/n6/audit.py $receipt $sha --repo . --before qa/n6/receipts/pre02-44713.tar.gz $base
~~~

在合并后一次运行中，将 --before 的两个值换成**合并前那次的收据和完整 SHA**，直接比较两个提交。默认验证各自相对冻结 DMRG 参考的误差，同时比较两次末态能量、斜率、L² 和 C₂。每次只验当前收据可省略 --before。保留最新提交的实际校验文件在仓库外，避免为了记载新 SHA 又产生新的待测提交。

无需集群即可重读已归档的一次检查。--repo 会核对该提交的完整源码树标识、所选文件、Git 归档字节和基准哈希，要求本地具有被测提交。使用不同 Git 版本导致 tar 元数据不同时，应核对版本与导出配置。省略 --repo 只核对收据及其记录的 SHA，不能确认本地仓库内容。审查程序不解包执行压缩文件中的任何代码。

~~~powershell
python -B qa/n6/audit.py qa/n6/receipts/pre02-44713.tar.gz 7d81baeb1df786645fdc7c6615828abc5cb3fdd8 --repo .
~~~

## 2　实算口径和依赖

[源清单](sources.txt) 由 git archive 在提交根选取 v0.3.0 与 v0.4.0，配套工具以 qa/n6 单独打包并留哈希。44508、44506、44507 的 g=0.860 冷启和 44512、44510、44511 的 g=0.862 续算，是 [reference.json](reference.json) 的已公开 DMRG 对照，顺序为真空与 S 双根、J、T。每项保留产生它的 result.json 摘要。参考只用于事后离线比对，不作冷启种子、截断或停止判据。

- [run.sbatch](run.sbatch) 在 example-node-384-0 上申请 4 个物理核、12 GiB，关闭同核双线程，复用 pin.py、timed.py，四个物理核顺序跑六个通道任务及计划和合并。与原 N=6 计划相比，J、T 从两个物理核改用同一分配的四个核。模板与实际计划分别保存。
- [gate.py](gate.py) 复用 cal14/plans.py、solve14.py、stitch.py，调用 fastg/move.py、v0.3.0 的 AB、paired 和两个版本的检查点。每个通道另起 Python 进程。固定种子 1260702，J、T 分别加 101、102。双根名义上限 256，初始 128、扩充 256，最初六扫、热启四扫。J 和 T 各用 1200、两轮四扫。真空和 S 使用完整 Spin(5) 单态、Lz=0，目标辅助算符 H+8L²；J、T 使用两个 SU(2) 通道，J 求 H，T 求 H+8C₂。报告的能量均为物理 H。
- 双根同时做边界与整链测量，恢复末态后再测。AB 用新的驱动器从检查点恢复并重新测 H、P、L²、C₂。固定态下 H(g)=H(0)−gP，斜率为 −⟨P⟩。真空和 S 的 C₂ 由内部单态固定。校验根序、保真、态标签、局部残差、真实同档漂移及跨 g 转移。冻结参考的四项最大允许偏差均为 10⁻⁸；双根局部残差上限 10⁻⁹。R=(E₀−3Eⱼ+2Eₜ)/(Eⱼ−E₀) 与 Δₛ=2(Eₛ−E₀)/(Eⱼ−E₀) 按实测重新计算。两个 g 是回归端点，不要求任一达到定标根。
- **禁用 ED。** 旧版 fusion.py 对 fsdmrg.ed 的依赖限于单轨道产生湮灭的符号。先核对该模块只导入并定义函数，随后封禁扇区构造、建矩阵、谱求解、全态自动核验，以及双根的小矩阵稠密回退。允许求双根展开用的至多 2×2 Gram 矩阵正定性，AB 的单态 1×1 归一化 H/G。每刀须为 block2 的迭代 Olsen 算法。本轮未运行任何 ED 对照或自动 ED。
- 已验证环境为 research-cluster 的 venv_block2、CPython 3.9.25、block2 0.5.4、NumPy 2.0.2、SciPy 1.13.1、psutil 7.2.2、tomli 2.5.0，OpenMP 固定，BLAS 单线程。44713 共选 49 个源码文件，工作进程实际导入 37 个。另有 2 个独立启动脚本、4 个原生构建文件。为保留包边界还带入 profile_scan.py、verify_reduced.py、joint.py、spin_dmrg/run.py、stream_verify.py 和 verify.py，这六个文件没有在本轮求解进程内加载。
- 集群若有编译器，使用 v0.3.0/tests/native_action.sbatch 的 build 分支和 v0.4.0/tools/env_batch/build.py。缺少 g++ 时，复用 main-qa-1223/native-cache 下按 [cache.sha256](cache.sha256) 文件自身摘要标识的独立副本。脚本核对四个源文件、两个动态库、两套源的逐字节一致性，随后才加载本次工作目录的库。缓存键为 1fc5d83a2a3703cd0f7c826ce1be7a0b36c18903d6e57f4e0b4186c6ecb74f41。原件为已核验的 LP64 MKL、GNU OpenMP 版本 native_gemm 和 project，来自先前独立试验 c0f014d 的部署快照，原始输入摘要为 2d452649d2f84d97ea4f217a54e72273db83828b7524148397dcf746f40736c1。复制后已对全部六项做 cmp 和 SHA-256 比对，运行不再依赖原实验目录。也可显式传 --cache 指向另一份相同布局、带 cache.sha256 的已核验缓存。源文件变化时须在有工具链的受控环境重新构建并核对，不能直接复用不匹配的二进制。

## 3　首轮实测及限制

| 项目 | 实测 |
|---|---|
| 候选 SHA | 7d81baeb1df786645fdc7c6615828abc5cb3fdd8 |
| 源码树 | 01db08e6ccec6bfba2bc4f91dffb575874d137bf |
| 求解源码归档 SHA-256 | 39116fb469af7bc658fc0c14215b40e75451e8075ac2579f439aad0310d99a4c |
| 参考 SHA-256 | 61b6a98ca5c8fc9e5b584b82b4a972e283e2a47f702318a31a683aa9406ea535 |
| 44713 收据（原附件 pre02-44713.tar.gz） SHA-256 | ae3b5ce42e3803380c08b29e47d317af2eb07aca620a1d8c7eff2119a0c3ea6c |
| 终态和资源 | COMPLETED 0:0，Slurm 28 秒，申请 0.0311 核时，工作进程 26.69 秒，CPU 28.34 秒，最高 RSS 290.37 MiB |
| 对照最大差 | E 1.24×10⁻¹⁴，斜率 2.60×10⁻¹⁰，L² 4.14×10⁻¹³，C₂ 2.22×10⁻¹⁵ |
| 物理复核 | 末态重载最大差 2.67×10⁻¹³，跨 g 转移最大差 4.27×10⁻¹²，最大双根局部残差 7.37×10⁻¹⁰ |
| 冷启端点 | R=0.000660009681，Δₛ=2.9361028355 |
| 续算端点 | R=−0.000261119113，Δₛ=2.9365985074 |

第一次 44708 因计算节点缺 g++ 在进入求解前退出，Slurm FAILED 127:0，失败日志另存。44713 采用原先通过核验的两项动态库，随后把库、源码与摘要迁移至独立缓存。历史收据保留当时的提交脚本和实际加载路径。当前默认缓存位置与 44713 当时的准备步骤不同，必须以每次新提交的实测结果为准。收据包含原始日志、输入摘要、各轮物理值、时间、重载记录和检查点清单；不包含波函数、编译产物或新的生产数据。

## 相同型号节点的选择

默认节点仍为 `example-node-384-0`。若其可分配内存不足，先检查同型号空闲节点，在预检和提交两步使用同一个参数，如 `--node example-node-384-1`。只允许单台 `example-node-384-0` 至 `example-node-384-4`。实际节点应与部署清单、控制器回执、十个阶段的记录一致。旧清单未写节点时固定按 0 号验收。物理核数、禁止同核双线程、内存上限、冷启和换点检验保持一致。不同节点的验收时间不可作为同机加速证据。
