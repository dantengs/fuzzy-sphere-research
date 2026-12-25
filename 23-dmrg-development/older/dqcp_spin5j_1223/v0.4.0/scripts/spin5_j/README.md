# 单根守恒流的冷启动对照

固定 J 的三个公开尺寸，先读 [计划](../../../../../branches/spin5-j/v0.4.0/scripts/spin5_j/PLAN.md) 和 [结果与局限](../../docs/Spin5守恒流实测.md)。主线默认求解不读本目录。`bench.py` 的两个子进程分别执行冷启动求解、重载及独立核验。所有依赖通过批脚本的 `PYTHONPATH` 指定。代码仅复用单个轨道上四个费米模式的符号规则，显式封锁扇区构造和 ED 求解。这里没有自动小体系 ED 验算入口。

## 来源与准备

1. 代码开发起点是 `ec670f4`。`80ba649` 增加带虚拟表示的末站读出，`e21938c` 引入 T 分支 `14e92f1` 的单根引擎。`3731f69` 复用 `ad5da51` 的独立核验组件。N=10 使用 `418db34`，末站局部恒等式使用 `1b715c5`。早期 N=6、8 对照采用的提交可查各任务 `.final` 的 `SubmitLine`。不可将不同提交的参数按同一版本解释。
2. 在独立实验目录创建 `native`、`logs`、`runs`。从项目根下的 `dqcp_dmrg` 执行 `git -c core.autocrlf=false archive <commit> v0.3.0/fsdmrg v0.4.0/spin_dmrg v0.4.0/scripts/spin5_j v0.4.0/tools/verify_join.py`，解包到实验目录的七位短提交号子目录。`native/pin.py` 取 `73fcbad:dqcp_dmrg/v0.4.0/scripts/cal14/pin.py`。登录端只作传输、校验和提交。
3. `native/_native_gemm.so` 与 `native/native_gemm.py` 来自 `calibration-speed-1223/parent/a11/v0.3.0/tests` 的已核验构建，源码在 `v0.3.0/tests`。`3731f69` 起需在对应快照下的 `v0.4.0/tools/verify_native` 放入 `join.so`，本次沿用 `verify-jt-1223/7bcceb2` 的构建。源码与构建方法见 [build.py](../../../../../main/v0.4.0/tools/verify_native/build.py) 和 [join.cpp](../../../../../main/v0.4.0/tools/verify_native/join.cpp)。集群统一依赖 `/work/example/dqcp_dmrg/venv_block2`，block2 0.5.4、NumPy 2.0.2、SciPy 1.13.1。完整文件指纹见 输入与收据（原附件 ） 中 `native.sha256` 和每个提交号对应的清单。若更换工具链，需另存新构建指纹与比较结果。
4. 从实验目录校验对应清单并提交。每份输出独占按作业编号命名的子目录，索引包括 `submissions` 的作业号顺序和 `logs` 中的启动记录、标准输出、调度终态。作业结束后立即用 `scontrol show job -o <job>` 采集 `logs/<job>.final`。这套机器的调度账本会把同核兄弟线程一同计入 `NumCPUs`，物理核时使用 `CPUs/Task` 与绑定回执。

## 复核现有结果

在本版本的 `v0.4.0` 中运行 `python -B scripts/spin5_j/summarize.py`，只用 Python 标准库。脚本核验收据 SHA-256、源清单、任务终态、物理核绑定、运行身份、后验算符期望与精度口径，并逐字节比较 `summary.csv`、`comparisons.csv` 和 `centers.csv`。在新建归档目录第一次生成汇总时可传 `--base <directory> --generate`，已有文件不会被覆盖。检查点的模型张量只留集群，随归档保存清单与完整标记。

## 再现的参数

从 `logs/<job>.final` 提取原命令和资源，替换为独立实验目录。`run.sbatch` 接收快照号、方法（`spin` 或 `ab`）、尺寸、种子、额外方向数和逗号分隔的键维。每个数字代表一次单向扫。对照用同一耦合、同一种子整数和同一线程数，各自随机初始化，不交换测得态。

`replay <job>` 只允许同目录白名单内已核验的小尺寸态。`terminal` 仅检查末站的磁分量张量恒等式，不求链的本征态。N=6、8、10 必须按 [计划](../../../../../branches/spin5-j/v0.4.0/scripts/spin5_j/PLAN.md) 先检查前一尺寸的物理结果，再进行后续对照。批脚本只限制每个任务，所有同时运行任务的申请总量须在提交时另计。

`4dc7ece` 引入 T 分支 `e78f272` 的完整 `sweep.py`。版本不同会改变 `extra>0` 的含义。这次追加对照从第二扫开始只在中央切口扩充物理残差方向，其他切口不额外压缩。早期对照全部用 `extra=0`。
