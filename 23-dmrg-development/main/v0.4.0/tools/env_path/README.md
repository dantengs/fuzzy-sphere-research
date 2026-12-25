# 小尺寸双根环境路径试验

本目录为独立分支 `feature/pair-env-next` 上的可选实验。基线沿用[已验收双根插件](../../speed/README.md)，约束见[测量前冻结的计划](PLAN.md)。[原始收据和测量结论](../../results_cluster/env_path/README.md)单独归档。生产入口、原插件文件和原生矩阵乘核不变。

## 实现的边界

原 [fastenv.grow](../../speed/extension/overlay/fastenv.py) 先枚举父块、粒子数变化、局部占据、左右耦合路径，查找线性系数，最后按项调用 [Views.project](../../speed/extension/env_reuse/views.py)。[Batch.flush](../env_batch/benchmark.py) 交给 [project.cpp](../env_batch/project.cpp) 以目标为单位并行进行矩阵乘。原版在批次之间用 Python 循环准备下一组工作。

[bridge.py](bridge.py) 先重验原清单和所有文件，在每个全新实验目录写出 candidate。它只在 fastenv.grow 已完成路径、方向和共享条件筛选后增加一次可选调用，其他七个数值模块、入口、基础来源与加载器保持原样。清单覆盖派生插件本体。单独的 inputs.sha256 还固定 bridge.py、walk.cpp、walk.so、两个原生库以及全部调用方源码。**仅复制 candidate 不能复现这个试验。**

1. [walk.cpp](walk.cpp) 通过 CPython 公开 API 读取已准备的路径。轨道局域占据范围 0 到 4，按原字典与列表次序遍历。反向用局域 ket 占据数乘父粒子数差判断费米符号，正向用父 ket 粒子数乘局部变化判断。局部厄米约化仍只在对角通道跳过原先跳过的标签对。未更改球面角动量或 Spin(5) 约化。
2. 用单次增长中已存在的标签对象索引目标矩阵。相同值却使用不同对象时，创建操作会在 Python 端拒绝重复矩阵。只缓存本次调用的目标索引，不跨模型或扫数复用矩阵。系数缺失继续调用原 edge.matrix，溢出表的大小和清空规则不变。矩形物理增长只压缩 ket，保留全部 bra 方向。输出行切片仍由 NumPy 创建。
3. 满 8192 项调用相同的 flush。超限项回原 project，先清队列，再按原分块收缩。需局部回退的部分共享路径、无投影的端点和非批处理调用留在原分支。每刀作用顺序、局部 Davidson 求解、截断与误差预算不变。
4. 新增的 C++ 在持有 Python 全局解释器锁的控制线程执行，只减少串行调度。既有 OpenMP 批处理继续独立并行。没有并行化 Python 字典，没有改变 BLAS 线程数。CPython 3.9 的符号和系统库须一致。该调度器依赖原 Views 的队列、超限判据和路径布局，修改任一条件均需重新检查。

## 复核或重新构建

**离线复核**只需 Python 3.9 以上标准库和包含实测提交的完整 Git 仓库。在仓库根运行下列命令。它们不需要数值依赖或集群连接。

~~~bash
python -I -S -B v0.4.0/tools/env_path/report.py
python -I -S -B v0.4.0/tools/env_path/test_report.py
~~~

report.py 根据冻结提交重建归档，检查所有输入摘要、终态、绑定、动态库来源、加载模块、双根记录、两代检查点清单与边界物理量，并逐字节比较两份 CSV。test_report.py 用内存副本模拟父态变化、错根、禁用操作、投影缺项、检查点改写、峰值异常和边界错判。收据不含波函数，离线只核对当时记录的张量摘要和读数。数值作业通过 [QA 防护](../../../qa/n6/gate.py) 屏蔽精确对角化、自动核验和局部稠密回退，仅允许原来的局部符号、最高权计算和双根正定性检查。

**集群复算**沿用 [cluster.py](cluster.py) 的 stage、[build.sbatch](build.sbatch)、[run.sbatch](run.sbatch) 和 [trial.py](trial.py)。使用新的短目录名和完整测试提交号。例如在 PowerShell 中先设定变量。

~~~powershell
$tool = "v0.4.0/tools/env_path/cluster.py"
$sha = git rev-parse HEAD
$build = "build-" + $sha.Substring(0,10)
python -I -S -B $tool $build --sha $sha --submit
python -I -S -B $tool $build --collect $buildJob
~~~

将 `$buildJob` 设为第一条命令返回的 Slurm 作业号后立即收取，核对 .final 和构建命令。用所得 build.sha256 中 walk.so 的摘要赋值给 `$library`。计算节点会比较源码、x86-64 架构、libpython 与动态链接状态，还需已核验的[原生缓存](../../../qa/n6/cache.sha256)。按 N=6、8、10 逐级重复下面的步骤，小尺寸使用 ab，N=10 使用 abba。每次换新标签，先检查资源和上一级结果。

~~~powershell
$tag = "trial-" + $sha.Substring(0,10) + "-n" + $n
python -I -S -B $tool $tag --sha $sha --n $n --order $order --build $build --library $library --submit
python -I -S -B $tool $tag --collect $job
~~~

`$job` 使用本级最新返回值。以下命令另行检查[队列和缓存边界](edge.py)。`--n 6` 仅指定小尺寸资源和系数缓存预算，此项只在两个新进程运行构造的投影样例，不生成父态。

~~~powershell
$tag = "edge-" + $sha.Substring(0,10)
python -I -S -B $tool $tag --sha $sha --n 6 --edge --build $build --library $library --submit
python -I -S -B $tool $tag --collect $edgeJob
~~~

计算与编译均通过 Slurm 运行。收据复用标准 N=6 的短期终态收集器，保存在 results_cluster/env_path 下，拒绝覆盖旧文件。离线检查新批次时将本次构建归档放在第一项，随后按顺序给出已完成的 DMRG 归档和可选的边界归档。可逐级检查，输出只到终端。下例复核原始批次。

~~~powershell
$r = "v0.4.0/results_cluster/env_path"
python -I -S -B v0.4.0/tools/env_path/report.py --receipts "$r/build01-44751.tar.gz" "$r/a1-44755.tar.gz" "$r/a2-44756.tar.gz" "$r/a3-44757.tar.gz" "$r/e1-44758.tar.gz"
~~~

新调用方需要先在隔离目录部署测试版 run.sbatch 的所有输入并执行相同的校验、固定物理核和防护。[trial.launch](trial.py) 在每次试验中启动独立进程。派生插件入口为本次目录的 candidate/worker.py，要求当前工作目录含校验过的 walk.so，Python 搜索路径含 v0.4.0/tools/env_path，`DQCP_ENV_MANIFEST_SHA256` 为派生清单的 SHA-256，`DQCP_ENV_MIB=96`。原版插件清单、生产启动脚本、默认环境和尺寸许可均无需改动。集群入口只接受 N=6、8、10。

walk.cpp 沿用 project.cpp 的原生面板维数检查，要求各轴在 1 到 2²⁰ 内。该范围内只要总工作量超出 2¹⁸ 就交回 Views。单轴超出范围会报错，未实现对这种输入的自动回退。不要将该限制误作所有 NumPy 输入均可替换的承诺。
