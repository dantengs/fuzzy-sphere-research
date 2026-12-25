# 从既有 T 检查点读四个期望值

[数值对照](../../results_cluster/spin5_t_readout/README.md)和[原始预案](PLAN.md)仅覆盖 N=6、8、10 的已公开 Tμν 热启动末态。这里没有新增求解。生产代码、原 QR 全态核验、给定预案里的转点方式及收敛判据均保留。

## 读数方法

1. [seal.py](seal.py) 按[热启动收据](../../results_cluster/spin5_t_warm/README.md)核对 [endpoints.json](endpoints.json)。限制父作业、完整代码摘要、物理态标签、耦合、第二代清单和完整核验摘要。每次测量都只读其原始检查点，分片校验和临时恢复复用 [warm.py](../spin5_t_warm/warm.py)。
2. [measure.py](measure.py) 使用原 AB 单根矩阵乘积态的副本转为单站点形式。Spin 先沿 [charged_verify.state](../spin5_t/overlay/spin_dmrg/charged_verify.py) 去掉右边界、反射轨道和无截断拆分为 AB 路径，反射使 2Lz 从 +4 变为 −4。四个算符是轨道标量。复用 pyblock2 0.5.4 的 `algebra.io.MPSTools.to_block2` 以最右端为中心做 QR 规范化和装载。该接口从末站点推断最低可达内部自旋，本入口只接受内部单态 T。规范化和站点拆分仍使用无截断 QR。
3. [AB 构造器](../../../v0.3.0/fsdmrg/ab.py) 装载 H(g)、P、L²、C₂，调用 [paired.matrix](../../../v0.3.0/fsdmrg/paired.py) 的 `expectation` 直接在态上求一阶矩。测前测后都检查归一化。四项确定后才对照既有全量 QR 的同末态收据。没有构造完整的 Oψ，因而没有其与 ⟨O⟩ψ 之间的残差。使用旧防护并禁用 DMRG、ED、密集本征求解、态展开和随机初态入口。
4. [readout_report.py](readout_report.py) 离线核对新旧作业、进程亲和性、部署源码、状态代次、最大误差与峰值。独立比较原 QR 和求解时读数，记录首次被否决的 44770，区分不同版本和顺序。反序要求原 N=10 正序通过且节时至少 20%。

## 离线复核

从仓库根运行。只用 Python 标准库和 Git。检查 `--repo` 需要保留试验与热启动的提交对象。既有报表逐字节校验，缺失时才写入。程序只读取收据元数据，不反序列化波函数，不连集群。

~~~powershell
$entry = "v0.4.0/scripts/spin5_t_readout"
python -B "$entry/seal.py"
python -B "$entry/readout_report.py" --repo --tables
python -B -m unittest discover -s $entry -q
~~~

## 复跑边界

[打包工具](replay.py)和[调度入口](read.sbatch)部署 64 个输入文件，重建 53 个冻结 T 源文件。用集群已有 `venv_block2` 的 block2 0.5.4、NumPy、SciPy，原始波函数在 `/work/example/dqcp_dmrg/spin5-t-warm-1223` 的白名单父目录。仅允许 `example-node-384-2` 余量充足时顺序执行，申请和绑定 16 个物理核，关闭同核第二硬件线程，BLAS 单线程。新作业必须使用独立目录，N=6、8、10 各自内存申请 12、20、40 GiB。计时和峰值以实际子进程为准。首次 N=10 原生 16 线程方案被否决。以 8 线程 Spin 的 N=6 预演为例，以下只打包并打印元数据。

~~~powershell
$sha = git rev-parse ed18ef8
$tag = "read6-" + $sha.Substring(0,12)
python -B "$entry/replay.py" $tag --parent 44752 --sha $sha
~~~

实际重跑须另有计算授权。追加 `--submit` 时逐字节核对工作树中的被测文件并检查节点余量。提交后立即用同一标签执行 `python -B "$entry/replay.py" $tag --fetch $job`，其中 `$job` 取调度器返回的真实编号。每一级都按预案先核对，再手动推进，提交入口不会替执行者决定是否晋级。封存的七份原始收据和既有报表是固定集合，后续复跑请单独归档并在独立试验中制定新集合。
