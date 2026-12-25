# 从公开 T 末态切换耦合

这里是受限的单根 DMRG 热启动试验，覆盖内部 Spin(5) 单态、轨道 Lz=2 的 Tμν。AB 用两个 SU(2) 子群约化。两种表示各自恢复原始末档的矩阵乘积态，各做两轮往返。**没有把两种表示的检查点互相转换。** 在 [预案](PLAN.md) 中列出耦合、键维、误差门槛与测试顺序。[数值结果](../../results_cluster/spin5_t_warm/README.md)区分求解、测量和原末态的独立复测。

## 如何核对

在独立仓库根目录执行下列命令。除 `response.py` 复用原定标公式需 NumPy、SciPy 及 Python 3.11 以下的 tomli 外，离线复核只需 Python 3.9+ 与 Git。没有被测提交对象时可省去 `--repo`，此时无法额外核对部署 tar 与 Git 提交逐字节一致。原始收据作为数据读取，不执行其中内容，不解包到工作区。

~~~powershell
python -B v0.4.0/scripts/spin5_t_warm/test_design.py -v
python -B v0.4.0/scripts/spin5_t_warm/test_review.py -v
python -B v0.4.0/scripts/spin5_t_warm/review.py --repo --tables
python -B v0.4.0/scripts/spin5_t_warm/response.py --write
~~~

- [父态身份](parents.json)由 [design.py](design.py) 从六份[既有独立检查](../../results_cluster/spin5_t/checks.csv)生成，后续只比对，不覆盖。检查点的身份与代次始终属于原问题。重建新问题时同时记载新耦合、父作业号、冷启动代码清单、父独立复测和末代摘要。旧输入只读。AB 加载前逐分片复制到临时目录，Spin 恢复指定代次并比对整份扫描历史。
- [worker.py](worker.py) 验证物理核和实际载入的模块路径，禁用 ED、稠密和稀疏矩阵的特征值求解入口。读取单根物理算符的非平凡局部本征问题使用 block2 迭代 Davidson。核验进程还禁用 DMRG 扫描。 [warm.py](warm.py) 使用原始低层入口。在 AB 路径用独立的 H、L²、C₂ 与 P 矩阵积算符测量。Spin 路径测边界 H、L²、H(0)，C₂ 由单态边界给出零。复测进程用 AB 约化态和四个原始标量算符单独测 H、L²、C₂、P，包含全态残差。
- [review.py](review.py) 逐轮核对身份、恢复后的固定态线性等式、节点绑定和两代完整性，按既定门槛判断。 [response.py](response.py) 用旧 DMRG 同点的真空和 J 构造只替换 T 时的匹配差，单独报告对耦合的线性敏感度。这不能给出新的定标根。命令行的 `--tables` 与 `--write` 只新建缺失文件或比对已有字节。不要把额外复跑结果直接追加到已封存的汇总中。

## 集群复跑

资源限定为 research-cluster 中有余量的 `example-node-384-2`，16 个物理核，N=6、8、10 依次申请 12、20、40 GiB。进程按顺序使用相同亲和性，OpenMP 绑定物理核，BLAS 单线程。依赖现有 Python 虚拟环境、block2 0.5.4、[原生缓存](../../../qa/n6/cache.sha256)和原始独立测量的 `join.so`。共享库都在作业开始前核对散列。六个父态位于集群 `/work/example/dqcp_dmrg/v0.4.0/spin5-t-1223` 下的白名单子目录。缺少原始分片或身份不符时停止，不自动冷启动。

[cluster.py](cluster.py) 从指定提交打包实际依赖、隔离求解器、预案和父态索引，核对 63 个部署文件。每一轮新建 `/work/example/dqcp_dmrg/spin5-t-warm-1223` 下的独立目录。[作业入口](run.sbatch) 使用 [stage.py](../spin5_t/stage.py) 组装冻结的 T 代码，核对 53 个原始输入及 7 个原生库清单项。生产导入路径不参与。示例命令仍在独立工作树的仓库根运行，提交前确认资源和计算授权。新标签不可复用。

~~~powershell
$entry = "v0.4.0/scripts/spin5_t_warm"
$sha = git rev-parse HEAD
$tag = "ret6-" + $sha.Substring(0,12)
python -B "$entry/cluster.py" $tag --N 6 --sha $sha
python -B "$entry/cluster.py" $tag --N 6 --sha $sha --submit
~~~

取得实际数字作业号后，立即收取收据，避免调度器清理终态。接收器只带回日志、元数据和分片摘要，实际波函数不出集群。失败时也保留证据，停止升级。

~~~powershell
$job = "替换为调度器返回的数字"
python -B "$entry/cluster.py" $tag --fetch $job
$file = "v0.4.0/results_cluster/spin5_t_warm/$tag-$job.tar.gz"
python -B "$entry/review.py" $file --repo
~~~

本次通过 N=6 验证后按 N=8 再 N=10 顺序更换尺寸和标签。仅 N=10 首次测量通过物理门槛、含复测节时至少 20%、峰值至多为 AB 的 110% 时，才允许用 `--reverse-after` 并提供首轮收据路径做反序重复。反序试次只改变两条路径的执行顺序，部署脚本须复核除调度入口外的归档字节相同。检查反序结果时要把两份收据一同交给 `review.py`。这里只给出独立试验，不启用生产定标，不改变生产前后测的要求。

## 后续独立测量候选，尚未实测

现有 [AB 约化核验](../../../v0.3.0/fsdmrg/verify_reduced.py) 与[流式拼接](../spin5_t/overlay/spin_dmrg/jt_verify.py)需要同时保留态和算符作用后的列，以计算全态残差。只需要标量期望值时，可考虑直接收缩同一原态的两条腿。既有 [paired.matrix](../../../v0.3.0/fsdmrg/paired.py) 依赖 block2 MPS，不能直接接收已拆成 AB 路径数组的 Spin 态。生产 Spin 环境又不能充当独立表示。可复用现有的路径转换、矩阵积算符原始分块和换耦合系数，只补独立标量转移。

设 $A_{axc}$ 是一站的 ket 矩阵，$a,c$ 为输入态左右约化标签，$x$ 为局域占据及自旋。$B_{uvw}$ 是同一态用作 bra 的矩阵，$u,w$ 为对应左右标签，$v$ 为局域标签。$l,r$ 是算符左右虚指标。令 $\mathcal{E}_{u l a}$ 是已收缩前缀的环境，左端从单位矩阵开始。对允许的局域耦合求和，有

$$
\mathcal{E}'_{w r c}=\sum_{a,x,u,v,l} f\,B_{uvw}^{\mathsf T}\,\mathcal{E}_{u l a}\, A_{axc}.
$$

此处 $f$ 是原始算符元素乘已有两个 SU(2) 的重耦合系数，同一指标的各路径须求和。实张量用转置即可。末端按物理目标标签取值，除以单位算符对应的范数，并加回算符常数。此法仅求 $\langle\psi|O|\psi\rangle$，不能替代 $\lVert(O-\langle O\rangle)\psi\rVert$ 核验。先用同代 N=6 检查点对照四个标量，再衡量 N=8、10 的总耗时与内存。若开销由大量小矩阵乘法主导，应先测重用已有原生乘法和分组的效果。本分支未执行这项新试验。
