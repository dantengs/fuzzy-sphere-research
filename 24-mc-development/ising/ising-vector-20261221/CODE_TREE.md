# N=5 第二个能隙的源码和对照入口

本页只记录计算流程。能量、参考谱和误差单独保存在获准公开的报告中。[标量计算入口](../ising-onegap-20261221-boundary/CODE_TREE.md) 列出基态和最低 \(0^-\) 态的来源及更早的实现。

## 两份独立的源码

两个分支都属于本地 `dqcp_standalone` 仓库。下表中的 tar 包对应实际送往集群的冻结文件。工作树另含历史入口。

| 用途 | 分支和版本 | 源码包 |
|---|---|---|
| 随机投影 | `codex/ising-vector-mc`，`b4512513e3816ed1af1f253fc01e4a49e5cc3602` | MC 源码 (`mc_source-b451251.tar`) |
| 独立精确对角化 | `codex/ising-vector-fuzzified`，`d138b4d0245e42770053b0930b866b59e44241ef` | ED 源码 (`ed_source-d138b4d.tar`) |

- MC 包的 SHA-256 为 `1b8de9138b66448c8bc0e58e4cc50296c712232a4d792249b2894d997fc9214c`。
- ED 包的 SHA-256 为 `19c95ce3f614dc1bea03cf06c44ee636c09bc3fa91d659eaa379990074a43a73`。

[公共哈密顿量](../../../07-ising-series/20261221-0157-vector/coordination/ONEGAP_CONTRACT.md) 固定了轨道顺序、交换宇称、赝势和能量零点。[向量态约定](../../../07-ising-series/20261221-0157-vector/coordination/VECTOR_CONTRACT.md) 固定了角动量、相干试探态、投影长度及能隙比。MC 仓库中的公共约定经 Git 换行归一化，已核对其与传输原件只相差一个回车字符。

### MC 端

| 入口 | 用途 |
|---|---|
| [vector.py](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/vector.py) | 收缩赝势得到三维扇区，构造提议率，按层抽泊松阶数和边界组，输出每次抽样的成对测量 |
| [series.py](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/series.py) 和 [boundary.py](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/boundary.py) | 本项目此前的传播递推、常量和正值检查 |
| [test_vector.py](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/test_vector.py) | 用完整的费米占据基独立核对矩阵元、角动量、试探态和扇区闭合性，测试阶数、边界插入与记录 |
| [VECTOR_PLAN.md](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/VECTOR_PLAN.md) 和 [VECTOR_STAT.md](../../../07-ising-series/20261221-0157-vector/mc/experiments/ising_mc_benchmark/VECTOR_STAT.md) | 修正后的正式推导和冻结判据，取代讨论阶段的初稿 |

实际命令接口为 `python -B -E -s vector.py STAGE ABSOLUTE_NEW_DIR`。只允许执行单个已获准阶段。计算环境为 Python 3.9.25、NumPy 2.0.2 和 SciPy 1.13.1。

### 独立参考端

[model.jl](../../../07-ising-series/20261221-0157-vector/ed/experiments/ising_fuzzified_benchmark/model.jl) 通过 FuzzifiED 在固定粒子数的占据基上建立模型。[vector.jl](../../../07-ising-series/20261221-0157-vector/ed/experiments/ising_fuzzified_benchmark/vector.jl) 分离角动量和交换宇称，检查最低态重数、试探态投影及有限投影时间参考。[输出协议](../../../07-ising-series/20261221-0157-vector/coordination/VECTOR_ED_SCHEMA.md) 说明数值误差和字段。[启动脚本](../../../07-ising-series/20261221-0157-vector/coordination/ed_step.sh) 使用 Julia 1.11.7 和 FuzzifiED 2.0.1，独立于 MC 运行。

## 比较和作业

1. [原始记录核对](../../../07-ising-series/20261221-0157-vector/coordination/verify_vector.py) 逐条检查包括舍弃段在内的随机数、阶数、边界标签与测量，检查能量及绝对归一化。沿用 [verify_boundary.py](../../../07-ising-series/20261221-0157-vector/coordination/verify_boundary.py) 和 [verify_orders.py](../../../07-ising-series/20261221-0157-vector/coordination/verify_orders.py) 的算术检查。
2. [输入核对](../../../07-ising-series/20261221-0157-vector/coordination/vector_io.py) 只使用相同阶段的已封存标量数据和参考。原标量判定由 [compare_boundary.py](../../../07-ising-series/20261221-0157-vector/coordination/compare_boundary.py) 和 [compare_onegap.py](../../../07-ising-series/20261221-0157-vector/coordination/compare_onegap.py) 确定。
3. [统计推断](../../../07-ising-series/20261221-0157-vector/coordination/vector_inference.py) 保留共享基态的协方差、分母可分辨性、Fieller 区间和投影判据。[比较入口](../../../07-ising-series/20261221-0157-vector/coordination/compare_vector.py) 限制读入范围，前一项未通过就停止。[人工数据测试](../../../07-ising-series/20261221-0157-vector/coordination/check_vector_inference.py) 覆盖比值和能隙判据。
4. [Slurm 作业](../../../07-ising-series/20261221-0157-vector/coordination/one_task.sbatch) 申请 ResearchCluster 的 `normal` 分区、`epyc9755` 特征及单线程。[单步入口](../../../07-ising-series/20261221-0157-vector/coordination/sealed_step.sh) 分开执行单元检查、单阶段 MC 和比较，没有自动递进。

集群目录为 `ResearchCluster:/scratch/researcher/ising_vector_n5_20261221`。MC 的 `mc/results/<stage>-a1/mc/` 保存 `vector.jsonl` 与 `summary.json`。参考位于 `ed/attempts/<beta>-a1/data/`。比较产物位于 `review/attempts/<stage>-a1/report/`。[范围约定](../../../07-ising-series/20261221-0157-vector/coordination/VECTOR_SCOPE.md) 规定每次递进都需要独立复核，不允许把不同投影或不同随机流合并。

## 如何核对摘要和统计表的末位

原始摘要 (`summary.json`) 中的能量字段 `E` 先对分子和分母各自用 `math.fsum` 求和并生成双精度均值，再相除。应将它与比较表中对应试探态的 `reconstructed.E` 对照。报告和 CSV 使用 `windows.main.energy.value`，这里把每个已记录的双精度观测值转成精确有理数，求和、取比之后才转回双精度。两条路径都由同一份[已冻结的比较程序](../../../07-ising-series/20261221-0157-vector/coordination/compare_boundary.py) 定义。

15 条分阶段态能量中，有 5 条在两种舍入顺序下末位不同，分别为初次试算的奇标量和向量、延长投影的奇标量，以及长投影的偶标量和向量。最终细分层的三个能量逐项相等。归档复核分别对照对应字段，未修改任何原始记录或比较文件。

在向量比较中，锁定的标量分阶段输入 各自保存当时已获准的标量记录。五组独立对照的原始文件还可在 向量测量 和 标量测量 中核对。
