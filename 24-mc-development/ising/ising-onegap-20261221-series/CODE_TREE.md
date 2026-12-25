# N=5 单点低能谱的代码位置

以下工作树都属于 `E:/research/DQCP_PQMC/dqcp_standalone/.git`。各分支独立冻结，本轮没有更改主工作树中的求解器，未合并或推送。所有比较共用[单点定义](../../../07-ising-series/20261221-0109-orders/coordination/ONEGAP_CONTRACT.md)和[参考接口](../../../07-ising-series/20261221-0109-orders/coordination/ED_REFERENCE_SCHEMA.md)。

| 分支与提交 | 入口与职责 |
|---|---|
| `codex/ising-onegap-mc` · `38209b0` | [原辅助场投影入口](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/onegap.py) 和[代码索引](../ising-onegap-20261221/CODE_TREE.md)。复用本项目已有的逐层更新、稳定化和模糊球张量。 |
| `codex/ising-onegap-symmetry` · `c526b83` | [中点宇称投影与整体更新](../../../06-ising-ground/20261221-0107-symmetry/mc/experiments/ising_mc_benchmark/symmetry.py) 和[试算记录](../ising-onegap-20261221-r2/R2_PILOT_ZH.md)。 |
| `codex/ising-onegap-series` · `d8311c8` | [正权重随机级数投影](../../../07-ising-series/20261221-0109-orders/mc/experiments/ising_mc_benchmark/series.py)。本项目按五轨道两个标量扇区的对称性编写的独立采样器。 |
| `codex/ising-onegap-fuzzified` · `4b38d21` | [模型](../../../06-ising-ground/20261221-0021-onegap/ed/experiments/ising_fuzzified_benchmark/model.jl) 和[单点独立参考](../../../06-ising-ground/20261221-0021-onegap/ed/experiments/ising_fuzzified_benchmark/onegap.jl)。Julia 1.11.7 和 FuzzifiED 2.0.1 仅用于参考端。 |

## 随机级数投影

- [推导与符号说明](../../../07-ising-series/20261221-0109-orders/coordination/METHOD_ZH.md) 给出试探态、四维基底、随机展开和适用范围。分析审查 (`SERIES_ANALYTIC_REVIEW.md`) 独立检查了表示和相位。
- [冻结方案](../../../07-ising-series/20261221-0109-orders/mc/experiments/ising_mc_benchmark/SERIES_PLAN.md) 和[统计判据](../../../07-ising-series/20261221-0109-orders/mc/experiments/ising_mc_benchmark/SERIES_STAT.md) 确定了独立随机流、每段测量数、统计误差、有效样本量及停止规则。不同版本的样本不混用。
- [物理测试](../../../07-ising-series/20261221-0109-orders/mc/experiments/ising_mc_benchmark/test_series.py) 以带费米符号的完整占据基逐项核对生产表示，测试矩阵闭合性、试探态、传播和归一化。完整占据基只用于这项检验。
- 采样快照 (`mc_source-d8311c8.tar`) 对应 `d8311c851ec21956dddc1d4365874070e36b5318`，SHA-256 为 `58c53fbdd29aa7ae7a736dbd5889abcb7d59bc35ff9c5ad02ace1ef326eb8453`。源码审查 (`series-review-final.txt`) 记录了审查范围。
- [调度文件](../../../07-ising-series/20261221-0109-orders/coordination/one_task.sbatch) 和[单阶段入口](../../../07-ising-series/20261221-0109-orders/coordination/sealed_step.sh) 每次仅执行一个指定步骤。采样器只接收阶段名和全新输出目录。每个扇区分别记录每次抽样的层阶数、左半与右半阶数、归一化分母和能量分子。比较程序使用封存副本，采样器不读取参考数据。
- 集群根目录为 `ResearchCluster:/scratch/researcher/ising_onegap_n5_20261221_series`。采样、比较和参考输入分别位于 `mc/results`、`review/attempts` 和 `review/inputs/ed`。作业固定在 `normal` 分区、`epyc9755` 特征、单核单线程。解释器为 Python 3.9.25，NumPy 2.0.2，SciPy 1.13.1。

代码可复算范围仅为本次 N=5 单点。使用同一哈密顿量时，通用辅助场表示与四维正权重表示的采样变量、误差来源和可扩展性各不相同。在第二种表示上验证成功也不能据此认定第一种表示已解决相关时间问题。
