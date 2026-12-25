# 边界抽样版代码与复算入口

这个分支针对首个能隙，使用本项目编写的蒙特卡洛内核和独立的 FuzzifiED 对照。[计算方法](../../../07-ising-series/20261221-0138-boundary/coordination/METHOD_ZH.md) 说明随机变量、投影及其局限，[上一版索引](../ising-onegap-20261221-series/CODE_TREE.md) 记录其他分支和独立 ED 的代码。

## 求解器

本地工作树为 ising-onegap-boundary，属于 `dqcp_standalone` 仓库。分支为 `codex/ising-onegap-boundary`，冻结提交为 `a8d64d40633395c92c1ddf7126e63dffc735c584`。未合并或推送。

| 文件 | 内容 |
|---|---|
| [物理约定](../../../07-ising-series/20261221-0138-boundary/coordination/ONEGAP_CONTRACT.md) | 模糊球哈密顿量、绝对总能量、奇态全部相干项、虚时间约定 |
| [boundary.py](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/boundary.py) | 以整数运算求阶数提议率，按指定种子生成每层阶数与边界组，测量分母及能量分子 |
| [series.py](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/series.py) | 沿用赝势张量、空穴收缩、两个宇称的四维表示和传播递推 |
| [test_boundary.py](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/test_boundary.py) 与 [test_series.py](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/test_series.py) | 检查完整带符号占据基、试探态、矩阵元、归一化、随机调用顺序和失败处理 |
| [BOUNDARY_PLAN.md](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/BOUNDARY_PLAN.md) 与 [SERIES_STAT.md](../../../07-ising-series/20261221-0138-boundary/mc/experiments/ising_mc_benchmark/SERIES_STAT.md) | 封存前确定的采样方案、统计判据、误差传播及停止规则 |

源码包 (`mc_source-a8d64d4.tar`) 的 SHA-256 为 `c9fb322888df928894bbc6fbce1da5c55be35f5575730e74cdec2fac23321186`。命令接口为 `python -B -E -s boundary.py STAGE ABSOLUTE_NEW_DIR`，STAGE 一次只接收一个获准阶段。每个阶段使用一个新目录，避免覆盖历史数据。重放需使用同一版本、同一环境和原授权条件。

## 复核与数据

[调度文件](../../../07-ising-series/20261221-0138-boundary/coordination/one_task.sbatch) 和 [单步脚本](../../../07-ising-series/20261221-0138-boundary/coordination/sealed_step.sh) 将计算限制在 ResearchCluster 的 `normal` 分区、`epyc9755` 特征、一个 CPU 线程。环境为 Python 3.9.25、NumPy 2.0.2、SciPy 1.13.1。[集群环境记录](../ising-onegap-20261221/RUNTIME_NOTES.md) 也列出独立参考端 Julia 1.11.7 和 FuzzifiED 2.0.1 的位置。

1. [随机流核对](../../../07-ising-series/20261221-0138-boundary/coordination/check_boundary_stream.py) 只重放发生器，逐条检查两种宇称的每层阶数和分组，包含舍弃样本。
2. [逐条数值重建](../../../07-ising-series/20261221-0138-boundary/coordination/verify_boundary.py) 和[共享检查](../../../07-ising-series/20261221-0138-boundary/coordination/verify_orders.py) 独立验证抽样率、权重、分子及归一化。用另一种有理数递推核对浮点抽样率向上取整。对哈密顿量插入，同时检查原始算符恒等式和浮点舍入界。
3. [统计比较](../../../07-ising-series/20261221-0138-boundary/coordination/compare_boundary.py) 使用[共享参考读取器](../../../07-ising-series/20261221-0138-boundary/coordination/compare_onegap.py)，直接读取封存原始记录及相同总投影时间的独立参考。[合成检验](../../../07-ising-series/20261221-0138-boundary/coordination/check_compare_boundary.py) 验证标签核算、删块、缺失数据、阶段停止和最终判定。
4. [比较入口](../../../07-ising-series/20261221-0138-boundary/coordination/checked_review.sh) 顺序调用随机流核对、[数值重建入口](../../../07-ising-series/20261221-0138-boundary/coordination/review_step.sh) 和统计比较。只有此前所有要求均通过，才评估下一项。

集群目录为 `ResearchCluster:/scratch/researcher/ising_onegap_n5_20261221_boundary`。各阶段原始输出位于 `mc/results/<stage>-a1/mc/`，独立比较和状态分别位于 `review/attempts/<stage>-a1/report/comparison.json` 和 `status.json`。独立参考源代码冻结在 `codex/ising-onegap-fuzzified` 的 `4b38d211788554bb598158ecfc089fcd439865bc`，见封存索引 (`ED_PRIVATE_REFERENCE_INDEX.md`)。
