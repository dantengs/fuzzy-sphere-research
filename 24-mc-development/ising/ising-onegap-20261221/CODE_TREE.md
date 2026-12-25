# N=5 模糊球 Ising 单能隙的代码与数据

本轮只比较基态与最低交换奇、总轨道角动量为零的态。两个工作树属于 `E:/research/DQCP_PQMC/dqcp_standalone/.git`，未合并到主工作树，也未推送。下列提交固定了本轮科学输入。

## MC 分支 `codex/ising-onegap-mc`

工作树 从 `adb40a7` 分出。提交 `81914bf` 确定 [模型和试探态](../../../06-ising-ground/20261221-0021-onegap/coordination/ONEGAP_CONTRACT.md)，`bc61143` 实现奇态，`7035f5d` 固定运行环境，`38209b0` 冻结统计方案。集群快照见 mc_source-38209b0.tar。

| 文件 | 职责 |
| --- | --- |
| [onegap.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/onegap.py) | 单点采样入口、奇态五个行列式的相干和、左右传播、原始逐扫记录 |
| [ground.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/ground.py) | 偶态、逐层更新、QR 正交化、单粒子传播、能量估计 |
| [physics.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/physics.py) | 模糊球赝势、辅助场分解、奇态的非归一化哈密顿量矩阵元 |
| [estimates.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/estimates.py) | 原生删块误差估计 |
| [test_ground.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/test_ground.py) 与 [test_onegap.py](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/test_onegap.py) | 代数、带符号占据基、实际短路径双向更新、插入测试 |
| [ONEGAP_PLAN.md](../../../06-ising-ground/20261221-0021-onegap/mc/experiments/ising_mc_benchmark/ONEGAP_PLAN.md) | 激活的阶段、随机流、初始舍弃数、统计判据及停止规则 |

`ground.py` 和 `physics.py` 中留有旧实验入口。此次用 `onegap.py` 的 `STAGES` 和 `KEEP`，单次只执行点名的一个阶段。没有读入精确谱、ED 本征矢或其他耦合的结果。

## 独立 ED 分支 `codex/ising-onegap-fuzzified`

工作树 从 `58f44b3` 分出。`0f02ab6` 组装并求解目标态，`4b38d21` 加入有限投影能量的绝对数值误差估计。Julia 1.11.7，FuzzifiED 2.0.1。

- [model.jl](../../../06-ising-ground/20261221-0021-onegap/ed/experiments/ising_fuzzified_benchmark/model.jl) 构造独立模型。
- [onegap.jl](../../../06-ising-ground/20261221-0021-onegap/ed/experiments/ising_fuzzified_benchmark/onegap.jl) 解析全局基态和奇标量最低态，并给出相同试探态的有限投影参考。
- [接口约定](../../../06-ising-ground/20261221-0021-onegap/coordination/ED_REFERENCE_SCHEMA.md) 和 封存索引 (`ED_PRIVATE_REFERENCE_INDEX.md`) 记录来源、误差口径和文件校验值。各投影时间的参考文件分开保存。

## 独立比较与追溯

[比较器](../../../06-ising-ground/20261221-0021-onegap/coordination/compare_onegap.py) 直接读取封存的两条逐扫序列和对应的独立 ED 参考，不依赖采样器的能量汇总值。[合成测试](../../../06-ising-ground/20261221-0021-onegap/coordination/check_compare_final.py) 使用人为构造的数据。[审查记录](FINAL_COMPARATOR_REVIEW.md) 给出对应文件指纹。

[运行入口](../../../06-ising-ground/20261221-0021-onegap/coordination/one_task.sbatch) 配置单线程环境，[单次运行脚本](../../../06-ising-ground/20261221-0021-onegap/coordination/sealed_step.sh) 只启动指定步骤。运行记录 (`RUN_N5_PILOT.json`) 和 作业证据 对应 [集群环境](RUNTIME_NOTES.md)。远程目录为 `ResearchCluster:/scratch/researcher/ising_onegap_n5_20261221`。原始样本位于 `mc/results/pilot-a1/mc/`，完整比较位于 `review/attempts/pilot-a1/report/`，其余参考独立保存在 `ed/`。
