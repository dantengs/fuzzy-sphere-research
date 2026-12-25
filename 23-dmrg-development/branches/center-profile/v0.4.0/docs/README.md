# v0.4.0 开发导航

以下是独立开发阶段的记录。常说的 v4 指 `v0.4.0/`。请在同一个检出目录中保留 [v0.3.0](../../../../main/v0.3.0/README.md)。当前程序仍从这里读取物理模型、双 SU(2) 分块和原生数值组件。

**想知道接下来做什么，先看 [可开发项目](可开发项目.md)。** 里面按研究顺序列出假设、实测、未过门槛的尝试及原因。想改代码，先在 [v0.4.0 组件库](components/README.md) 和 [基础组件库](../../../../main/v0.3.0/docs/components/README.md) 查已有实现。项目的[分支与合并办法](../../../../main/docs/branches.md)和[小规模验收](../../../../main/qa/n6/README.md)在仓库根目录。

## 一次四态定标经过哪些文件

密度矩阵重整化群（DMRG）在相同耦合 $g=V/U$ 下求真空、标量 S、守恒流 J 和应力张量 T。真空与 S 在同一套基底求两根。J、T 分别求单根，所以是三个作业、四个物理能级。这里的 T 指应力张量，不要与其他内部表示的同名记号混用。

| 顺序 | 直接读这些文件 | 它们负责什么 |
|---|---|---|
| 1. 选点和计算规模 | [尺寸预测](../../../../main/v0.4.0/scripts/cal14/forecast.py) · [初始计划](../../../bond-budget/v0.4.0/scripts/cal14/plans.py) · [检查点续算](../../../../main/v0.4.0/scripts/cal14/advance.py) | 固定 N、g、父态、每一路的键维上限 M、精度和输入证据 |
| 2. 作业与线程 | [集群入口](../../../../main/v0.4.0/scripts/cal14/pinned.sbatch) · [物理核绑定](../../../../main/v0.4.0/scripts/cal14/pin.py) | 核对部署清单、资源和实际使用的线程。作业脚本按已部署的目录布局载入求解器 |
| 3. 选择求解通道 | [solve14.py](../../../bond-budget/v0.4.0/scripts/cal14/solve14.py) | `solve` 分发角色，`pair` 求两根，`choose` 决定继续、升档、结束或保留未收敛结果 |
| 4a. 真空和 S | [整扫](../../../../main/v0.4.0/spin_dmrg/sweep.py) · [环境](../../../../main/v0.4.0/spin_dmrg/fastenv.py) · [局部求解](../../../../main/v0.4.0/spin_dmrg/davidson.py) · [截断](../../../../main/v0.4.0/spin_dmrg/truncate.py) · [检查点](../../../../main/v0.4.0/spin_dmrg/checkpoint.py) | Spin(5) 内部单态，固定轨道磁投影。两根共享基底，求解时用 $H+8L^2$ |
| 4b. J 和 T | [move.single](../../../../main/v0.4.0/scripts/fastg/move.py) · [paired.sweep](../../../../main/v0.3.0/fsdmrg/paired.py) · [模型](../../../../main/v0.3.0/fsdmrg/model.py) | 生产路线沿用双 SU(2) 子群分块。J 求 H，T 求 $H+8C_2$。$L^2$ 和 $C_2$ 分别检查轨道与内部表示 |
| 5. 读数和定标 | [边界读数](../../../../main/v0.4.0/scripts/calibration_speed/boundary.py) · [同点拼接](../../../../main/v0.4.0/scripts/cal14/stitch.py) · [候选与验证](../../../../main/v0.4.0/scripts/cal14/evidence.py) · [求根公式](../../../../main/v0.4.0/scripts/calibration/match.py) | 去掉惩罚后读取物理能量及斜率。核查标签和漂移，再封存预测、实算候选 |
| 6. 成本与证据 | [结果审计](../../../../main/v0.4.0/scripts/cal14/ledger.py) · [峰值内存](../../../../main/v0.4.0/scripts/calibration/resources.py) · 原始结果目录（原附件 ） | 保留作业、每轮读数和按时间对齐的内存占用。检查点大文件留在集群 |

四态使用无惩罚物理哈密顿量 $H(g)=H_d-gH_p$。以 $D=E_J-E_0$ 定义能标，使 $\Delta_J=2$。令 $R=(E_0-3E_J+2E_T)/D$，目标 $R=0$ 等价于 $\Delta_T=3$。最后独立读 $\Delta_S=2(E_S-E_0)/D$。插值给出的零点和实际求解过的耦合点须分开。R 很小也可能来自几个能级的误差抵消。

## 开发思路与实验证据

| 要判断的问题 | 设计与实测 |
|---|---|
| 评审建议哪些值得做 | [R1–R5 与 S1–S7 复核](../../../../main/v0.4.0/results_cluster/review_audit/README.md) · [单端精算与短扫回放](../../../../main/v0.4.0/results_cluster/sweep_budget/README.md) · [四态中替换 T](../../../../main/v0.4.0/results_cluster/t_matching/README.md) |
| 双根求解器的基础设计 | [原始流程与结构](../../../../main/v0.4.0/docs/计算流程与代码结构.md) · [P0 验证](../../../../main/v0.4.0/docs/P0验证.md) · [优化进展](../../../../main/v0.4.0/docs/优化进展.md) |
| 如何用尽量少的整扫定标 | [N=10 方案](../../../../main/v0.4.0/docs/N10耦合定标方案.md) · [耦合与键维联动](../../../../main/v0.4.0/results_cluster/fastg/README.md) · [成本取舍](../../../../main/v0.4.0/docs/定标成本与优化取舍.md) · [收敛判据](../../../../main/v0.4.0/docs/收敛与性能审查.md) |
| 已有哪些物理结果 | [N=10 三个实算点](../../../../main/v0.4.0/results_cluster/calibration_n10/README.md) · [N=12 四态和升档](../../../../main/v0.4.0/results_cluster/calibration_n12/README.md) · [N=14 计划](../../../../main/v0.4.0/scripts/cal14/PLAN.md) |
| 双根能否提速 | [共享环境](../../../../main/v0.4.0/speed/README.md) · [C++ 路径入队](../../../../main/v0.4.0/results_cluster/env_path/README.md) · [同收敛条件换点](../../../../main/v0.4.0/results_cluster/pair_transfer/README.md) |
| T 能否用内部 Spin(5) 单态 | [冷启动](../../../../main/v0.4.0/results_cluster/spin5_t/README.md) · [换点与反序对照](../../../../main/v0.4.0/results_cluster/spin5_t_warm/README.md) · [快速读数和内存反例](../../../../main/v0.4.0/results_cluster/spin5_t_readout/README.md) |
| 是否已完整分解轨道 SO(3) | [联合约化原型](../../../../main/v0.4.0/spin_dmrg/joint.py) · [整扫对照](../../../../main/v0.4.0/docs/joint_benchmark.md) · [投影和扇区限制](../../../../main/v0.4.0/docs/joint_kernel.md)。完整联合约化仍为原型 |
| 多少核、多少内存合适 | [多核效率](../../../../main/v0.4.0/docs/多核效率.md) · [EPYC 同机分配](../../../../main/v0.4.0/results_cluster/calibration_n12/performance/README.md) · [规模估算](../../../../main/v0.4.0/docs/N10测时与规模估算.md) |
| 哪些方向没有收益 | [性能复审](../../../../main/v0.4.0/docs/review/README.md) · [可开发项目的删除线和原始证据](可开发项目.md) |

## 主线和在研工作怎么区分

`main` 包含已通过验收的程序、可选试验及其复核资料。看默认求解路径时从上表的第 3 步进入。看某项试验是否值得用时，读对应目录的 `PLAN.md` 和 `results_cluster` 下的报告。新版可选试验仍须显式选择，原作业不会跟随仓库更新自动改变。

未合入的工作在 feature 分支 和本地独立工作树。用 `git worktree list` 可查本机分支与实际路径。旧文档中的 `codex/dqcp-*`、`feature/dqcp-*` 和原仓路径用于追溯历史。新的开发以独立仓库内的相对链接为准。

[同点复算与升档误差](../../../../main/v0.4.0/results_cluster/spectral_control/README.md)列出 N=14 加速对照、N=12 和 14 的跨档误差及 N=16 快照拒绝原因。新读数使用[三路只读验收](../../../../main/v0.4.0/scripts/spectral_control/README.md)。

[停扫判据的文献和实例](../../../../main/v0.4.0/docs/谱学精度与停扫.md)与[键维和资源预估](../../../../main/v0.4.0/results_cluster/bond_budget/README.md)区分单档稳定、跨档变化、单进程峰值及多路并行预算。

[双根扩充试验](../../../../main/v0.4.0/results_cluster/pair_support/README.md)说明为什么通过小尺寸测试的三种策略在 N=10 暂停采用。

[双根组合](../../../../main/v0.4.0/results_cluster/pair_combined/README.md)列出完整扩充下 N=6、8、10 的分段计时、物理偏差与两次序结果。

[J/T 同作业对照](../../../../main/v0.4.0/results_cluster/jt_combined/README.md)与[同代次核验](../../../../main/v0.4.0/results_cluster/jt_scalar/README.md)分别量化求解和独立物理读数的代价。

[局部求解计数和单次代价](../../../../main/v0.4.0/results_cluster/center_profile/README.md)按物理切口、方向和往返分解 N=6、8、10 的真实日志。
