# alpha_0.2.0：DQCP 内存与多核优化

当前目录与分支为 `alpha_0.2.0`，SO5DQCP/FuzzySphereCore 版本0.2.0。并行优化24项已完成实现、测量选择或明确延期；修正版代码快照 `97ce744` 已完成分批检查及N8/N9最终物理验收；N8主流程2255.115秒、峰值4.349 GB，N9主流程917.165秒、峰值22.459 GB；N10已按用户要求重建为分段DAG（2656–2665，18868a7调度修复），初始谱完成即释放节点；旧2651–2655取消、结果保留，定时跟进已停用。详见实施台账（原路径 `docs/alpha_0.2.0_并行优化台账_20260921.md`）和[结果与延期清单](../../25-ed-development/exact-l/docs/alpha_0.2.0_%E5%B9%B6%E8%A1%8C%E4%BC%98%E5%8C%96%E7%BB%93%E6%9E%9C_20260921.md)。

以下为继承基线的历史能力与证据，不代表本轮020验收结果。

2026-09-15 历史阶段已收尾：本轮 23 个性能配置、69 次求解全部结束并通过一致性核对，开发已暂停。已完成事项、最终测试数据与代码分支的准确位置见 [详细阶段报告](../../25-ed-development/core/fuzzy_sphere_%E9%87%8D%E6%9E%84%E4%BC%98%E5%8C%96%E9%98%B6%E6%AE%B5%E6%80%BB%E7%BB%93%E4%B8%8E%E6%B5%8B%E8%AF%95%E6%8A%A5%E5%91%8A_20260915.md)。

历史基线分支为 `codex/fuzzy-sphere-physics-core`；020为独立版本仓库。旧实现仅提供按函数选取的数学参考；没有整体复制旧源码文件或运行时加载旧模型目录。两模型现已实现原生一般 Exact-L，CPU 优先，GPU 暂缓。

## 能力与当前进度

- **FuzzySphereCore**：模型无关的角动量代数、矩阵/action 求解、谱窗与缓存、任务队列、RBM、复数矩形矩阵元、生成元拟合、K²、投影后重对角化及简并子空间追踪。
- **SO5DQCP**：四味、`Ne=2Norb`，`H=Hden+V0 Hpair`。原生四塔耦合支持一般 L、磁分量、离散对称性约化、C² 和矩形张量算符；保留原有 N9 compact action 路径。
- **O5Vector**：六味、`Ne=Norb`，`H=Hdensity-U1 Hgradient+h1 Hfield`。原生六叶耦合支持一般 L、M、Cartan 电荷与向量奇偶性，以及 H、C²、生成元和带电向量插入；保留 M-scheme API。

一般 L 的运动学由公共角动量核心承担；费米 Fock 表示、Hamiltonian、内部 Casimir 和物理张量仍由各模型定义。O5 原生装配只使用 FuzzifiED 的模型项系数，不使用其多体基底或装配后端。小尺寸物理回归使用仓库内独立 Fock oracle，不加载旧源码。

**统一测试 470/470 通过，O5 扇区矩阵保存/恢复另外 62/62 通过。O5 与 DQCP N8 主流程均已完成；DQCP 非平凡扩窗补算和 O5 RBM 修正版集群复核通过。** 测试日志为 `results/validation_exact_l_final.log`。流程覆盖低能 L=0 标量、L=1 后裔、L=2 应力候选及带电向量 L=0 四类 sector，复用谱计算 C² 标签、生成元拟合、K² 投影、H 重对角化、有限 N 微观归一化 OPE 估计、谱窗稳定性和 RBM 独立参数检验。“完整流程”指这些计算环节贯通，不代表求出全部 Hilbert 空间本征态或完成 CFT 算符普查；拟合不通过时保留诊断结果。

O5/DQCP 的 N8 主任务分别耗时 3.883 小时 / 27.794 分钟，峰值采样 RSS 为 8.080 / 3.812 GiB，8 核平均利用率为 13.56% / 37.91%。微观归一化 OPE 绝对比值分别为 0.294733826393 / 0.178218007456。O5 原四点 RBM 未通过态残差要求，独立任务验证的 11 点修正版通过；O5 源窗 4.5→5 未增加实际状态，因此源窗收敛未证实。详见 项目状态（原路径 `docs/project-state.md`） 与 [Exact-L 与 N8 报告](../../25-ed-development/core/docs/exact-l-n8-report.md)。
## 按 N 自动提交裸数据计算

新增入口 `cluster/submit_raw.py`：一次提交自动建立公共基底、四个独立谱任务、依赖矩阵元任务和完成汇总。耦合显式输入；基底随 N 生成，求态数按边界简并与 guard 自适应增长。KK、拟合与 OPE 归入后处理。默认选择全部适用分区，可限制分区、节点及各阶段 CPU/内存。见 [提交说明](../../25-ed-development/core/docs/raw-submit.md) 和 优化开发方向（原路径 `docs/optimization-next.md`）。

裸数据任务图已在 ResearchCluster 完成 O5/DQCP N4 共 16 个作业验证，均正常退出；自适应窗和跨进程矩阵元验证通过。见 [实际验证记录](../../25-ed-development/core/docs/raw-dag-validation.md)。

## 运行

需要 Julia 1.11 和 O5 模型项依赖 FuzzifiED 1.3.0。正常环境首次安装依赖后运行：

```powershell
julia --project=. scripts/setup.jl
julia --project=. --threads=4 test/runtests.jl
julia --project=. --threads=8 experiments/n8_pipeline.jl o5 8
julia --project=. --threads=8 experiments/n8_pipeline.jl dqcp 8
```

N8 命令默认分别输出到 `results/n8_o5` 和 `results/n8_dqcp`，可用第三个参数指定输出目录。小尺寸入口为 `experiments/spectrum.jl`、`experiments/o5_conformal.jl` 和 `experiments/rbm_scan.jl`。

本机 E 盘运行时发生设备读取故障后，已用校验通过的官方 Julia 1.11.7 恢复 C 盘运行环境；当前权威暂存区为 `C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914`，其 `runtime/julia-1.11.7/bin/julia.exe` 是本机可用替代入口。正常环境无需依赖该临时路径。

O5 原生准备可共享一个 context，避免重复构造角动量数据：

```julia
using FuzzySphereCore
import O5Vector

ctx = O5Vector.ExactLContext(4)
source = O5Vector.prepare_exact_l(4; L=0, context=ctx)
target = O5Vector.prepare_exact_l(4; L=1, context=ctx)
theta = (U1=0.197, h1=-0.0985)
s = lowest_states(at(source.family, theta); nev=6)
t = lowest_states(at(target.family, theta); nev=6)
O = O5Vector.transition(source.space, target.space; channel=:field, l=1, m=0)
M = matrix_elements(O, s, t)
```

同一 context 的惰性缓存按顺序准备；独立并行任务使用各自的 context。谱窗、残差和独立初始方向提供数值证据，不能单凭小残差断言多重态完整。

## 已有数值与性能证据

此前本机 DQCP N9、14238 维 compact 低能计算已完成：`E0=12.482947731823312`，前三态与旧基线差不超过 `6.8e-14`；求解 32.66 秒，构造加求解约 218 秒。集群 N9 的 11 组并行测量现已全部完成：八任务外层并行相对单核批次快 6.13 倍，比同八核内部并行快 2.73 倍；同八点的 120 次求解能量在保存精度下完全一致。完整 CPU/RSS 数据与口径见 [N9 并行实测](../../25-ed-development/core/docs/n9-inner-results.md)。

同一 N9 action 的 7 次热运行中位数为旧实现 547 ms、新串行 253 ms、新 4 线程 134 ms，作用差异 `2.75e-15`；串行每次分配由约 1.02 GB 降至 0。这是 action 测量，不是完整 ED 加速比。另有 12 个独立 N6/N8 物理任务、4 worker、BLAS=1 的三轮批次证据：固定波次中位数 10.65 秒、动态队列 4.01 秒，能量一致，基底准备均在批次外。

更多记录：原实施报告（原路径 `docs/implementation-report.md`）、DQCP 函数来源（原路径 `docs/dqcp-migration.md`）、O5 函数来源（原路径 `docs/o5-migration.md`）、[O5 原生 Exact-L](../../25-ed-development/core/docs/o5-exact-l.md)、[RBM 结果](../../25-ed-development/core/docs/rbm-experiment.md)。这些历史报告中的旧能力边界与测试计数保留其当时语境；当前状态以本页及项目状态为准。
