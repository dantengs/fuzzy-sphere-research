# 重构实施与验证

本文保留初始 CPU 切片的测量记录。后续一般 Exact-L 与 N8 实测状态以 [最新报告](exact-l-n8-report.md) 为准。

2026-09-14；新分支 `codex/fuzzy-sphere-physics-core`。新仓库直接建立在本项目目录。旧仓库、worktree 和归档未被修改，未进行历史合并、整文件 checkout 或模型目录复制。

## 已落地的设计

公共核心只有 `packages/FuzzySphereCore` 一份。`models/SO5DQCP` 和 `models/O5Vector` 是两个独立 Julia 包，依赖同一个核心 UUID；根 Project 的 path sources 固定本工作区的唯一来源。

| 计算内容 | 实现与作用 |
|---|---|
| DQCP Hamiltonian | 四味半填充，Hden+V0 Hpair；原四塔和离散对称数学按函数迁移 |
| O5 Hamiltonian | 六味 filling=1，Hdensity−U1 Hgradient+h1 Hfield；系数只定义一次 |
| action | `size/eltype/mul!`；矩形复数收缩；task 独立 workspace |
| 谱 | 小块完整 dense oracle；大块重启 block Ritz，不物化大 H；可选 warm hints |
| 谱窗/缓存 | 单 sector 按 cutoff 扩窗并保留 guard；同 family/参数可复用已满足精度和态数的谱 |
| RBM | 独立训练/holdout，缓存 HqQ；任意实/复 affine 系数，直接残差避免 Gram 大数相消 |
| 态追踪 | 明确配对的简并簇做 SVD 对齐；近简并旋转保留能量矩阵 |
| 共形代数 | 实系数拟合同时保留实/虚约束；严格能量 lowering；K² 权重显式输入；投影后重对角化 H |
| 并发 | 动态补充的有界任务池；每个任务独占 action scratch；错误结果与无关成功结果可以分别保存 |

没有插件注册框架、发布资格服务、job ID 依赖、日志模板校验、每次 matvec 的哈希/有限性扫描或 CPU 利用率准入门槛。必要检查集中于物理边界、求解残差和相关 observable 的约定。

## 解决的实际数值问题

1. DQCP 把两项 Hamiltonian 的多次 lift/gather/scatter/restrict 合为一次；BLAS 中间矩阵复用。输出分组各有唯一写者，线程不共享可写 scratch。
2. O5 原生稀疏矩阵的列内行索引未排序。新桥接层通过 triplets 建规范 CSC，再展开 Hermitian 存储；避免 `mul!` 看似正确而稀疏加法/索引错误。
3. 旧核心的完整 dense→SVD→再对角化链改为直接 dense eigen+所选态残差。合法一维 sector 和完整小块请求可运行。
4. 独立审查用“已经精确收敛的激发态作 seed”重现了错误提前停止。修复后限制 hint 占用方向，并要求额外随机探索的低 Ritz block 一同收敛。
5. 实 Hamiltonian 现在可通过线性拆分作用于复数态；嵌套 affine action 递归分配独立 workspace；复相位 seed 不再触发实数转换错误。
6. 对大常数能量平移，归一化残差不能保护激发能精度。求解支持额外 `atol`，结果保留绝对残差；已知常数仍应在求解前去掉。

## 物理验证证据

| 对照 | 结果 |
|---|---|
| DQCP N4/N6 compact 谱 | 与 e55410c 旧实现低谱差 ≤2.85e-14；多个 V0 的 action 差为零 |
| DQCP compact 空间 | C、X1、X2、X 生成元、isometry 范数及 H 不变子空间泄漏验证通过 |
| DQCP N9 action | 213944→14238 维；与旧 action 差2.75e-15；新串行/线程作用一致 |
| DQCP N9 完整计算路径 | 统一 block solver 前三态与旧参考差≤6.8e-14，绝对残差≤9.9e-13；55步、248次action |
| O5 N4/N6 Hamiltonian | 与 ac27cbe 单独提取的构造函数对照，项矩阵 Frobenius 差≤3.7e-14 |
| O5 独立 native ARPACK | 同参数前六能量差≤2.7e-14；L2/C2、复向量相位、逆向 adjoint 和选择定则通过 |
| 大于 dense 阈值的独立数值 oracle | 310维复 Hermitian、333维稀疏重启求解，能量差约2e-14/2e-13 |
| 谱窗与简并 | 300维多重简并例子从3→6→12态扩窗，保留整个目标簇及guard |
| 两模型 RBM | DQCP rank12/75，残差≤5.86e-9；O5 rank13/78，残差≤3.40e-15；独立 holdout 子空间 fidelity≈1 |

详细可复算命令、旧函数来源和物理约定分别见 `dqcp-migration.md`、`o5-migration.md`、`independent-review.md`、`rbm-experiment.md`。

最终统一命令 `julia --startup-file=no --compiled-modules=no --threads=4 --project=. test/runtests.jl` 通过 **153/153** 项，测试执行45.8秒（不含Julia及包加载）。完整输出保存于 `results/validation.log`。N9大尺寸另行执行，不放进每次默认测试。

## 实测性能口径

N9 action 的七次热运行中位数：旧 wrapper 547.34 ms，新串行253.16 ms，新4线程134.17 ms。对应旧 wrapper 到新4线程约4.08倍，新增单任务线程收益约1.89倍。串行每次分配从1,020,478,360 B降至0；线程调度约3424 B。旧 wrapper 的输出分配也计入，但只占消除分配的一小部分。

12个独立 N6/N8 计算、4 workers、BLAS=1，三次固定波次耗时 `[10.6534,10.4569,10.7041]` 秒，动态队列 `[4.0146,3.9664,4.1374]` 秒，能量完全一致。两者共享相同预构造 family，基底准备同等排除；由此测得批次中位数收益2.65倍。

RBM 成本采用三次热测量中位数，包含全部 snapshot 求解和 reduced 构建，online 包含全空间向量与残差。两个小算例的额外查询盈亏平衡均约4次。DQCP 的巨大 query 比例包含 dense oracle 的逐列 action 物化成本，不作为生产规模的普遍 RBM 加速结论。

以上是本机指定工作负载的结果。没有以 action 加速推算完整 ED 加速；没有把这些测试称为集群/NUMA、GPU 或完整生产认证。

另执行一次真实 N9 build→compact→solve：sector构造130.66秒、isometry54.56秒、求解32.66秒，总计218.45秒。前三能量为 `[12.482947731823312,14.903393854580422,17.220290692214444]`。这是新路径的单次完整计算记录；未在同一机器重测旧完整runner，所以不报告完整ED加速比。数值及全部容差见 `results/dqcp_n9.toml`。

O5额外的N4完整谱→物理Lambda→K²→H重对角化入口见 `experiments/o5_conformal.jl`。它遵循旧模型的严格能量lowering及仅对L=0成立的分量因子3。N4没有独立第三导数锚点，改进拟合不能通过；已经校准的原始Hamiltonian密度生成元仍可给出可解释投影结果。投影误差单独保留，不与ED残差混淆。详见 `docs/o5-conformal.md`。

该入口同时复用向量态和插入算符得到有限N微观归一化singlet估计约0.245221567713726，与旧函数比值相符；本例最低singlet经raw-K投影后比值不变。没有据此宣称改进算符或大N的CFT预测已经成立。

## 当前能力边界与后续扩展

- 初始 L=0 切片已扩展为 DQCP 原生一般 Exact-L、C2 和带电矩形张量；N8 本轮目标的带电张量算符与标量 K² 流程见 [Exact-L 与 N8 报告](exact-l-n8-report.md)。
- O5 已新增原生 recoupled Exact-L，同时保留 M-scheme/Ry；支持一般 L/M、C2 和物理生成元。旧 release 资格流水线未整体迁入。
- 原始微观矩阵元与最终 CFT OPE 必须区分；K² 完整目标窗也不能消除算符污染或有限尺寸误差。
- GPU、DMRG、跨节点单次 ED、生产默认入口切换及全套大规模谱窗认证仍需对应物理工作负载，未声称实现。
- Julia 的本机 `pipe_open EBADF` 通过禁用预编译及现有依赖元数据解决；没有把这类环境问题加入物理函数。

本次功能入口是当前目录的 `experiments/`；旧计划和审计保留为设计输入，不进入默认包加载或测试搜索路径。
