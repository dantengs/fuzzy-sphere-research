# 普通 O(5) Wilson–Fisher：Fitzpatrick 后续计算计划

日期：2026-09-04。本文是计算计划与上下文检查点；本轮不提交计算、不切换现有工作树。

## 目标与已核实起点

目标是六个微观费米子内部态、Ne=Norb 的普通 O(5) Wilson–Fisher 模型。用户已明确要求后续采用 Fitzpatrick 优化，取代此前规模扩展线“不使用 Fitzpatrick”的限制。

本地已有分支 `codex/o5-fitzpatrick-improvement`，HEAD 为 `e5b7636`：

- `cc7d2f4`：生成元与 K†K 投影。
- `ca9a030`：同尺寸基态初值缓存。
- 当前主工作树在 `codex/so5-dqcp-k-projection`，该树的 O5 目录与 Fitzpatrick 分支没有已提交差异。
- `.scale-worktree` 位于 `codex/o5-paper-scale`，包含普通 O5 的分块扫描、断点和跨尺寸评分工程。

实施时为既有 Fitzpatrick 分支建立独立工作树，按文件引入 scale 分支的通用分块/持久化实现。部署固定提交版本的代码快照；不把 DQCP 的 Hamiltonian、量子数或 OPE 本征态作为普通 O5 输入。

已验证的旧固定耦合为 `(U,h)=(0.197,-0.0985)`。以下是旧 stress=3 标尺下的结果，只作为回归基线和有限尺寸候选：

| Norb | source / target / singlet anchor 态数 | Delta S'（投影） | lambda_phi_phi_S'（投影） | descendant K2 / (4 Delta S - 2) |
|---:|---|---:|---:|---:|
| 6 | 48 / 48 / 64 | 3.509666 | 0.01136760 | 0.766389 |
| 7 | 48 / 48 / 64 | 3.547614 | 0.01301782 | 0.841633 |
| 8 | 48 / 48 / 96 | 3.583377 | 0.01439907 | 0.899308 |

证据：`o5_run/FITZPATRICK_HOTSTART_RESULTS.md` 及 `results_fitzpatrick_hotstart/{n6_warm,n7_warm,n8_anchor96}/generator_ope_comparison.csv`。N8 的 anchor=64 版本没有包住第三条锚定条件；anchor=96 才通过当时的验收。不能把旧 accepted 字段等同于完整 cutoff 收敛或最终 primary 认证。

## 两层优化的职责

1. 微观耦合 `(U,h)` 决定 Hamiltonian、本征谱与是否接近临界区。
2. Fitzpatrick 的生成元系数决定 Lambda=P+K，随后利用 K†K 分离 primary 与 descendant，并在候选子空间内重对角化 H。

第二层不会改变裸 Hamiltonian 或保证修复最低 Delta_phi、Delta_S 的偏差。最低态 OPE 保持不变可以是正常回归结果。首个非平凡目标仍是 S' 与 d²S 的混合；进一步改善局域插入算符的 UV 污染属于另一项工作，不能与态投影混为一谈。

方法依据：[FFK 生成元构造](https://arxiv.org/html/2409.02998v2#S4)、[FFK OPE 与 primary 提取](https://arxiv.org/html/2602.04958v1#S3)。论文的实算对象是 Ising；O5 的表示、截断和验证须独立建立。

## 阶段 A：回归、标尺和态识别

先在本地或一台空闲 AMD 上做 N6、N7、N8 的小规模回归。

- 旧 stress=3 模式精确回归历史数据，然后增加贯穿完整流程的 current=2 模式作为后续主口径。
- current 标尺使用 `alpha_J=2/(E_J-E0)`。J 的能量必须来自同一 N、同一 Hamiltonian 的已验证 current 态；可复用同点旧谱，也可补算 `(q1,q2)=(1,1)` 的相关扇区。
- 更换标尺后重新计算 Delta、锚定态目标、生成元归一化、K†K、闭合与代数检查；不能只改变最终 CSV 的能量列。
- stress 在 current 标尺下作为有限尺寸诊断，不再逐尺寸硬性求解 stress=3。
- source/target/anchor 独立增加。N8 从已验证的 48/48/96 开始，对比 64/64/128；仅当窗口仍未闭合或结果不稳定时继续增加。按同一物理能窗比较，处理截断边界上的近简并簇。
- 旧阈值 0.8 只作为历史设置。新阈值须位于实际谱隙平台内，报告平台内变化，并显式标识近零范数后裔。

关键物理检查：在标准 CFT 规范中，标量后裔 d²phi 的 K†K 本征值是 `4 Delta_phi-2`。接近自由标量下界时它也很小；小 K² 空间并不全是真 primary。用生成元作用的塔关系、同表示后裔 overlap、能量间隔和 cutoff 稳定性区分它。此判断来自 [FFK Eq. (3.2)](https://arxiv.org/html/2602.04958v1#S3.SS1)，不直接照搬 Ising 的数值阈值。

本阶段通过条件：旧数值回归；current 态身份明确；锚定条件独立且条件数可控；source/target 窗闭合；候选 subspace、Delta 与 OPE 在加深 cutoff 后稳定；投影态同时报告能量方差及其无量纲版本。N6–8 原始通过记录不免除这些新增检查。

独立源码审查已确认以下验收缺口，列为本阶段的具体修正项：

- `o5_fitzpatrick_generator.jl:419`：旧代码以 `max(threshold_count,nstates_out)` 保留模式；不足阈值要求时仍会产生强制补足的候选。诊断可以保存，生产结果不得据此自动宣称存在所需 primary。
- `o5_fitzpatrick_generator.jl:486`：旧 closure margin 在 source 已按 target ceiling 裁剪后计算。正值必须配合预定能窗的完整性和独立 cutoff 检查，不能单独作闭合证明。
- `o5_fitzpatrick_generator.jl:467`：invariance defect 分母使用未减真空能的 H；改用 D=alpha(H-E0) 和明确的局部能隙尺度，避免指标依赖能量零点。
- `o5_fitzpatrick_generator.jl:966`：旧外推只过滤 `generator_fit_accepted`。新流程须同时过滤所有实际用到的通道投影状态、截断覆盖、后裔分类和稳定性；报告每个拒绝原因。
- 对所有保留态记录 `alpha² Var(H)`，结合混合簇能隙与跨 cutoff/尺寸变化判断。投影态在有限尺寸本来就可能不是 H 的本征态，不要求方差人为归零；不满足精度预算时，只保留为混合态诊断。

上述是后续实现任务，本轮尚未修改这些代码。

## 阶段 B：把已有原型改为可恢复的集群流程

保留同尺寸 warm start，但增加真正可复用的全态与矩阵元产物：

1. 每个 `(N,U,h,sector)` 求解后，保存已验证的 eigenvalues、所需 eigenvectors、基底标识和数值设置。
2. 构造三个生成元候选项及 OPE 算符的低能矩阵元，逐块保存，完成后释放大型对象。
3. 生成元拟合、K†K 阈值扫描、态分类、误差评估和不同标尺的后处理优先读取小矩阵。

旧普通 O5 的能谱 CSV 可用于回归、重定标和候选点筛选，但不能恢复缺失的矩阵元。ground-state seed 不能替代全 eigensystem，也不是中途 Krylov 断点。只有已有产物在模型、耦合、扇区、基底、截断及版本上匹配时才跳过计算。

新结果采用独立 run 目录、同目录临时文件与原子发布、身份/版本清单、输出哈希和完成标记。同一产物只允许一个写入任务。算符块与 ED 扇区独立调度；小矩阵后处理只在完整输入校验后运行。复用 DQCP 的调度和原子发布思路，不复用其物理数据。

## 阶段 C：低 N 临界候选与生成元联合诊断

首先读取已有 N4–9 扫描结果，按 current 标尺重新整理连续谱支。已有固定点 `(0.197,-0.0985)` 是回归锚点，旧网格候选 `(0.217,-0.105)` 是比较点，二者都不称为已确定的临界耦合。

首轮新计算规模限定为：围绕选出的一个连续分支中心，在 N6、N7、N8 各做一个 3×3 局部网格，共至多 27 个 Hamiltonian 点；匹配的全态输入直接复用。初始步长建议 `dU=0.005`、`dh=0.0025`，依据旧原始网格的局部变化修订。最优点触边时只扩展该方向，出现内部候选后步长减半。

每一点内层拟合 Lambda；外层比较以下独立诊断：

- 不参与生成元锚定的 vector、T2 及更高后裔矩阵元方向和幅度误差。
- current 定标后的共形塔间隔、stress 偏差及其随 N 的变化。
- S'、d²S 和 near-null 后裔的连续身份；同 N 相邻耦合采用 subspace overlap，跨 N 使用表示、塔关系和 OPE 指纹，不直接相乘不同 Hilbert 空间的向量。
- 原始 primary、投影候选和归一化相关函数在相邻尺寸的稳定性。

不得用每一点已被拟合为零的三条训练残差作为外层调参目标。保留一部分塔/矩阵元作为最终留出验证；若某指标参与调参，它就不再是独立验证。MC 维数默认只作外部对照。

一个多指标最优点只能称为候选。最终临界判断还需独立的有限尺寸相关函数/标度检验；若引入 CPT 拟合，应先取得 O5 自身的算符归一化与矩阵元，才讨论消去 g_S、g_S'，不能套用 Ising 系数或把三个生成元系数当成两个微观耦合。

阶段产物是内部候选区、误差分解和逐尺寸连续分支。如果再度出现单调边界、Gaussian 分支竞争或训练与留出指标冲突，先解释冲突，不批量扩大到 N10。

## 阶段 D：N9 与 N10

在阶段 A/B 通过后，允许与低 N 局部扫描并行做一个旧固定耦合的 N9 Fitzpatrick pilot，用来验证六内部态的大矩阵元流程和真实资源峰值。

- N9：完整生成元与所需 OPE；source/target 从 48 起，singlet anchor 从 96 起，按能量覆盖决定是否加深；这些是起始值而非已验证足够的截断。
- N9 pilot 完成后，在低 N 选出的候选点及最少量邻近点验证连续性与耦合敏感性。
- N10：只在候选与 N9 资源测量通过后启动，先处理最大/最昂贵扇区。先完成 S'–d²S 和三个已有 OPE 通道，再按需求扩展更高 primary。
- N10 旧 14 态的 ED 单点结果已存在；Fitzpatrick 的深谱与跨态算符会增加成本，不能据此承诺相同耗时或内存。
- N11 及以上仍留待 DMRG。现有六内部态 Int64 ED 在 N11 需要 66 个模式，不能靠增加节点资源解决编码限制。

## 集群资源方案

下表为初始申请方案，不是实测内存结论或实时空闲声明。

| 工作 | 优先位置 | 初始求解线程 | 内存与并发原则 |
|---|---|---:|---|
| N6–8 回归/局部网格 | 本地或空闲 AMD 2 | 16–32 | 先实测单任务峰值，再决定同节点是否可并发 |
| N9 单点及 cutoff pilot | 空闲 AMD 3 | 48 | 初始预算 180–260 GiB，每节点一个大任务，超出则调整 |
| N10 最大扇区 pilot | Intel 可用后 | 48 | 初始上限预算 400 GiB；实际需求超出就修改算法/分块 |
| 小矩阵投影/拟合/整理 | 本地或剩余资源 | 1–8 | 读取持久化低能矩阵，避免重跑 ED |

延用新集群已验证的物理核/NUMA配置；Julia/BLAS单线程，OpenMP独立设置。保留 `example-node-384-4`，不抢占仍在运行的 DQCP 作业。实际提交前再核对队列、可用内存、共享路径和代码快照。

拟议新结果根：`/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/`。本轮未创建这个目录。旧 runtime/depot 可在核验后复用。

本轮远程只读查询没有得到集群输出：当前环境将 ssh 解析为 `.sbx-denybin/ssh.bat`。因此只确认本地分支，未确认远程分支、实时队列或当前空闲节点；这不影响给出上述条件式调度计划。

## 外推与首轮交付

首轮核心交付：一套可重现的 N6–9 Fitzpatrick 普通 O5 数据，明确区分 raw eigenstate、K-projected candidate、identified descendant 和未确定态，随后补充验证过的 N10 点。

输出至少包括 Delta_phi、Delta_S、Delta_T2、Delta_S'，lambda_phi_phi_S、lambda_phi_phi_T2、lambda_phi_phi_S'，完整 K² 谱、子空间系数、后裔 overlap、生成元留出误差、能量方差及 cutoff/耦合/有限尺寸误差。

只在同一连续分支与清楚的耦合策略下外推。先比较有物理依据的受限修正形式和拟合窗口，保留 cutoff 与耦合误差；N6–10 仅五个尺寸，不足以支持许多自由指数和多项修正同时拟合。不能直接把 Ising 的收敛幂次作为 O5 的幂次，也不能只选恰好接近 MC 的拟合。

时间依据：旧机器 N8 的 48/48/96 单点约 621 秒；N9/N10 深谱与矩阵元的集群耗时尚未实测。以 pilot 给出后续预算，不把旧能谱或 DQCP OPE 的耗时/RSS 当作本流程测量值。

## 本轮状态增量

- 完成：本地分支定位；N6–8历史CSV核验；FFK方法和near-null descendants核验；独立源码审查并由主代理核对定标/投影/外推关键行；形成分阶段计划。
- 新决策：用户授权后续使用Fitzpatrick；current=2作为建议生产口径；旧stress结果保留为回归；先做截断/识别/持久化，再扩大规模。
- 未执行：代码修改、工作树创建、远端部署、Slurm提交、自动监控。
- 文件变更：仅本计划文档。
