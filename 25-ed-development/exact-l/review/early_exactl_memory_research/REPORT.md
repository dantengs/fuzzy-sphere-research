# 最早 Exact-L 的内存机制、历史优化边界与候选台账

核查日期：2026-09-22。研究 A；仅历史、源码和既存结果审计。未修改计算代码，未运行新物理计算或性能测试，未提交、取消或迁移 Slurm 作业。新生成的文件只有本报告、静态证据核查脚本、Git 导出的历史源文件和 provenance.json。

## 结论

**最早可追溯的可运行 FourTower Exact-L 不是 `alpha_v0.0.1`。** 本地 Git 证据把初版后端定位到 `bd5bcc56447aecb2a81685bbec8d00a5e15af88c`（2026-09-14 13:36），更早的 `efb3b34` 只有维数 census 与小 N oracle，明确 `backend_ready=false`。`c2c0c8c` 是随后共享核心、general-L、C₂/矩形算符、N8 KK/OPE 和 raw 保存流程发展后的冻结基线。本文分别审计这两层，不把后来的 C₂/label 开销倒灌给初版。

**最值得恢复研究的是原 Exact-L 的存储所有权，不需要 SO(5) 细分或新 gamma 才能做。** 首批可研究：装配后释放不再使用的 transition 表；参数族只持有只读因子而不携带闲置工作区；顺序阶段复用工作区；去掉已完成消费者的高维态副本；按列分批做矩阵元及残差。这些保持原物理范围的候选与“降低线程数”“少算态”“重做全 W/H”有清楚边界。

**不能据此宣布 N11 已可达，也不能宣布 Exact-L 在 N11 必败。** 已有 N8 单 sector 对象实验显示可释放一层约 78.44 MiB 的 transition 驻留，并非目标规模峰值。N10→N11 同 q00 未离散约化 Exact-L 的 L0/L1/L2 维数约增长 9.2 倍；省去重复表示可能有帮助，但必须知道峰值来自因子、求解器、标签还是并发，才能判断是否跨过内存门槛。A 未核查所有 N11 作业退出状态；不能用候选优化替代研究 B 的真实作业证据。

## 1. 版本身份与入口：先纠正“最早”的含义

| 层次 | 已核对 Git 身份 / 时间（UTC+8） | 实际范围与不能推导的结论 |
|---|---|---|
| Exact-L census / 小 N oracle | `efb3b347be431b52500aebeb5e46b4974eb98b37`，09-14 00:29 | `exact_l_oracle/STATUS.md` 写明后端未就绪；有 N9 维数收益和 N4 oracle，不是 N9 生产 Exact-L |
| 最早可追溯可运行 FourTower 后端 | `bd5bcc56447aecb2a81685bbec8d00a5e15af88c`，09-14 13:36 | N4/6 oracle、N8 packed stress、N9 L0 q00 C+ W+++ BlockLazy/compact；不能当 general-L CFT 全流程 |
| 初版部署与外层并行记录 | `aa4c77de2c14baedab292136149c17bab5582105`，09-14 14:51 | 是 bd5 后代，不是替代哈希；两个 FourTower 源文件和 bd5 完全相同 |
| donor 的早期内存改动 | `e55410cbbdba62135a0b056b956e15738d80ad1e`，09-14 17:54 | `FourTowerDQCP.jl` 仅 Lanczos 部分相对 bd5 改用预分配/视图；Tower/BlockLazy 未变。adapter 另有 construction-only 引用释放及 bounded concurrency |
| 共享核心初版 | `86a32c10a0784e4ce682e0afb40fc2f6e41ba00a`，09-14 22:22 | 迁移 donor 数学定义，新增 workspace/owner action；该仓库根提交也不是 Exact-L 首次出现 |
| general-L 与观测量 | `bfa44b1773b13cd99f32e2b5e9137831049bd640`，09-15 00:23 | 加入一般 L、C₂、charged tensor、contact moment 和 N8 pipeline |
| raw DAG 与坐标存档 | `a912a7fda4e8d5addd6d58caab095270700c116e`，09-15 11:18 | basis→四 sector→矩阵元→collect；已能只恢复坐标，不重建完整 H |
| 冻结早期完整基线 | `c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c`，09-15 12:38；tree `972e92d4706da980cb3aa63cd3239fc28b1436bd` | 本地 `alpha_v0.0.1` 干净；是完整流程的可复核内存基线，不能改称首次 Exact-L |

静态核查见 provenance.json（原路径 `provenance.json`）。本次将 bd5 两个源文件直接从 Git 对象导出到 `source/first_four_tower/`，不依赖现在的工作区内容。SHA256：

- bd5/aa4 `FourTowerDQCP.jl`：`ea7236c002cd46ef136e128ee9bc27d6ef4ae1e6912b62a4be946b4725ac03b7`；e554：`7612ae121dc5135ea7b97ac74e5875722c1a7082b87043db374305a04a3b896b`。
- 三版 `FourTowerCD8.jl`：`fbf3f31b2d5afedc543d3997d5faa6771fb3a07ad2764030070b708e3a495f54`。历史 N9 summary 的 known-reference SHA 与之吻合，但该字段只给 CD8 文件，不能单独认证整次部署。
- `alpha_v0.0.1/cluster_n8/source_receipt.json` 中 32 个部署文件 SHA 全部与 `bfa44b1` Git 文件吻合；其 `base_commit=86a32c1` 是打包时基点，不等于部署内容只含 86a32c1。`cluster_n8/jobs.tsv` 记录 DQCP 作业 2368、8 核、32 GiB；**这是身份/提交回执，不能仅由它判定作业完成**。
- c2c0c8c 的 14 个关键源文件与干净 alpha 工作区一致（忽略 CRLF）；历史内存探针引用的 `docs/pre_kimi_c2c0c8c_reference` 存在对应文件者也全部一致。因此可以把其原始 TOML 作为 c2c0c8c 的已保存小规模证据。

“最早”仍有边界：以上是本地可达 Git 中最早提交的 backend，不声称找到了所有未提交草稿的首次创建时间。09-04/05 的旧 FuzzifiED 生产流程没有因此变成 Exact-L；两者另做证据审计。

## 2. 初版 Exact-L 已经避免什么、仍保留什么

初版 N9 实用路径为 `build_block_lazy_sector → build_cd8 → orbit_isometry → CompactOperator → solve`。它已用四 flavour 楔幂 highest-weight、CG 耦合路径、簇因子与有限离散轨道 U；**不需要全 m-scheme×Exact-L 稠密 W，不需要全 Exact-L 稠密 H**。源码里的 `build_utree`/truth/dense routines 是小 N oracle，不能因为函数存在就算进 N9 生产峰值。

初版同时保留三个 H 表示：ScalarTask、packed CSC、BlockLazy；必须按入口区分。

- `FOUR_TOWER_STATUS.md` 记录 N8 字面 ScalarTask 约 29,877,600 个 Hden 和 43,152,768 个 Hpair task，达到约 8.69 GB private memory，随后采用 packed，再采用 BlockLazy。这里大量任务描述是真实问题，但不能算作 N9 BlockLazy 又携带了一套 ScalarTask；`build_lazy_sector` 的 preflight 用 `build_tasks=false`。
- 初版 BlockLazy action:1024（原路径 `FourTowerDQCP.jl:1024`） 每次作用分配所有 group 的 X/Y，task 的 `R24*X*R13'` 又分配中间矩阵；compact lift:175（原路径 `FourTowerCD8.jl:175`） 每次分配 full vector 与 orbit buffer。
- 初版 Lanczos:1479（原路径 `FourTowerDQCP.jl:1479`） 常驻 `Q=n×m`，两次全重正交中 `Q[:,1:iteration]` 是切片副本；e554 将其改为视图/`mul!`/缓冲复用。这是确实适用于最初版、后来已经改过的内存流量问题，不能把“再实现同一优化”当新收益。
- 初版 RBM adapter:22（原路径 `FourTowerCompactRBMAdapter.jl:22`） 把只用于构造 U 的 signed-generator `actions` 和 `projector` 放进长期 `native`；e554 的 adapter 去掉这两个字段，仍保留同一 isometry。它是已有历史示例：完成构造后解除多余强引用可以保留后续并发解算，不需要重做群论基底。本轮未提取这个改动单独的目标规模RSS差值。
- c2c0c8c 的 owner action 已经预分配 inputs/outputs/scratch，初版每 matvec 的整套 X/Y 分配问题已在迁移中处理。后续更多工作区的常驻成本是不同问题。

## 3. 存储生命周期台账

记 `D` 为目标 (L,q) 完整 Exact-L 维数，`d` 为原请求离散 character 后维数；两者均不是原始全 Fock 维数。`k` 为保存/标签态数，`m` 为 Krylov 容量，`b` 为 Ritz block width，`s(T)` 为元素字节数。表中规模公式是数组载荷，未计对象头、字典容量、分配器、线程调度及库工作内存。

| 对象层 / 源码锚点 | 创建、消费者与最后用途 | 初版 / c2c0c8c 状态与可优化边界 |
|---|---|---|
| **leaf/Tower**：初版:109（原路径 `FourTowerDQCP.jl:109`）；alpha tower:13（原路径 `tower.jl:13`） | bitstring blocks、highest-weight SVD bases、descended leaf states、density/create RME、pair scalar cache；sector.transition_sector.tower 强引用；多个 sector 可共享同一个 Tower | 初版已存在。`leaf_states(M=J)` 返回同一 highest-weight matrix，不能两次算载荷。H 构造只按需求 RME；离散 symmetry 会用 leaf states。冻结 gauge 必须保留，不能为了释放 cache 重新做 SVD 再假定坐标相同 |
| **CG/6j/9j 与 RME**：alpha tower:91（原路径 `tower.jl:91`）；channels:42（原路径 `channels.jl:42`） | 标量角动量 cache 与矩阵 RME 不同；RME 经 get! 按 key 缓存，返回矩阵可被多个消费者引用；Pandya 临时 G/B/recon 形状 N⁴，构造后不是全部常驻 | 初版有缓存，但没有 alpha020 的全 rank leaf prefill 或每 assembly task 的 9j 私有表。清热缓存会重算；最后消费者结束后的会话清理才是低干扰候选 |
| **cluster transition matrices**：alpha transitions:22（原路径 `transitions.jl:22`）；blocks:79（原路径 `blocks.jl:79`） | 由出现的 input cluster 构造 density/create/annih/pair 表；随后把小块复制进 `R=zeros(outlayout.dim,inlayout.dim)`；最终 s.transition_sector 继续持有原表 | 初版与 c2 都有真正的“两层表示同时驻留”。一些 pair scalar 矩阵还被 Tower 引用，清表释放量小于整表 summarysize；不能把整表大小当净节省。可在 block 消费完后拆除不再需要的表引用 |
| **BlockTask / 因子矩阵**：alpha blocks:18（原路径 `blocks.jl:18`）、109（原路径 `blocks.jl:109`） | block_cache 按数学 key 生成 R；BlockTask 保存对 R13/R24 的引用，identity 按尺寸共享；缓存字典退出不释放仍被 task 引用的 R | 初版已有 BlockLazy。任务数×矩阵尺寸会重复算同一因子；应用 `IdDict`/联合对象图去重。任务列表可很大，但不是全 H；禁止把多个引用当多份 payload |
| **H execution workspace**：alpha action:56（原路径 `action.jl:56`）、204（原路径 `action.jl:204`） | c2 family 先构造 den/pair 两套 action，at(f,θ) 再构造融合 action；每套 X/Y 总计约 2D 个实数，外加独立 scratch；compact 又有两条 D full buffer 与 orbit buffers | 初版每次分配，c2 改常驻。c2 的两套闲置 family workspace 是可避免重叠；因子 shared，节省只能算 workspace/额外 transpose/描述。活跃并发 action 必须各有独立 scratch |
| **转置矩阵**：alpha action:60（原路径 `action.jl:60`） | reverse path 的 `Matrix(R')` 是实体副本；family pair 与 fused action 各构造一份 | 可研究跨 action 共享只读 transpose，或不复制的 BLAS transpose view。N8 单 action 原始 1376 次引用/1376 唯一源矩阵，不能声称已证明单 action 内重复 transpose |
| **Krylov / eigenstates**：alpha solvers:101（原路径 `solvers.jl:101`） | c2 Q/AQ 两个 d×m；Vwork/AVwork/Rwork 三个 d×b；种子谱、返回态及最终 `_residuals` 的 W 可重叠；主工作集约 s(T)d(2m+3b) | 初版 bespoke Lanczos 只有 Q，不可把 c2 的 Q/AQ 数量倒灌给它。c2 AQ 用于复用 Hq 和重启；删 AQ、缩 m/nev 是时间/收敛权衡，非低风险生命周期优化 |
| **StateSet/label**：raw_helpers:4（原路径 `raw_helpers.jl:4`）；solvers:8（原路径 `solvers.jl:8`） | StateSet constructor `Matrix(V)` 拷贝；labelled 同时 copy(V)、HV、CV，简并簇 B/HB/CB 与排序结果再分配；标签态与 cache seed 并非同一矩阵 | general-L 完整流程后来引入，初版只有少数 L0 target。可减少 ownership copy/整批 temporaries，但必须保持完整近简并簇的 C₂/H 旋转、排序与 cache seed 不被破坏 |
| **C₂ / full residual**：observables:140（原路径 `observables.jl:140`） | c2 构造各非零荷移 target 和 forward/backward；terms 持有矩形 action；每次作用 `backward*(forward*x)` 临时分配，ObservableSum 又拆 real/imag | general-L 后来引入；不是最初 L0 energy-only 的必要存储。target 已用 observable_sector，**没有装配所有 target 的 H**。可以复用临时向量；不能删除 Casimir 所需荷分量 |
| **L² witness** | Exact-L 输入标签给 L；不能用 L(L+1) 再验证自己的标签，冒充 independent L² action | 初版 small-N Utree/L+ oracle 有独立测试；c2 raw_sector 标签是 compact C₂/H，没有一条生产规模独立 raw-basis L² witness 链。它是验收证据缺口，不是现有最大 L² 缓冲；若以后接入必须另计工作区 |
| **rectangular tensors / KK/OPE**：tensors:4（原路径 `tensors.jl:4`）；operators:75（原路径 `operators.jl:75`） | DensityTensor 强引用 source/target BlockLazySector，即使只需布局也可能钉住 H；matrix_elements 一次形成 target维×source态数的 OVs，再收缩；KK 的小 K 矩阵与 lifted 高维态要分开计 | general-L 后来引入。raw_restore 已给空 H task 的轻量 sector，因此 raw 矩阵元路径本就不钉住完整 H；一体 n8_pipeline 才有实际重叠。分列产生最终矩阵元可避免整块 OVs |
| **多 sector 与参数点**：n8_pipeline:143（原路径 `n8_pipeline.jl:143`）；submit_raw:18（原路径 `submit_raw.py:18`） | n8_pipeline 先准备四 sector，再求谱，spaces/caches/initial/states/expanded/projection/reuse 重叠；raw DAG 分作业且每 sector 自有物理内存；不同 θ 同 sector 可共享只读因子 | 初版 N9 benchmark 是四 snapshot+一个 query 独立 solve 的并发；不能当四 L 完整 CFT。相同进程可共享，进程间不能把同一 basis 文件当共享 RAM。降低并发可省内存，但必须报吞吐代价，非无代价建议 |

## 4. “只保留请求 channel”具体能做什么

这里必须区分三种 channel：用户请求的物理 (L,q,character)、叶/簇的张量耦合通道、最终谱中标记出的 SO(5) 表示。安全的需求集合是**用户要求输出加上为输出提供作用、标签、矩阵元与残差所需的依赖闭包**。

1. **只对请求的外部 sector 构造 H**：早期 BlockLazy 本来接受指定 L/q，raw DAG 本来逐 sector 求解。不能宣称旧代码无条件构建所有 W sector。若用户已请求四 sector 与 KK/OPE，删掉其中一项会改变物理范围；可以改变它们同时驻留的方式，但须保持并行约束和存档契约。
2. **观测量只保留连接所需荷分量**：bilinear_tensor:111（原路径 `observables.jl:111`） 已按源目标 dq 筛 f,g；不是全 16 个 flavour 分量无条件堆积。C₂ 仍需其完整求和里的所有非零分量；“只请求 q00”不能删掉中间 q≠0 的 root 作用。
3. **transition 表只生成最终 block 消费的输出 key**：现有表由 input cluster 枚举大量合法 output Jc，而最终 assemble 仅取对应 outlayout。可先从实际 tasks/布局收集需求 key，再并行一次生成；这是真正可能进一步减少构造峰值的候选。必须包括 Hden/Hpair 所需所有 λ、pair create/annih 及相同 gauge。先记录消费 key 覆盖率，不能直接截角动量或只算“看起来主导”的 λ。
4. **只保留后处理请求的算符**：原 raw_transition 已只计算 generator 两个 contact candidates 或 vector insertion；候选不应删掉校准/KK 所需的另一个 contact term。一次创建两个 candidate 后顺序消费，可进一步拆成需求工厂并及时释放，但收益需测。
5. **只存需要的态**：只有在同步保存全部约定 states/guards、且最后消费者结束后才能释放。raw_transition 明确对 **所有保存态，包括 guard** 留原始矩阵元；没有授权时不得缩成少数标签后的 singlet/vector。输出数为 k 的求解还可能需要更多 guard/Krylov 方向，不能把它们称为不需要的态。
6. **恢复坐标不重复建基/全 H**：raw_coordinates:71（原路径 `raw_coordinates.jl:71`） 已实现这一点。basis 一次冻结 highest-weight gauge，sector 保存 channels/groups/U；分析恢复空 task 的轻量 sector。把这项能力重新包装为新方案没有新增收益。

## 5. 已保存实测告诉了什么

本次只重新读取原始 TOML 与探针源码，并核对它们引用的源码版本；没有复跑。

| 原始证据 | 已记录数值 | 可以说 / 不可以说 |
|---|---|---|
| N8_retention.toml（原路径 `N8_retention.toml`） | q00 L0，D=26452，d=1995；family+active 联合图 140,150,776 B；清 transition 后少 82,250,744 B；Hx relative error=0 | 可说独立对象上的同次作用不受这层表影响；不能说完整谱/KK/OPE通过，不能说 RSS 下降58.7% |
| 同上 | family 两套 workspace 6,047,632 B；active workspace 4,463,368 B；每 action reverse copy 2,926,112 B | 工作区是真实独立载荷；R 因子共享不能再算一份。workspace与family整体收益重叠不可加总 |
| 同上 | 清表后构造 C₂，联合图新增 133,942,872 B，10 terms | 说明 C₂ 伴随计划可能比清理后的 H 大；该数字不是完整流程峰值，且 N8→N11 不能线性外推 |
| N8_lifecycle.toml（原路径 `N8_lifecycle.toml`） | family+active 相对 active-only 多 11,226,064 B；serial warmed mul! 分配 0 B | c2 的 H 热作用已预分配；“旧版每次 H 都分配整套 X/Y”只适用于更早 donor，不能用在这里 |
| N8_direct_blocks.toml（原路径 `N8_direct_blocks.toml`） | 若干49×49等 block可由 Tower/RME重建，样本误差0；pair create/annih构造分配仍明显 | 支持表和最终block的数学可分离性；不是全 H streaming 实现、目标规模RSS或不降速证据 |
| allocation_probe.toml（原路径 `allocation_probe.toml`） | N6 StateSet复制、view钉住parent、Tensor钉住source/target均真；label测试使用随机向量与人工分离E | 对象语义可用于优化设计；不能当物理谱标签成功 |
| 早期 CD8_STATUS | N9 q00 L0 C+W+++四能级与residual，combined summarysize 755,186,056 B、Sys.maxrss 3,285,565,440 B | 是少数 L0 target，不是 CFT谱/OPE完成。summarysize与Sys.maxrss不可混加；CD8_STATUS与后续N9 scaling也不是同一次运行 |

研究 A 的状态分类：oracle/census=仅准备或小 N 验证；N9初版=单 sector 少数低态；c2 N8 pipeline有保存的有限窗口KK/OPE工作流，但本轮未重做其完整科学验收；上述 memory probes=局部对象/作用测试；N11=本轮未验收。**OOM、timeout、cancel、nonconvergence必须由实际作业记录判定，不能由源码规模猜测。**

## 6. 优先候选：保持物理流程和并行结构

下列是相对指定历史基线的候选，不声称在当前 alpha020/后续版本仍未实现。每项修改若开始，应在独立对照分支进行；本研究没有做实现。

| 优先级 / 候选 | 可改内容、收益依据 | 科学不变量与并行边界 | 匹配测量与回退 |
|---|---|---|---|
| P1-A 装配表消费后释放 | c2 blocks 构造结束后，分离final factor/坐标和可丢表；历史N8联合图少82.25MB提供直接依据。更进一步按消费key生成放P2 | 已装配R不变；仍需Tower/gauge及后续C₂/tensor能力。释放必须在所有构造任务join后；不改owner线程数、task集合或计算顺序 | N8/目标N阶段RSS+联合对象图，Hden/Hpair随机实复作用、完整残差、序列化恢复和KK/OPE；保留开关回退为retain_transitions。不能每matvec清/重建 |
| P1-B affine family不保留闲置执行器 | den/pair保留只读plan，当前theta一个task-owned workspace；历史N8 family额外11.23MB为量级证据，不全算净峰值 | coefficients、物理R和compact U不变；RBM实际需要terms作用时借用独立executor。并发theta仍各有scratch，不能锁成串行 | family/at/RBM对照、构造次数、活对象、墙钟、matvec数；独立workspace并发测试；回退旧family constructor |
| P1-C 顺序生命周期与残差buffer | raw_sector已一次构造H复用；不再套用020外层fullH修法。c2 `_residuals`由整批W改逐列可复用，real/imag逐列复用；一体pipeline清理initial等无后继大对象 | 所有原始文件、guard、H/C₂残差照旧；完整作用后再归约。每个同时活跃调用者独占缓冲，内部owner并行不减 | 相同态数/精度下分配流量、阶段RSS、复数相位、逐态残差；回退batch API。临时分配减少不等于同量RSS节省 |
| P1-D matrix_elements分列/小批 | 把一次OVs的target维×ks载荷改为target维×batch；最终kt×ks小矩阵仍全部保存，所有guards仍计算 | 同一矩形算符、source/target规范、复共轭及矩阵列序；不求新态、不造全H。原apply本来逐列调用，保留其内部并行；GEMM批大小要测 | 比较完整原始矩阵元与KK/OPE输出；固定线程下批大小扫描、墙钟与RSS；回退现有整批路径 |
| P2-A 标签所有权/簇buffer | 明确consume/borrow，避免StateSet重复copy；按完整简并簇或worker缓冲更新，不盲删copy(V) | 不修改仍被cache/seed持有的V；不切开近简并簇；H/C₂联合旋转和排序一致 | clusters重数、能量矩阵、residual、cache前后比对；不能保证簇流式与原整批一样快；回退copy语义 |
| P2-B 只生成所需transition key | 先从输出layout/task需求构造key闭包，不生成永不消费的cluster output；先量“生成vs消费”唯一payload | 完整Hden/Hpair、所有非零λ和pair通道不变；同key只生成一次后共享只读因子，维持可并行任务 | 构造RSS、键覆盖率、唯一矩阵字节、task系数/hash、作用与谱对照；回退全表生成 |
| P2-C 矩形action仅持layout | 一体pipeline的DensityTensor.source/target改成只需维数/groups的轻量布局，避免H计划被尾部算符钉住 | raw_restore已轻量不重复记收益；保留坐标/index映射/相位、R因子与task私有scratch | 联合对象图必须真少引用；确认后续conformal消费者不依赖完整sector；回退原sector字段 |
| P2-D C₂顺序复用中间buffer | 先只优化 `B†(Bx)` 输出/real/imag临时量，仍保留所有root plan；比每次重建所有C₂更低风险 | 全部root相加后算总C₂残差；不能把各root残差平方和替代总残差；内部并行保留 | 实/复完整C₂ action、Hermiticity、标签重数与残差，分配与墙钟；回退旧mul!。流式root plan若有重建开销需独立评估 |
| P3 有界大block/cache与Krylov预算 | 当实测显示final factor或向量池主导时，再研究owner/tile大块预算、动态扩容/重启策略 | 不允许仅靠少算态、缩guard、减精度或关闭并发达成。少存AQ会多H作用、缩m会多restart；均非无代价 | 必须完整同物理工作量端到端对照，报告重算/IO/迭代代价。达不到内存和时间双条件就保留baseline |

第一轮最有辨别力的是 P1-A/B/C/D 分开对照，不把所有候选合并后只报一个 PASS。对 bd5 最原始版，Lanczos视图与H/compact预分配也是低风险来源，但已有 e554→共享核心历史实现可作对照，优先复用已证实的边界，而不是另写一套后端。

## 7. 旧 O1–O11 台账哪些可以搬回最早版本

| 旧编号 | 对最早 bd5 | 对 c2c0c8c 早期完整流程 |
|---|---|---|
| O1 普通window留到expanded | 初版无该四sector扩窗入口，不适用 | n8_pipeline的initial/states/expanded确有重叠，但states仍参与KK；不能原封不动套020 `window`最终只读态数的代码位置。raw_sector只有一个raw_window，不存在同一O1触发 |
| O2a fullH与label H复用 | 无该入口 | raw_sector:74/84已用同一H；无需新修。n8_pipeline saved调用at有构造成本，但没有020长期fullH；真正相关的是family多工作区P1-B |
| O2b 窗口H反复构造 | 依具体adapter，不能泛套 | cached_lowest!路径命中不足时at创建新工作区，适用n8_pipeline；raw_window已经传H复用 |
| O3 residual短命向量 | 原Lanczos有Av/差向量，e554已部分复用 | `_residuals`批量W及临时表达式明确存在；020 full lift residual具体入口不存在于c2，不能把不存在的W算为其峰值 |
| O4/O5 标签所有权/旋转 | 初版没有general-L C₂ labelled流程 | 适用，且c2 StateSet有额外copy；必须保护简并簇与cache |
| O6 pieces/results合并 | 初版串行BlockLazy，无020 pieces合并 | c2 blocks也无020 chunk merge，不能拿它解释初版成本；可研究key需求及真正的transition双层存储 |
| O7 KK/OPE尾部生命周期 | 初版L0 RBM缺少完整KK/OPE，不适用 | n8_pipeline适用；raw分作业已有阶段隔离和light restore，须按最后消费者检查 |
| O8 参数谱淘汰 | 初版四训练点+query是有限请求，不可删所需snapshot | SpectrumCache可长存多theta；单theta扩窗旧seed合理；训练/holdout态若仍使用不能删 |
| O9 Krylov大数组 | 初版Q，无c2 AQ/三Ritz池；应做各自公式 | 保护项适用；不缩m/nev制造无代价节省 |
| O10 angular cache | 有全局/局部普通缓存，无020分片+task9j设计 | `prepare_transition_leaves!`全rank预填、四root并发与局部9j重复均属后来机制；不得回溯归因。最后消费者之后清理的原则适用 |
| O11 basis/U/checkpoint | 初版orbit U必须保留；raw contract尚未出现 | 冻结Tower和coordinates/raw_restore已存在，必须保持；它本来就避免重复SVD与完整H恢复 |

旧 M01（表）、M02（family）、M05（tensor钉住sector）、M08/M10（apply/矩阵元）、M11–M17（态/标签/后处理）比020 O编号更接近 c2 源码问题。后来alpha010/020已有多项实现，不能从2026-09-21的“某项未实施”推出2026-09-22当前状态。本报告不重新审计所有后续分支。

## 8. 峰值来自哪里，生命周期优化能否把 N10 推到 N11

没有按同一入口记录的目标 N 分阶段峰值，就不能可靠地选出一个“最大对象”。应按四个峰值候选看：

1. **prepare**：Tower+transition表+正在构造的final blocks+全部存活sector/C₂计划。
2. **solve**：共享只读对象+活跃求解器 `s(T)d(2m+3b)`+private action workspace+旧seed+returned-state暂存。
3. **label/residual/save**：原谱与label副本+HV/CV+完整简并簇缓冲+full lift/C₂输出+序列化暂存；如果m小而k大，这一阶段可能超过solve。
4. **KK/OPE/RBM**：两端窗口、矩形因子/workspace、OVs、lifted投影态，再加未释放的四sector H/C₂或后续训练态。

应使用去重模型：

`M_peak ≈ M_unique_shared + Σ_active(M_solver + M_private_workspace) + M_phase_transients + M_IO + runtime overhead`。

“共享32份因子”不是正确加法；不同进程的独立载荷才各算一份。累计allocated_bytes、live对象图、采样RSS、OS/Slurm峰值是四类计量，不可互换。

已保存整数计数 dimension_counts.toml（原路径 `dimension_counts.toml`） 给 q00 未离散约化数据：

| N | Exact-L0 D | Exact-L1 D | Exact-L2 D |
|---|---:|---:|---:|
| 10 | 1,861,956 | 5,522,928 | 9,019,024 |
| 11 | 17,137,224 | 50,998,712 | 83,670,784 |

它们是已保存的独立整数计数，不是本轮新物理计算，也不是实际 compact d。N11 L2 一条 D 长 Float64 vector 为 669,366,272 B≈0.6234 GiB；即使 Krylov在d中，full action/lift仍可能按D。不要直接把D代入compact Krylov，亦不能用“除以固定群阶”冒充精确d，需读取对应character rank。

从N10到N11，固定目标k和m下向量部分随d增长；若窗口内态数k还增加，会更快增长。因子表的增长与d不一定同阶。因此N8某层减少58.7%不能推出N11总RSS减少58.7%，更不能证明抵消约9倍维数增长。

**可检验的希望**：若真实峰值由表与final blocks、闲置family、旧窗口/OVs、多个阶段重叠主导，P1可以在不改变物理范围与并行任务数下降低峰值；若峰值已由一个活跃sector必要Krylov/输出态主导，单纯生命周期减少很难解释跨一个N的全部需求，需另研究求解器/表示或更多资源，且说明时间代价。当前证据只能给出这个条件判断。

目标规模准入所缺的最小证据：相同N/L/q/character/θ、同请求窗口/guards/容差、同硬件和Julia/BLAS线程，对baseline与单项候选保存prepare/solve/label/矩阵元阶段RSS、联合对象图、matvec/restart/迭代数、分配量/GC与总墙钟。结果需同时保留能量/C₂多重度、独立L²证据状态、完整残差、窗口闭合、基底/U可恢复性和所请求KK/OPE。只能在匹配测量后写“未观察到并行耗时退步”。

## 9. 可复核产物与研究边界

- provenance.json（原路径 `provenance.json`）：Git身份、SHA、32文件部署回执匹配、alpha和历史probe源匹配。
- [初版 FourTowerDQCP](source/first_four_tower/FourTowerDQCP.jl) 与 初版 FourTowerCD8（原路径 `FourTowerCD8.jl`）：从bd5 Git对象导出，供稳定行号复核。
- c2 raw_coordinates（原路径 `raw_coordinates.jl`）、raw_pipeline（原路径 `raw_pipeline.jl`）：早期完整流程的保存/矩阵元契约。
- 既存原始结果：`review/pre_kimi_memory_20260920/`、`review/memory_inventory_20260920/`；本文没有覆盖或更新它们。

本报告回答内存机制与可保持物理流程的候选，不替代完整 N10/N11 作业史、原作者公开代码来源审计或新的性能验收。没有从“不完整结果”推出“算法不可行”，也没有从“可释放对象”推出“生产已完成”。
