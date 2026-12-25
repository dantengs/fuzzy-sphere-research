# Fuzzy sphere 双项目代码审查与重构规划

日期：2026-09-14。对象：四味半填充 SO(5) DQCP 与六味 ordinary O(5) vector model。本文是实施规划，不表示重构或性能验收已经完成。

## 1. 判断与优先级

**现有代码积累值得保留，但没有一条现成分支同时满足：单一公共计算核心、清楚的模型边界、轻量科学工作流、可扩展的单任务多核与多任务并行。应重构，不宜继续把几条旧分支整体合并成更大的集成分支。**

两项目的混乱程度不同：

| 项目/层面 | 判断 | 实际影响 |
|---|---|---|
| SO(5) DQCP exact-L/RBM 当前线 | 局部结构已改善；已有 core/adapter 和有界并发 | 可作为迁移起点，不能称为完全没有并行设计 |
| SO(5) 谱、K、外部 OPE 与 exact-L 的总体组织 | 权威入口分散，快照、工作区、集群产物并存 | 接口和结果来源难统一，独立模块不易组合 |
| O(5) 旧开发线 | 工程复杂度较高，模型、运行合同、恢复、资格检查在同一历史里累积 | 修改计算常需理解大量启动和状态管理代码 |
| 两项目之间 | 已出现公共包复制后独立演化 | 同一修复不能自动传递，依赖解析可能得到不同实现 |
| 归档重复 | 明显，但主要有保存证据的合理用途 | 应退出日常源码入口；不能仅凭归档体积判定算法低效 |

本规划的优先级为：**物理含义与必要精度 → 得到完整可解释结果的时间 → 批量任务吞吐和核时/内存成本 → 工程整理。** CPU 利用率是定位瓶颈的观测量，不是物理计算的最终目标。

建议先打通两模型共用同一核心的两个小尺寸计算，再同时推进热点多核优化和任务解耦。不要把“全部门禁、全部清洁、全部后端认证完成”放在首次真实计算之前。

## 2. 本次依据、范围与证据等级

已阅读用户指定的四份材料：

1. 公开论文与代码库学习目录（原路径 `fuzzy_sphere_公开论文与代码库学习目录.md`）。
2. [三篇论文技术改进总结](../../24-mc-development/learning/fuzzy_sphere_%E4%B8%89%E7%AF%87%E8%AE%BA%E6%96%87%E6%8A%80%E6%9C%AF%E6%94%B9%E8%BF%9B%E6%80%BB%E7%BB%93_20260914.md)。
3. SO5DQCP_BRANCHES.md（原路径 `SO5DQCP_BRANCHES.md`）。
4. O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md（原路径 `O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md`）。

并检查本地 Git refs、worktree、提交树、核心源码、启动脚本和已有性能回执。细节见本目录的 DQCP 代码证据（原路径 `audit_dqcp_evidence.md`）、O5 代码证据（原路径 `audit_o5_evidence.md`）、定量盘点（原路径 `audit_inventory.md`）。盘点可用 audit_inventory.py（原路径 `audit_inventory.py`） 复算，逐路径结果保存在 JSON（原路径 `audit_inventory.json`）。

证据分三类：**源码确认**（确有这种实现）、**历史实测**（已有指定配置的回执）、**建议/待测**（预测收益，尚未实施）。本次没有运行大规模 ED、提交集群作业、修改计算源码或移动/删除旧资料；因此不声称任何新加速比。文献方法以用户提供的本地报告为背景，本次不重新认证其全部论文数值。

## 3. 当前分支和目录边界

### 3.1 必须更新旧文档中的状态认识

- SO5 独立仓库当前 HEAD 为 `e55410c`，本地另一分支是 `aa4c77d`。旧 `92f52fb` 是里程碑而非另一套当前生产系统。
- 技术学习仓库本地 `codex/so5-dqcp-n11-census-scale` 当前指向 `270683c`；迁入 SO5 的目录快照标签是 `a25da0f`。这两者必须分别审查，不能把目录说明中的“当前本地版本”直接当作今天的活动 ref。
- `a25da0f` 在本次检查的 SO5 与技术学习 Git 对象库中均不可解析。因此旧文档中的“超前 24 个提交”目前不能由本地 ancestry 复验。迁移可使用已保存的 donor tree/tar，并记录它是归档来源，不伪造原始提交关系。
- O5 独立仓库当前分支 `codex/o5-cpu-exactl-benchmark` 仍是 unborn；同时已有 **13 个 `archive/o5/*` 本地归档 refs**。所以“没有当前 HEAD”和“没有任何 Git 历史对象”是不同事实。
- O5 目录中的 `.kk-exactl-integration-worktree` 和 `.n10-resume-worktree` 仍由技术学习仓库管理；其 tips 分别为 `7e0a637`、`469eb7e`。
- `codex/o5-rbm-pilot` 与 DQCP K 分支同为 `6cf69dc`，不是 O5 RBM 的可靠命名；两个 SpMV 优化分支同为 `ddc7ea6`，不能计作两份独立优化。

### 3.2 分支取舍

| 来源 | 保留内容 | 新项目中的位置/处理 |
|---|---|---|
| DQCP `6cf69dc` | DQCP 生成元、K/OPE 约定和低 N 基准 | DQCP 模型适配、回归数据 |
| DQCP `a25da0f` 快照；另核 `270683c` | 缓存态复用、F/G、signed-complex 投影和跨 sector OPE | 按内容对比选取物理修复；不预设两者的新旧/祖先关系，迁移时记录归档摘要 |
| DQCP `92f52fb` | m-scheme RBM/EC 初始对照 | 历史基准，不继续开发 |
| DQCP `aa4c77d` | FourTower、compact exact-L、RBM/EC 功能基线 | 后端与 DQCP adapter |
| DQCP `e55410c` | 部分 Lanczos/affine 临时工作区复用、有界并发、core/adapter 分离 | 优先提取；继续补 action 缓冲复用和线程化 |
| O5 `ac27cbe` | 六味 Hamiltonian、sector、低尺寸结果 | O5 模型最小定义与基准 |
| O5 `f662663` | 固定共同耦合、流式 sector、外推问题 | 实验配置与结果对照 |
| O5 `84e4050`、`66be72f` | 生成元/KK、已发现的运行边界 | 提取物理实现；旧启动合同不全搬 |
| O5 `ddc7ea6` | native SpMV/Confs 候选及性能数据 | 独立数值后端、基准；不默认启用 |
| O5 `c8f83d4`、`fd11b62` | N10 continuation/retry 的实际经验 | 只保留保护昂贵结果所需的恢复逻辑 |
| O5 `64e817c`、`469eb7e` | affine 定义、耦合窗、训练/holdout 问题 | 通用 RBM 的 O5 适配和实验配置 |
| O5 `6a43364`、`7e0a637` | exact-L、direct K、小尺寸对照、资格实验 | 数学实现与回归来源；保留 hybrid 能力边界 |

不要求抹掉历史、不以目录名自动判错，也不要求所有模块“从零重写”。选择成熟实现并保留来源说明，比复制全部历史或无差别重写都更稳妥。旧材料退出默认搜索、加载和测试路径即可；历史删除不是本次任务。

## 4. 重复与复杂度的具体证据

### 4.1 重复不能只按文件数量判断

固定提交树中的统计如下；源码包含测试和启动脚本，不包括 Markdown 与结果数据。跨分支共享历史不相加。

| 提交/快照 | 全部文件 | 源码文件 | 源码总行数 |
|---|---:|---:|---:|
| DQCP exact-L `e55410c` | 303 | 47 | 13,184 |
| DQCP exact-L `aa4c77d` | 129 | 37 | 11,289 |
| DQCP/O5 混合历史 `6cf69dc` | 123 | 18 | 5,312 |
| census 本地 ref `270683c` | 215 | 88 | 14,953 |
| census 迁移快照 `a25da0f`（筛选目录） | 164 | 84 | 12,615 |
| O5 初始 `ac27cbe` | 22 | 4 | 739 |
| O5 集成 `7e0a637` | 450 | 223 | 37,750 |

`a25da0f` 目录只迁了选定 SO5 文件，与 `270683c` 完整提交树的数量不能作为代码增减比较。O5 从 739 行增至 37,750 行包含大量新增物理功能，不能把增长全部视为冗余。

同一个 tip 内完全相同 blob 的重复组，DQCP 当前树有 3 组，O5 集成树有 7 组；主要来自 deployment/helper snapshot。这是归档方式问题，不能据此说求解器重复执行了七遍。

### 4.2 真正优先处理的是公共核心漂移

两个项目的 `ExactLKKCore/Project.toml` 完全相同，名称、UUID、版本 `0.1.0` 一致。`protocol.jl`、`generator_fit.jl`、`small_k.jl` 的 Git blobs 也相同；但模块入口、`numerics.jl` 和测试已经不同。O5 版本增加了 complete-window 与 transition-window 求解支持，DQCP 版本并没有相同实现。

证据入口：DQCP numerics（原路径 `numerics.jl:97`）、O5 numerics（原路径 `numerics.jl:119`）。

这表明“已经叫通用包”尚未等于“只有一份通用实现”。应建立一个可独立依赖的权威核心；两个模型锁定同一发布版本或明确 commit。模型仓库不得再复制其 `src/`。无需为了检查这一点给每次 matvec 增加哈希：用正常包依赖管理解决。

### 4.3 数值接口中混入了过强的统一策略

当前核心公开 `solve_lowest` 受 `dense_limit=512` 限制，并将 dense 完整谱作为统一认证路线。这可保护小尺寸 multiplicity 对照，但不能作为通用大规模求解器接口。DQCP N9 路线另有自己的 action/迭代求解体系；统一规划必须吸收这条路线，而非给所有模型强制转 dense。

两版 dense 路径都先做完整 `eigen`，再对完整本征向量做 SVD、Rayleigh–Ritz 和再次对角化。对可信 Hermitian dense solver，建议默认先直接测残差和正交性；只有失败或输入来自组合/近似子空间时才 refinement。这里确认了额外运算路径，尚未测量它占总时长的比例。

`check_block` 对矩阵做有限值扫描和 `norm(H-H')`；若输入是未来的 lazy action，这种接口可能要求物化矩阵。应区分显式矩阵与线性 action，避免为通用“检查”摧毁 matrix-free 的内存优势。

### 4.4 DQCP 的并行已有效，但尚未触及主要串行部分

当前 N9 minimal runner 明确把每个 Lanczos/BlockLazy matvec 保持串行，只并行多个 solve。批次按固定波次执行，c2 是 2+2+1，c4 是 4+1；快任务结束也要等待同一波的其他任务。backend build 同样串行。建议改为有界持续补充的工作池，并另行优化单次 action。

历史 c1/c2/c4/c5 各三次实验的中位数如下，来自当前分支已有回执，并非本次重新运行：

| 并发数 | 完整 runner / s | 完整流程相对 c1 | exact 阶段 / s | exact 相对 c1 |
|---:|---:|---:|---:|---:|
| 1 | 700.165 | 1.000× | 397.351 | 1.000× |
| 2 | 554.916 | 1.262× | 256.684 | 1.548× |
| 4 | 461.755 | 1.516× | 178.197 | 2.230× |
| 5 | 419.459 | 1.669× | 126.693 | 3.136× |

c5 的 exact 阶段 CPU/wall 约 3.986，即相对于所分配 5 核约 79.7%；完整流程约 39.3%。RSS 中位数约从 3.033 GiB 增到 6.170 GiB。约 219 s 的串行构建和其他阶段限制了总收益。这些是小样本、既有节点负载条件下的结果，不是隔离机器上的普适扩展曲线。

源码中 `FourTowerDQCP.mul!` 每次创建 X/Y 并计算产生临时数组的矩阵乘积，compact lift/restrict 也分配缓冲，上层 adapter 还采用 `native_operator*x` 再复制；现有 warmed matvec 回执约有 0.975 GiB 分配。代码与现象支持优先消除分配，但各项具体占比仍需 profile，不能把全部分配都归因于某一行。

### 4.5 非物理流程阻断具有明确实例

DQCP external-OPE 现有流程包含 staging、遥测终结、独立 validator、pilot 回执、admission、任务表与 control audit。`validate_charged_fg_shard.py` 的资源/affinity/swap 条件能够使输出验收失败。应保留算符方向、sector、signed-complex K2、收敛和闭合条件，资源信息改为诊断。精简对象是这类具体非物理阻断，不是笼统删除所有 validator。

### 4.6 O5 的迁移已经开始，但入口与并行仍未统一

`7e0a637` 的 exact-L 真正实现已迁至 `lib/O5ExactLAdapter`；旧 `o5_run/exact_l` 下若干文件只是 4 行兼容壳，不能当成两份独立维护的实现。应沿用这种去重方向，最后让新入口直接依赖模型适配器。

然而当前 builder 明确记录 `assembly_threads=1`；Angular/Recoupled/RankOne 含全局可写 cache，FullCPU oracle 还改变 FuzzifiED 全局设置。直接给外层 channel 循环加 `@threads` 会引入共享状态风险，应先隔离 workspace/cache 或暂用进程并行。

`run_kk_exactl_pipeline` 按 exact→KK→rank-one→direct 顺序运行，direct 的三个通道还逐个建块、全谱分解与投影。应提取一次准备、多个请求复用的计算图，区分真正的数据依赖和只是写在前后的调用。

O5 job2297 的 full KK baseline/candidate 时间比约 1.0167，direct matvec 约 0.8602（候选反而较慢）；不能据此声称持续高利用率或普遍加速。RBM job1466 的约 13.927× 是 N6、25 queries 的局部 online 指标；高能态诊断未通过，OPE 没有因此认证。两者都应保留为限定配置下的证据，不扩大性能与物理结论。

## 5. 目标设计：一个公共计算包，两个薄模型项目

### 5.1 物理边界

| 内容 | 公共包负责 | 模型文件负责 |
|---|---|---|
| 几何与索引 | 球面角动量工具、倍整数记号、可复用的组合/recoupling 原语 | flavour 数、填充、局域表示、具体耦合树 |
| Hilbert space | basis/action 的接口、查找与分块数值工具 | 可用守恒量、内部 Casimir、离散对称操作及相位 |
| Hamiltonian | affine 组合、CSR/CSC/lazy action、`mul!` | 具体项、正负号、耦合定义与归一化 |
| 求解 | Hermitian eigensolver、block Krylov、重启、残差、子空间工具 | 要求哪些 sectors、多少态和物理能窗 |
| RBM/EC | 子空间构建、投影算符、greedy、残差、查询 | affine 系数、训练区域、目标态/调参观测量 |
| 共形生成元 | 矩阵拟合、能量降低、K†K、子空间投影和 H 重对角化 | Lambda 候选、拟合锚点、能标、缩短态与角动量权重 |
| OPE | 矩阵元 contraction、复数与矩形算符支持 | 插入算符、内部群因子、相位/真空减除/归一化定义 |
| 并行 | 工作队列、工作区所有权、资源预算的通用工具 | 哪些物理请求互相依赖 |
| 结果 | 保存计算数组与最小状态描述 | CFT 标签、有限尺寸外推与论文展示 |

DQCP 的 `Nf=4, Ne=2Norb` 与 O5 的 `Nf=6, Ne=Norb` 不能共享模型参数默认值。O5 的 `H=H_density-U1 H_gradient+h1 H_field` 也不能替换成 DQCP density+pairing 约定。

“模型无关”首先意味着**算法只接收算符、空间和参数，不识别 O5/DQCP 字符串**；不意味着新模型只改 flavour 数就自动获得 exact-L。FourTower DQCP、六味 O5 的 recoupling 和内部群约化仍须由各自适配器提供。DMRG、GPU、多节点单次 ED 也不在首版自动兼容承诺内。

### 5.2 建议目录与依赖方向

以下名称是建议，不是已建立的目录：

```text
FuzzySphereCore.jl/                 # 单一权威、独立版本
  Project.toml
  src/
    FuzzySphereCore.jl
    spaces/                        # basis 描述与可复用索引工具
    operators/                     # affine、矩形 transition、action
    angular/                       # Wigner/CG/recoupling 通用原语
    solvers/                       # dense oracle、block iterative
    reduced/                       # RBM/EC、残差与投影
    conformal/                     # fit、lowering、K2、projection
    execution/                     # 最小工作池与工作区管理
  ext/                             # 依赖确有需要时才启用
  test/                            # 小型数学/数值测试
  benchmarks/                      # 算法与资源比较

SO5DQCP/                           # 保留独立物理项目
  Project.toml
  models/SO5DQCP.jl
  models/dqcp/{Hamiltonian,Sectors,Operators,ExactL,Conventions}.jl
  experiments/{spectrum,rbm_scan,kk_ope}.jl
  configs/                         # N、耦合、sector、精度
  cluster/run.sbatch               # 集群配置只在此层
  test/                            # DQCP 小尺寸与关键回归

O5Vector/
  Project.toml
  models/O5Vector.jl
  models/o5/{Hamiltonian,Sectors,Operators,ExactL,Conventions}.jl
  experiments/{spectrum,rbm_scan,kk_ope}.jl
  configs/
  cluster/run.sbatch
  test/
```

只允许 `实验 → 模型 → 公共核心`；核心不反向 `include` 两模型、不读取集群目录、不识别作业 ID。首版不建立插件注册中心、schema 版本协商层、万能工作流框架或独立“验证服务”。项目共享一个普通启动模板即可。

新项目使用可读的 Julia 文件表达物理，TOML 只放参数。不要把 Hamiltonian 变成几百行配置 DSL；科学家应能直接读到耦合符号和算符定义。

### 5.3 最小接口与对象生命周期

建议接口示意（尚未实现，不是现有 API）：

```julia
space = build_space(model, size_spec, sector)
family = affine_hamiltonian(model, space)       # H_q action 与系数映射
H = at(family, theta)
ws = workspace(H, solver_options)
states = lowest_states(H, request; workspace=ws)
O = transition(model, op_label, source_space, target_space)
M = matrix_elements(O, source_states, target_states)
```

- `Sector` 表达守恒量和空间；Hamiltonian 耦合留在 `theta`，不要把每个新耦合当成全新 basis。
- `LinearAction` 提供 `size`、数值类型与 `mul!`；矩阵和 lazy action 均可实现。首版支持 `Float64/ComplexF64`，预留更高精度扩展，不强行把复数转 real。
- `BasisHandle` 在同一进程内代表已经建好的排序和约定；只读结构可复用，scratch 归每个 solver/task 单独拥有。
- `StateSet` 保存 E、V、残差、实际解出的量子数/能窗；不要把大量发布合同字段塞进每个向量对象。
- `Transition` 明确 target×source 方向；同一 source/target eigensystem 被多个 O 复用，不能每计算一个算符就再解两次谱。
- K 的 component 权重必须作为物理输入。`3Kz†Kz` 只在相应旋转/分量约定成立时用；一般态与 spinning channel 采用显式分量求和或正确的 Wigner–Eckart 重建。
- 最低求解支持合法的 1 维 sector 和完整小块请求；不要沿用“维数必须大于 1、请求态数必须小于维数”的统一限制。

## 6. 物理优先的检查精简方案

### 6.1 检查放在最早必要的位置，只做一次

| 检查 | 默认策略 | 理由 |
|---|---|---|
| 模型、粒子数、sector、基底次序、算符方向 | 构建/导入边界检查一次 | 错配会产生物理错误 |
| 选定态的本征残差、范数、必要的量子数与简并簇完整性 | 求解完成时检查 | 是结果可信度的一部分 |
| OPE 相位、CG 因子、归一化分母、投影能窗 | 使用相应 observable 时检查 | 谱正确不代表 OPE 正确 |
| 同一个 H 的全矩阵有限性/Hermiticity | 新构建显式矩阵检查一次；成熟内核不在每个调用重扫 | 保留正确性，消除 O(nnz) 重复成本 |
| lazy H 的 Hermiticity | 小尺寸显式 oracle + 随机双线性探针 + 求解残差 | 不物化大矩阵；探针是诊断而非严格证明 |
| 缓存的 basis/算符物理身份 | 导入一次；本进程对象复用 | 不能仅靠维数相同判断兼容 |
| commit、环境、关键输入的来源 | 每次运行记录一次 | 支持复现，不进入数值热循环 |
| 包内文件精确集合、重复 hash、命名、未使用缓存、可选遥测 | 默认不阻止科学计算 | 通常不改变数值含义 |
| CPU 利用率、日志完整性、作业回执字段 | 性能诊断；不否定已正确算出的结果 | 不把流程完美性当物理真值 |
| cutoff/fit/threshold 敏感性 | 随主结果输出；若确实破坏目标态含义则限制该结论 | 有条件地区分系统误差与无效结果 |

**用户要求减少的是非物理匹配，basis/sector/相位匹配属于物理正确性，仍应保留。** 但可通过只读对象、明确接口和单次导入使这些检查远离计算主循环。

### 6.2 结果局部失败，不把整项实验全部作废

推荐数据流：`得到原始谱 → 保存 → 派生 K/OPE → 记录各量的适用范围`。例如某个 target window 不足时，保留已收敛谱、其他无关 OPE；只阻止发布那个依赖缺失态的 K2/OPE 结论，并安排扩窗。

O5 旧 `Delta_max=4.2` 反例应保留为截断不足的回归；4.5 及 48/48/64 是特定 N=6 配置的已知锚点，不升级为任意 N、任意模型的固定要求。先扩大所需窗口，再讨论阈值选择；不通过删除控制态掩盖缺失方向。

昂贵作业只需原子写出、参数与基底标识、已完成 block 列表、可以继续的 solver checkpoint。无需为每个阶段再套一层 manifest/preflight/admission/receipt，或要求日志文本与硬编码模板完全一致。

## 7. 单任务多核：把线程用于真正的热点

### 7.1 分阶段优化，不能只设置线程环境变量

| 阶段 | 优先动作 | 需观察的量 |
|---|---|---|
| Confs/basis | 按前缀/量子数约束分块枚举；任务局部输出；合并后固定排序 | 枚举量、剪枝率、负载差、内存与总时间 |
| recoupling/装配 | 按估计非零元或耦合通道分块；局部 triplets/cache；分段合并 | 每块时间、合并成本、峰值中间内存 |
| 显式稀疏 matvec | 按行所有权/nnz 均衡；Hermitian 存储形式与线程算法联合选择 | 带宽、实际 work、线程缩放 |
| lazy exact-L action | 按输出块所有权划分收缩，复用 tower 数据与索引计划 | action 时间、重复 recoupling、写冲突和临时分配 |
| eigensolver | block Krylov/多向量 action；预分配；只求必要谱窗 | matvec 数、正交化占比、迭代数、收敛态数 |
| K/OPE | 批量作用于向量矩阵；复用谱和矩形算符 | 每个新 observable 增量成本 |
| RBM offline | 并行 seed snapshots/holdouts、增量投影 Gram | 全空间 actions 次数与构建总成本 |
| RBM online | 小矩阵查询分批，少核运行 | 每秒 queries、总核时；不强求每次查询多核 |

### 7.2 写入所有权比大量原子加法更重要

CSR 按行算 `y_i` 容易做到唯一写者；CSC 或仅存 Hermitian 一半时，一个列任务可能写多个 `y_i`，需要额外策略。候选方案包括完整行式存储、输出分块、任务局部向量后归约、按列分组 scratch。选型须同时比较内存、带宽和完整求解速度。

不要机械复制 `threads × dimension` 全长缓冲：它可能先耗尽内存。也不要在每个两体项上用 atomic，争用可能抵消并行收益。并行装配优先“局部生成—分段排序/归并”，必要时两遍统计并预分配，控制所有局部 triplets 的峰值。

Julia 可迁移 task 的缓冲应绑定 task/工作对象，不以 `threadid()` 作为长期所有权键；官方文档明确提醒 task migration 的影响。[Julia 多线程文档](https://docs.julialang.org/en/v1/manual/multi-threading/)

### 7.3 并行层之间的预算

默认每个进程只让一个计算层主导并行：

| 模式 | Julia 工作线程 | OpenMP | BLAS | 适用 |
|---|---:|---:|---:|---|
| native m-scheme | 1 | t | 1 | 单次 native SpMV 已有效扩展 |
| Julia exact-L | t | 1 | 1 | Julia action/装配线程化 |
| 小 block 吞吐 | 每进程 1 或少量 | 1 或少量 | 1 | 多 sector/参数点同时执行 |
| 稠密小空间集中阶段 | 少量 | 1 | 经基准选择 | 单独重对角化或大批投影 |

这些是待测起点，不是强制常数。OpenBLAS 的线程池是进程级共享的，并非简单的“每个 Julia task 各 t 个 BLAS 线程”；避免机械用线程数乘积当作实际运行核数。在 Julia task 并行时以 BLAS=1 起步，按具体后端测量。[Julia 性能文档](https://docs.julialang.org/en/v1/manual/performance-tips/)

同一进程内不并发修改全局 FuzzifiED backend、BLAS 线程数、native 库路径或模型全局变量。遗留代码尚未消除这些全局状态前，模型/后端配置不同的任务用不同进程。共享只读数据可以在线程内复用，但可写 workspace 不能共享。

先在一个 socket 内确定带宽饱和点，再试跨 NUMA；固定绑定与 first-touch，分清物理核/SMT。CPU 利用率高但带宽饱和时，不继续堆核，改把空闲核用于另一独立 block。

## 8. 多任务并行：按物理数据依赖构图

### 8.1 推荐计算图

```mermaid
flowchart TD
    P[模型、N、sector 与参数请求] --> B[各 N 和 sector 的 basis / affine actions]
    B --> E[各参数点和 sector 的谱求解]
    B --> O[所需矩形算符构造]
    E --> S[各点已收敛谱立即保存]
    S --> R[RBM / EC 子空间与查询]
    S --> G[所需 anchor 和 source/target 就绪后拟合生成元]
    O --> G
    G --> K[每个通道独立 K2 / primary 子空间]
    K --> M[所需态与算符就绪后 OPE]
    O --> M
    S --> F[分尺寸谱分析]
    M --> F
    F --> A[具备所需尺寸后外推与汇总]
```

不同 N、不同守恒 sector、固定耦合网格点通常独立。以 stress 确定能标不意味着所有 ED 要等待 stress：先解出原始 E，待参考能级就绪再统一转 Delta。OPE 只等待自己的 source、target 与算符；无需等全模型所有 sector 完成。

### 8.2 可以解除的串行边与不能解除的边

| 当前/常见依赖 | 处理 |
|---|---|
| 下一个参数点必须等上一个 warm-start | 改为可选 hint；没有 seed 仍可独立求解 |
| N+1 必须等 N 的 cross-N seed | 只在确有且正确的跨空间映射时作为加速提示；默认独立 |
| 一个通道等待整批 source/target/所有 OPE | 改为该通道实际输入就绪即可 |
| cache 已有仍等一次旧生产作业 ID | 依赖已完成物理数据，不依赖历史作业身份 |
| 所有 block 先通过全局 receipt 再分析 | 各 block 输出后即可局部分析，最终汇总报告缺项 |
| 精确 greedy 的下一 snapshot | 依赖当前 reduced basis；保留这条算法边 |
| avoided crossing 的态追踪 | 可先独立解谱，再做子空间匹配；追踪本身有顺序 |
| 同一 Krylov 迭代的相邻步 | 不能用任务调度消除；并行化 action/正交化或改变算法 |

RBM 可并行候选残差评估、初始 seeds、独立 holdouts；若一次采多个高残差点，必须注明改为 batch-greedy，并在加入后重新评估冗余和残差。不要声称精确 greedy 的所有 snapshots 天生独立。

### 8.3 轻量调度与内存预算

首版使用本地有界 worker pool 或 Slurm job arrays；任务记录只需 N、sector、theta、请求态/窗口、输入引用、核数和预计内存。只在少量真正多输入节点保存依赖关系，不另造大型工作流系统。

节点资源满足：

\[
\sum_{j\in\mathrm{active}}c_j\le C,\qquad
M_{\mathrm{shared}}+\sum_j M_{\mathrm{private},j}+M_{\mathrm{margin}}\le M_{\mathrm{available}}.
\]

跨进程数据不默认算作共享内存：每个进程加载 H/basis 的成本都要计入，除非实际用了共享映射并测量。task 数量应同时受核数和峰值内存约束。按最长预计作业优先分配可缓解尾部等待，按实测完成量动态补任务。

例如一个 48 核节点，可以比较 1×48、2×24、4×12、8×6；这是实验矩阵，不是现有最优配置。对内存重任务并发数可能必须低于这些组合。没有足够可用工作时，减少核数并结束作业，不制造空转。

Slurm 用 array concurrency 限额；一对一阶段可用 `aftercorr`，真正汇总才等整组 `afterok`。source/target 多对一依赖用具体元素或小批任务，不能用一对一机制假装满足多输入依赖。官方说明 `afterok:ArrayJobID` 会等待全部元素成功，因此会引入整组屏障。[Slurm job arrays](https://slurm.schedmd.com/job_array.html)

每个任务独立写结果，单一汇总者聚合，避免多进程追加同一 CSV/同一可写结果容器。保存正确数据所需的原子写和 checkpoint 应保留；可选 telemetry 失败只产生提示。

## 9. 物理与算法优化的组合

### 9.1 affine 分解先于参数扫描加线程

固定 N、sector、基底后建立 `H(theta)=sum_q a_q(theta) H_q`；耦合变化只更新系数。矩阵构造、球谐系数、内部群矩阵、recoupling 数据应按真实依赖复用。若参数改变守恒对称性或基底截断，则显式建立新空间，不能盲目复用。

O5 的 `HU=-H_gradient` 应写在唯一模型文件中。跨 sector 算符与 reduced observable 也按同一约定保存，避免在 fitter、scan 和 OPE 脚本各自复制一套符号。

### 9.2 RBM 需要可查询的残差，不需要繁重“证书流水线”

保留 `A_q=Q†H_qQ` 与计算任意点残差所需的信息。正交 Q、归一化 y 时：

\[
\rho^2=\|H(\theta)Qy-EQy\|^2,
\quad B_{pq}=(H_pQ)^\dagger(H_qQ).
\]

可从 Gram blocks 求残差，也可分块保存 `H_qQ` 或直接回到全空间计算，按内存/查询量选择。复数系数时正确使用共轭；不能照抄只支持实数的二次型。近机器精度时用谱平移、直接残差或更稳定方法处理大数相消，不能一律 `sqrt(max(rho2,0))` 后宣称误差为零。

残差限定与真实谱的距离；要认定特定态、态向量或 OPE 准确，还需要隔离 gap、简并簇、物理标签和相应矩阵元对照。保留少量独立 exact holdouts；发布端点、KK/OPE 所需深谱在首版仍用 exact solver。

在线收益应扣除离线成本。若每次 exact 查询耗时 `T_ED`、RB 查询 `T_RB`、建模额外成本 `T_off`，大致盈亏平衡量为 `T_off/(T_ED-T_RB)`；分母非正时没有该意义上的收益。顺手保存 snapshots 支持 warm start，但不把整个扫描排成一条链。

### 9.3 exact-L 按模型逐级扩展

保留 DQCP N9 compact 路线的已有优势；O5 从 N4/N6 正确的 H/Lambda/K 对照继续，优先补 native fit 或等价输入证明、C2-resolved isometry/selector。没有这些证据时仍称 hybrid crosscheck。

通用求解器允许用户请求低能态或完整小块；大块用 block/multistart 方法和必要的简并簇检查。残差小不保证遗漏方向不存在；但不应因此禁止整个大维数计算。把“已计算低能 Ritz 数据”和“已确认目标多重态完整”分开表达。

### 9.4 保持物理改进的层次

调 Hamiltonian 改善临界区域/有限尺寸；调 Lambda 改善生成元；K2 净化态；插入算符改进降低 operator contamination。这些层不混用参数或收益口径。小 K2 态仍需识别 near-shortening descendants，投影后在 retained subspace 中重对角化 H。

本规划建议把更多物理设计放在另一份 [补充建议](fuzzy_sphere_%E8%BF%9B%E4%B8%80%E6%AD%A5%E8%AE%BE%E8%AE%A1%E4%B8%8E%E4%BC%98%E5%8C%96%E5%BB%BA%E8%AE%AE_20260914.md)，避免首轮重构范围过大。

## 10. 验收：少而关键，兼顾延迟与吞吐

### 10.1 最小物理回归组

| 工作流 | 必须证明的内容 |
|---|---|
| DQCP 小 N 谱 | H 符号/填充、sector 维数、低能谱、L2/C2 与残差 |
| O5 N4/N6 基线 | 六味模型、affine 符号、谱/表示/归一化 |
| 两模型 K/OPE 代表通道 | source→target 方向、复相位、分量权重、截断与投影后态 |
| exact-L | 同一物理子空间的 H/action/谱；可得时用 isometry 比较子空间而非任意列向量 |
| RBM | 非训练点残差与 exact 值；目标态/观测量所需误差 |
| 并行 kernel | 随机向量与代表物理 action 对照，重复执行无竞态；完整计算无精度退化 |

继承原实验相同参数与容差做迁移基线；不要在重构时同时改耦合、cutoff、solver 精度和后端。新容差以所需物理量的误差预算确定，不把某个旧脚本的 `1e-13` 宣称所有 N/所有算法的统一标准。简并态比较 projector/principal angles 等不变量，允许等价基底旋转。

### 10.2 性能比较

选定一个小块、一个实际中等块、一个可负担的大块；另有同参数集合的多任务 workload。固定节点/输入/容差/输出数量，分别测冷启动、热构建复用、完整求解和批量吞吐。稳定中等任务至少三次，长作业先做少量代表重复，避免基准本身耗尽计算预算。

最少记录：wall、进程/子进程合计 CPU time、已分配核数、峰值内存、matvec 次数、残差与完成任务数。阶段拆分只记录 basis/assembly/solve/contraction/I/O 等主要部分。

\[
U=\frac{T_{\mathrm{CPU}}}{C_{\mathrm{allocated}}T_{\mathrm{wall}}},\quad
S(t)=\frac{T(1)}{T(t)},\quad
\mathrm{throughput}=\frac{\text{完成且有效的任务数}}{T_{\mathrm{campaign}}}.
\]

同时报告 allocated core-seconds 和实际 CPU seconds。较低利用率但更少 wall/核时可能来自更好的算法；较高利用率却更慢可能是原子争用、重复工作或内存瓶颈。

旧 O5 文档中的 85%/80%/70% 等利用率 hard gates，建议改为诊断目标，不作为所有模型/规模统一阻断条件。若候选未稳定改善所需指标，则不替换默认后端；已算出的正确结果仍保留。单次差异小于重复波动时写“未证明加速”。

## 11. 实施顺序与可并行工作

| 阶段 | 具体交付 | 验收/退出条件 | 与其他阶段的关系 |
|---|---|---|---|
| P0：固定科学切片 | 每模型一份小尺寸可运行输入、现有结果与精度；一个核心来源表 | 能直接运行到谱和一个 observable | 不先造基础设施 |
| P1：统一核心 | 合并两份 ExactLKKCore 的必要功能为单一依赖；两个薄模型入口 | 两模型同一核心版本通过 P0；无源码复制 | 先只迁已用功能 |
| P2a：单任务热点 | profile 后选择一个 action/assembly 热点，完成工作区与多核实现 | 物理等价且代表 workload 得到可测收益 | 可与 P2b 同时进行 |
| P2b：任务解耦 | 统一最小 runner、sector/参数队列、可选 seed、独立结果输出 | 无关任务不等待；同一批 workload 吞吐提高 | 不依赖 exact-L 完整化 |
| P3a：RBM 统一 | 通用 affine/reduced core、任意 query residual、模型实验配置 | holdout + offline/online 成本成立 | 用现有可靠后端即可 |
| P3b：exact-L 扩展 | DQCP action 改善；O5 native 能力缺口逐项补齐 | 对应层级 oracle/子空间证据 | 不阻塞 P2b 和 m-scheme 研究 |
| P4：K/OPE 共用基础 | 复数矩形算符、谱复用、模型专有权重/锚点分离 | 代表通道物理回归，增量计算不重做 ED | 基于 P1 与所需谱 |
| P5：生产切换 | 代表大尺寸/多任务实验，新入口成为默认 | 精度、延迟或吞吐收益有据；可回退 | 最后整理旧资料入口 |

每阶段至少产生一份可运行科学结果和短 benchmark 表；没有科学收益的纯工程阶段应缩小。每次迁移一条纵向计算切片，不进行“全代码搬完后才首次测试”的大爆炸重构。

首批具体任务建议：

1. 统一两份 ExactLKKCore 的差异，保留 O5 transition-window 能力，解除 solver 与发布规则的耦合。
2. 在新核心下分别运行 DQCP 和 O5 的最小谱/矩阵元例子，证明模型边界。
3. 将 basis/Hamiltonian 准备、谱求解、算符 contraction 变为可分别调用的函数，复用 E/V。
4. 建立一个 sector/参数队列；warm start 可选，不再串接整张参数网格。
5. 对最耗时 action 做 1/2/4/8/… 核实测，再决定 row-owner、block contraction 或进程 packing。
6. 把仅影响命名、回执、可选日志的退出条件改为记录，不重复扫描同一已确认数组。
7. 用两个物理模型测试公共包后，再接第三个最小模型验证扩展成本。

## 12. 完成标准

- 两模型只依赖同一权威公共核心；模型源码中能直接找到 Hamiltonian、sector 与归一化。
- 新模型可以用少量物理定义接入已有 spectrum/RBM 流程；新 exact-L 映射的额外工作被明确列出。
- 常规计算不依赖旧 worktree 路径、特定作业 ID、资格报告或完整归档目录。
- 算出的谱、K/OPE 与基线在各自物理容差内一致；正确数据不因遥测/归档问题丢弃。
- 大任务内部至少一个主要热点有多核收益证据；独立任务批次有并发/吞吐收益证据，二者分别报告。
- 无共享可写 scratch 竞态、无无界嵌套线程、无不必要的全组等待。
- 总耗时、核时、内存和物理精度足以解释默认配置选择；不以“线程已设满”或单个测试数目证明完成。

当前推荐行动是按 P0→P1 起步，并行开展 P2a/P2b 的设计与基准。其余模块按物理需求逐步吸收，不再新增一条同时背负全部旧历史和全部发布合同的“大一统实验分支”。
