# SO(5) DQCP 计算经验、故障复盘与代码开发问题

记录日期：2026-09-06（Asia/Shanghai）  
项目边界：四 flavour、半填充、`Sp(2) ~= Spin(5)` 的 SO(5) DQCP fuzzy-sphere 计算。  
主要信息源：当前工作区、任务 `research-notes`、任务 `research-notes`，以及下文列出的 checkpoint、验证报告和代码。

> 本文是可复用的工程与数值复盘，不是论文中的最终结果表。文中的 continuum 区间是模型、拟合窗和 leave-one-out 敏感性包络，不是统计置信区间；作业完成、产物通过验证和物理解释成立是三个不同的质量门。

## 1. 一页结论

这次计算最重要的经验不是“多申请 CPU”，而是把计算拆成可验证、可恢复、可复用的阶段：

1. 谱计算先保存足够深的、带完整量子数和本征矢的 sector cache，再单独完成物理多重态归并、KK 投影、OPE 收缩和外推。
2. 旧数据默认应复用，但只能在模型、调参、schema、源文件哈希、态标识、残差、正交性和能窗闭合全部兼容后复用；“文件存在”不是复用条件。
3. 有严格简并时，不能按求解器返回列直接给态贴 `L^2`、`C2` 标签。必须在精确能量简并块内依次对角化 `L^2` 和 `C2`，然后才可发布固定数量的态。
4. DQCP primary 的识别必须使用本项目的 `K^\dagger K` 方案。能量序号、最近文献根或最接近 bootstrap 数值都不能替代 primary 判定。
5. OPE 不能只保存投影系数的绝对值平方。投影态的复振幅和相位必须在同一次 Julia 计算中保留，并用实际投影矢量完成三点函数收缩。
6. ResearchCluster 的 AMD 节点虽然有 512 个逻辑 CPU，但只有 256 个物理核；当前 FuzzifiED 内核存在每线程长度为 Hilbert 维数的私有工作向量和串行归约，盲目从 48 线程增至 256 线程可能增加几十 GiB 内存并降低效率。
7. 实测可行的并行单位是独立 sector、sector pair 或 shard，而不是在一个巨大进程内堆满线程。N=10 重块应先以高内存 pilot 定标；N=11 不能沿用当前全物化架构。
8. 全谱外推必须保留歧义。当前只可称为“精确量子数扇区内按能量序号建立的 provisional 轨迹”；没有跨 N 波函数 fingerprint 时，不得把 ordinal 当作算符身份。
9. fuzzy-sphere 的单个 OPE 系数不能直接与 mixing bootstrap 的 `lambda_eff` 对比。在缺少统一二点函数、Clebsch–Gordan、相位和 mixing 映射时，只有同名维数可直接比，`f_S/f_T` 也只是条件性幅值比。
10. 结果目录必须不可变、带 manifest 和 SHA-256，并以 `SUCCESS`/`VALIDATED`/`FAILED` 标记质量状态。合并和后处理只能依赖所有上游 validator 的 `afterok`，不能只依赖计算进程退出码。

## 2. 模型、数据与命名边界

### 2.1 SO(5) DQCP 主线

- `N = N_orb`，四个 fermion flavours，半填充 `N_e=2N`。
- 哈密顿量为 density 项与 `Sp(2)` pairing 项；计算使用每个 N 对应的 pseudocritical tuning。
- 常用归一化为

  ```text
  Delta = alpha * (E - E0),  alpha chosen so that Delta_J = 2.
  ```

- 谱、KK 和 OPE 都必须引用同一个模型定义、同一组调参和同一 normalization anchor。

### 2.2 禁止混入的相邻数据

仓库中还存在六 flavour、`nu=1` 的 O(5) vector/Wilson–Fisher 计算，例如 `remote_results/nm9_edf2e09`。它与本项目不是同一模型，不能并入 DQCP 的 N 序列，也不能拿其 OPE 或 KK 结果填 DQCP 表。

同样，bootstrap 的 `Lambda=19` 或其他截断结果是外部对照，不是 fuzzy-sphere 轨迹识别器。任何数据联接都必须先检查：

- model family；
- flavour 数和 filling；
- SO(5) representation；
- spin 与 particle-hole parity；
- normalization/CG convention；
- bootstrap truncation 与原始根是否经过筛选。

## 3. 当前产物基线和可复用资产

### 3.1 共享目录和运行环境

- ResearchCluster 共享根目录为 `/scratch/researcher`；旧的 `/scratch/ed` 路径已经废弃。
- DQCP 项目目录：`/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project`。
- 结果目录：`/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results`。
- 已使用的 Julia 运行时：`/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia`；实际运行还应绑定对应 depot 和冻结的 `Project.toml`/`Manifest.toml`。

不得使用 `sudo`，不得修改集群配置、目录权限或搬移旧目录。所有部署、检查和计算必须在用户已有权限内完成。

### 3.2 严格有限能窗谱 atlas

已验证的 atlas 根为：

```text
/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results/
  clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6
```

其 `SUCCESS` 与独立 validator 均为 PASS。这里的“full spectrum”只表示已保存且通过闭合检查的有限窗口，不表示无限 CFT 全谱。

| N | 保存的物理多重态总数 | `Delta <= 5.5` |
|---:|---:|---:|
| 6 | 946 | 209 |
| 7 | 969 | 217 |
| 8 | 975 | 214 |
| 9 | 691 | 215 |
| 10 | 703 | 206 |
| 合计 | 4284 | 1061 |

N=6--8 为所有 20 个 sector 重新生成了 72-state cache。N=9、10 的已有 50-state 数据在审计后被复用，因为所有 sector 的已存末端都高于分析窗：最小末端分别约为 `Delta=5.93577` 和 `5.94509`。这一结论只对 `Delta<=5.5` 的当前合同成立，不能推演为“50 态对所有后续工作都足够”。

### 3.3 旧数据复用得到的数值证据

旧谱与新 cache 的集合包含关系已作数值核对：

| N | 旧能级被新 cache 包含 | 最大能量差 |
|---:|---:|---:|
| 6 | 240/240 | `2.69e-12` |
| 7 | 200/200 | `1.84e-12` |
| 8 | 240/240 | `1.20e-12` |

这里应使用“unordered set subset”解释，而不是逐行 ordinal identity。严格简并空间中本征矢允许任意幺正旋转，文件行号或求解器列号不是物理态身份。

### 3.4 本地后处理基线

两个纯 Python 标准库分析包目前均有 PASS 验证：

- `dqcp_analysis/results/full_spectrum_n6_n10_provisional_20260905_v3`
  - 4284 个 level 全部保留；
  - 1061 个 `Delta<=5.5` level 进入轨迹分析；
  - 268 条 provisional 轨迹；
  - 207 条具有至少三个尺寸、可拟合的轨迹；
  - 1510 个 fit rows，135 条 bootstrap compatibility edges；
  - 3432 条未拟合或分流记录均保存在 disposition ledger。
- `dqcp_analysis/results/ope_n6_n10_raw_projected_extrapolation_20260905_v4`
  - 五个尺寸 N=6--10；
  - 108 个拟合记录，12 个 continuum summary；
  - 25 个 raw/projected 对照，28 个 bootstrap 对照项；
  - 禁止 individual OPE 与 `lambda_eff` 直接比较的 validator 已通过。

这些本地产物是后处理和合同验证基线；集群某一条 DAG 的实时状态必须以远端 immutable marker、manifest 和 Slurm 终态为准。此前创建的监控任务已按用户要求取消，取消监控不等于取消 Slurm 作业。

## 4. ResearchCluster 资源使用经验

### 4.1 节点拓扑

| 节点类型 | 数量 | Slurm CPU | 物理拓扑 | 内存 |
|---|---:|---:|---|---:|
| AMD EPYC 9755 | 5 | 512 logical | `2 sockets x 128 cores x SMT2` | `376000 MB` |
| Intel Xeon 8474C | 1 | 192 logical | `2 sockets x 48 cores x SMT2` | `500000 MB` |

项目始终排除 `example-node-384-4`，给用户保留一台 AMD 机器。因此实际可用于本项目的 AMD 节点是 `-0/-1/-2/-3`。

### 4.2 超线程和 CPU 申请

当前可靠模板应包含：

```bash
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
```

Julia 和 BLAS 保持单线程，FuzzifiED/OpenMP 当前生产值为 48 线程。申请到的 Slurm CPU 数与进程实际使用线程数必须分开记录：在 SMT2 节点上，申请 48 个物理核可能在某些 accounting 展示中体现为 96 个逻辑 CPU。

关闭 SMT 的原因不是理论上所有程序都一定更快，而是当前工作负载受内存带宽、NUMA 和每线程 scratch 支配，兄弟线程通常增加竞争而不增加物理执行资源。任何重新启用 SMT 或把 FuzzifiED 扩展到 128/256 线程的决定，都应由同节点 scaling benchmark 支持。

### 4.3 为什么“占满一块 CPU/节点”不一定更快

FuzzifiED 当前稀疏构造和 matvec 内核会为每个 OpenMP 线程分配长度为 `D` 的 Float64 私有向量，并通过临界区归约完整向量。对 N=10 重 sector `D=21,794,580`，仅这部分 scratch 约为：

| OpenMP 线程 | 私有 scratch |
|---:|---:|
| 48 | 7.79 GiB |
| 128 | 20.78 GiB |
| 256 | 41.57 GiB |

256 线程相对 48 线程多约 33.8 GiB scratch，并显著增加归约流量。因此，调度上能申请 256 核不等于计算上能有效利用 256 核。当前更有收益的策略是：

- 一个节点运行彼此独立且内存总量受控的 sector/pair；
- 重块按 socket 拆成两个独立 128-thread sector stage，再运行流式 K contraction；
- 避免在单一进程中同时持有两个 basis、`H`、`L2`、`C2`、96 态矩阵和所有 `K X_source`。

### 4.4 已验证的分层资源策略

- N=6--8：可在 AMD 节点并置多个独立任务，但要按真实峰值内存而非 requested memory 猜测并发数。
- N=9：两个约 128 GiB 级任务可安全共享一台 376 GB AMD 节点；大批量前先串行 pilot。
- N=10 light pair：AMD 约 340--360 GiB 资源类，一个节点一个任务。
- N=10 heavy pair：优先 Intel 约 450 GiB，96 个物理核预留但当前 FuzzifiED 仍用 48 线程；重 pair 串行，pilot 通过后再放行 remainder。
- 所有长计算使用 `7day` partition；`normal` 的一天上限不适合重任务。

2026-09-06 的并行调整经验是：只有在 N=10 light pilot `exit_code=0` 且 validator、`SUCCESS`、`VALIDATED` 哈希一致后，才把 light array throttle 从 3 提到 4，使四台非保留 AMD 节点各跑一个任务。并发扩张必须跟在成功 pilot 后面，而不是跟在“机器空闲”后面。

### 4.5 资源遥测仍是代码缺口

Slurm 集群 accounting 没有可靠给出终态峰值，`.batch` step 的低 RSS 也不能代表数值进程。下一版模板必须持久化：

- 每阶段开始/结束时间；
- cgroup `memory.current` 与 `memory.peak`；
- `/proc` 的 `VmHWM`；
- CPU efficiency、affinity 和 NUMA placement；
- operator nnz、basis dimension、配置数；
- GC live bytes；
- eigensolver iteration/convergence；
- 输出语义 fingerprint 和 SHA-256。

对 AMD 376000 MB 节点，`--mem=360G` 只给系统留下约 7.2 GiB，不是安全裕量。建议生产准入要求重复测得峰值不超过 330 GiB，并在 340 GiB、swap 或 OOM event 时停止。

## 5. 计算 DAG 与质量门

推荐的生产链为：

```text
冻结输入/manifest
  -> test-only 与 schema 检查
  -> 小规模或最小 shard pilot
  -> sector cache 计算
  -> sector 独立验证与哈希
  -> pair/channel KK 计算
  -> KK shard 独立验证
  -> 原子 merge
  -> merge 独立验证
  -> OPE contraction
  -> 谱/OPE 外推
  -> bootstrap 兼容性对照
  -> 最终报告
```

各阶段必须满足以下原则：

- compute 不负责宣告“科学有效”；validator 才负责质量判定。
- merge 只能读取通过验证的 shard，不能在缺件时生成部分正式结果。
- 正式目录由 staging 原子发布；失败时保留 `FAILED`/日志，不覆盖旧 root。
- submitter 是唯一含 `sbatch` 的入口；prepare 和 `--mode=test-only` 不得提交计算。
- 新的大批量、高内存或资源包络不确定的工作必须先交用户审核；普通、范围有限、已验证流程可在方案确认后提交。
- 所有本项目作业继续排除 `example-node-384-4`。

早期出现 JOB 59 在跑而 60--63 全部 `PD (Dependency)` 的情况，本质上不是“后续作业没有工作”，而是串行依赖链只允许第一个生产者运行。这种依赖适合 pilot gate，不适合本来可以独立并行的 shard。之后应把 DAG 写成“pilot -> 并行 remainder -> merge”，而不是将所有计算串成一条链。

## 6. 缓存复用合同

### 6.1 可复用条件

一个 cache 只有同时满足下列条件才可复用：

1. 模型、N、flavour、filling、Hamiltonian 参数和 tuning 完全一致；
2. Julia/FuzzifiED 环境和序列化格式可读，schema version 明确；
3. sector key、basis fingerprint、源路径和 SHA-256 匹配；
4. state count 足够，且请求的能窗闭合；
5. 不能在第 72/73 态或其他截断边界切断精确/近简并多重态；
6. `H` residual、norm、Gram、`L^2`、`C2` 标签和状态计数通过门限；
7. KK 使用时，源与目标两个空间都闭合；
8. OPE 使用时，保留了复本征矢、态序、相位/基变换和 operator convention；
9. 独立 validator 通过，manifest 与 marker 一致。

### 6.2 不可接受的复用理由

以下理由都不足以证明 cache 可用：

- 文件名里有同一个 N；
- 行数看起来一样；
- 前几个能量差不多；
- 是上一轮任务生成的；
- 能用 Julia `deserialize` 打开；
- 50 态通常够低能谱；
- raw OPE 数值接近 projected OPE；
- bootstrap 中有一个相近根。

### 6.3 恢复而不是重算

在 v4/v5 sector batch 中，30 个 sector pair 有 17 个已成功、13 个失败。恢复流程通过 SHA-bound recovery index 复用了 17 个成功产物，只重算失败部分，最终 30/30 通过。这个模式应成为默认：

- 成功 shard 不因批次版本升级而自动重算；
- 新版本通过兼容包装或 recovery manifest 引用旧 immutable payload；
- 只有 schema/物理合同不兼容时才重算；
- 恢复索引本身也需要哈希和 validator。

## 7. 谱计算的主要故障与修复

### 7.1 精确能量简并块内的量子数未对角化

**现象**：v4 的 30 个 sector pair 中 13 个失败。虽然 `H` 本征值正确，但严格简并子空间中的求解器向量不是 `L^2` 或 `C2` 本征态，导致标签、Gram 或后续物理多重态归并失败；另有一个 Lowdin 后阈值问题。

**根因**：对简并本征空间逐列测量量子数，隐含假设求解器恰好选择了同时对角基。这个假设不成立。

**修复**：

1. oversolve 96 states；
2. 对返回子空间做 Lowdin 正交化；
3. 在精确 `H` 简并块内对角化 `L^2`；
4. 在相同 `H+L^2` 块内进一步对角化 `C2`；
5. 检查 72/73 边界不切断简并块；
6. 只发布前 72 个通过残差和正交门的态；
7. 生产 Lowdin gate 使用 `1e-8`。

**通用教训**：简并空间的物理对象是 projector/subspace，不是某个求解器列向量。所有回归应优先比较能量集合、projector、Gram 和对称性子空间，而不是逐列相位敏感的本征矢。

### 7.2 归并 schema 漂移

atlas merge 曾因 N=7 legacy CSV 缺少 `nm` 字段失败。原子 staging 阻止了半成品正式发布，之后 reader 增加兼容解析并生成 v6。

**教训**：

- 每个 CSV/JSON 必须声明 `schema_version`；
- 必填列应在读取开始即检查并给出可行动错误；
- legacy adapter 应产生规范化副本，而不是在下游散落 `if column exists`；
- 兼容层只能补充可由 provenance 唯一确定的元数据，不能推断物理量。

### 7.3 N=10 generator 元数据兼容

N=10 v7 pilot 因 legacy summary 缺少 `selected_generator` 立即失败。没有重算 generator 系数，而是先核对原来的 fit、holdout、nonregression、condition 和 closure gates，再生成 immutable compatibility wrapper，增加：

```text
selected_generator = fitted_dqcp_generator
k2_*_accepted = true
```

系数文件逐字节复制，wrapper 记录源 SHA 和 provenance。

**教训**：可验证的元数据缺字段可以用不可变适配层修复；不能借“兼容”之名改变系数、阈值或计算结论。

## 8. KK primary 投影的物理与实现经验

### 8.1 判定对象

本项目使用 DQCP conformal generator 构造 `K^\dagger K`。有限 N 下应报告：

- primary-subspace supported；
- descendant-dominated；
- mixed/threshold-indeterminate；
- cutoff-sensitive indeterminate。

这些是有限尺寸证据标签，不是严格 CFT primary 的最终证明。尤其在近简并空间中，可信对象是低 `K^\dagger K` 子空间及其对阈值/截断的稳定性，而不是“某一条 raw energy eigenstate”。

### 8.2 每个 N 独立拟合 generator

generator 系数不能从低 N 外推后直接移植。每个新 N 都要重新通过：

- density/pairing affine check；
- Gram rank 与 condition；
- vacuum leakage；
- current calibration；
- stress 与 phi/tensor holdout；
- closure 与非回归检查。

若 `generator_fit_accepted=false`，KK 和 projected OPE 必须 fail closed。

### 8.3 Wigner--Eckart 权重

非标量源使用已经审计的空间权重：

```text
w(l,l+1) = (2l+3)/(l+1)
w(l,l-1) = (2l-1)/l
```

因此 spin 4 到 3、5 的权重分别为 `7/4` 和 `11/5`。spin 0 的 scalar factor 3 是特例，不能无条件推广到其他 spin。

### 8.4 阈值和截断不是调参旋钮

baseline `K^\dagger K` 阈值为 0.25，同时保留 0.1/0.5 等敏感性信息和同一 cache 的 50/72-state nested comparison。阈值的用途是报告分类稳定性，不是强行产生预期数量的 primary。

任何 channel 若出现以下情况都应拒绝发布：

- 源或目标能窗未闭合；
- `K^\dagger K` 非 Hermitian 或出现超容差负本征值；
- projected mode Gram 非单位阵；
- 50/72 截断导致分类跨越；
- multiplet 在截断边界被切开；
- signed/complex mixing coefficients 丢失。

## 9. OPE 开发中最关键的问题

### 9.1 只保存 `|c_i|^2` 无法重建投影态

设投影态为

```text
|P_a> = sum_i c_ai |E_i>.
```

OPE 振幅包含线性或双线性的复系数。若只保存 `|c_ai|^2`，所有相对相位、符号和简并子空间内的基变换都丢失，无法重建 `<P_a|O|P_b>`。这曾是 projected OPE 工作流的核心代码缺陷。

修复方式是在同一次 Julia 运行中保留 complex coefficients 或直接物化投影态，并在 `dqcp_k_projection/dqcp_projected_ope.jl` 中用实际投影矢量收缩。验证包括：

- raw identity regression；
- state norm 和 coefficient orthogonality；
- `K^\dagger K` residual；
- forward/backward conjugacy；
- direct-vector 与 coefficient-transformed contraction 一致；
- generator 未被接受时 fail closed。

### 9.2 OPE sector 和 operator convention 必须显式化

当前实现涉及的关键 sector 关系包括：

- `singlet_source` 与 OPE even basis 一致；
- `phi_source` 的离散量子数为 `q11(P,X,Ry)=(-,-,+)`；
- `tensor_source=(+,+,+)`；
- `current=(+,+,-)`；
- `f_S`、`f_stress` 使用 zero-weight `phi00/even`；
- `f_T`、`f_J` 使用跨 sector density operator，`red_q=1`。

这些约定、二点函数归一化、Clebsch–Gordan 因子和相位 convention 必须写入输出，而不是只存在于源码局部变量中。任何 prefactor（例如曾核对的 `sqrt(2)`、`sqrt(3)`、`sqrt(15/8)`）都应配 exact/unit test。

### 9.3 raw 与 projected 的含义不同

N=6--10 的 `S`、`J`、`T` 和 stress 的 raw/projected 差异处于机器精度，说明这些 leading/protected operator 在当前子空间中稳定。`T'` 不同：raw candidate 和 KK projected mode 不是同一个算符。

| N | `T'` projected 相对 raw-candidate 的差异 |
|---:|---:|
| 6 | 24.39% |
| 7 | 18.04% |
| 8 | 12.97% |
| 9 | 8.94% |
| 10 | 5.73% |

差异随 N 减小是有用的有限尺寸趋势，但不能据此宣称两个对象已在有限 N 相同。对 `T'` 更稳健的 raw 诊断是候选子空间的 OPE norm，而不是任选一个能量本征态的单个振幅。

此外，projected `T'` 的 dimension 是投影态的 `H` expectation，通常有非零 energy variance；它不是精确 `H` 本征值。

### 9.4 不能凭现有数据发明更多 OPE

在 `5 x 5` 交换通道中只有 `1 + 10 + 14`，高阶 vector 5 不在当前 `phi x phi` 交换内容中，不能因为谱上出现一个 higher-vector state 就输出 `f_{phi phi higher-vector}`。

类似地，早期尝试通过 current orthogonalization 获得 `STT`/`SSS` 时，实际测得的是含允许的 `SJJ` 与更高 singlet mixing 的组合。未扩大独立 singlet probe basis 并解开 mixing 前，这些量只能作为 diagnostic，不能命名为目标 OPE 或 bound。

## 10. 全谱、OPE 外推与 bootstrap 对照

### 10.1 全谱外推合同

当前 provisional 轨迹只在完全相同的：

```text
(model, SO(5) representation, spin, particle-hole parity)
```

sector 内建立。若没有跨 N 波函数 overlap/fingerprint，能量 ordinal 只能作临时轨迹假设。正确做法是：

- 保留一个 sector 内的一对多候选与分支；
- 不为改善拟合或接近 bootstrap 而挑选分支；
- 至少三个 N 才拟合；
- 主拟合用 `a+b/N`；
- `a+b/N+c/N^2`、late window 和 leave-one-out 只作敏感性；
- 高于 `Delta=5.5` 的 level 保留在 inventory，但不外推；
- 未决项进入 disposition ledger，不静默删除。

下一步若要从 provisional 升级为 operator-level 轨迹，应保存跨 N 可比较的算符矩阵元/overlap fingerprint，并使用 subspace matching 处理 level crossing 和简并旋转。

### 10.2 OPE 外推快照

当前 N=6--10 线性主拟合给出的阶段性值和非统计包络如下：

| 量 | 线性主值 | 敏感性包络 |
|---|---:|---:|
| `Delta_phi` | 0.581426 | [0.576508, 0.635232] |
| `Delta_S` | 2.669664 | [2.660408, 2.775571] |
| `Delta_T` | 1.444071 | [1.431230, 1.585112] |
| `Delta_J` | 2.000000 | [2.000000, 2.000000] |
| `Delta_stress` | 3.000191 | [2.999663, 3.000237] |
| `Delta_Tprime(projected)` | 4.197770 | [4.186593, 4.326793] |
| `f_phi_phi_S` | 0.238940 | [0.237437, 0.255283] |
| `f_phi_phi_J` | 0.773200 | [0.771727, 0.791340] |
| `f_phi_phi_T` | 1.238537 | [1.228478, 1.239532] |
| `f_phi_phi_stress` | 0.174836 | [0.173368, 0.190844] |
| `f_phi_phi_Tprime` | 0.090310 | [0.089267, 0.101443] |
| `f_S/f_T` | 0.195427 | [0.194283, 0.207965] |

二次拟合的设计矩阵 condition 约为 `2e3--5e3`，目前只适合作为病态敏感性诊断，不应覆盖线性主拟合。包络较宽主要反映很短的 N 序列、拟合模型和晚窗变化，而不是 Monte Carlo 误差。

### 10.3 与 mixing bootstrap 的正确对照

- 同名 scaling dimension 且 quantum numbers 一致时，可以进行直接数值对照。
- bootstrap root 匹配必须限制在 `P=+` 并按精确 `(SO(5) rep, spin)` 建 many-to-many compatibility edges。
- 不得用最近 root 给 fuzzy level 指派算符身份。
- 单个 fuzzy OPE coefficient 不能直接等同于 bootstrap `lambda_eff`。
- 在完整二点函数、CG、相位和 v-s-t mixing map 未统一前，`f_S/f_T` 仅作 conditional magnitude ratio。
- `T'` 可作有序谱位置和量子数的 correspondence，不是 operator identity。

## 11. 代码开发问题清单与建议优先级

### P0：影响科学正确性

1. **统一 artifact schema registry**：所有 CSV/JSON/JLSO 增加 schema name/version、必填字段、单位和 convention；legacy 只经单一 adapter 进入规范 schema。
2. **态身份与子空间身份分离**：建立 `state_id`、`multiplet_id`、`subspace_id` 和 `trajectory_hypothesis_id`；简并块回归比较 projector 而非列号。
3. **保留复投影数据**：KK 输出必须持久化 signed/complex coefficients、Gram、基向量顺序和 source hashes；禁止只存 probability weights。
4. **质量门集中化**：残差、Hermiticity、non-negativity、closure、threshold、50/72、72/73 degeneracy、conjugacy 等门限从脚本散点迁入版本化 contract 模块。
5. **模型隔离**：SO(5) DQCP、六 flavour O(5) 和 Ising 使用不同 artifact namespace 和 model fingerprint，loader 默认拒绝跨模型合并。

### P1：影响成本和恢复能力

1. **compute/validate/publish 三分离**：worker 只写 staging；validator 产生 verdict；publisher 只接受 PASS manifest。
2. **内容寻址 cache index**：以模型、sector、basis、tuning、代码和数据 SHA 为 key，而不是靠路径命名猜复用。
3. **pair-local 生命周期**：sector A -> validate/hash -> sector B -> validate/hash -> streamed K -> compact output；不长期保存所有大矩阵。
4. **内存生命周期优化**：释放 `H` 后再建 `L2/C2`；避免 96->72 reorder copy；使用一个 dense state matrix 和 column metadata；及时断开大对象引用并记录 GC 后内存。
5. **流式 K contraction**：直接累积紧凑的 `X_target^\dagger K X_source`，不保留所有 `K X_source` 图像。
6. **阶段性 checkpoint**：basis、eigensolve、symmetry refinement、KK、OPE 各有独立可校验 checkpoint，失败从最近阶段恢复。

### P2：影响性能判断和维护性

1. **基准矩阵**：同一健康节点比较 48、128、256 线程及 `2x128` sector split；记录 wall time、CPU efficiency、内存峰值和数值 fingerprint。
2. **NUMA-aware worker**：明确 socket/locality 与进程绑定，禁止默认 first-touch 造成跨 socket 访问。
3. **结构化日志**：JSONL phase events 加定期 heartbeat；日志必须能区分“构 basis 很久但正常”和“无输出/死锁”。
4. **自动资源分类器**：由精确 pair dimension、state count、operator nnz 与已测 telemetry 给出内存类和节点类；不以 N 单独决定资源。
5. **纯后处理环境**：继续保持全谱/OPE 外推脚本只依赖 Python 标准库，使 cluster postprocess 不受额外包安装影响。
6. **端到端合成测试**：构造含精确简并、近简并、截断边界、相位旋转、schema 缺列和 hash mismatch 的小模型，测试整个 fail-closed DAG。

### P3：下一尺度架构

N=11 的固定粒子 Hilbert 维数为 `C(44,22)=2,104,098,963,720`。根据 N=6--10 的精确 shard 计数，N=11 典型 pair 预计约 2.66 亿，重 pair 约 5.31 亿；当前全物化 worker 不可直接扩展。

N=11 的合理顺序是：

1. 先实现两个互相独立、非物化的 exact counter，并回归 N=6--10；
2. 经单独批准后只跑 count-only census；
3. 独立建立 N=11 pseudocritical tuning；
4. 独立重拟合 N=11 generator；
5. 先最小 pair、再最大 pair 的 matrix-free/streaming pilot；
6. 只有两个 pilot 都通过内存、时间、closure 和数值门，才考虑其余 pair。

不得因为 N=10 能跑完，就把相同脚本加大内存直接提交 N=11。

## 12. 推荐的下一版目录和接口

```text
dqcp/
  contracts/
    model_v1.json
    spectrum_cache_v2.json
    kk_channel_v2.json
    projected_ope_v2.json
  registry/
    tuning.csv
    artifacts.csv
  compute/
    sector_cache.jl
    kk_pair.jl
    projected_ope.jl
  validate/
    validate_sector.jl
    validate_kk.py
    validate_ope.py
  publish/
    merge_atlas.py
    publish_atomic.py
  analysis/
    spectrum_trajectories.py
    ope_extrapolation.py
    bootstrap_compatibility.py
  slurm/
    common.sh
    submit.sh
  tests/
    synthetic_degeneracy/
    schema_compat/
    end_to_end/
```

接口上建议所有 worker 都接受：

```text
--contract
--input-manifest
--output-staging
--threads
--state-count
--energy-window
--telemetry-file
```

并只输出：payload、provenance、validation inputs 和日志。worker 不直接写 `SUCCESS`；只有 validator 可以写 `VALIDATED`，publisher 在核对两者及 manifest 后再写正式 `SUCCESS`。

## 13. 每次提交前的检查表

### 科学合同

- [ ] 明确是四 flavour SO(5) DQCP，不含六 flavour O(5) 数据。
- [ ] N、tuning、normalization anchor、能窗和 state count 已冻结。
- [ ] primary 使用 KK，不使用能量排序或 bootstrap 最近根代替。
- [ ] OPE 的 sector、operator、二点函数、CG 和相位 convention 已声明。
- [ ] raw/projected、finite-size/continuum、diagnostic/final 字段不混名。

### 复用与输入

- [ ] 先建立 reuse inventory，再决定重算项。
- [ ] 所有输入 SHA-256、schema、model fingerprint 和 basis fingerprint 一致。
- [ ] cache 的源/目标能窗闭合，且截断不切简并块。
- [ ] 旧数据按集合或 projector 对账，不按文件行号强行一一对应。

### 资源

- [ ] 排除 `example-node-384-4`。
- [ ] `--threads-per-core=1 --hint=nomultithread`。
- [ ] Julia/BLAS/OpenMP 线程数明确且无 nested oversubscription。
- [ ] 内存按 phase peak 和安全裕量申请，不以节点总内存填满为目标。
- [ ] 新资源类或大批量已交用户审核。
- [ ] pilot、并行 remainder、merge 的依赖关系符合实际可并行性。

### 验证与发布

- [ ] H/L2/C2 residual、norm、Gram 和简并块处理通过。
- [ ] KK Hermiticity、non-negativity、threshold 和 cutoff sensitivity 通过。
- [ ] OPE forward/back conjugacy 与 direct/coefficient contraction 通过。
- [ ] merge 输入完整、无重复、无缺件。
- [ ] staging -> validator -> atomic publish；旧结果未覆盖。
- [ ] `SUCCESS`、`VALIDATED` 和 manifest SHA 一致。
- [ ] 遥测、Slurm job ID、节点、资源请求、终态和退出码已归档。

## 14. 仍未完全解决的问题

1. 全谱的跨 N operator-level identity 仍缺可靠波函数/算符 fingerprint；现有 268 条轨迹是 provisional。
2. N=10/N=11 的可靠终态内存模型仍需要持久化 cgroup peak 和分阶段遥测。
3. 48/128/256 与 `2x128` 的同节点 benchmark 尚未形成可发布结论。
4. `T'` 是 KK projected subspace mode，不是某条 raw 本征态；其 energy variance 和 basis/window sensitivity 应继续报告。
5. fuzzy OPE 与 v-s-t mixing bootstrap 的完整 normalization/CG/phase 映射尚未闭合；不得直接比较 individual `lambda_eff`。
6. `STT`、`SSS` 仍受 `SJJ` 和 higher-singlet mixing 污染，需要更大的独立 singlet operator basis。
7. N=11 必须先完成 exact non-materializing census、tuning 和 matrix-free/streaming 架构验证。

## 15. 关键文件索引

### 项目政策与 checkpoint

- `docs/clusterseu_submission_policy.md`
- `docs/clusterseu_20260905_kk_continuation.md`
- `docs/clusterseu_20260905_dqcp_full_spectrum_kk_v1.md`
- `docs/n10_parallel_acceleration_amd256_plan_20260906.md`
- `docs/n11_scale_and_next_plan_20260905.md`
- `docs/so5_dqcp_continuation_final_20260902.md`
- `docs/code_audit_spectrum_ope.md`

### KK 和 projected OPE

- `dqcp_k_projection/dqcp_k_projection.jl`
- `dqcp_k_projection/dqcp_k_queue_projection.jl`
- `dqcp_k_projection/dqcp_projected_ope.jl`
- `dqcp_k_projection/DQCP_K_DERIVATION_AUDIT_20260902.md`
- `dqcp_analysis/dqcp_full_spectrum_kk_contract_20260905_v1.jl`
- `dqcp_analysis/dqcp_full_spectrum_kk_shard_20260905_v1.jl`
- `dqcp_analysis/dqcp_cached_projected_ope_20260905_v3.jl`

### 分析和验证

- `dqcp_analysis/extrapolate_dqcp_full_spectrum_n6_n10_20260905_v1.py`
- `dqcp_analysis/extrapolate_dqcp_ope_n6_n10_20260905_v2.py`
- `dqcp_analysis/validate_dqcp_full_spectrum_cache_shard_20260905_v4.py`
- `dqcp_analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py`
- `dqcp_analysis/validate_dqcp_full_spectrum_kk_merge_20260905_v1.py`
- `dqcp_analysis/results/full_spectrum_n6_n10_provisional_20260905_v3/validation.json`
- `dqcp_analysis/results/ope_n6_n10_raw_projected_extrapolation_20260905_v4/validation.json`

## 16. 最终原则

这个项目应把“尽量不浪费集群资源”解释为：最大化**已验证科学产物/节点小时**，而不是最大化 CPU 占用率。最有效的节省来自可靠复用、独立 shard 并行、失败后局部恢复、早期 fail-closed、流式内存架构和清楚的物理非声明。只要这几条被写进代码合同而不是依赖人工记忆，后续扩展 N、补全谱、提取 OPE 和对接 bootstrap 才会持续可复现。
