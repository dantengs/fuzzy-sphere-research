# 降低内存峰值且不牺牲总时间：源码与调度研究

对象：`kimi-ds-gemini`，提交 `a8d5c4c`。研究日期：2026-09-19。本文件只分析源码、已有历史记录与先前独立审查证据；未运行生产任务、未改生产代码，也没有把预计内存节省写成实测 RSS。

目标工作流是：满足稳定能窗的 CFT 谱 → 所需 OPE 矩阵元 → KK 投影及稳定性分析。这里的“完整”不等于每个目标扇区全谱；态数由能窗、边界保护态及 OPE/KK 扩窗稳定性决定，不得任意固定 nev 以取得较小内存数字。

## 首要结论

最可靠的共同改进是消除同一数学对象的重复驻留和重复构造：共享只读块及转置、O5 只预填缺失 RME、算符完成矩阵元任务后及时释放、按 source-target 扇区对安排 OPE/KK 工作、把 root/owner 的 Gram 贡献分块累加。它们不要求增加 H 或 C 的应用次数。

“少存 Krylov 向量、再跑一次 H”“每次 Cx 重建所有 root action”“强制全 GC + sleep”“每 socket 复制只读数据”则不是无代价内存优化，不能与上述措施混称。新 two-pass solver 已有独立正确性反例，其更低内存不能作为可用基线。

本研究使用**唯一底层数值数组的可达字节**口径：Float64=8 B，ComplexF64=16 B，64 位 Int=8 B。Dict、数组头、任务、allocator 容量、BLAS workspace、碎片另计。共享引用与 transpose wrapper 不重复计算底层数据。RSS 可能显著高于这个数，进程释放引用也不保证 RSS 立即下降。

## 1. SO5DQCP 各层驻留与重算计数

令 n 为 source sector 维数，k_q 为 companion/root target 维数，p 为同时投影的实态列数，G 为实际非空 Casimir root/Cartan action 数，r_a 为第 a 个 ObservableSum 的非零 flavour 项数。当前 SO(5) 最多 8 个非零 root 加 2 个 Cartan，因此 G≤10；空 charge sector 可减少该数。每个长 root 最多 1 个 flavour 项、短 root 最多 2 个、每个 Cartan 最多 4 个，因此 forward 总 flavour 项上界 20（取决于 Gram 本征向量基与 sector 是否存在）。

### 1.1 共享只读数学组件与构造缓存

| 对象 | 当前所有权/源码 | 字节与生命周期 |
|---|---|---|
| 角动量 CG/6j/logfactorial | `packages/FuzzySphereCore/src/angular_momentum.jl:13-25,46-88`，进程全局锁保护 | 同 key 共享；小 scalar 表优先保留，不按每 sector 清空 |
| Tower 的 blocks、hw、state、RME、pair_scalar | `models/SO5DQCP/src/tower.jl:13-23,38-47` | 各 Tower 拥有矩阵；observable_sector 复用 source Tower。矩阵总数等于各 cache 非 nothing 条目数；精确 payload=8Σ length(unique matrices) |
| pair-create 64 shards | `channels.jl:69-87`，进程全局 | key 含 N,K,cluster keys，却没有 session；存 real 矩阵或 nothing。先查、锁外算、锁内提交，允许同 key 并发重算，但最终仅一个缓存值 |
| LazyTransitionTables | `transitions.jl:4-17,20-111` | 每 cluster/input 有四类 transition 列表；列表可能引用缓存矩阵，也可能持有新密集矩阵。不能把所有表按独立矩阵相加 |
| 最终 BlockTask 的 R13/R24 | `blocks.jl:19-25,109-188` | task 持有矩阵引用；删 Dict 不删仍被 task 引用的块。identity 只按 unique dimension 存一份，成本 8Σ_d d² |

`strip_transients=true` 只使返回 sector 不再保留 transition tables，原 lazy 局部变量可能存活到构造函数结束。它不清理 Tower 缓存，也不去除重复 BlockTask 矩阵。应在**构造函数返回后的阶段边界**统计最终图，而不能把局部赋空的时间点当全部释放已完成。

当前 blocks 装配为每 thread 建一个 cache。设某唯一 block b 出现在 d_b 个 cache，最终 block payload 是 `8Σ_b d_b |b|`，理想是 `8Σ_b |b|`；d_b≤worker 数，但实际需按对象 ID 去重测。`empty!(local_caches)` 后这些重复块仍被任务引用。按源码，改回单共享 key 的 canonical block storage 不需要重复数学计算。

### 1.2 Hamiltonian action：不是每线程一份 n 向量

`action.jl:63-81` 为每个 coupled group 建 inputs 和 outputs。group 布局是 isometry，故两组元素和恰为 2n，实数组基础成本 **16n B**，与线程数无直接乘法关系。

Scratch 按 owner 和 `(left_rows,right_cols)` 复用，不能按 contraction 数直接相加。定义

`S_H = Σ_owner g [dim24(g) × Σ_{d∈D_g} d]`，

其中 D_g 是该 owner 所有输入 dim13 的不同取值，则 scratch payload 是 **8S_H B**。row tiles 仅对已有 scratch 切不同 rows，不额外分配完整 scratch；`action_workspace` 每 clone 再付 `16n+8S_H`，left/right 只读矩阵共享。

`CompactAction`（`action.jl:159-179`）额外有 input/output 两个 full n 向量与每 orbit 的临时 b。若所有 orbit.full_ranges 分割 full space，额外是 **24n B**；加上 full BlockAction 为 `40n+8S_H`，另计 compact isometry q。不能仅根据 compact 维数估计 full lift 的内存。

`affine_family`（231-243 行）先构造 d,p 两个完整 action，而 `at(f,V0)` 又新建融合 action。若 family 与返回 action 均保留，三个 inputs/outputs payload 合计 **48n B**，另有三个 scratch 集与 p/融合 action 的 reverse block copies。当前 solve_dqcp_sector 直接构造一个 BlockAction，不触发这个三实例问题；参数扫描的 family 使用者会触发。

### 1.3 重复转置：可减驻留，也可减构造时间

`BlockAction.add`（`action.jl:69-75`）对每个 transfer task 的 reverse branch 都做 `Matrix(t.R24')` 和 `Matrix(t.R13')`。即使多个 task 共享同一个原矩阵，也按 task 次数重复复制。总新增 payload 为

`8Σ_{transfer task t} (|R13_t|+|R24_t|)`。

两条方案：

1. **更低风险第一步**：每 action/plan 用 IdDict 对原矩阵 identity 缓存一次实体转置。省去所有重复转置，仅改变构造时复用，不改 Contraction 的具体 Matrix 类型与热 BLAS 路径。
2. **进一步减少到零实体转置**：让 Contraction 支持 Matrix 与 `Transpose{Float64,Matrix{Float64}}`，`left/right` 使用只读 transpose wrapper。不要简单改成抽象字段 `AbstractMatrix` 而引入每次收缩动态派发；可用小 union 或按方向分 concrete typed 队列，并保留专门收缩方法。

标准 dense BLAS 能表达转置乘法；但 `contract_tile!` 的 `view(t.left,rows,:)` 在 left 是 transpose wrapper 时，实际 stride/dispatch 未必与原 Matrix 相同。因此 **owner-only 与 forced row tiles 都需 benchmark**；若 view 触发 generic mul!，先保留去重后的实体 left transpose、仅对 right 用 wrapper，不可宣称理论省拷贝必然更快。

`DensityTensor.adjoint`（`tensors.jl:148-151`）也按每个 contraction 复制 `Matrix(t.right')/Matrix(t.left')`；可以共享 adjoint plan 的底层块，但 inputs/outputs/scratch 必须独占。`cluster_pair_annih`（`channels.jl:89-92`）还复制并缩放 transpose；其 phase 可搬到 BlockTask coefficient，但这是接口和 phase routing 改动，不列为第一批最低风险措施。

### 1.4 ObservableSum 的重复 layout buffers

一个 flavour DensityTensor 从 n→k 的 inputs/outputs 元素和为 n+k，因此每项 **8(n+k) B**，另有其 scratch。ObservableSum wrapper 又分配 bx/by 两个实向量，再付 **8(n+k) B**（`observables.jl:113-161`）。总 r 项即

`8(r+1)(n+k) + 8Σ_{a=1..r} S_a`，另计只读 R 块。

这些 flavour 项在同一 ObservableSum.mul! 内按次序执行；并没有同时计算 r 项。因此可把同一 source/target layout 的输入、输出、shape-compatible scratch 移入**该 composite action 私有 arena**，各项共享执行存储。计划只保留只读 owners 和块，执行时传 arena。理想 layout 成本从 `8(r+1)(n+k)` 降到约 `8(n+k)` 加必要复数输出，且可只 gather 一次 x，而当前每项都 gather。这个方向有机会同时降低内存和时间，但需先修此前发现的 ObservableSum/SO5Casimir 构造器 regression。

同一个 arena 不能借给并发调用或 nested action；外部若要求并发，每个 top-level task 独占 arena，不按 threadid 选。

### 1.5 Casimir 的三种路线与全局次数

**常驻 C**：旧 `so5_casimir` 保存 G 对 forward/backward ObservableSum，因此最多 2G 个 composite action。每个 forward、backward 都有上述各 flavour buffers；另有顶层 Complex temp `16max(k_q)+16n` B。backward 按 F†重新构造，尽管算符数学上是 forward†。改成共享只读 adjoint plan 可避免第二次构造块，但不能把同一 mutable action 直接共用为 forward/backward。

**streamed Cx**（`observables.jl:596-625`）：每次调用都重新建立每个非空 companion（中性复用 source）和每个 root 的 forward、backward，故一次 Cx 约 **2G 次 flavour_charge 构造 + G 次 forward action + G 次 backward action**。峰值只保留当前 root 双向 action与复向量 `16(k_q+n)`，而不是所有 roots；source Tower caches 仍常驻。

**当前 seed purifier**最多 25 步：因此最多 **50G 次 flavour_charge 构造、50G 次 action**，上界约各 500 次，另外 companion metadata 被重复创建。它不是单次建 C 后25次应用，也不是免费预处理；而且已知数学正确性有问题，不应为了内存继续强化它。

**streamed projected Gram**（`observables.jl:511-589`）：每 root 只建 forward，一次投影共 G 次 charge action 构造及 Gp 次 action；每 companion 分配 U_real、U_imag 两个 k_q×p 数组，合计 **16k_q p B**，另有 complex column **16k_q B**。再加当前 source V 的 **8np B**、一个 root action与其 arena。`parallel_matrix_inner_product` 每次分配 `8t p²` thread partials 和 `8p²` result；real/imag 分开两次函数调用，是 2G 次 Gram kernel，不是 G 次。

Complex ObservableSum 还抽取 real.(x)、imag.(x) 临时数组（`observables.jl:164-190`），反向复输入每 root 会发生这些分配。用预分配实/虚 staging 与一次条件判定能减 transient；不能粗暴去 imag 分量。

## 2. Tile Gram：只分块存储、不重复应用算符的边界

父任务正在原型验证，推荐沿 **输出 owner/row tile** 切分：每个 tile 同时保留全部 p 列的 Re/Im 结果，累加 `U_tile†U_tile` 后立即复用 tile buffer。若 tile 高度 b，目标 workspace 从 `16k_q p` 降至 **16bp B**；source V 仍为 `8np`。每个 operator contribution、每个 RHS 只计算一次，数学收缩次数可保持 Gp，不需为列对重复做 action。

注意三点：

- 仅把 `mul!(full_output,...)` 的结果再切 view，**不会**消除 full_output。需要执行计划能仅计算该 owner/tile，并将输出直接写入 tile arena。
- 如果 source 输入 gather 每 tile 重做，会增加数据搬运。source group 缓存应每 RHS gather 一次，或将 rhs_batch 对同一输入 group 的 gather 与所有依赖 owner 收缩复用；以字节流量计入计时。
- 仅按 RHS 列组 streaming 而不存前组结果，跨列组 Gram 需要重算或外存读回。不能把跨列组项遗漏，也不能把增加的 C 应用次数隐藏在“内存分块”里。

Gram 累加可在与 owner contraction 相同任务内使用小 p×p 局部矩阵，屏障后归并；对角块可用对称更新减少重复乘加，但跨线程求和顺序需要误差验收。实与虚两部分都需累计，不能基于猜测删一半。若某 root 已证明全局单一 phase，可将 phase 移到 scalar 并使用实 block，这是可选额外优化，需对 Gram 的任意 degenerate 本征向量选择保持正确。

## 3. Krylov 与状态：哪些内存不能靠错误少算获得

### 3.1 可靠 block Ritz 现有存储

`packages/FuzzySphereCore/src/solvers.jl:158-169` 中 n维、capacity=c、block width=w：

- Q 与 AQ：2nc 元素。
- Vwork、AVwork、Rwork：3nw 元素。
- scratch：n；block orthogonalization 再加 nw 与 cw；projected 再加 c²。
- element bytes 是 T 的 8 或16；return StateSet 还有 nk 个态。

缓存 AQ 会避免每次 Rayleigh–Ritz/restart 重算 H*Q。单纯删 AQ 减 nc 字节却增加 matvec，不能承诺总时间不增。可减少回归里无用副本、让重启用已有 V/AV，但不得省略正交化和残差质量门槛。

### 3.2 v0.5.3 two-pass 的具体时间税

`solvers.jl:701-899`：实际迭代 m_a、重建 k_r、去冗余后 d_Q、输出 k_o：

- pass1：m_a 次 H；三 n 向量，外部 seed 仍被 caller持有，故实际至少 4n。
- pass2：m_a−1 次 H；三 n 向量+X(n×k_r)，外部 seed仍在。
- `Q_X=X[:,Q_cols]` 是复制；复制瞬间同时 X 与 Q_X：n(k_r+d_Q)，不只是 k_r。
- 显式 W_QX：n d_Q，和 Q_X同时驻留；本步 d_Q 次 H。
- 验证：k_o 次 H；psi_mat 的 nk_o 与 Q_X、w_res 有生命周期重叠。

总 H 应用次数 **2m_a−1+d_Q+k_o**，另加 seed 与 Casimir 投影的全部成本。默认 m_krylov=72、nev=6 时 k_targets 实际 `max(nev+6,12)=12`，不是注释所称“nev+4约10”；若 m_a=72,d_Q=12,k_o=6，即161次 H。这个数字不比较不同算法的收敛迭代数，只证明重建确实重新算了一遍。

无重算的改进：将 `Q_X'*(H Q_X)` 逐列/小batch累计，复用一个或 b 个 H-output列，W_QX 从8nd_Q降至8nb，H次数仍d_Q；必要时随后 residual仍独立计算。这和压缩 Gram 相同思想，但小batch BLAS效率需计时。X压缩可原地搬移有效列并传 view，避免复制；要保证 view不会将本应释放的大parent永久保留。

此算法目前有漏态/错误irrep实证；以上仅列 payload，并不建议把它继续当可靠生产谱求解器。

## 4. O5 的不同内存结构与直接候选

O5 不走四塔 dense block H action，而主要装配 SparseMatrixCSC。应分别处理，不能套用 DQCP 的一个 n 向量模型。

### 4.1 Context 与 arenas

`NativeO5.Orbit`（`exact_l.jl:23-33`）持有 blocks/hw/rmes/components/arenas，`ExactLContext`（1061-1069 行）再持有 nodes与projected。source/target ExactLSpace必须共享同一context；当前 API 同时装配多个operator到同一context **不安全**。

`ColumnArena`（`arena.jl:10-55`）每worker保留 rows/vals、每column scratch与merge cursors。若一组 arena有效总 nnz=Z，rows+vals=**24Z B**；容量cap=C时实际已分配payload是24C。倍增策略在新增长后通常 C<2Z，但保留历史大arena后，当前Z可以远小于C，所以不能拿2Z作跨任务上界。

装配结束还分配完整 CSC rowval/nzval，再付24Z与8(ncols+1)。因此复杂矩阵提交阶段 payload≈**24C+24Z+8(ncols+1)**，另计crows/cvals与缓存，而不是只有输出CSC。这是现有arena以复用换分配量的设计。`filled=0`只重置计数、不回收容量。

`prepare_exact_l`（1107-1120 行）连续装配density/gradient/field三项与C2，四个结果常驻；如果矩阵可实数化，`real.(A)` 创建新实CSC，其典型payload16Z+8(n+1)，而旧complex A和arena在转换瞬间可能还在。单参数点可用已有 `assemble_fused_hamiltonian` 直接生成H，消除三项独立矩阵及其相加成本；多参数扫描应保留AffineFamily避免每θ重新装配，选择取决于后续任务DAG。

### 4.2 直接避免重复 RME 预填

`assembly_inputs` 的 parallel 分支（`exact_l.jl:799-804`）把全 keylist交给 `_shared_parallel_fill!`，其中对每key直接 `_local_rme_value`；没有先筛 `!haskey(orb.rmes,key)`。serial分支调用有get!的local_rme，不重算旧key。

令第j次operator需要K_j：当前parallel重算次数Σ_j|K_j|，理想缺失填充为|∪K_j|。当前还会在orb.rmes存旧值时，shards存新算的同key矩阵，产生重复峰值。**先筛 missing keys** 可以同时减少时间、分配与峰值，保留所有值与zero/nothing缓存；是优先级很高的低风险Pareto候选。需要注意orb必须由一个session独占构造，防止筛完后别的任务改变状态。

当前 `_shared_parallel_fill!` 已有最多8个构造task，防止过多临时矩阵并发；这个限额是可保留的**有限在途计算**模式，与每worker复制Orbit完全不同。

### 4.3 保留 O5 现有 source-column streaming

`reduced_matrix_elements`（`exact_l.jl:1262-1299`）外循环每个source column block **只装配一次 O_blk**，内循环遍历 RHS batches，因而不因RHS数增加装配次数。Z成本16 n_target min(rhs_block,k_source)，Xb成本16 column_block*rhs_block（实际T决定），小M=16 k_target*k_source；另计O_blk及arena。当前Xb复制是有意使sparse*dense保持contiguous/快路径，不可为减少几MB改成generic strided view造成30倍退化（源码已有记录）。

可把固定尺寸Xb改为可复用contiguous buffer、边界用view；保留同一列块组装一次。只有缺矩阵元时再组装会加重算；应预先收集此operator的全部需要RHS再批处理。若同一个O频繁用于多轮迭代，反复stream装配不比常驻CSC划算。

### 4.4 Arena ownership transfer与清理

将arena output直接交给CSC可以消除最后一份copy，但多worker的strided block顺序不连续，当前full CSC需重排；直接borrow也会被下一次arena重写。简单保留arena并让CSC引用它是错误的。更改布局/分段CSR或一次性ownership move是中风险架构工作。

低风险策略：构造阶段需要反复复用arena就保留；确定所有后续算符都不会再装配后，在session barrier释放arena和不再用的Orbit caches。`cleanup_context!`（1122-1126）当前只empty nodes/projected，**并未释放Orbit.rmes/hw/components/arenas**。不能把该函数调用当整个构造内存已释放。

`RowSparseAction`（`packages/FuzzySphereCore/src/operators.jl:102-111`）通过实体transpose CSC建立按输出row遍历；这不是普通dense transpose wrapper能替换的结构。可在转换完成且依赖归零后释放原CSC，只保留一种canonical存储，避免A和At两份。除非严格验证对称并接受专门内核，不能直接令At=A。

## 5. Session ownership 与 clear_atomic_caches!：禁止异步清缓存

`models/SO5DQCP/src/cleanup.jl:1-6` 参数`t`完全未使用，直接无锁empty所有全进程pair-create shards。`cluster_pair_create`用对应shard锁读取/写入；清理没有拿同一把锁。因此另一个session正在构造、或未来prefetch任务正在构造时，cleanup可能与Dict访问并发。此前已复现的block-local Dict问题是另一处错误，不能混淆。

就算修成每shard加锁，也只能防止该瞬间的数据竞争。由于 `_cached_compute` 在锁外计算，clear后另一个在途计算可重新insert；这不是“整个缓存清空完成”的持久保证。清除共享cache还可能抢掉别的session的热点，令其重算。GC不会替你做session同步，也不能释放被其他action/task仍引用的矩阵。

建议明确三层所有权：

1. **进程数学常量**：CG/6j等小纯函数cache，读共享，有锁，通常不清。
2. **模型session/构造阶段cache**：Tower、pair-create、O5 Orbit、canonical block table；session持有，所有构造task加入同一个task group，barrier后才清。共享session的多个空间按依赖计数管理，避免不明global cleanup。
3. **执行workspace**：每top-level task独占，必要时从有容量限制的arena pool借用；只读plan共享。使用结束归还，任何任务仍持有lease时不得trim/empty。

过渡实现至少需要将所有构造入口、清理和预取放在一致生命周期锁/reader lease下，并在清理前join在途任务。更长期可把pair-create shards移入Tower/session。`ScopedShardCache`（`memory.jl:29-56`）有锁empty较好，但其类型本身也不提供整个session barrier或引用计数，不能直接声称解决所有生命周期问题。

## 6. CFT/OPE/KK任务DAG：两扇区工作集与有界预取

给每个产物标注key：模型/耦合/N/exact-L/charges/离散对称性、basis版本、稳定能窗/保护态、算符归一化和相位约定、输入state checkpoint hash。此前运行器缺少这些字段，不能以现有checkpoint当可靠复用键。

推荐调度：

1. 对每扇区求稳定能窗并保存有效state及诊断；required k_s来自实际CFT/OPE/KK收敛需求。全尺寸求解workspace与已不再用H计划可先释放。
2. 预先形成观测边 `O: source→target`，选择source/target两扇区作为工作集。将同一边的density、vector、generator、OPE/KK所需分量按可共享投影/cluster块分组，但一次只常驻一个大operator或一个tile。
3. 该边的全部需要态列/算符分量完成后，存小矩阵、残差/规范元数据和校验；operator依赖计数归零即释放。保留source或target中还有最多后续边的一个，换入下一个扇区。
4. 完成所有依赖边后才释放大state/isometry。KK后续若只需要已计算的小矩阵，在小空间进行投影；若算法尚需full-space lift或扩窗，必须保留state checkpoint供准确恢复，不可假定“小M足够”。
5. 每次扩能窗仅补新态相关行列与稳定性诊断，可复用旧已验收矩阵元，但前提是basis/subspace对齐与简并旋转处理完整。不能用不同基底的旧行列直接拼接。

两扇区state工作集的payload为 `b_s n_s k_s+b_t n_t k_t`，不是四个扇区的和；加上一个operator/row tile、必要source-target basis与cached数学组件。若source=target，同一StateSet只算一次底层存储。按边顺序重新加载checkpoint会有I/O代价，所以这是在足够顺序复用下的候选；不能无测量承诺任何DAG都“不增加总时间”。

**有限预取**只允许一个next tile或下一个state小batch，并计入硬预算：当前工作集+next payload+两边所有in-flight scratch≤budget。优先预取磁盘state读取，或与无共享可变context的计算重叠。若prefetch要用同一个O5 context/arena，或触发全局clear，当前代码禁止。两个operator的完整构造同时在途会恢复双份峰值，不是“免费隐藏”。CPU/内存带宽已饱和时prefetch只增加争用，默认串行phase、有测量证据才启用。

## 7. 线程、BLAS、NUMA与GC预算

`docs/analysis_128_256_regression_20260915.md:59-98` 的历史对照报告DQCP 256线程NUMA interleave没有改善，128线程单socket也严重退化；`DEVELOPMENT_STATUS_20260916.md:72-114` 报arena降低分配但未消除高核ED回退。这是已有特定工作负载数据，不能无条件外推为当前N=11最佳核数。

实用默认：许多小dense block的外层Julia并行时，先把BLAS设为1，并限制有效owner任务数与in-flight构造数；大Gram/GEMM阶段可以单独测BLAS预算，但不要同时让满额Julia worker各开满额BLAS线程。线程预算是每phase的资源合同，应记录实际Julia/BLAS线程数，不能把nthreads当worker cap。

NUMA首触可让负责owner的worker初始化将使用的workspace，避免所有页由主线程触及；它不减少逻辑payload，只可能改善访问。按socket复制只读matrices增加内存，和本目标相反，不列为低风险Pareto措施。共享只读块虽节省内存，也可能有remote reads，应测，不能因此复制整份H与Krylov。

`sync_purge_memory!`（`memory.jl:73-93`）每次两次full GC、Linux malloc_trim、默认sleep2s；sleep不是内核内存完成事件。`solve_dqcp_sector`加runner、purifier、投影、finally的默认等待合计至少8s（post-assembly2+pre-solve2+purifier1+Gram1+solver-finally1+post-solve1），未含GC/trim。若嵌入多点扫描会重复支付。只有某phase确有大批无用对象且逼近budget时才集中回收；修ownership、降低分配优先于增加屏障。

非Linux `get_proc_rss_gib` 用的是全机 used memory，不是进程RSS（`memory.jl:58-70`）；Windows数值绝不能用于某action省了多少GiB的证据。

## 8. 实施优先级与验收口径

| 顺序 | 候选 | 数学重算次数 | 内存变化 | 时间判断 |
|---|---|---|---|---|
| 1 | O5 only-missing RME prefill | 减少重复key计算 | 去掉旧/新重复cache及临时算子 | 最强源码级Pareto候选 |
| 1 | DQCP canonical block/实体transpose按对象去重 | 不增加，构造常减少 | 降Σ d_b|b|到Σ|b|；transpose按unique计 | 先保持热内核，最稳妥 |
| 1 | 修task-owned组装与session清理 | 不增加 | bounded worker scratch；不靠threadid | 正确性前提；可参考O5 worker-index模式 |
| 2 | owner/tile Gram | 不增加，前提是不重复gather/contraction | 16k_qp→16bp | 父任务原型需验证warm/cold总时间 |
| 2 | 生命周期DAG释放operator/state；source-target两扇区 | 计算不增，可能I/O增加 | 减少无用常驻图 | 有任务复用计划才承诺无时间回退 |
| 2 | ObservableSum共享私有layout arena | 不增加；可少gather | 多flavour重复layout缩成一份 | 接口改动中等，需相位与并发验收 |
| 2 | streamed H_sub，取消整W_QX | H次数不变 | 8nd_Q→8nb | batch太小可能GEMM退化，需测 |
| 3 | transpose wrapper覆盖dense Contraction | 构造减少 | 删除全部实体transpose | forced tile stride必须验收 |
| 3 | O5 final CSC ownership move/分段row action | 不增加数学，减少copy | 去掉提交阶段24Z副本 | 数据布局架构变更，非首批 |
| 不采用为默认 | two-pass丢Krylov/每步重建C/频繁清cache | 明确增加 | 降驻留但反复重算 | 正确性或总时长不满足目标 |
| 不采用为默认 | NUMA全矩阵复制/多个完整operator预取 | 可能减少延迟 | 增峰值 | 与本目标冲突 |

验收应同时固定物理输出与任务规模：同一能窗及保护态、同一OPE/KK观测集合、相同容差/归一化；检查谱、全空间H/C residual、态Gram、目标子空间及扩窗稳定性。记录唯一live payload估计、峰值RSS、total allocated bytes、matvec/算符构造/cache-miss次数、每phase与端到端wall time。冷缓存和热复用都测，先单任务再有界并发，不以一次tiny matvec代替整条CFT/OPE/KK完成时间。

在这些记录出现前，本报告的“Pareto候选”表示源码上不需要额外数学重算且减少冗余存储；不代表已经验证任何硬件上总时长一定下降。
