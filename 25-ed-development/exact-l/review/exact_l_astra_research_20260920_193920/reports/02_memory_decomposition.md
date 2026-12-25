# 按需存储、数学拆分与分层并行调研

研究日期：2026-09-20。证据范围为同目录 `source/` 冻结副本；仅阅读与文献调研，没有修改生产代码、运行数值、安装软件或操作集群。下列收益均是待测假设，不是性能承诺。本文路径行号相对于冻结 `source/`。

## 核心结论

优先顺序应为：校准按对象身份去重的分阶段内存模型；解除不必要的常驻 action/workspace；在严格不变子空间之间安排独立任务；最后研究单个大空间的分布式算子作用。不要把 tensor/channel/occupation 的计算分块当成独立谱块。

父任务提供的最新状态为 raw 179 / branch 140 在 `build_sector` 前被内存门拒绝、39 个先前分支通过。本调研不重新认定这些状态；构造前约 2.5 GB RSS 不能说明被拒分支的构造、Krylov、标记或验证峰值，更不能据此关闭内存门。

## 1. 哪些块可以独立求谱

对 Hermitian H，若一组正交投影满足 ΣPα=I 且 [H,Pα]=0，则 H=⊕αPαHPα，块谱并集就是总谱。这里“正交、完备、H 不泄漏”三项缺一不可。

* **可独立**：固定粒子数及已验证守恒电荷、固定总角动量 L、在该电荷空间内确实闭合且与 H 对易的离散对称不可约块。现有入口以 `two_L,q1,q2` 构建 context，再用 `compact_isometry(... C,X1,X2,X)` 选分支（`experiments/n8_legacy_regression.jl:764–812`）。必须保留稳定子群条件；会把 q 映至另一 q 的变换不能直接在单 q 空间按 ±1 分块。
* **有条件可独立**：SO(5) Casimir 本征子空间。仅在实际参数下 [H,C2]=0 且投影完整时成立；一个 Casimir 值也不自动给出唯一 irrep 或全部重数。应检验完整作用的泄漏、维数/重数及独立谱，而非只检验投影矩阵内部残差。
* **不能独立求谱**：cluster13/24 的中间耦合角动量、occupation group、canonical transition key、Pandya channel、单个 generator。`blocks.jl:329–340` 明确存在 occupation transfer；`action.jl:87–93` 将正反 transfer 加到同一 H。删除非对角耦合会改变物理模型。

这些计算块可用于 Hx 的并行：每个输出 group/tile 累加所有输入耦合，由唯一 writer 写出；不能分别求本征值后拼接。Casimir 的 generator 会经过不同电荷 companion 空间再返回，必须保留完整 forward/backward 和求和。不同 θ 可作为独立物理参数任务，但 warm start 只是求解提示，不是等谱；近简并分支仍需完整性检查。

## 2. 数据生命周期与操作边界

令 D 为 full exact-L 维数、d 为 compact 维数、m 为 Krylov 容量、k 为保留态数，b 为标量字节数。

| 数据 | 现有生命周期与证据 | 可释放/复用/分块/重算方案 | 收益条件与代价 |
|---|---|---|---|
| tower、通道/布局、canonical 因子 | sector 常驻；`blocks.jl:344–374` 合并 key 后只构造一个 canonical table，tasks 按引用持有矩阵 | 同一 context 的只读因子共享；按实际使用 key 保留；跨进程默认不共享 | 避免每个 task 复制；已有优化，不能再次计作新增收益。跨 context 是否同一物理基底须验证 |
| transition table、chunk specs、Pandya 临时量 | 构造阶段；`strip_transients=true` 丢弃 lazy transition tables，已清空临时字典 | 构造屏障后取消引用；极大冷因子按需生成/有界缓存 | 重算增加构造与 Hx 时间；`empty!` 不保证 allocator 立即归还 RSS |
| BlockAction 的 X/Y | 每个 action 两组 layout 矩阵；`action.jl:77–94` | 只为同时执行的 action 分配；同一序列复用 workspace | 每套约 2bD，另有布局/对象开销；并发不得共用可写缓冲 |
| contraction scratch | 已按输出 owner 和矩阵尺寸去重；row tiles 共用不重叠行，`action.jl:80–87,109–121` | 可研究 per-worker/分批 owner scratch arena | 当前所有 owner 各保留 scratch；改成批次可省容量，但增加调度、初始化或重打包，需防 alias race |
| 反向转置矩阵 | 单 action 内按矩阵身份复用，`action.jl:10–17`；不同新 action 各有本地 cache | 只读 plan 层共享 concrete transpose，或验证 BLAS transpose 路径 | 共享省真实副本；view 可能改变 BLAS/布局性能，不应默认更快 |
| CompactAction | 每套额外 full input/output 和各 orbit 缓冲；`action.jl:184–189` | U 只读共享，lift/restrict workspace 按执行会话分配 | compact 求谱并不等于完全没有 D 维内存；融合消除 full 向量是更大改造 |
| affine family | `action.jl:245–252` 先建 d/p 两套 action；`at` 又建融合 action | 把只读描述和执行缓冲分离，terms 按需实例化 | 仅用 at 的 legacy 路径有潜力；`reduced.jl:31` 使用 family.terms，不能直接删字段 |
| C2 的 factors/plans | DensityTensorPlan 只读；`observables.jl:100–178` workspace 才分配 X/Y/scratch | 冷 generator executor 懒建并回收；按形状复用 arena | 现有 `SO5Casimir.action_workspace` 一次实例化全部 forward/backward；并非只保留一个 generator 的全部内存 |
| C2 中间向量 | `observables.jl:742–796` 顺序 terms，共用 max companion temp_k 和 term_n | 现有复用应保留；最终态逐列验证 | 只减少顶层临时向量；注释中的“10 倍”“256 核”不是全流程实测 |
| Krylov Q/AQ | `solvers.jl:171–177` 两个 d×m 密集矩阵及 V/AV/R；其他 solver `847–849` 也保留 Q/AQ | 预算内厚重启；AQ 按块重算；输出态分批标记/验证 | Q+AQ=2bdm。重算 AQ 可省 bdm，但增加 H 调用；减 m 可能增加重启或漏近简并方向 |
| raw/labelled/lifted 态 | cache 保留 raw，labelled 复制，验证还 lift；内存模型已显式计这些面 | 停止扩窗后释放无后续用途的 raw；最终态逐列 lift | 避免多份 dk/Dk 共存；扩窗 warm start 和近简并整体旋转仍需必要块 |

另一个模型的 O5 `ExactLContext` 已在 `exact_l.jl:1142–1153` 清 nodes/projected/RME/components/arena，并保留小 occupation/HW 基础表。这个生命周期原则可借鉴，但不能把 O5 的 cleanup 名称或基底结构直接套到 DQCP。

## 3. admission 的重复 canonical 风险

`models/SO5DQCP/src/admission.jl:68–104` 的 canonical_bytes 不仅估计矩阵，还含 identity 矩阵和候选 task 元数据。`_exact_l_hamiltonian_action_bytes` 在 282 行把 canonical_bytes 再加进 action_bytes；458–461 行 retained_sector 已有一次 canonical，context 再加 action；solver 又在 family_action_bytes 中乘四个 action。与此同时真实 `Contraction.left/right` 引用 sector 矩阵，`action_workspace` 也保留这些引用（`action.jl:254–258`）。因此存在共享对象反复计入保守上界的明确结构性风险，不能把这个上界解释为实际必须驻留的独立矩阵总量。

scratch 估计也按候选 contraction 计数，真实实现按 owner/shape 去重；零系数、选择定则和共享转置还会影响差额。反过来，Julia 对象、任务缓存、allocator 高水位与 BLAS workspace 仍可能未被精确覆盖。**目前只能认定需校准，不能给出可减多少 GB，更不能证明 branch 140 安全。**

建议未来建立：Mphase=M只读唯一对象+M同时存活workspace+M态矩阵+M运行时余量；总峰值取 maxphase，并计阶段交叠。按对象身份遍历整个持有者图一次，不要把多个独立 summarysize 相加；分别报告逻辑 payload、已分配堆、进程 RSS/cgroup 峰值。实际入口 789–790 行常驻 full_h/full_c2，810–829 行 family 两 action、cached_lowest! 内临时 at、随后 labelled 的 at。四套 compact action 是否同时存活要看引用/任务缓存/GC，不能根据调用次序想当然相减。先保留现有保守门，再用安全规模校准误差与余量。

## 4. jobs×cores 与单问题 16–256 核

对独立对称块，先优化单位节点吞吐量。J 个进程通常复制 J 份 context，只共享同一进程内的引用并不能省跨作业内存。约束为 ΣMjob,peak 加系统余量不超过节点可用内存，核心绑定不超物理核，并兼顾内存带宽竞争。一个大 context 内多个分支可共享只读 sector，但每个并发分支仍需独立 H/C2 工作区、Q/AQ 和输出态；若单 context 已接近门限，分支串行往往更可行。

16→32→64→128→256 核只在实际节点有相应物理核且数据可放入时才有意义。Hx 包含 gather/scatter 流式访问、大小不一的双矩阵乘与线程屏障；正交化读写 d×m 数据，Ritz 有小矩阵阶段。Roofline 原理说明速度受带宽和算术强度共同限制，核数增加不会无限加速。这里“带宽可能饱和、细 tiles 可能调度占优”是由结构作出的推论，尚无本分支硬件计数器证据。[原始 Roofline 技术报告](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2008/EECS-2008-134.pdf)

现有多 owner 并行宜先以 BLAS=1 建基线，再比较少 Julia 线程/较多 BLAS 线程；不默认把两者线程数相乘就能获得等量计算资源。Julia 官方说明 OpenBLAS=1 使用调用线程，多线程 OpenBLAS 有共享线程池，并要求实测避免过度订阅。[Julia 性能文档](https://docs.julialang.org/en/v1/manual/performance-tips/#Multithreading-and-linear-algebra)

跨 NUMA 时同时考察线程绑定与初始化页面位置；集中初始化大 Q、X/Y 可能把页面放在单 NUMA 域。比较并行 first touch 与交错策略，既看远程访问也看总带宽，不把 interleave 当万能优化。内核文档指出内存策略决定分配节点，且受 cpuset 约束。[Linux NUMA memory policy](https://docs.kernel.org/admin-guide/mm/numa_memory_policy.html)

跨节点不能沿用共享指针：分布式 Hx 要分发相应输入 group、归并输出，分布式正交化需全局内积归约；Krylov 基底也需分布存储，否则每节点复制 Q/AQ 不解决单问题容量。应先构建耦合图并估计跨分区通信量。SLEPc 官方文档说明 MPI 分布式模型与正交化约 O(n·ncv²) 的成本；这支持“分布式 eigensolver 是独立工程路线”，并不证明替换后必更快。[SLEPc 概述](https://slepc.upv.es/release/)，[EPS 手册](https://slepc.upv.es/release/documentation/manual/eps.html)

## 5. 最小 benchmark 矩阵（仅计划，未执行）

| 阶段 | 最小对照 | 必须记录 |
|---|---|---|
| 内存生命周期 | 安全小规模与可获准的中规模；同一 L 的两个字符分支；冷构造→context→family→solve→label→verify→释放 | 唯一对象字节、每阶段 RSS/cgroup 峰值、GC 后 RSS、action 个数、d/D/m/k |
| 工作区方案 | 原版 vs 仅按需 family vs per-worker scratch；先单线程再 16 核 | full Hx/C2x 差异、分配字节、峰值、冷/热时间；每次只变一项 |
| 单作业扩展 | 固定输入和预算，16/32/64/128/256 物理核；超过节点能力的点跳过 | Hx、C2x、正交化、Ritz、总时长及 bandwidth/NUMA，记录 BLAS 配置 |
| 同资源吞吐 | 合法节点上 1×64、2×32、4×16；内存允许才运行 | 总完成数/小时、总峰值、单作业退化、绑定；context 复制代价 |
| Krylov 取舍 | 两个安全 m；缓存 AQ vs 分块重算 AQ 的后续原型 | H 调用总数、重启数、正交误差、全残差、目标态和近简并重数、总时间 |

先用 action 微测筛掉明显劣化，再保留一个中规模端到端验证；冷运行与热运行分开，固定种子与输出窗口，报告重复波动。验收包含完整 H/C2 残差、正交性、对称泄漏、独立参考谱及目标重数；小规模一致仅证明该范围。任何新的集群执行仍须父任务另行取得明确授权。
