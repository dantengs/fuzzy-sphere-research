# 最小构件与按需生命周期

## 本次已实现，尚待 Julia 验证

`prepare_exact_l_context` 只建立并保留 sector，使用 `build_sector` 默认的 `Tower(N)`；不再调用估计内存模型和 admission 预拒绝。H 求解阶段不建立 full verification H、Casimir companion sectors、C2 plans、C2 scratch 或 compact C2 的两个升降维工作向量。

`solve_legacy_branch` 每次 H 求解结束后才进入 `_label_legacy_attempt`。该阶段通过 `with_so5_casimir_workspace` 创建一个完整 C2 执行器，重复用于全部向量的标记及最终 `action_verify_full`。full H 执行器也只在该阶段建立，compact H 和独立 full H 检查顺序复用其工作区。阶段结束只返回数值结果，context 和长期 task-local fallback 不保有 C2 执行器。扩窗仍按原 `labelled` 后的能量和原边界簇阈值进行，非最终轮次不会额外做全物理验证。

这里“释放”指消除强引用、允许 GC 回收；没有承诺 RSS 立刻下降或已实测节省多少。Tower 中原有原子因子缓存仍按原规则存在，本次没有增加缓存，也没有伪称它们被清空。若发生扩窗或切换 tuple，C2 plan 和执行器将重建，换取它们不与下一次 H Krylov 基同时驻留。`affine_family(materialize_terms=false)` 已经避免了未使用的 Hden/Hpair 执行器，本次无需再改 action.jl。

## 什么值得保留，什么值得重建

令 D 为实际向量维数，m 为 Krylov 子空间容量，b 为块宽，r 为最终保留态数；以下字节公式适用于 Float64，都是源码级数量关系，不是新增运行预算。

| 数据 | 最小来源与建议 | 重建代价 |
|---|---|---|
| H 的物理分块 | sector 的 channels/groups、BlockTask 的 R13/R24 因子和系数、紧化等距映射 | 保留这些共享构件；不生成完整 D×D H。重算角动量耦合与约化矩阵元可能很贵，不能把所有因子都当廉价临时量 |
| H 输入/输出/scratch | action.jl 的 BlockAction 构造可由上述因子恢复 | 主要为分配/清零及调度分箱。输入输出约 `16·sum(group矩阵元素数)` 字节，加每组不同scratch形状的 `8·sum(size)`；不是物理数据，阶段外无需保留 |
| reverse transpose | R13/R24 的转置副本 | O(因子元素数) 搬运；现有实现为 BLAS 路径保留具体矩阵，是否改转置视图应单测，不在此次生命周期修改中撤回已有优化 |
| compact 升降维工作区 | OrbitIsometry + full action | full input/output 两个 Float64 向量约16D字节，再加orbit缓冲；验证阶段可重建，无需同时保存多个相同 H 执行器 |
| C2 | 4×4 gamma/荷表、原sector及Tower；`so5_casimir`生成shift companion布局与flavour因子 | tiny Gram对角化廉价，伴随sector布局和因子生成不保证廉价；执行scratch可重建。本次延迟整个C2到验证阶段，并在阶段内跨向量复用 |
| C2 顶层scratch | 最大中间维数 K、源D | `ComplexF64 temp_k/term_n`为16(K+D)字节，另有每个forward/backward执行器的实布局scratch及可观测量向量。此处不再重复枚举共享因子来估算总RSS |
| 求解结果 | E、最终 V 和物理检验记录 | V 自身至少8Dr字节；后续OPE/矩阵元需要向量，不能只留本征值替代 |

## 两遍 Lanczos / checkpoint：当前不宜直接替换

经典不重正交的三项 Lanczos 可在第一遍只保存起点、α/β，再第二遍重建基并累计所需向量。若输出 r 个向量，工作存储由约8Dm降为约8Dr加少量长度D的向量及小投影数据，代价约额外 m 次 H 作用和 O(Dmr) 的累计运算。严格简并、多向量起点、有限精度下丢正交不能忽略；一手数值模板明确指出收敛方向会污染后续向量，并讨论重正交与多重本征空间。[Netlib：重正交](https://www.netlib.org/utk/people/JackDongarra/etemplates/node108.html)、[多重本征值](https://netlib.org/utk/people/JackDongarra/etemplates/node106.html)。

**本项目当前的 block_ritz 并非可以只存 α/β 的三项递推。** 它存 Q 和 AQ，合计约16Dm字节；每次投影、残差扩展、两遍重正交及厚重启都依赖整个保留空间。KrylovKit BlockLanczos 也保存正交基、块QR/秩判定和厚重启变换；单独保存块三对角矩阵不足以保证重建同一有限精度路径。PRIMME 原论文同样说明一般块方法需要维护 V、W=AV，并以重启控制空间。[PRIMME 原论文](https://www.cs.wm.edu/~andreas/publications/primme.pdf)、[KrylovKit 固定版本源码](https://raw.githubusercontent.com/Jutho/KrylovKit.jl/v0.10.4/src/eigsolve/blocklanczos.jl)。因此不能直接删 Q/AQ 再称“两遍算法等价”。

可单独考虑的后续选项，均未实现：

1. **去掉AQ但保留Q**：理论省8Dm字节，但当前每次 Ritz 要重新算H·Q；原先只作用新增b列，可能变为每轮作用k列。算符昂贵时可能明显变慢，先用现有分时决定是否值得。
2. **只在重启边界做检查点**：保存保留块V、AV、随机数状态及算法参数，约16Db字节加小矩阵；读回可重新启动同一物理问题。若省AV则约8Db字节，但恢复要额外b次H作用。必须记录正交/残差状态，不能保证跨BLAS线程数逐位一致。
3. **完整基落盘**：保存Q/AQ约16Dm字节，至少一次写与一次读的数据量；带宽B时理想I/O下界约32Dm/B秒，未含同步/元数据。只保存Q可用m次H作用换8Dm磁盘空间。这是I/O与重算权衡，不是免费消除内存。

当前优先级是先执行本次按需生命周期改动，验证相同物理结果和实际资源占用；不把求解器换成新的重放算法，不扩大checkpoint框架。除非成熟求解器出现可复现、适配层无法解决的特殊内存瓶颈，不从头编写求解器；以上重建代价仅用于判断现成库和现有算符的取舍，不构成自研实施计划。
