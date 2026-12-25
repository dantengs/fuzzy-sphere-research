# 2695：Exact-L → SO(5) 约化的并行与重复工作审查

2026-09-21。只读审查现有代码、2695 已回收资源记录及阶段报告；没有修改生产源码，没有运行新算例。以下把已有实测、源码事实与待验证推测分开。源码指针以当前 beta_v0.3.0 工作树为准；后续部署须保留源码哈希与 epoch 阶段标记以便精确对齐。

补充2696实测：主流程已按epoch日志和1秒CPU样本对齐，`cluster_irreps_N8/results/phase_cpu.json` 当前快照确认 Xppp C2装配322.097 s / 8054.431 core·s，平均25.006核（78.144%）；eig 54.722 s / 94.037 core·s，平均1.718核（5.370%）。因此“装配已较高并行、eig低核利用率”现在有阶段实测支持；1秒采样插值不是精确函数CPU计数，也尚未证明增加eig BLAS线程会加速。

## 结论

2695 慢的首要原因是为了得到小空间而预付了 **8189 次完整 C2 作用及一次完整 8189 阶特征分解**，不是小空间 Hv 慢，也不是整个 Casimir 路径没有开线程。C2 逐列装配占进程 wall 的 65.9%；其内部已使用 Julia 并行，长期 CPU 窗约 25/32 核。外层列、Casimir 各根项与每项内部 flavour 和均串行，只有最内层张量收缩、部分布局循环并行。

第二个明确阶段瓶颈是 54.37 s 的稠密特征分解：Julia 32 线程不会使它自动使用 32 核，它走 LAPACK，2695 的 BLAS 配置为 4。仍不能把 360–390 s 的低 CPU 窗精确归到某函数，原记录缺 epoch 阶段标记。

已找到可直接消除的重复工作：对同一 W 两次 `opnorm(W)` 实际各作一次 SVD。然而它们不在主瓶颈量级：所有已命名建基阶段与总建基之间的余额只有约 **0.808 s**，其中还包含其它检查。不能把移除这两次 SVD 宣称为几十秒优化。

## 1. 已有测量

来源：`cluster_N8/results/reduced/resources.json`、同目录 `report.toml`；CPU 窗为主智能体从已有样本得到的窗口统计。

| 量 | 2695 实测 |
|---|---:|
| 进程 wall | 488.0797 s |
| child CPU | 9902.8316 core·s |
| 平均忙核 | 20.2894 / 32，效率 63.40% |
| Casimir 逐列装配 | 321.7302 s，8189 列 |
| Casimir 稠密特征分解 | 54.3708 s |
| 核的独立 C2 作用检查 | 38.8906 s，991 列 |
| Hd / Hp 约化及泄漏检查 | 15.8577 / 12.6826 s |
| 完整约化构造 | 456.8989 s |
| 小空间低能求解 | 2.7353 s，439 matvecs |
| 热小空间 Hv | 86.71 μs |
| Linux child ru_maxrss | 4,574,424 KiB = 4.684210176 GB |
| sampled aggregate RSS 峰值 | 4.642267136 GB |

C2 装配平均每列约 39.29 ms；991 列独立核检查约 39.24 ms。两者接近说明其成本基本就是同一种完整 action 重复次数，不能把核验证计为免费。它有独立物理作用，不能为了速度删掉全空间残差门槛。

CPU 窗：60–330 s 约 25 核，360–390 s 约 1.55 核，390–420 s 约 6.74 核。这些是窗口占用证据，不是各函数的 profile。若仅将某段 25 核的工作理想线性提升至 32 核，该段最多约省 22%；不能由此推断整个流程几倍加速。

## 2. 实际调用链与并行边界

```text
basis.jl:dense_columns                         8189 列串行
  IsometryAction.mul!                         每列 lift / C2 / restrict
    OrbitIsometry lift/restrict                默认最多16 Julia workers，另有grain门槛
    SO5Casimir.mul!                           根/Cartan各项串行求和
      forward ObservableSum.mul!              flavour项串行
        DensityTensor.mul!                    gather/contract/scatter内部并行
      backward ObservableSum.mul!             同上
```

源码证据：

- `basis.jl:9–16`：`for j=1:n` 每次完整 `mul!`，没有外层列并行，也没有真正多右端张量收缩。
- `packages/FuzzySphereCore/src/projection.jl:20–35`：每列先 `U*x`，随后 C2，最后 `U'*y`。复数 C2 的 source/target 工作向量在构造时创建并复用，通常不会每列重新分配原空间向量。
- `models/SO5DQCP/src/symmetry.jl:104–115,389–406`：等距映射最多 16 workers，且 `grain=128` 使小 orbit 数时进一步降低任务数。32 Julia 线程并不等于这部分32核。
- `models/SO5DQCP/src/observables.jl:167–174`：C2 的所有 `(forward,backward)` 串行；forward 完成后再 backward，用共享中间向量。
- 同文件 `103–118`：ObservableSum 逐 flavour 项串行，先拆实/虚部，逐项全向量累加。
- `models/SO5DQCP/src/tensors.jl:24–38,43–67`：真正张量乘法使用按成本分配的 owner tiles；原空间维数至少32768时 gather/scatter 也并行。每个 flavour action 有独立的 gather、contract、scatter 同步边界。
- `models/SO5DQCP/src/action.jl:25–64,100–112`：共享系数矩阵与独占输出 tile 已存在；`mul!` scratch 复用，不能说底层在反复重建系数或每次建立算符。
- `observables.jl:203–211` 的最多4 worker是 **Casimir 算符建立** 的上限，对应5.49 s setup，不能误当321.73 s热作用的4核上限。

**已证实**：`parallel=true` 在本链中确实传到 DensityTensor；高忙核窗也与此一致。**未证实**：各个内循环的负载不均、调度开销、带宽限制分别占多少。单凭当前源码无法给出百分比。

## 3. 可确认的重复工作和内存边界

### 3.1 基单位列未利用稀疏支撑

`dense_columns` 的输入每次只有一个 compact 分量非零，且 OrbitIsometry 是局部 orbit 结构；但是 DensityTensor 的 gather、全部 contraction owners/tiles、scatter 都按完整布局执行，代码没有依输入活跃组剪枝。输出支撑当然可能扩大，不能仅保留初始组；若做支撑感知执行，必须沿 forward/backward 的既有连接图传播并验证完整矩阵及残差一致。

这是**源码确认的未利用结构**；是否可大幅降321 s尚未测量。它与当前 Exact-L/C2 路线兼容，不需要新增物理表示算法。

### 3.2 batch=16 不等于底层真正 block action

`basis.jl:25–34` 在批内仍逐列调用 CompactAction；batch只用于 `W'*Z` 和 `W*h` 的矩阵乘法。`packages/FuzzySphereCore/src/operators.jl:56–72` 的一般 `apply!` 也只是列循环。因此简单把 `mul!` 改成 `apply(A,X)` 并不能证明重用了一次布局、提高了底层算术强度。

要获得真实 block 收益，需为现有 DensityTensor/BlockAction提供多右端布局及收缩，复用相同系数和调度；内存随 batch 增加，必须有显式上界。当前没有此收益实测。

### 3.3 不能直接在线程间共享现有 action

IsometryAction、SO5Casimir、ObservableSum、DensityTensor 都有可变工作缓冲。给 `dense_columns` 直接加 `Threads.@threads` 会产生竞争。若试验外层少量列并行，必须每个任务使用独立 `action_workspace`，同时压低内层并行/BLAS线程，记录新增缓存字节。盲目32份 workspace 或同时每列内层32线程可能增峰值及调度拥挤。

### 3.4 两次无必要 W 的 SVD，以及重复正交检查

`basis.jl:90–91` 的两个分量循环各作 `opnorm(W)`。本机与集群均为 Julia1.11.7；本机标准库 `LinearAlgebra/src/generic.jl:679–685,743–745` 明确默认矩阵2范数返回 `svdvals(A)[1]`。

已有检查计算了 `δ=norm(W'W-I)`。可只算一次并缓存 δ，用

`norm(W,2) ≤ sqrt(1+δ)`

作为泄漏修正项的严格上界。这里右侧矩阵误差使用Frobenius范数，上界有效；最终应同时存实测原始泄漏、对称化改变量和修正后上界，不降低门槛。报告末尾再次 `norm(W'W-I)` 也可直接复用 δ。

收益边界：2695命名阶段合计约456.091 s，总build456.899 s，剩约0.808 s含SVD、正交性、非厄米检查等。因此这是低风险整理，不是首要加速来源。

### 3.5 可见数组及分配

- dense compact C2为536,477,768字节。`norm(c-c')` 会产生同尺寸差矩阵临时量；这与严格检查相容，但可用分块/逐元素累加保持相同范数定义减少瞬时内存。
- `eigen!` 的 bang 只表示输入可覆盖，不保证没有本征向量/工作区。Julia1.11.7 `symmetriceigen.jl:8–9` 调用 `LAPACK.syevr!('V','A',...)`，明确计算全部本征向量。
- W约64.92MB，两个991²实矩阵共约15.71MB；这些远小于4.68GB进程峰值，不能拿输出矩阵尺寸当RSS。
- `h[:,cols]=W'*Z` 与 `Z .-= W*view(h,:,cols)` 创建批大小的乘法临时结果，可用预分配 `mul!` 减少分配。但现有batch临时只有约1MB，不能在无分配profile下宣称它是主要内存/耗时来源。
- ObservableSum总是作实部action；若输入恰纯虚，还会另作虚部action，因此实部为零时存在可跳过工作。**条件性机会**：本次根分解的 F 可能为实相位，不能据源码就断言2695实际付了双倍代价。先统计各项实/虚支撑再决定。

## 4. eig阶段及 CPU 窗的解释边界

`run_n8.jl:5` 将BLAS设为4线程；Julia进程32线程由启动参数设置。稠密特征分解走 LAPACK `syevr!`，不使用 Julia 的 owner tile线程池。算法各子阶段还可能串行或内存受限，因此4线程配置也不保证平均4忙核。

**可验证修复建议**：只在独占 dense eig 阶段临时调整BLAS线程数，退出后恢复适合Julia并行的小BLAS配置；比较同一已保存C2矩阵、同一节点、相同残差与完整991维识别结果。不能全程把BLAS设32而保留32路Julia小矩阵并行，这可能过量并行。

没有测量前不宣称16/32 BLAS一定更快。也不因低CPU窗就归罪Python监控：资源文件中monitor CPU仅0.616 s，child CPU为9902.83 s，监控不可能解释主耗时。

## 5. 建议验证顺序（尚未实施）

1. 采用主流程正在添加的epoch阶段标记，将 setup、8189列装配、eig、991列核验证、Hd/Hp下降、正交/对称化和solve与1秒CPU/RSS样本精确对齐。另记录BLAS库与实际线程数。
2. 先修复两次opnorm及正交重复，预分配批乘法临时；分别报告变更量，预期只属有限收益。
3. 对原Casimir装配测一次有意义的分层计时：lift/restrict、各root forward/backward、ObservableSum、DensityTensor gather/contract/scatter；避免在最内层每个小乘法插昂贵计时。
4. 在不变物理路线下比较支撑感知单位列装配、真实block action或受控的外层少量列并行。每项仅改变一个因素，独立缓冲与完整残差先过关，再比较wall/CPU/RSS。
5. eig单独比较BLAS线程配置；多表示任务共享同一compact字符块的C2装配/分解，避免singlet和14重复支付一次全块分解。`+++`与`++−`是不同字符块，不能直接共用同一投影后的C2矩阵。

上述建议都在既有Exact-L→SO(5)分解→小基底Hv路线内。没有建议用较弱验证替代完整子空间残差，也没有用热Hv提升来掩盖冷构造成本。对单次少量低能任务，应继续以同一最终物理任务的总wall/CPU/RSS比较；全C2成本可能本身超过原低能求谱，线程优化不能自动消除这一摊销问题。
