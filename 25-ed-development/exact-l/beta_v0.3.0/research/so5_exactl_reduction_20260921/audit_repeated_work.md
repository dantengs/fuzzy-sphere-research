# 当前优化代码：重复计算与并行调用链审计

## 主线程补充：2696 阶段采样对齐

已将 `cluster_irreps_N8/slurm-2696.log` 的 epoch 起止与 `results/samples.csv` 按秒采样插值对齐，结果保存 `cluster_irreps_N8/results/phase_cpu.json`。这是运行中快照，不是最终总资源记录。

| +++组阶段 | 墙钟秒 | 采样CPU秒 | 平均核数 | 32核利用率 |
|---|---:|---:|---:|---:|
| C2装配 | 322.097 | 8054.431 | 25.006 | 78.14% |
| C2本征分解 | 54.722 | 94.037 | 1.718 | 5.37% |

因此低利用率主段已定位到稠密本征分解，C2装配主成本则不是仅由低核数造成。BLAS设为4线程是事实，但更多线程能提高多少仍需同任务测量；不能将4→32直接当8倍加速。1秒插值使短阶段CPU估计不精确，上表的长阶段更适合比较。

2026-09-21。范围为 `basis.jl`、`run_irreps_n8.jl`、`action.jl` 及其 SO5DQCP/FuzzySphereCore 调用链。只读源码与已回收2695结果，没有改动运行中的2696或任何生产源码，没有运行新算例。此报告专注重复工作；进程内存寿命与峰值的详细审查由另一智能体负责。

以下 `run:` / `basis:` / `action:` 分别表示本目录三个相应 `.jl` 文件；其余路径相对项目根。行号对应审查时工作树。

补充阶段测量：`cluster_irreps_N8/results/phase_cpu.json` 的2696 Xppp快照已将日志epoch与1秒样本对齐。C2装配322.097 s、8054.431 core·s，平均25.006核/78.144%；eig54.722 s、94.037 core·s，平均1.718核/5.370%。这替代了此前仅凭30秒窗的归因猜测；eig线程配置改变后的收益仍未测量。本文行号和重复工作清单保留为修复前审计证据，后续修复另由源码diff记录。

## 1. 首先区分：大量必须执行的工作与可直接消除的重复

**2695主成本有测量**：8189列C2装配321.730 s；完整eig54.371 s；991列原空间C2核验证38.891 s；Hd/Hp下降15.858+12.683 s。冷构造456.899 s，小空间求8态2.735 s。热Hv86.71 μs并没有抵消冷构造成本。

**2696当前代码调用数可静态确定，但完整耗时未得出**：构建同一个 Exact-L sector一次；构建两个字符等距映射；原空间so5_casimir重建两次；按字符组进行两次compact C2装配/分解；三个irrep分别C2原空间检查、Hd/Hp下降和小空间求谱。

`+++`中的singlet/tensor已经共享一次C2分解，不能错误报告为三个irrep各分解一次。`+++`与`++−`的投影不同，需要不同compact矩阵；可共享的是原空间C2算符及其只读系数，不是直接复用两个不同字符的compact矩阵。

## 2. 逐项账目

| 项目与源码证据 | 实际次数 / 尺寸 | 性质与测量边界 | 建议及验证条件 |
|---|---|---|---|
| 同一原空间C2重复构造：`run:152–154,185–188`；`observables.jl:180–211` | 两个字符组各 `so5_casimir(sector)` 一次，共2次；sector均为N8 q00 L2、124068维 | **已证实可复用**。2695一次setup为5.493 s，只是可比量级，不是2696第二次的耗时上界 | 将原空间C2在group外建一次，逐组包不同U。当前group串行，可顺序共用scratch；如并行则独立workspace。验证两个字符组矩阵、C2残差、秩与谱不变，并单列setup减少量 |
| C2逐列装配：`basis:9–15`，`run:155` | `d_+++ + d_++−`次全原空间C2 action；已知d_+++=8189。每列输入虽为单位向量，完整链仍执行 | **主瓶颈已测**：2695 321.730 s /8189≈39.29 ms。不是重复算同一列，但未利用单位列局部支撑 | 现有路线内可测试支持感知的原空间连接图执行或真实block action；不能直接删列或用抽样冒充全块。比较装配矩阵和后续残差完整一致 |
| 原空间C2残差回查：`run:68–80` | 每irrep r次；全程r₁+r₅+r₁₄次。2695 singlet为991次 | **必要独立验收**。2695 38.891 s /991≈39.24 ms，与装配每列近同。compact本征方程残差不能替代它，因还须检查U外泄漏 | 保留全列原空间门槛。只能以真实block/共享布局加快。若将校验合并进更低层流程，必须仍证明完整原空间 `(C2−c)UW`，不能只算已装配小矩阵 |
| 两个字符组重复建立Hd/Hp执行计划：`run:160–163` | 每组2个BlockAction，总4个原算符执行计划；每组的两个irrep共享这对action | 只读系数来自同一sector，重复的是owners/scratch/layout计划。2695两个component setup合计0.125 s，非主瓶颈 | 可原空间Ad/Ap只建一次，再包不同U；串行group可复用scratch。需确认上一group缓存未被并发引用。先测量，再决定是否值得改 |
| Hd与Hp分别下降：`run:82–87`；`basis:25–35` | 每irrep各r次原空间Hd与Hp，共2r；另有2r次用于字符泄漏的U lift | **两项物理作用均必要**，不能只验证Hd+gHp。相同W的input lift/gather在两分量间重复，但两项收缩不是相同工作 | 可设计同一输入lift/gather后分别计算两个输出、分别记录残差；这是同路线内执行融合。必须保留独立Hd/Hp矩阵与各自泄漏。未测收益 |
| 每个最终8态再回查原空间H：`run:107–115` | 每target 8次Ad+8次Ap；三target共48次原分量作用 | **必要端到端验收**：检查solver坐标组合、耦合与原空间实现。已有每基列封闭不能替代直接最终态检查。2695没有此完整新阶段，不能套旧阶段时间 | 保留。固定g可用现有fused原H action执行8次，避免重复输入布局，但须保留前面的分量验收；验证残差等价且不弱化阈值 |
| 两次保存同一W/Hd/Hp：`run:96,130`；`basis:111–114` | 每target写两次完整reduced.jls，共6次；求谱之间数值矩阵未改变，只report变化 | **已证实数据重写**。第一次提供失败恢复，不应简单移除。singlet一次数值payload约80,635,688字节（8189×991 W及两991²矩阵），第二次重复这些字节；实际I/O时间未分项 | 把不可变数值artifact写一次，report单独原子更新；保留“求解失败仍有已验证缓存”的语义。反序列化核对哈希/矩阵/状态及恢复流程。不能把重复字节直接当wall节省 |
| 同一W的两次opnorm、两次正交检查：`basis:66,92,102` | 旧2695入口2次8189×991 SVD及2次W'W；当前2696 `run:59,89–91`已使用一次δ及sqrt(1+δ)界 | **2696已避开**。2695未命名build余额约0.808 s，包含这些和其它检查；不能解释几十秒低CPU窗 | 未来旧入口也可统一缓存δ，非当前2696修改。保持严格泄漏上界；报告中不把它排为主优化 |
| 小空间每Hv两次矩阵乘：`action:32–38` | g非零时每次Hd*x+gHp*x；每target固定g=-0.8904。非alias调用无需复制x | **可选择融合**，不是回到原空间；保留Hd/Hp有跨耦合复用价值。2695 439 solver matvecs、86.71μs热Hv，冷成本远大于热循环 | 固定g时可一次组装H小矩阵，后续一次乘；和双分量形式比较线性组合及残差，测整个solver收益。不能按2次→1次假定wall正好减半 |
| warm测量：`run:120–123` | 每target一次warmup+200次timed+一次allocation测量，共202次小Hv | 为用户要求的热作用测量而显式增加；2695按其86.71μs仅200次约0.0173 s，不能当主重复成本 | 保留或把时间单列排除物理计时；无需为几百个小Hv更改主流程 |

其中第二项的d_++−、r₅、r₁₄应采用2696实际输出，不能拿未经验证的猜测当运行调用数。公式给出完成路径的精确静态计数；失败路径会提前终止。

## 3. 并行链：哪些层已并行，哪些层仍串行

1. **列外循环串行**：`basis:11–14`。不能直接加 `@threads` 共享A，因为下列各层均有可变scratch。
2. **每列lift/restrict最多16 workers**：`models/SO5DQCP/src/symmetry.jl:389,397`默认 `workers=min(16,Threads.nthreads())`，`foreach_chunk`在104–115行还受orbit数量和grain=128限制。此次Julia32核不代表该段也能32核。改32是否更快未测。
3. **根项串行**：`observables.jl:167–174` 按 `(forward,backward)` 次序逐项相加；每项共享Casimir中间向量。
4. **flavour组合串行**：`observables.jl:103–118`，ObservableSum每项依次调用原实张量。
5. **底层张量收缩已并行**：`tensors.jl:43–67`。source/target维数至少32768时gather/scatter也开线程；contract使用owner tiles及成本分箱。这里不是“漏传parallel=true”。
6. **频繁同步边界存在**：每个flavour action依次gather/contract/scatter，多个根的forward/backward又串行。是否主要受调度、短任务或内存带宽影响，尚无profile，不填比例。
7. **Casimir setup的4-worker上限不是热作用上限**：`observables.jl:205`只限制生成terms，2695该phase5.493s；不能解释321.73s为“只开4核”。
8. **eig线程池不同**：`run:5,157`为BLAS4的LAPACK；Julia32的task pool不参与稠密eig并行。Julia1.11.7 `LinearAlgebra/src/symmetriceigen.jl:8–9`调用全本征向量的 `syevr!('V','A',...)`。单独切换BLAS线程可测，但不承诺线程增多必加速。

若试验列外少量并行，必须 `action_workspace`隔离每个task的scratch，并联合控制内层Julia与BLAS线程数。当前32核内部25核平均占用说明已有明显并行；仅凭平均利用率不能证明所有调度良好，也不能把32/25当整个流程可实现加速。

## 4. 排除一个误归因：当前C2没有进入generic real-op/complex-input双实乘分支

`packages/FuzzySphereCore/src/operators.jl:56–67`确实会对real operator和complex X无条件各乘实部、虚部，即便虚部为零。

但本次实际调用链为：

- IsometryAction包装SO5Casimir，二者 `eltype`均为ComplexF64（`observables.jl:157`，`projection.jl:14–16`）。输入real单位列经过promote后使用已有complex source_work。
- `projection.jl:29–32` 的operator是Complex，故直接 `mul!(target,SO5Casimir,source)`，不走real operator的 `apply`分支。
- SO5Casimir调用ObservableSum的专用 `mul!`，后者拆出real xr/xi，调用DensityTensor的Float64专用 `mul!`。
- ObservableSum只有 `has_imag=any(!iszero,xi)` 时才执行第二次虚部乘法；generic FuzzySphereCore `apply!`不在这条热链。

因此不能把generic分支的无条件双实乘说成2695/2696 C2的已证实浪费。ObservableSum对纯虚输入仍先做全零实部action是**条件性机会**，必须先检查实际term相位/输入，尚无测量。

## 5. 已有复用与不应删除的检查

- `run:185`只建立一次Exact-L sector，两个group共用，未重复构建塔和H系数。
- `run:155–168`给同一+++组两个target共享C2 factor、Ad、Ap。
- 原始H两分量action都复用既有系数与工作缓冲，并非每次重建算符。
- ReducedAction只持两小矩阵；热Hv不做W lift、不重新算C2、不重建CG。
- 全irrep C2原空间残差、Hd/Hp各自封闭、最终8态原空间H回查属于不同验证层次，虽增加action次数，不宜以“已在小矩阵检查”删除。
- 第一次序列化是故障恢复点；应去掉重复payload写入，而非删掉恢复能力。

## 6. 建议优先级与验收条件

**先用2696 epoch确定主耗时**，不改正在运行的job。优先验证C2单位列的支撑感知/真实block执行、eig阶段BLAS设置，这两处才对应2695的主要时间。每个改动须比较完整C2/Hd/Hp或其基变换等价、各irrep秩、分量泄漏、最终谱及原空间残差，并同时记录wall、child CPU与峰值RSS。

原空间Casimir建一次、计划共享、缓存artifact只写一次是明确的去重建议，但现有量级只支持“可避免若干setup/I/O”，不能宣称解决几百秒瓶颈。双opnorm问题当前2696已避开且2695上限不足一秒；不可将它作为主成果。

本审计没有修改源码、提交job或承诺未测量的加速。`parallel_audit.md`保留更完整的2695阶段背景；本文件是按用户最新要求整理的重复工作清单。
