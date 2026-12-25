# alpha_0.1.0 多核并行性能审查与机会台账

日期：2026-09-21。实际对象是 `X:/research/fuzzy sphere计算优化/alpha_0.1.0`，当前分支 `alpha_0.1.0`，提交 `edba5af19c9a75454b04447da5ad92f58fef6b46`。它已包含内存修复与近期装配优化，与冻结的alpha_v0.0.1不同。当前没有同名发布tag；版本按目录和提交识别。精确工作树状态、文件SHA256及未跟踪标记见本轮provenance.json。

本轮只审查、保存源码快照和整理已存在测量，没有修改计算代码，没有提交集群作业，没有新跑性能测试。重点是DQCP exact-L→原始谱→诊断→KK的调用链；O5及第三方底层实现不作全面审核。**静态可并行不等于已证明加速；结果必须在匹配物理请求下实测。**

## 核心判断

当前不是“没有多核”：H action已按owner/tile并行；CompactAction部分lift/restrict已并行；离散生成元channel构造也已有并行。缺口主要在：构造阶段的长串行链、全局构造锁、矩形后处理未传并行参数、多RHS逐列执行、正交化/Ritz串行比例、外层独立任务未统一按资源调度。

最直接的调用遗漏是 `physical_candidates` / `vector_insertion` 没传parallel，落入默认false。最值得深入的装配改造是“先枚举并去重物理块key、冻结共同小组件，再并行构造唯一块”，而不是让每个线程重新计算并缓存同一大矩阵。

## 当前调用与并行边界

```text
run_pipeline / raw_sector
  → raw_basis / highest_weights           串行；小组件cache可写
  → build_sector [BUILD_LOCK]
       four_channels / Pandya             串行
       cluster_transition_tables          串行
       build_block_lazy_sector            串行
  → compact_isometry [BUILD_LOCK]
       generator_action                   串行准备 + channel并行（已实现）
       orbit_isometry                     各orbit仍串行
  → affine_family / at
       BlockAction.mul!                   owner/tile并行（已实现）
       CompactAction                      超阈值orbit并行（已实现）
  → lowest_states
       apply!(H,Qblock)                   RHS逐列，列内H可以并行
       正交化 / 小Ritz                    无显式Julia多线程，受BLAS配置影响
  → labelled                            列/簇串行；C₂每项顺序、项内可并行
  → physical_candidates / vector_insertion
       构造串行；默认parallel=false       现有开关未接通
  → matrix_elements                     8列批次顺序执行
  → KK小矩阵与H重对角化                  通常规模较小
```

## 已保存的性能证据：必须区分版本与测量范围

### 装配前一版本的N8 profile

`results/assembly_profile_n8_cluster/revision.txt` 指向 `fc561ca`，早于当前的相位简化/重耦合缓存改进。256 Julia线程、BLAS=1，phases.toml明确是首次调用、含编译和profiler开销：

|阶段|秒|累计分配字节|GC秒|
|---|---:|---:|---:|
|Hamiltonian sector|14.0564|11,344,020,824|6.7469|
|compact isometry|11.3216|1,027,545,688|0.7702|
|完整C₂构造|6.9139|6,077,611,680|1.7195|
|affine family|约0.0000105|96|0|

这些数值说明应分阶段看构造和分配成本；**不是当前版本稳态耗时，不是256核加速比，也不能把GC占比直接外推为可消除的串行比例。** 未有匹配单核对照，不根据“256线程”推断利用率。

### 当前目录中N6生成元构造对照

记录为8线程，脚本先预热，逐生成元取三次最小时间后累加。只比较同一新相位公式的serial/threaded，不把旧显式磁量子数求和与新公式差异算成多核收益：

|sector|serial秒|threaded秒|比值|
|---|---:|---:|---:|
|scalar|0.006145|0.0039644|1.55|
|descendant|0.0169153|0.0076832|2.20|
|stress|0.0250565|0.0158195|1.58|
|vector|0.0028004|0.0016023|1.75|

这是小N单阶段、最小值统计，非完整任务加速；结果文件未单独记录源码SHA，不能把当前HEAD当其独立证明的运行版本。角动量误差约1e-14、投影误差约1e-15支持该局部变换。N6保存的H/C₂残差为0是未执行分支的初值，见P24，不能当物理验收。

历史N9报告中外层任务并行优于单点内部多核，是前代工作负载的参考；当前版本需重测，不能直接继承加速比。

## 逐项台账

|编号|环节|优先级|
|---|---|---|
|P01|全局构造锁串行化独立构造请求|优先|
|P02|单味基底与最高权空间构造串行|次优先|
|P03|四塔channel枚举与布局串行|次优先|
|P04|簇跃迁表构造仍串行|优先|
|P05|最终Hamiltonian任务和因子装配串行|优先|
|P06|Pandya各角动量通道可独立计算|次优先|
|P07|全局角动量锁可能阻碍新增并行|优先|
|P08|离散生成元已部分并行，勿重复报为未并行|已有并行|
|P09|orbit_isometry的各轨道小矩阵分解串行|优先|
|P10|H action已有owner/tile并行但可能负载不均|已有并行|
|P11|compact lift/restrict存在串行阈值和通用串行路径|次优先|
|P12|矩形DensityTensor仅收缩并行，gather/scatter串行|优先|
|P13|KK与向量插入入口未启用已有并行开关|优先|
|P14|矩形算符与共形生成元的构造串行|优先|
|P15|C₂各荷通道构造串行|优先|
|P16|C₂作用按项串行是共享缓冲的有意设计|次优先|
|P17|多RHS apply!仍逐列作用|优先|
|P18|求解器正交化与Ritz阶段未显式多线程|优先|
|P19|诊断簇与残差列存在独立任务|次优先|
|P20|不同sector或参数点尚未统一资源调度|优先|
|P21|未跟踪sector流水线已有外层并行方案但有等待|待验收|
|P22|矩阵元8列批次与候选算符按顺序计算|次优先|
|P23|写盘可与下一小任务重叠但不是无限异步|观察|
|P24|并行性能记录中存在验证字段歧义|优先|

### P01 全局构造锁串行化独立构造请求

**代码：**models/SO5DQCP/src/SO5DQCP.jl:27（原路径 `SO5DQCP.jl:27`）.

**现状：**build_sector、compact_isometry及多个矩形算符构造入口使用同一个BUILD_LOCK。不同线程同时请求也会排队。内部显式开线程的generator_action不因此自动变串行。

**可做的并行：**先预生成共同只读基底/RME，再按独立sector或算符计划并发；必要时缩小锁范围。

**约束与验证：**Tower里的Dict仍可写。不能仅删除锁或把build_sector包进@spawn；内部worker也不应再争用由父Task持有的同一锁。

### P02 单味基底与最高权空间构造串行

**代码：**models/SO5DQCP/src/tower.jl:62（原路径 `tower.jl:62`）.

**现状：**按粒子数n、磁量子数M构造并SVD，现有循环串行。

**可做的并行：**按n或不同M分配独立工作，稳定排序后合并；先评估此阶段占比。

**约束与验证：**多个任务不能并发get!同一个普通Dict。最高权基底可在简并空间任意旋转，必须共享保存gauge或以物理投影/谱比较。

### P03 四塔channel枚举与布局串行

**代码：**models/SO5DQCP/src/channels.jl:21（原路径 `channels.jl:21`）.

**现状：**组合枚举、offset分配为串行；build_cluster_layouts/build_coupled_groups随后串行。

**可做的并行：**按占据数组合枚举局部channel列表，再稳定归并和前缀和生成offset。

**约束与验证：**禁止并发push!同一数组；改变排列须保存坐标映射。小规模任务可能不抵调度成本。

### P04 簇跃迁表构造仍串行

**代码：**models/SO5DQCP/src/transitions.jl:22（原路径 `transitions.jl:22`）.

**现状：**各输入ClusterState及density/create/annih通道依次构造，循环内反复访问Tower和群论缓存。

**可做的并行：**枚举唯一请求→预填小RME→并行构造不同key→单次确定性归并。是装配阶段重点候选。

**约束与验证：**不能每线程复制整张表；普通Dict写入和配对标量缓存存在竞争，需只读预填或明确锁。临时输出并发数受内存预算限制。

### P05 最终Hamiltonian任务和因子装配串行

**代码：**models/SO5DQCP/src/blocks.jl:99（原路径 `blocks.jl:99`）.

**现状：**groups循环串行，block_cache用get!；Hden/pair/transfer共用部分因子。

**可做的并行：**先收集去重的数学key，并行生成每个唯一块一次；再按owner并行生成task列表。

**约束与验证：**直接在group循环开线程容易同时构造同一矩阵或损坏Dict。必须复用只读因子，避免回到每线程大缓存的内存问题。

### P06 Pandya各角动量通道可独立计算

**代码：**models/SO5DQCP/src/channels.jl:103（原路径 `channels.jl:103`）.

**现状：**lambda/mu与四轨道循环串行，最后重构检验。

**可做的并行：**以lambda为任务，有界批次计算系数并按固定顺序合并。

**约束与验证：**不要一次保留所有lambda的N⁴张量。保留重构残差和归一化检查；只在测得占比值得时实施。

### P07 全局角动量锁可能阻碍新增并行

**代码：**packages/FuzzySphereCore/src/angular_momentum.jl:13（原路径 `angular_momentum.jl:13`）.

**现状：**CG/SIXJ缓存访问及logfact增长使用同一锁；热cache命中也走锁。新ninej缓存属于一次装配Task。

**可做的并行：**预热、冻结只读系数表，或按缓存/分片降低争用；记录lock等待再决定。

**约束与验证：**当前尚无锁等待比例实测。Task-local并不自动让共享Dict线程安全：显式决定每个worker的缓存所有权，不能假定子Task继承了正确缓存。

### P08 离散生成元已部分并行，勿重复报为未并行

**代码：**models/SO5DQCP/src/symmetry.jl:276（原路径 `symmetry.jl:276`）.

**现状：**当前先串行冻结leafblocks，再@threads生成各channel结果；angular_overlap已用精确相位简化。

**可做的并行：**剩余routes/leaf预处理可按唯一key优化；根据channel成本调度而非盲目加线程。

**约束与验证：**现有路径明确做到worker只读小块和独占输出。应保持此设计；小N收益受串行准备限制。

### P09 orbit_isometry的各轨道小矩阵分解串行

**代码：**models/SO5DQCP/src/symmetry.jl:102（原路径 `symmetry.jl:102`）.

**现状：**发现轨道、构造局部投影、eigen、分配compact_offset在一个串行循环中。

**可做的并行：**拆成串行轨道发现→并行独立轨道投影/eigen→按稳定次序前缀和分配compact索引。

**约束与验证：**每轨道临时矩阵尺寸不同，按成本和内存调度。eigen向量规范可能变化，比较UU†及物理谱，不强求逐元素U相同。

### P10 H action已有owner/tile并行但可能负载不均

**代码：**models/SO5DQCP/src/action.jl:11（原路径 `action.jl:11`）.

**现状：**按估计乘法成本贪心分桶；大owner切行tile；gather/scatter在dim≥32768时才并行。

**可做的并行：**记录每桶实际耗时、最大桶/平均桶、tile数、内存带宽，再调阈值或批处理小任务。

**约束与验证：**这些是待测瓶颈，不是已证明负载失衡。更多tile带来views、调度和小BLAS开销；共享scratch只允许互不重叠行写入。

### P11 compact lift/restrict存在串行阈值和通用串行路径

**代码：**models/SO5DQCP/src/action.jl:174（原路径 `action.jl:174`）.

**现状：**CompactAction的大orbit负载会并行；通用OrbitIsometry.mul!仍按orbit串行，IsometryAction调用它。

**可做的并行：**统一可复用的orbit分桶执行接口，使C₂/矩形投影也能按需用并行lift/restrict。

**约束与验证：**需要类型兼容和互斥输出；对小orbit盲目线程化反而变慢。不能把compact所有路径说成已经并行。

### P12 矩形DensityTensor仅收缩并行，gather/scatter串行

**代码：**models/SO5DQCP/src/tensors.jl:23（原路径 `tensors.jl:23`）.

**现状：**parallel=true时按owner @threads，但gather_layout!和scatter_layout!串行；没有H action的成本分桶/大owner行切分。

**可做的并行：**复用H的owner成本模型、行tile和布局分桶；按矩形输入输出各自尺寸决定阈值。

**约束与验证：**矩形source/target不同，不能照搬方阵索引。每任务独占输出行和scratch；内存不应随线程数复制整个输出。

### P13 KK与向量插入入口未启用已有并行开关

**代码：**experiments/raw_helpers.jl:46（原路径 `raw_helpers.jl:46`）.

**现状：**DQCP generator_candidates和vector_tensor调用未传parallel，默认false；因此内层DensityTensor不会开启已有并行。

**可做的并行：**在后处理执行策略中显式传parallel，单任务优先验证内层并行；外层并行时可显式关掉内层。

**约束与验证：**这是调用链确认的遗漏，不是所有模型都相同。仍需同请求对比，因为小块线程化可能不划算；构造本身不会因该开关自动并行。

### P14 矩形算符与共形生成元的构造串行

**代码：**models/SO5DQCP/src/observables.jl:47（原路径 `observables.jl:47`）.

**现状：**味通道/簇组合构造串行；generator_candidates的density与pair候选依次构造且有BUILD_LOCK。

**可做的并行：**去重因子key并预填小RME后，以候选或唯一块为独立构造单元。

**约束与验证：**与P01/P04共享线程安全前提；只开并行作用开关不能解决构造阶段。避免同时保留过多大候选计划。

### P15 C₂各荷通道构造串行

**代码：**models/SO5DQCP/src/observables.jl:175（原路径 `observables.jl:175`）.

**现状：**按dq构造target、Gram分解、forward/backward；当前with_recoupling_cache降低重复计算但未并行该循环。

**可做的并行：**常驻小群论分解；在只读共同基底上有界并发构造独立root计划，或与当前求谱阶段预取重叠。

**约束与验证：**受BUILD_LOCK和Tower缓存写约束。小16维Gram的eigen不值得单独多核，重点是大的root计划。

### P16 C₂作用按项串行是共享缓冲的有意设计

**代码：**models/SO5DQCP/src/observables.jl:158（原路径 `observables.jl:158`）.

**现状：**逐forward/backward项顺序累加，复用intermediate和term_output；各项内部tensor可并行。

**可做的并行：**先改善单项owner并行。若内层负载小，再比较少量root外层并发和局部归约。

**约束与验证：**不能直接@threads此循环：共享中间量和y会竞争；每root私有大向量会放大内存。属于权衡，不应简单判定漏并行。

### P17 多RHS apply!仍逐列作用

**代码：**packages/FuzzySphereCore/src/operators.jl:56（原路径 `operators.jl:56`）.

**现状：**通用路径逐列mul!；求解器作用Q新列和矩阵元8列批次仍调用它。

**可做的并行：**优先专用BlockAction/DensityTensor块作用，把多RHS共享因子收缩为更大BLAS操作；或少量外层列任务。

**约束与验证：**同一个action含可变scratch，不能并发调用同一实例。外层列并行须独立workspace，并关闭或预算内层并行。

### P18 求解器正交化与Ritz阶段未显式多线程

**代码：**packages/FuzzySphereCore/src/solvers.jl:105（原路径 `solvers.jl:105`）.

**现状：**默认:mgs，逐列dot/axpy存在递推依赖；:block已实现但常规入口未显式选择。主流程BLAS=1限制矩阵乘法库的线程。

**可做的并行：**先用现有phase_seconds测H作用/正交化/Ritz占比；比较:block和受控BLAS线程配置，尤其宽窗口。

**约束与验证：**不可并行破坏Gram-Schmidt顺序；不可在多个活动任务中反复改进程级BLAS线程数。保留重正交化、简并完整性和全残差。

### P19 诊断簇与残差列存在独立任务

**代码：**experiments/raw_helpers.jl:4（原路径 `raw_helpers.jl:4`）.

**现状：**HV/CV逐列apply；不同近简并簇和最终逐列范数串行。

**可做的并行：**先预划分完整简并簇，再独立处理互不重叠簇；残差范数可按列归约，使用独立小缓冲。

**约束与验证：**HV/CV使用同一action不能直接列并行；完整簇不能拆散。矩阵写入区间必须互斥，排序在所有任务完成之后。

### P20 不同sector或参数点尚未统一资源调度

**代码：**experiments/n8_pipeline.jl:135（原路径 `n8_pipeline.jl:135`）.

**现状：**主流程按sector准备和求解；公共bounded_map存在但不等于入口已使用。raw分阶段可独立运行。

**可做的并行：**不同L/荷/参数点是自然外层并行单位；共用只读模型时每任务独立workspace，按字节预算准入。

**约束与验证：**同进程构造仍受BUILD_LOCK。不同进程复制缓存和基底；必须控制总内存。求谱窗口依赖E0和stress能标，先算锚点后继续扩窗。

### P21 未跟踪sector流水线已有外层并行方案但有等待

**代码：**experiments/dqcp_sector_pipeline.jl:45（原路径 `dqcp_sector_pipeline.jl:45`）.

**现状：**脚本已按sector组织独立作业，依赖basis、scalar/stress锚点；等待期间仍持有已装配的p/cache等对象。

**可做的并行：**把依赖写成DAG并做资源预算；避免给等待数据的任务长期占满节点，可拆初始锚点与扩窗阶段。

**约束与验证：**本文件未跟踪，不属于bec5385提交的已交付能力；本轮未提交/运行这些作业。并行任务共享输出需配置指纹和完整性校验。

### P22 矩阵元8列批次与候选算符按顺序计算

**代码：**packages/FuzzySphereCore/src/operators.jl:77（原路径 `operators.jl:77`）.

**现状：**有内存友好的8列分块，但批次间串行，乘target.V′由BLAS执行；候选矩阵元也依次计算。

**可做的并行：**比较块宽、BLAS矩阵收缩与task并行；可按候选/源列批有界并发。

**约束与验证：**每任务私有work和action_workspace，输出列互斥；保留复共轭与全部交叉矩阵元。小KK矩阵本身通常不是多核重点。

### P23 写盘可与下一小任务重叠但不是无限异步

**代码：**experiments/raw_pipeline.jl:11（原路径 `raw_pipeline.jl:11`）.

**现状：**当前同步序列化、临时文件改名。

**可做的并行：**用容量1的保存队列，让下一小任务准备与写盘重叠；先测I/O占比再决定。

**约束与验证：**待写对象不能被复用修改；队列保留大V会增加峰值，共享文件系统可能被并行I/O压垮。

### P24 并行性能记录中存在验证字段歧义

**代码：**experiments/check_assembly_parallel.jl:41（原路径 `check_assembly_parallel.jl:41`）.

**现状：**N6输出H/C₂残差和energy_error为0，但代码仅在N8 scalar且提供参考文件时执行相应验证。

**可做的并行：**后续报告将未执行字段写为missing/显式executed=false；性能表保留独立角动量和投影证据。

**约束与验证：**本轮仅记录，未改源代码。不能把这些零当成精确物理验收；角动量比较和投影误差是实际执行的不同证据。

## 物理上哪些独立，数值上哪些不能直接拆

不同L、守恒荷和明确离散character的H块可独立求谱，同一个L中的表示多重度alpha必须完整保留。KK需要源/目标两个扇区的态和相容矩阵元，先完成谱再做跨扇区分析；E0和stress能标形成真实依赖。Krylov迭代各轮相互依赖，不能把迭代次数当独立任务；一轮内的多个Hv和部分归约才有并行机会。近简并簇必须整体辨认C₂，不能拆成独立态后各自贴标签。

## Julia并行实现约束

共享普通Dict写入、共享action的scratch和并发累加同一输出都需要显式设计。当前内存优化增加了缓冲复用，因此“对列加@threads”反而更容易发生数据竞争。优先使只读数据共享、每个Task拥有可变工作区，不用可迁移Task的threadid长期绑定缓冲。[Julia多线程文档](https://docs.julialang.org/en/v1/manual/multi-threading/)

Julia线程池和BLAS线程池分别配置。外层任务、内层owner、BLAS三层同时加线程可能互相争用资源；不能用简单乘法把它们解释成可用物理核。主流程BLAS=1对小块并发合理，但大正交化矩阵可能受限，应比较执行策略；不要让多个任务同时更改全局BLAS设置。[Julia线性代数并行建议](https://docs.julialang.org/en/v1/manual/performance-tips/#Multithreading-and-linear-algebra)

## 建议实施顺序

1. 先补计时和入口参数：显式记录后处理parallel开关、H/C₂作用/正交化/Ritz/装配各阶段、实际BLAS与Julia线程数；修复未执行字段冒充零残差的报告语义。
2. 比较接通矩形算符已有并行能力的收益；统一H与DensityTensor负载调度。此阶段不必改物理算法。
3. 改造唯一块装配与独立orbit分解；冻结小组件、限制同时在途大块，避免每线程复制缓存。
4. 比较块RHS、:block正交化及固定BLAS配置组合；扩大低能窗时特别关注正交化与内存带宽。
5. 按实际内存峰值调度少量独立sector/参数点。单点延迟和批量吞吐分别报告；不要只追求占满全部CPU。

如果串行时间占比为s，理想总加速上限为1/[s+(1-s)/p]。这里只作解释，不以含编译profile估计s。构造快了以后瓶颈会移动，应重新测，不沿用旧比例。

## 性能实验与科学验收合同

- 固定源码SHA、入口、N/L/荷/character、耦合、态数、容差、谱窗、guard、种子、机器和物理核绑定。
- 至少比较1/2/4/8物理核；更大核数依据任务规模。固定总物理核后比较单任务内部并行与少量外层任务；多节点与单节点另列。
- 编译/冷缓存、预热内核、完整端到端分开；重复报告中位数及波动，保留原始记录，不仅给最好一次。
- 同时记录wall、core-seconds、阶段计时、GC时间、累计分配、峰值RSS、每bucket耗时、线程配置与请求完成量。
- 物理比较包括全H/C₂作用、谱/多重度、完整残差、正交性、窗口边界；KK还需复相位矩阵元、投影子空间和源/目标窗稳定性。
- gauge可旋转时比较投影算符或用严格坐标变换；不能仅逐元素比较SVD基底。数值归约顺序变化允许在既定误差范围内，但不能放松原目标精度来换速度。

## 范围与交付

本轮没有新的匹配线程扩展实验，因此给出的是代码审查、已保存证据复核及待验证机会；不是24项都需要立即改，也不是已经证明24项都能加速。未跟踪流水线不视为正式交付版本。原始alpha_v0.0.1保持不动。

源码快照、版本/状态/哈希、24项JSON/CSV、历史证据副本保存在 `review/alpha_parallel_20260921/`。现有程序和结果未修改。后续每项修复应在本台账对应编号下追加匹配工作量与物理验证证据。
