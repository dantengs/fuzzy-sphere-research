# Exact-L 调研总报告与主控裁定

2026-09-20；三名 GPT-6-astra / medium 独立调研，主控阅读报告、源码及官方文档后汇总。本轮只有基线保存和研究文档，无生产代码变更、安装依赖、数值试验、新集群提交或取消。现有计算继续。所有性能收益均待测。

## 当前代码和结果已经固定

见 ../BASELINE.md。完整工作树（含未提交及未跟踪内容、本地results）已归档并逐文件核对；Git HEAD只是来源基点。集群保存独立只读结果副本251文件、805834211字节，包含完整q11旧参考矢量和修复证据。日志快照时间为11:41:11–12 UTC，运行中的结果不是终态。完整数值大文件留在远端固定副本，本地evidence保存日志/表格/分支以及全文件哈希。

## 主结论

| 用户问题 | 研究结论 | 最小后续动作（未实施） |
|---|---|---|
| 成熟求解器能否接入 | 可以。现有 H 的 Float64 Hermitian matrix-free mul! 能作为适配边界；无需重写 exact-L 基底 | 保留 StateSet 和物理验证，试接 KrylovKit BlockLanczos；PRIMME作为备选；自研求解器保留对照 |
| 是否可减少无用存储 | 可以定位明确候选，但节省字节尚未测量 | 校正共享 canonical 计数；按需建立 family d/p action；研究 Casimir executor 和 scratch 生命周期 |
| 大问题怎样拆 | 不同 L、守恒电荷及合法离散对称块能独立求谱；内部channel/occupation耦合不能删掉 | 先按 L 作业拆分，同 L 内顺序复用 context；极慢 L 再考虑拆character |
| 小问题内多核 | matvec已有内部并行，但正交化默认MGS，块作用按列循环，wrapper锁8核 | 保存已有阶段计时，比较原MGS、现成块正交化与成熟库，再选择核数 |
| 独立扇区如何用集群 | 调度原理简单，目前缺最小分片入口与结果汇合 | 复用原分支函数、TOML输出和比较函数，增加L选择及collector；不要另造通用调度框架 |

## 1. 工具选择

首选原生 Julia KrylovKit 0.10系列 BlockLanczos。它支持回调算符和重复极端本征值；块起点宽度约束可同时分辨的简并重数，不能用单向量ARPACK在严格简并下依赖舍入噪声补态。接入时用最低代数值 :SR，保留热启动但补充独立方向，统一返回 StateSet，并重新用项目原H计算绝对/相对残差。库容差定义不能直接等同现有阈值。

PRIMME的块回调、locking和预条件值得作为第二候选，代价是C ABI/Julia适配。SLEPc适合真正跨节点的分布式矩阵和归约，不是多开MPI进程就能直接用于当前共享内存action。SO3lver已提供exact-L空间和算符体系，更适合独立实现对照；为更换求解器而整体迁移基底不符合当前最小改动目标。Mathematica/Python可用于符号系数与约定核验，目前未发现必须引入跨语言运行时才能解除主瓶颈的证据。

官方依据：[KrylovKit eigsolve](https://jutho.github.io/KrylovKit.jl/stable/man/eig/)、[SO3lver](https://docs.fuzzified.world/so3lver/interface/)。详细接口、兼容性和替代方案见01报告。

## 2. 内存与正确拆分

数学上只有满足正交完备且与H对易的投影块，才能分别求谱后取并集。中间角动量、occupation、Pandya、generator等存在耦合，只能分解Hx的计算和数据，不能把其局部本征值拼成原问题的谱。

当前已共享canonical只读因子、清理部分构造临时表，属于有效基础。需要改进的候选包括：内存模型重复统计共享canonical；family预建两套d/p工作区但at又建融合action；C2虽顺序累加，却预建各generator的executor；Q/AQ及raw、labelled、lifted多份态矩阵的同时存活。先量化真实所有权和生命周期，不把构造前RSS作为未执行分支的峰值，也不把估算上界当真实占用。

按需重算AQ可以省存储，但会增加H调用，未必更快；多进程复制context也可能抵消扇区并行的收益。应以总wall、峰值RSS及相同物理精度评价，而不是只看某个分配量。

## 3. 分层并行和流程计时

首选J个独立L任务×每任务p个物理核。J与p同时受节点内存、内存带宽、NUMA和可运行任务数约束。同L多个分支共享只读context有利，但同时求解需要独立可写action/workspace及Krylov矩阵，不能直接线程共享。

需分别记录：编译/冷启动、系数及基底、H/C2构造、isometry、每次扩窗求解的action/正交/Ritz、标签、完整物理验证、输出和GC。现有phase_seconds已存在，优先接出计时，不新建复杂监控系统。每次扩窗时间需累计，不能只报最后一次。

初次强扩展从1/4/8/16核做代表块筛选，受益才扩32/64/128/256；以节点真实物理核计数。再在相同资源预算比较多任务较少核与单任务较多核的总工期。当前wrapper硬锁8核，实验需要解除这个配置限制；不修改运行中冻结版本。Julia线程+BLAS线程不是简单相乘的有效核数。

来源：[Julia线程与BLAS](https://docs.julialang.org/en/v1/manual/performance-tips/#Multithreading-and-linear-algebra)、[Slurm数组任务](https://slurm.schedmd.com/job_array.html)。

## 实施顺序建议，非本轮执行

A. 在隔离候选中接出已有计时，同时实现一个最小成熟后端适配；先一个已知重简并小问题和一个有旧结果的实际exact-L块。维持原残差/简并阈值，不把完整Atlas、q11、K/OPE验收当作后端第一次试接的先决条件。

B. 依据同一代表块的阶段计时与对象生命周期，选一个明确内存改动做单变量对照。共享内存模型修正与实际工作区优化分开报告。

C. 增加按L分片和复用原比较逻辑的collector。优先使用现有元数据和分支输出，不为此开发新的通用台账平台。只复用满足本次请求的已完成分支；TOML中的标量谱不等于本征矢checkpoint，也不能补做OPE/子空间验证。

D. 在相同物理结果下调jobs×cores，再决定是否值得开发多RHS算符内核、PRIMME或MPI。没有证据前不追加自研本征求解算法。

三报告的测试矩阵是候选研究范围，不要求一次执行全部组合。完整项目验收仍是后续交付目标；最初成果应是可复现的实际低能谱对照及清楚的时间/内存数据。

## 详细报告

- 01_solver_research.md：成熟求解器、接口和数值边界。
- 02_memory_decomposition.md：生命周期、按需存储、正确拆分与NUMA/MPI。
- 03_pipeline_parallelism.md：逐流程并行、任务分片、结果汇合与试验设计。

后续原则固定为：先查成熟工具，实证比较后再决定适配或自研；优先物理结果，按实际变更做必要验证，不让工程验证框架取代计算。