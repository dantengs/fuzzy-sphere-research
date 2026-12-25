# beta_v0.3.2 的 Hv 与求解成本审查

2026-09-22。只读核查源码、文件哈希及已保存实测；未提交新作业、未改生产代码。

## 结论

不能笼统说 beta 已消除 alpha_0.2.0 的性能问题。N8 已验证的投影缓存入口避开了每次 Hv 的大空间往返，但仍使用相同 block_ritz 求解器；N10 目前只有完整表示投影作用，没有目标独立基和 H，更没有端到端性能证据。beta 中保留的通用生产 pipeline 仍包含 alpha 的分块作用实现，不能把它当作已经接入 SO5 小块的入口。

## 1. 已验证 N8 入口的不同之处

`research/so5_exactl_reduction_20260921/solve_saved_irrep.jl:12–18` 反序列化既有 Hd/Hp，构造 ReducedAction，再调用 lowest_states。`action.jl:12–39` 明确存储两张 Float64 稠密目标矩阵，每次 Hv 为两次矩阵向量乘法，没有 lift/gather/scatter/restrict；不调用 Casimir。

作业2699保存数据：singlet/vector/tensor 的 warm Hv 分别0.06371/0.55656/0.55058毫秒，求解阶段分别3.973/3.383/3.981秒，迭代51/79/65次，matvecs439/574/504。三表示共18个比较能级最大差4.228e−13。总wall26.190秒、同时采样RSS1.676GiB；Exact-L对照121.997秒、2.930GiB。此比较复用历史投影及Hd/Hp；不含首次构建。求解阶段含首次编译，不能用 warm Hv×matvecs 从总时间中精确反推正交化时间。

## 2. 求解器成本仍然存在

alpha_0.2.0 与 beta_v0.3.2 的 `packages/FuzzySphereCore/src/solvers.jl` SHA256完全相同：
`D7BE4545843AD4A729118A8C259D7341E57F930EA9DEDDB1E807810597BF6109`。

`lowest_states(method=:iterative)`实际是 restarted block Rayleigh–Ritz（返回method=:block_ritz），并非换回最初 FuzzifiED 的求解器。beta缓存入口使用orthogonalization=:block，但没有消除正交化、重启和重复Hv。源码105–108行定义参数；141–147行分配Q/AQ及工作区；169–207行记录Hv、Ritz和残差。

N8缓存入口只把iterations/matvecs等写入报告，没有保存求解器已有的phase_seconds及restarts。因此现有2699报告不能完整回答该入口的正交化占比。后续性能验收应保存已有计时字段，不需要为此更换求解算法。

## 3. 已定位的可避免重复工作

ReducedAction没有块向量apply!专用实现。`packages/FuzzySphereCore/src/operators.jl:55–74` 的通用路径对X每列循环，逐列调用两次GEMV；StridedMatrix的GEMM特化不适用于该自定义类型。因而块求解并未让这两张目标矩阵在多个向量间充分复用。这是确定的实现事实；其实际收益须匹配测试，不能静态声称会加速多少。

对固定耦合，Hd+gHp可以一次组合成H，再重复作用；或者保留两项但实现块GEMM。前者涉及额外构造/瞬时内存和Hd/Hp生命周期，后者涉及批量大小与BLAS线程。均应保留现有基准后测量，不在本审查中修改。

反序列化读取整个reduced.jls；历史payload还含W等数据。即使ReducedAction本身不保留W，加载时仍需承担这些数据的读取和分配；不能把action_metrics中的两张数组大小当进程RSS，也不能仅凭变量作用域断言W在何时被GC回收。

## 4. N10 两类风险尚未消除

第一，当前群论多项式只实现投影作用。singlet一次投影需4或5次根Gram，vector需8次加权根Gram；每次包含字符lift/restrict和因子作用。它们目前是预计算验证，未进入H循环。如果未来把这套完整投影机械地嵌入每次PHP，可能重现“较小物理空间、较贵每次作用”的问题。当前没有这种生产实现，也没有相应计时。

第二，若直接沿用N8两张稠密Float64目标矩阵，数组存储预算为16d²字节：

| N10扇区 | 目标d | Hd/Hp合计，十进制GB |
|---|---:|---:|
| scalar |8270|1.094|
| descendant |23138|8.566|
| stress |38579|23.814|
| vector |22242|7.916|

这是条件性数组预算，不是实测RSS；不含基底映射、加载临时对象、求解器、OPE及并发进程。目标小块可以使用稠密存储，但不能把N8中“小”的成本直接外推N10。

## 5. 旧通用流程仍在，必须核对入口

alpha与beta的 `models/SO5DQCP/src/action.jl` SHA256相同：
`9A1182F64636980370915D550EF1EC0CFACFFA1DC3ED43F86AEEAD4CF8C537B7`。
其中BlockAction的104–128行仍做gather/张量乘法/scatter，CompactAction的174–190行仍做空间往返。beta的 `experiments/dqcp_sector_pipeline.jl` 通过n8_pipeline/raw_coordinates使用该通用流程。该pipeline文件与当前alpha不是逐字相同；本结论依据调用路径及底层action文件，而不是声称所有文件完全一致。

`RELEASE_NOTES.md` 已明确：N8投影缓存入口不是完整DQCP生产pipeline的自动替代。N10的submission.json仍标记Hamiltonian_constructed=false与independent_basis_constructed=false。

## 后续验收重点

先完成真正的目标独立坐标和可复用算符表示，记录构造与作用的独立成本。求解时保存matvec次数、phase_seconds、restarts、正交化时间、CPU秒和进程峰值内存，并将首次构造计入端到端比较。继续保留当前求解器作为对照，先评估目标块Hv的块批量作用，避免同时改算符、求解器和线程后无法归因。

本次没有N10能谱结果，也不宣称已解决N10 descendant瓶颈。
