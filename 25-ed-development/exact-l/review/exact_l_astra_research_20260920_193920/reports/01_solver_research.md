# exact-L 成熟本征求解器调研

研究日期：2026-09-20。证据范围：冻结 `source/` 的静态源码、下列官方文档和官方源代码；未安装依赖、未运行 Julia、未提交集群。下文“已核实”表示源码或文档事实，不表示已经通过本项目数值测试。

## 结论

**首选试接 KrylovKit 0.10 系列的 BlockLanczos；性能/稳健性备选为 PRIMME 的实对称块求解接口。** 第一阶段保留现有 exact-L 基、紧化等距映射、物理 Hamiltonian 和独立验收，只替换 `lowest_states` 内的迭代后端。现有自研 `block_ritz` 留作基线，不应在成熟块算法尚未比较前继续扩展重启/locking 框架。ARPACK 可用于非简并小规模交叉检查；SLEPc 留到确有跨节点内存需求时；SO3lver 更适合作为独立物理实现参照，而不是本次低侵入求解器替换。

所有候选尚未在冻结算符上实测，不能宣称加速或生产可用。库的“converged”只解决所返回向量的数值收敛，不证明目标窗口无遗漏。

## 1. 已核实的实际接入点

- `experiments/n8_pipeline.jl:675–687`：DQCP `prepare_dqcp` 先 `build_sector(two_L=2L)`、再 `compact_isometry`，形成 `affine_family(...compact=true)`；不是先加 Casimir penalty 再筛 exact-L。
- `n8_pipeline.jl:1051–1054` → `cached_lowest!`；其 `cached_window:539–577` 扩充请求态数并检查边界簇之后至少两个 guard 态，明确将结果标为 `guard_heuristic_only`。多 L 汇总、20 个物理元组及 q11 全 L 覆盖是上层工作，不能由一个本征库代替。
- `packages/FuzzySphereCore/src/solvers.jl:132–259` 的 `lowest_states`：小维度 dense oracle，否则自研重启 block Rayleigh–Ritz；默认两遍 MGS，保留低 Ritz 块及其作用，向残差方向扩展。`cached_lowest!:297` 按参数缓存并提供热启动。
- `models/SO5DQCP/src/action.jl:38,132,170,208`：`BlockAction`、`CompactAction` 是 `AbstractMatrix{Float64}`，提供原位向量 `mul!`，声明对称/Hermitian；后者执行紧空间升维、全 exact-L 算符、降维。`operators.jl:30,60` 的 `AffineAction` 和 `apply!` 可复用。**目前 `apply!(Y,H,X)` 按列循环；名称 BlockAction 指物理分块，不等于原生多 RHS 算子。**
- 工作区可变：BlockAction 的 inputs/outputs/scratch、AffineAction 的 scratch 不能被多个并行回调共享；`action_workspace` 可建立独立工作区。单次调用内部已有线程化收缩。
- `_residuals` 重新作用原 H，计算绝对残差和 `absres/max(norm(Hv),abs(E),1)`。这些验收须保持；库的 `tol` 不可与本项目 `tol` 直接等同。生产 `saved` 记录物理残差但未传出 `phase_seconds`；现有 `experiments/single_job_bench.jl:155` 已能记录它，适合后续比较入口。

## 2. 为什么优先 KrylovKit BlockLanczos

官方 API 支持 `eigsolve(f, Block(vectors), howmany, :SR, BlockLanczos(...))`；`:SR` 是最低代数本征值，不应换为最小模。重复本征值维数为 m 时，单向量 Krylov 在精确算术下只能提供一个该空间方向；官方明确块宽 p 最多同时分辨 p 重简并，不能靠舍入噪声补齐。[官方本征接口](https://jutho.github.io/KrylovKit.jl/stable/man/eig/)

其 BlockLanczos 采用厚重启，适用于实对称/复 Hermitian；可配置重正交化和块 QR 阈值。[算法文档](https://jutho.github.io/KrylovKit.jl/stable/man/algorithms/) 固定版本 0.10.4 的实现以绝对 Ritz 残差判断收敛，`krylovdim` 是子空间向量维数，且小投影矩阵仍做 dense Hermitian 对角化，不能预设其 Ritz 阶段一定更快。[0.10.4 实现](https://raw.githubusercontent.com/Jutho/KrylovKit.jl/v0.10.4/src/eigsolve/blocklanczos.jl)

**建议接口，尚未实现：**在 FuzzySphereCore 中增加明确后端参数，保留 dense 路线；用 `x -> H*x` 提供返回独立 Float64 向量的安全原型，以正交化后的热启动向量加独立随机补充构造 `Block`。专家接口显式传 `BlockLanczos`；若使用自动算法选择的函数接口，则显式传 `ishermitian=true`，不能依赖函数对象推断对称性。不能返回下一次调用会被覆写的共享临时向量。完成后检查 `info.converged`、转为矩阵、排序，重新调用项目 `_residuals`，再封装同一 `StateSet`。保存库版本、块宽、krylovdim、重启/操作数和原始库残差。若底层提前退出而项目复验失败，按失败处理，不能放宽 tol。

简并宽度应基于**当前 exact-L/离散对称块内**的重数，而不是直接使用完整 SO(5) 表示维数。块宽 p 与请求态数 nev 是两个参数，不能相互替代；固定版本代码的工作区还包含额外块与残差向量，内存估算应覆盖 O(n·(krylovdim+p)) 向量存储及 O(krylovdim²) 投影空间，不能只按 nev 列估计。先用小 N oracle 确定必要宽度；未知重数用加宽块、加深窗口、独立随机起点比较。热启动只能加速，不能排除与旧 seed 正交的低态。`nev` 落在简并簇中间时，应求完整边界簇及 guards，再由上层截取发布窗口。

依赖核实：冻结 Core 只声明标准库，Julia compat 1.11，Manifest 记录 Julia 1.11.7；KrylovKit 仅出现于 FuzzifiED weakdeps，**并没有安装版本条目，不能把可选扩展当作可用依赖**。官方 0.10.4 项目接受 Julia 1.6 起，依赖 VectorInterface、PackageExtensionCompat 等；与 1.11 的声明兼容不等于本环境已验证。[官方 Project](https://raw.githubusercontent.com/Jutho/KrylovKit.jl/v0.10.4/Project.toml)

线程推断：可继续利用 H 内线程；不能假设库的块正交化自动变成高效 BLAS3，更不能假设自带 MPI 分布。后续应分别测 Julia 线程和 BLAS 线程组合，防止算符线程与 BLAS 线程嵌套争用。

## 3. 备选与排除理由

| 候选 | 已核实能力 | 对本主链的判断 |
|---|---|---|
| PRIMME | C API `dprimme`、`matrixMatvec(x,ldx,y,ldy,blockSize,...)`，块/locking、可选预条件、监控；支持并行归约回调 | 首选后端不理想时的性能备选；库成熟，但 Julia 适配成本明显更高 |
| ARPACK/Arpack.jl | 实对称隐式重启 Lanczos，向量起点、`nconv`/操作数；官方警告不可多线程并发调用库 | 可经现有矩阵/`mul!` 接入，但不是处理严格多重简并的首选；算符内部线程与并发调用 ARPACK 要区分 |
| SLEPc | PETSc MatShell 的 MATOP_MULT 支持 matrix-free EPS；有块方法/分布式工具链 | 单节点替换成本过高，当前算符也没有 MPI 所需分区与通信；有跨节点需求时再投入 |
| FuzzifiED SO3lver | CompOperator 的 GetEigensystem 转调 KrylovKit，支持线程化物理分块作用 | 不是独立求解器核心；换入它涉及复合基/算符重构，适合物理交叉验证而非热路径替换 |

来源：[PRIMME C 接口](https://www.cs.wm.edu/~andreas/software/doc/c.html)、[PRIMME 软件能力](https://www.cs.wm.edu/~andreas/software/)、[Arpack.jl](https://arpack.julialinearalgebra.org/stable/)、[SLEPc shell matrix](https://slepc.upv.es/release/documentation/manual/extra.html)、[SO3lver 接口](https://docs.fuzzified.world/so3lver/interface/)。

PRIMME 的最低成本试接是单进程 Float64 C ABI，块回调内部先顺序 `apply!`；若未来实现真正多 RHS 再替换回调。必须尊重 leading dimension、保持 Julia 对象生命周期、捕获回调异常，并统一 BLAS ABI/线程设置；默认相对于算子尺度的 eps 验收仍要用项目原 H 复验。多进程还需 `nLocal` 和归约，不能仅启动 MPI 就声称分布式。官方接口没有提供本项目即用型 Julia backend；找到的 [Primme.jl 仓库](https://github.com/andreasnoack/Primme.jl) 未获得 Julia 1.11 可用性的当前实证，故不建议把“Pkg.add 即可生产”写入计划。

SLEPc 的 Julia 桥接也需单独验收：官方 [PETSc.jl](https://github.com/JuliaParallel/PETSc.jl) 当前说明 Windows 支持受限；[SlepcWrap 的依赖声明](https://raw.githubusercontent.com/bmxam/SlepcWrap.jl/master/Project.toml) 绑定较旧 MPI/PetscWrap 范围，不构成本项目 1.11 集成证据。不要把 PETSc 的存在等同于 SLEPc EPS 已可调用。SO3lver 文档示例还出现修改版 KrylovKit 的 LockedLanczos，不能混同上游稳定版；默认向量 initvec 也不能代替块起点的简并覆盖。

## 4. 分阶段验证与性能决策试验（全部未执行）

**第一轮只做一个已知严格重简并 toy 和一个实际 exact-L 块。** 两者保持原验收阈值，toy 对照 dense 谱，实际块复验物理残差并对照现有后端；记录初步耗时和内存即可作出是否继续试接的决定。以下反例、重复测量及全局覆盖按阶段推进，不作为产生首个可审查物理结果的前置大工程。

1. **接口/数学门槛：**同一实 H 的随机双线性对称性、线性性及向量/块作用一致性；小 N 独立 dense 全谱，对能量簇按维数及子空间主角比较，避免逐列比较简并向量。输出重新验证 full lifted H、完整 C2 作用和 L2；沿用现有 N8_PHYSICS_ACCEPTANCE，绝不只检查 Casimir 期望。
2. **后续稳健性反例：**初次 toy 通过后再分批增加旋转后的重简并矩阵（m=p−1,p,p+1）、近简并簇、nev 切断簇、纯激发态 seed、与最低空间正交的 seed、秩亏/重复 seed、大恒等偏移和小能隙。后两种必须同时满足当前绝对及归一化残差。预期失败也应明确报告，不能“返回若干低残差态”算通过。
3. **完整交付时的覆盖要求：**在单块试接有价值后，才增加同一 theta/sector 的增宽块、增大空间和独立种子比较。若随后宣称完成全 N8 物理交付，仍分别需要 20 元组 legacy240、Atlas1440、q11 全允许 L 汇总和既定 K/OPE 证据；这些全局工作不阻挡最小后端试接及初步物理结果。guards 只是窗口证据，不升级为数学完整性证明。
4. **扩大性能比较：**首个实际块显示收益后，再选小 dense 可校验块、中等实际 exact-L 块及受正交化内存带宽影响的大块；比较当前 MGS 基线、现有 block 正交化路线、KrylovKit BlockLanczos。相同 H、nev、seed、误差门槛、内存预算，预热后各测三次，分离冷启动/准备/求解/复验；记录总时、RSS、分配、H 向量等价调用数、重启、残差、簇重数和动作/正交/Ritz 分时。对库操作数用外包计数校正，不能将一次块回调算一次向量作用。
5. 固定核数预算，最少比较“多 Julia 线程+BLAS1”和“较少 Julia 线程+适量 BLAS线程”；只有同等科学结果且总时间/峰值内存更优才进入生产候选。若 KrylovKit 块正交仍占主导，再做 PRIMME 试接；若主要时间在 H，先优化多 RHS 作用，换库未必有收益。

**何时才需要继续自研：**目前没有发现成熟库在“matrix-free、实 Hermitian、重复最低本征值”上存在功能空白。项目确需自己保有的是物理算符、完整性证据、独立残差门槛和记录层；只有上述公平实验显示库接口限制或可复现数值失败无法通过适配解决，才立项修改求解器核心，并给出最小反例。当前结论是明确的试接优先级，而非速度或 N11 生产正确性承诺。
