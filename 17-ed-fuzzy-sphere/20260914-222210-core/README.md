# Fuzzy sphere：物理计算核心与两个模型

新仓库分支：`codex/fuzzy-sphere-physics-core`。从空 Git 历史建立，旧分支只按函数选取数学实现和数值基准；没有合并、整体复制旧源码文件或运行时加载旧模型目录。

最终统一回归 **153/153 通过**，包含两模型的谱/算符、简并与复相位、迭代求解、RBM和物理K²/OPE小算例；N9大块求解另外实测完成。

## 计算入口

需要 Julia 1.11，以及 O5 基底/算符装配依赖 FuzzifiED 1.3.0。正常环境首次执行：

```powershell
julia --project=. scripts/setup.jl
julia --project=. --threads=4 experiments/spectrum.jl
julia --project=. --threads=4 experiments/rbm_scan.jl
julia --project=. --threads=4 experiments/dqcp_n9.jl
julia --project=. experiments/o5_conformal.jl
julia --project=. --threads=4 test/runtests.jl
```

本机已经有 Julia 和依赖。可在当前目录直接运行：

```powershell
$julia = 'E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe'
$env:JULIA_DEPOT_PATH = 'E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot'
& $julia --startup-file=no --compiled-modules=no --project=. --threads=4 experiments/spectrum.jl
```

这里使用的是已安装的 Julia/第三方包，模型源码和公共核心均来自本仓库。本机 Julia 启动注册表解压/预编译子进程会报 `pipe_open EBADF`，因此本次使用 `--compiled-modules=no`，并用 `scripts/local_manifest.jl` 从已安装依赖的元数据生成本地、忽略提交的 Manifest。它只选 FuzzifiED 的依赖闭包；标准环境仍使用上面的 `scripts/setup.jl`。

## 已实现的物理路径

- **SO5DQCP**：四味、`Ne=2Norb`、`H=Hden+V0 Hpair`；L=0 四塔 exact-L 和 C+ W+++ compact 空间，保留 N9 路径。融合 affine action，只做一次 lift/gather/scatter/restrict；workspace 归各次计算所有。
- **O5Vector**：六味、`Ne=Norb`、`H=Hdensity-U1 Hgradient+h1 Hfield`；Cartan/向量奇偶性/Ry sector，L2/C2 和复数矩形插入算符。FuzzifiED 稀疏索引只在导入时规范化一次。
- **FuzzySphereCore**：唯一公共包；矩阵/action 共用求解、可增长谱窗、谱缓存、动态有界队列、RBM、实/复系数拟合、显式分量权重 K²、投影后重对角化、简并子空间对齐。

`experiments/spectrum.jl` 先保存原始谱，再复用本征态计算多个微观矩阵元。`experiments/rbm_scan.jl` 分别训练两个模型，在独立参数点对照 exact 结果，记录全部离线成本和带全空间残差的查询成本。它不把微观矩阵元直接命名为归一化 CFT OPE。

`experiments/dqcp_n9.jl` 已完成14238维真实低能谱：前三态与旧基线差≤6.8e-14，求解32.66秒，构造加求解约218秒。`experiments/o5_conformal.jl` 复用完整N4谱计算已校准原始生成元、K²和投影；N4缺少第三导数锚点，改进生成元拟合保留为未通过诊断。

```julia
using FuzzySphereCore
import SO5DQCP, O5Vector

sector = SO5DQCP.build_sector(6)
family = SO5DQCP.affine_family(sector; compact=true)
states = lowest_states(at(family, -0.915); nev=4, tol=1e-9, atol=1e-8)

problem = O5Vector.prepare(4)
cache = SpectrumCache(problem.family)
theta = (U1=0.197, h1=-0.0985)
source = cached_lowest!(cache, theta; nev=6)
O = O5Vector.transition(problem.space, problem.space; channel=:field, l=0, terms=problem.terms)
M = matrix_elements(O, source, source)
```

`tol` 是归一化残差；`atol` 可额外限制绝对残差。能量包含很大常数平移时，应先去掉常数再求激发谱。迭代谱窗的 guard、独立初始方向和残差给出数值证据，不构成无条件的多重态完整性证明。

## 性能与边界

本机 N9、14238 维 compact action，7 次热运行中位数：旧实现 547 ms，新串行 253 ms，新 4 线程 134 ms；与旧实现的向量作用差异为 2.75e-15。串行每次堆分配由约 1.02 GB 降为 0。4 线程 action 约分配 3.4 KB 调度对象。这是 action 测量，不能当作完整 N9 ED 加速比。

12 个独立 N6/N8 物理任务、4 个 worker、BLAS=1，三次完整批次：固定波次中位数 10.65 s，动态队列 4.01 s，约 2.65 倍；两路径能量完全一致。基底准备对两者都在批次外。默认不嵌套 action 并行和参数点并行。

详见 实施与验证报告（原路径 `docs/implementation-report.md`）、DQCP 函数来源（原路径 `docs/dqcp-migration.md`）、O5 函数来源（原路径 `docs/o5-migration.md`）、[RBM 结果](../../25-ed-development/core/docs/rbm-experiment.md)。基准命令：

```powershell
julia --project=. --threads=4 benchmarks/dqcp_action.jl 4 6 9
julia --project=. --threads=4 benchmarks/task_pool.jl
```

当前 DQCP exact-L action 限于 L=0；O5 主路径仍是 M-scheme/Ry，尚未完成原生 recoupled exact-L/direct-K 的迁移。GPU、DMRG、单次 ED 跨节点和全套大尺寸生产切换不属于本次已验证能力。没有新增资格回执、预检服务或资源利用率硬门槛。
