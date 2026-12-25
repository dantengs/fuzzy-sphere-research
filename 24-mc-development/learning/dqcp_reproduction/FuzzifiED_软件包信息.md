# FuzzifiED 软件包信息与本项目采用方式

更新时间：2026-08-29

## 1. 它到底是什么

`FuzzifiED.jl` 是周正（Zheng Zhou）开发的 Julia fuzzy-sphere 数值软件包，目标是把 fuzzy sphere 上的模型构造、对称性分块、稀疏矩阵生成、低能本征态求解和观测量测量组织成可复用接口。它支持：

- 精确对角化（ED）；
- 经由 ITensor 扩展进行 DMRG；
- 费米子、玻色子以及玻色子—费米子模型；
- 连续 `U(1)` 与离散 `Z_p` 对称量子数；
- 球谐观测量、总角动量、内部对称 Casimir、纠缠量和 OPE 矩阵元；
- 可选的 HDF5、SparseArrays、KrylovKit、CUDA 和 ITensor 扩展。

官方入口：

- 源码：https://github.com/FuzzifiED/FuzzifiED.jl
- 在线文档：https://docs.fuzzified.world/
- 软件论文：https://arxiv.org/abs/2503.00100
- SO(5) DQCP 官方示例：https://github.com/FuzzifiED/FuzzifiED.jl/blob/main/examples/so5_dqcp_spectrum.jl

## 2. 软件栈的三层结构

| 层 | 仓库/包 | 作用 | 普通用户是否需要手动处理 |
|---|---|---|---|
| Julia 前端 | `FuzzifiED.jl` | 模型、量子数、基底、算符和测量的高层 API | 是；在 Julia 中直接使用 |
| 数值后端 | `FuzzifiED_Fortran` | 高性能构造 ED 基底/矩阵并调用 ARPACK 等例程 | 通常不需要 |
| 二进制封装 | `FuzzifiED_jll.jl` | 用 BinaryBuilder 为 Windows、Linux、macOS 等平台分发已编译后端 | 由 Julia 包管理器自动安装 |

因此，通常不需要自己配置 Fortran 编译器。`Pkg.add("FuzzifiED")` 会连同 `FuzzifiED_jll` 一起处理后端库。

## 3. 版本与许可证

本复现固定为：

- Julia `1.10.12`；
- `FuzzifiED.jl = 1.3.0`；
- `FuzzifiED_jll = 1.2.4+0`；
- MIT License。

官方 `Project.toml` 对 Julia 的兼容范围是 `1.10, 1.11, 1.12`。本项目同时提交 `Project.toml` 和 `Manifest.toml`，以免以后包升级改变 API 或数值行为。

## 4. 安装与最小检查

在 Julia REPL 中：

```julia
using Pkg
Pkg.add("FuzzifiED")
using FuzzifiED
```

本项目无需全局安装，直接在项目目录中执行：

```powershell
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. src/so5_dqcp_spectrum.jl
```

也可在 PowerShell 中一键运行：

```powershell
.\run.ps1
```

入口会为 `N_orb=6,...,10` 自动选择论文逐尺寸 tuned `v0`；其他尺寸必须显式传 `-V0`。可用 `-Threads` 控制 Julia 线程数。

如果 `julia` 不在 `PATH`，传入可执行文件：

```powershell
.\run.ps1 -Julia 'C:\path\to\julia.exe'
```

## 5. 与 SO(5) DQCP 复现直接相关的 API

| API | 本项目中的物理含义 |
|---|---|
| `GetNeQNDiag` | 固定总粒子数，半填充取 `N_e=2N_orb` |
| `GetLz2QNDiag` | 固定球面角动量 `L_z` |
| `GetFlavQNDiag` | 固定四个 flavour 的 Cartan 荷 |
| `GetParityQNOffd`、`GetFlavPermQNOffd`、`GetRotyQNOffd` | 使用离散变换进一步分块 |
| `Confs` | 枚举满足对角量子数的 Fock configurations |
| `Basis` | 在指定离散对称 sector 中构造多体基底 |
| `GetDenIntTerms` | 构造密度—密度赝势相互作用 |
| `GetPairIntTerms` | 构造 SO(5) pair-channel 相互作用 |
| `Operator`、`OpMat` | 从二次量子化项生成 sector 内稀疏矩阵 |
| `GetEigensystem` | 求最低若干能量和本征矢 |
| `GetL2Terms` | 测量 `L(L+1)`，识别球面自旋 |
| `GetC2Terms(..., :Sp)` | 测量 SO(5)≅Sp(4) 二次 Casimir，识别内部表示 |

代码的逻辑链是：

```text
量子数与 sector → Fock configurations → symmetry-adapted basis
→ Hamiltonian sparse matrix → low-energy eigensystem
→ L²/C₂ measurement → CFT operator identification
→ current/stress calibration → scaling dimensions
```

## 6. 官方示例与本复现的区别

官方 `examples/so5_dqcp_spectrum.jl` 是非常好的 58 行入门程序，但它默认：

- `N_orb=7`；
- pair 赝势写成 `-0.9`；
- 用 stress tensor 令 `Delta_T=3` 定标；
- 只在终端显示排序后的能级。

本项目为了严格对应论文 Table II，增加了：

- `N_orb=7` 的论文逐尺寸参数 `V/U=0.8717`，代码约定中写为 `v0=-0.8717`；
- 默认用 SO(5) conserved current 令 `Delta_J=2` 定标，同时报告 stress-tensor 定标作交叉检查；
- 自动识别 `L` 与 SO(5) Casimir；
- sector 重复态去重；
- CSV、SVG、PNG 输出；
- Table II 自动提取、误差比较和测试；
- 命令行参数，便于做尺寸和耦合扫描。

## 7. 能做什么，不能直接做什么

适合直接做：

- 小到中等 Hilbert 空间的 ED 低能谱；
- 根据 `L²`、内部对称 Casimir 和离散量子数配 CFT towers；
- 有完整本征矢时计算密度矩阵元、相关函数和 OPE 比值；
- 用 ITensor 扩展做更大尺寸的 DMRG；
- 在已有 fuzzy-sphere Hamiltonian 上推广 flavour 数或内部对称群。

不能把它误解为：

- 自动识别所有 CFT primary 的黑箱；
- 已经内置完整 DQCP 论文中 23 个 primary 与 76 个 descendant 的一键表格；
- determinant QMC 软件包；
- 已经写好的 O(5) Wilson–Fisher 项目。O(5) 需要把通用 O(N) 模型改为六 flavour，并重新调参、分块、做有限尺寸外推和 OPE 群论归一化。

## 8. 计算规模的现实边界

ED 的瓶颈仍是 Hilbert 空间指数增长。SO(5) DQCP 的四 flavour、半填充 `N_e=2N_orb` 在 `N_orb=7` 时适合普通工作站复现；更大尺寸要谨慎评估内存和 sector 维数。拟议的 O(5) Wilson–Fisher 六 flavour 模型在固定 `N_e=N_orb` 时，未分块空间为

```text
N_orb=6 : 1,947,792
N_orb=7 : 26,978,328
N_orb=8 : 377,348,994
```

所以 O(5) 的 ED 现实起点应是 `N_orb=5,6`，在确认对称性和定标后再尝试 `7`；系统谱与 OPE 的可靠外推很可能最终需要 DMRG。
