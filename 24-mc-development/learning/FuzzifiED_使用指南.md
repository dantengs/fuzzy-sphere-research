# FuzzifiED.jl 使用指南：从最小 ED 到论文复现

> 对应 FuzzifiED.jl 1.3.0（核对日期 2026-08-17，源码 commit `99756e54656d316868042c340182c3c29fe49934`）。已用 Windows 便携 Julia 1.10.11、FuzzifiED_jll 1.2.4+0、4 threads 实测包安装、官方教程和随附 quickstart；DMRG 未实跑。定量研究仍应在自己的环境重跑 smoke test，并以官方文档为准。

## 1. 它是什么、不是什么

[FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl) 是 Julia 的 fuzzy-sphere 数值包：

- 通用 fermion/boson 基底、守恒量和离散对称性分块；
- 用 Haldane pseudopotential、密度和 polarization 构造多体算符；
- Fortran/ARPACK 后端做稀疏精确对角化；
- 计算 `L²`、密度分量、OPE 矩阵元、关联函数等；
- 配合 ITensors/ITensorMPS 构造 MPO 并做 DMRG。

它当前不是 fuzzy-sphere determinant QMC 实现。QMC 论文基于另行构造的四-flavour模型和通用 ALF 框架。

## 2. 安装

FuzzifiED `Project.toml` 支持 Julia 1.10–1.12。建议用稳定版 Julia。

### Windows

```powershell
winget install julia -s msstore
julia --version
```

也可从 [Julia 官方下载页](https://julialang.org/downloads/)安装。

### Linux/macOS

```bash
curl -fsSL https://install.julialang.org | sh
julia --version
```

### 安装 FuzzifiED

在 Julia REPL 中：

```julia
using Pkg
Pkg.add("FuzzifiED")
using FuzzifiED
```

若希望固定本次验证版本：

```julia
using Pkg
Pkg.add(PackageSpec(name="FuzzifiED", version="1.3.0"))
```

如果 registry 尚未同步：

```julia
using Pkg
Pkg.Registry.update()
Pkg.add("FuzzifiED")
```

仍有问题时可从仓库 URL 安装底层 JLL 和主包：

```julia
using Pkg
Pkg.add(url="https://github.com/FuzzifiED/FuzzifiED_jll.jl")
Pkg.add(url="https://github.com/FuzzifiED/FuzzifiED.jl")
```

主包为 MIT；底层 Fortran 二进制通常由 `FuzzifiED_jll` 自动处理，不需要自己编译。

## 3. 最小 smoke test

```powershell
julia -e 'using FuzzifiED; println("FuzzifiED loaded")'
```

Windows PowerShell 若单引号行为受环境影响，可进入 Julia REPL 手动执行：

```julia
using FuzzifiED
println("FuzzifiED loaded")
```

随后运行本目录的最小脚本：

```powershell
julia .\fuzzified_ising_quickstart.jl
```

脚本从 `N_m=8` 开始，构造 even/odd 两个离散对称扇区，输出低能量、`<L²>` 和一个有限尺寸 `f_{σσϵ}` 估计。它是 API 入门，不是高精度论文结果。

### 本次实测记录

执行命令等价于：

```powershell
julia --threads=4 --project=. .\fuzzified_ising_quickstart.jl
```

在 Julia 1.10.11 / FuzzifiED 1.3.0 下退出码为 0，约 3.8 秒。关键输出为：

```text
configurations = 1064
even basis dimension = 188
odd basis dimension = 164
even-sector <L^2> = approximately [0, 0, 6, 6, 0, 0]
finite-size f_sigma_sigma_epsilon = 1.0117429085006657
```

`L²` 中 `10^-15` 量级的负数是浮点舍入，可视为 0。官方 `examples/tutorial_ising.jl` 也在同一环境成功运行：122570 configurations、even-sector basis dimension 16106、约 5 秒、`f_sse=1.0272246026808853`。这些数值用于验证安装/API；论文级 `Δ` 需要在 `ising_spectrum.jl` 中扫描扇区并用 stress-tensor gap 定标。

## 4. 最小 ED 工作流

FuzzifiED 的核心对象关系是：

```text
quantum-number diagonals -> Confs
off-diagonal symmetries + sector labels -> Basis
Hamiltonian terms -> Operator -> OpMat
OpMat -> GetEigensystem -> energies, eigenvectors
observable terms -> Operator/OpMat -> expectation values / matrix elements
```

### 4.1 基底与量子数

```julia
using FuzzifiED

nm = 8                 # LLL 轨道数 2s+1
nf = 2                 # Ising 两 flavour

qndiag = [
    GetNeQNDiag(nf * nm),
    GetLz2QNDiag(nm, nf),
]
confs = Confs(nf * nm, [nm, 0], qndiag)  # Ne=nm, 2Lz=0

qnoffd = [
    GetParityQNOffd(nm, nf, [2, 1], [-1, 1]),
    GetFlavPermQNOffd(nm, nf, [2, 1]),
    GetRotyQNOffd(nm, nf),
]
basis = Basis(confs, [1, 1, 1], qnoffd)
```

`Basis` 的 `[1,1,1]` 指选择的三个离散对称 eigenvalues。完整低能谱需要扫描所有相关 sector，不能只计算这个块。

### 4.2 Hamiltonian

```julia
sigma1 = [1 0; 0 0]
sigma2 = [0 0; 0 1]
sigmax = [0 1; 1 0]

terms_h = SimplifyTerms(
    GetDenIntTerms(nm, nf, 2 .* [4.75, 1.0], sigma1, sigma2) -
    3.16 * GetPolTerms(nm, nf, sigmax)
)

h_op = Operator(basis, terms_h)
h_mat = OpMat(h_op)
energies, states = GetEigensystem(h_mat, 6)
```

`2 .* [4.75,1]` 是当前官方 ED 教程所采用的 package 规范，不等于所有论文都把 `V₀,V₁` 用同样整体系数定义。

### 4.3 识别角动量

```julia
l2 = OpMat(Operator(basis, GetL2Terms(nm, nf)))
l2vals = [real(states[:,i]' * l2 * states[:,i]) for i in axes(states,2)]
```

将 `<L²>` 与 `ℓ(ℓ+1)` 比较。近简并态可能需要在简并子空间内再对角化 `L²`；完整 `SO(3)` multiplet 还应在不同 `L_z` 块中一致。

### 4.4 OPE 矩阵元

构造 `n_z` 的球谐 `ℓ=m=0` 分量：

```julia
sigmaz = [1 0; 0 -1]
density_z = GetDensityObs(nm, nf, sigmaz)
terms_nz00 = SimplifyTerms(GetComponent(density_z, 0.0, 0.0))
```

由于 `n_z` 连接 `Z₂` even/odd sector，要构造跨基底 `Operator`。一个常见有限尺寸比值是

```math
f_{\sigma\sigma\epsilon}\simeq
\langle\sigma|n^z_{00}|\epsilon\rangle/
\langle\sigma|n^z_{00}|0\rangle.
```

完整写法见随附 `fuzzified_ising_quickstart.jl` 和官方 [`tutorial_ising.jl`](https://github.com/FuzzifiED/FuzzifiED.jl/blob/main/examples/tutorial_ising.jl)。

## 5. 运行官方论文复现示例

如果需要 examples，而不是只安装 package，建议 clone 完整仓库：

```powershell
git clone https://github.com/FuzzifiED/FuzzifiED.jl.git
cd FuzzifiED.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples\tutorial_ising.jl
```

为了完全固定本次核验的示例代码，可在 clone 后执行：

```powershell
git checkout 99756e54656d316868042c340182c3c29fe49934
```

然后按目标选择：

| 目标 | 脚本 | 备注 |
|---|---|---|
| 先熟悉 API | `tutorial_ising.jl` | 单个 sector、`L²`、OPE |
| 理解底层对象 | `tutorial_ising_primitive.jl` | 更原始的构造方式 |
| 创始工作谱/共形塔 | `ising_spectrum.jl` | 默认规模可能较大；文档映射到 Table I、Fig. 4 |
| 相图 | `ising_phase_diagram.jl` | 扫描 `V₀,h` 或相关参数 |
| OPE | `ising_ope.jl` | 多 sector 和局域算符矩阵元 |
| 四点函数 | `ising_correlator.jl` | 连续角变量/相关函数 |
| entropic `F` | `ising_space_entangle.jl` | real-space cut、IQH subtraction 和外推 |
| 共形生成元 | `ising_generator.jl` | 较高级；用于 primary/descendant 判定 |
| 缺陷 CFT | `defect_spectrum.jl`, `defect_correlator.jl` | 对应后续公开实现 |

官方对照见 [examples 文档](https://docs.fuzzified.world/examples/)。先把脚本中的 `nm` 调小到 8 或 10 做环境测试，再恢复论文规模。

## 6. DMRG 安装与入口

在 Julia 中安装 weak dependencies：

```julia
using Pkg
Pkg.add(["FuzzifiED", "ITensors", "ITensorMPS", "HDF5", "KrylovKit"])
```

部分 MPO 构造示例还建议：

```julia
Pkg.add(url="https://github.com/ITensor/ITensorMPOConstruction.jl.git")
```

入口脚本：

- `examples/tutorial_ising_dmrg.jl`
- `examples/tutorial_ising_dmrg_easysweep.jl`

官方基础示例的一组 sweep 策略大致是 `maxdim=10→20→50→100→200→500`，逐步降低 noise，cutoff 约 `1e-8`。本次只核对了脚本和依赖，没有实际运行 DMRG。这套参数只适合作为起点。定量计算应继续增加 `maxdim`，并报告：

- 每个 sweep 的能量变化和最大/累积 discarded weight；
- 中链 entanglement entropy 是否稳定；
- 不同初态、noise schedule 和 cutoff 的一致性；
- excited-state projector 权重及已求低态精度；
- 小尺寸下与 ED 的能量、量子数和矩阵元一致性。

为了性能稳定，ITensor 计算常把 BLAS threads 设为 1，再按硬件开启 block-sparse threading；不要同时让多层线程过度订阅。大规模任务用 HDF5 checkpoint。

## 7. 资源预期

- `N_m=8`：适合安装/API smoke test；不用于高精度外推。
- `N_m=12`：官方 `ising_spectrum.jl` 的常见复现起点；通常仍可在工作站上做分块 ED。
- `N_m=16`：完整 Hilbert 维数约 `6.01×10^8`；必须依赖对称性分块。官方资料中的特定块可达约 `2.2×10^6` basis states、`2.1×10^8` sparse nonzeros，矩阵内存约数 GB，实际取决于 sector 和存储方式。
- `N_m≥18`：完整多 sector ED 很快进入高内存/HPC 区；优先考虑 matrix-free、DMRG 或只求少数目标 sector。

不要把“创始论文在普通笔记本完成 `N_m=16`”理解成所有 `N_m=16` 参数扫描、全 sector、多观测量都只需同等资源。

## 8. 第一次论文级复现的建议配方

### A. 谱与缩放维数

1. 用 `N_m=8` 跑通 `tutorial_ising.jl`。
2. 用 `N_m=10,12` 跑 `ising_spectrum.jl`；记录版本和每个 sector 的 basis dimension。
3. 扫描所有 `(P,Z,R_y)`，求各块最低若干态。
4. 用 `L²` 标记 `ℓ`，确认跨 `L_z` multiplet。
5. 在 even/parity-even `ℓ=2` 中识别 stress tensor，设 `Δ_T=3`。
6. 检查 `σ,ϵ,T` towers 的 descendant 间距及 null states。
7. 逐步增加 `N_m`，用 overlap 而非纯能量排序追踪 avoided crossing。

### B. `f_{σσϵ}`

1. 在 even sector 识别 `|0⟩,|ϵ⟩`，odd sector 识别 `|σ⟩`。
2. 用 `GetDensityObs` 和 `GetComponent(...,0,0)` 构造 `n_z,00`。
3. 固定 eigenvector 相位；计算矩阵元比值。
4. 用多个 `N_m` 外推。可先测试 `1/N_m`，但也应测试 irrelevant operator 和 curvature correction。
5. 与创始 OPE 论文和官方 example 输出做回归。

## 9. 常见失败及诊断

| 症状 | 常见原因 | 检查 |
|---|---|---|
| 低能量整体差一个因子 | pseudopotential/密度归一化约定不同 | 检查教程中的 `2 .* ps_pot`、半径、Pauli 轴、Hamiltonian `1/2` |
| `L²` 不是接近 `ℓ(ℓ+1)` | 近简并子空间未对角化；sector/basis 不完整 | 在简并子空间对角化 `L²`，检查 `L_z` 与离散量子数 |
| 找不到 stress tensor | 漏扫 sector、尺度未调到临界、能级身份交换 | 扫全 sector；检查 `(Z₂+, parity+, ℓ=2)` 和 descendant 结构 |
| OPE 的绝对值对、符号乱跳 | eigensolver 任意 rephasing | 固定相位基准或用相位不变量矩阵元闭环 |
| DMRG 很快“收敛”但与 ED 不同 | product 初态被困在低纠缠子流形 | 改初态，加 noise，先作用 `H`/低 bond 预热，比较 entropy |
| 激发态不正交或能量异常 | projector 权重/前态精度不足 | 改权重，提高前态 `maxdim`，直接测 overlaps |
| 随 `N_m` 漂移不能用直线拟合 | leading irrelevant exponent 不是 `1/N_m`；avoided crossing | 根据 `R^(3-Δ)` 加 correction，按 overlap 追踪态 |
| 包能加载但 DMRG 方法不存在 | weak dependency 没安装/导入或版本不兼容 | 安装并 `using ITensors, ITensorMPS, HDF5`，核对官方 compatibility 页 |

## 10. 可复现性记录模板

至少保存：

```text
Julia version:
FuzzifiED commit/version:
FuzzifiED_jll version:
ITensors / ITensorMPS versions:
BLAS vendor and thread counts:
N_m, N_e, 2L_z:
all discrete sectors:
V_l, h and overall Hamiltonian convention:
radius/observable normalization (including ObsNormRadSq, ObsMomIncr):
eigensolver method/tolerance/number of states:
DMRG sweep/maxdim/noise/cutoff/checkpoint:
critical-point tuning rule:
state matching and phase convention:
finite-size fit ansatz and fit window:
```

## 11. 官方资源

- [FuzzifiED 文档首页](https://docs.fuzzified.world/)
- [教程](https://docs.fuzzified.world/tutorial/)
- [examples 与论文结果对照](https://docs.fuzzified.world/examples/)
- [GitHub 主仓库](https://github.com/FuzzifiED/FuzzifiED.jl)
- [软件论文 arXiv:2503.00100](https://arxiv.org/abs/2503.00100)
- [ITensor 兼容性说明](https://docs.fuzzified.world/itensors/)

若官方 API 在后续版本变化，应优先查看仓库 `examples/tutorial_ising.jl` 与对应 release/commit；不要盲目把旧论文脚本和新 package 混用。
