# 用 FuzzifiED 复现 SO(5) DQCP 的 fuzzy-sphere 低能谱

本项目复现 Zheng Zhou、Liangdong Hu、Wei Zhu、Yin-Chen He 的论文：

> *SO(5) Deconfined Phase Transition under the Fuzzy-Sphere Microscope: Approximate Conformal Symmetry, Pseudo-Criticality, and Operator Spectrum*, Phys. Rev. X **14**, 021044 (2024).  
> [DOI](https://doi.org/10.1103/PhysRevX.14.021044) · [arXiv:2306.16435](https://arxiv.org/abs/2306.16435)

数值后端是周正维护的 [FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl)。本项目固定 Julia 1.10–1.12 兼容的 FuzzifiED 1.3.0，并从官方 `examples/so5_dqcp_spectrum.jl` 扩展出命令行参数、完整对称扇区标签、CSV、自动表示识别和论文 Table II 比较。

软件包的组成、版本、安装方式、核心 API 与能力边界见 [`FuzzifiED_软件包信息.md`](../../../24-mc-development/learning/dqcp_reproduction/FuzzifiED_%E8%BD%AF%E4%BB%B6%E5%8C%85%E4%BF%A1%E6%81%AF.md)。

快速导航：

- `paper_reader/paper.md`（原路径 `paper_reader/paper.md`）：DQCP 论文全文中英对照、图表就近插入和稳定来源锚点；
- [`fuzzy_sphere_论文学习路线.md`](../../../24-mc-development/learning/dqcp_reproduction/fuzzy_sphere_%E8%AE%BA%E6%96%87%E5%AD%A6%E4%B9%A0%E8%B7%AF%E7%BA%BF.md)：Wei Zhu / Yin-Chen He 奠基工作、Fitzpatrick 共形生成元与 DQCP 的阅读顺序；
- [`src/so5_dqcp_spectrum.jl`](src/so5_dqcp_spectrum.jl)：实际运行的 SO(5) 谱复现代码；
- [`O5_vector_model_下一阶段路线.md`](../../../24-mc-development/learning/dqcp_reproduction/O5_vector_model_%E4%B8%8B%E4%B8%80%E9%98%B6%E6%AE%B5%E8%B7%AF%E7%BA%BF.md)：从通用 O(N) fuzzy-sphere 模型到 O(5) spectrum、OPE、bootstrap 与多临界 CPT 的实施方案。

## 1. 已复现的结果

实测环境：Windows、Julia 1.10.12、FuzzifiED 1.3.0、FuzzifiED_jll 1.2.4+0、4 threads。

- `N_orb=7`、`N_e=14`、四 flavour；
- 物理参数 `V/U=0.8717`，代码内部因 Hamiltonian 符号约定传 `v0=-0.8717`；
- 固定 `(N_e,L_z,σ_1,σ_2)=(14,0,0,0)`，扫描 20 个离散对称扇区；
- 先用最低 `(ell=1,P=+,SO(5) rep=10)` 态固定 conserved-current 维数 `Delta_J=2`；
- 调参点给出 `Delta_stress=2.999954`，与 CFT 要求的 3 一致到约 `5e-5`；
- 12 个 Table-II 能级与论文三位小数结果的最大差为 `4.90e-4`。

| 算符 | `(ell, P, SO(5) rep)` | 本项目 | PRX Table II |
|---|---:|---:|---:|
| `I` | `(0,+,1)` | 0.000000 | 0.000 |
| `phi` | `(0,-,5)` | 0.583442 | 0.583 |
| `T` | `(0,+,14)` | 1.454625 | 1.455 |
| `J` | `(1,+,10)` | 2.000000 | 2.000 |
| `M_6pi` | `(0,-,30)` | 2.566822 | 2.567 |
| `S` | `(0,+,1)` | 2.894490 | 2.894 |
| stress tensor | `(2,+,1)` | 2.999954 | 3.000 |
| unnamed | `(1,-,35)` | 3.029999 | 3.030 |
| unnamed | `(1,+,10)` | 3.175989 | 3.176 |
| unnamed | `(2,+,14)` | 3.314960 | 3.315 |
| `M_8pi` | `(0,+,55)` | 3.887023 | 3.887 |
| `S_minus` | `(0,-,1)` | 5.373287 | 5.373 |

结果文件：

- `results/so5_nm7_spectrum.csv`：去除离散扇区重复后的物理能级；
- `results/so5_nm7_spectrum_sector_states.csv`：保留全部扇区标签的原始状态；
- `results/so5_nm7_spectrum.svg` / `.png`：按球面自旋、SO(5) 表示和 parity 绘制的谱；
- `results/table2_comparison.csv` / `.png`：本次结果与论文 Table II 的逐项比较。

## 2. 物理目标

传统 Landau 理论用“对称性破缺模式”分类连续相变；Néel 反铁磁与 valence-bond solid (VBS) 破坏不同对称性，因此它们之间的直接连续相变需要 deconfined quantum criticality (DQCP) 这一超越 Landau 的机制。

论文研究的问题更尖锐：`SO(5)` 对称 DQCP 究竟是

1. 真正的幺正 3D CFT；
2. 连续但不共形的固定点；
3. 没有真实固定点、却在附近 complex fixed points 阴影下缓慢 RG walking 的 pseudo-critical 弱一阶相变？

fuzzy sphere 把空间放在 `S^2`、时间放在 `R`，并用球面最低 Landau 能级 (LLL) 的有限个轨道作保持精确 `SO(3)` 的 UV 截断。径向量子化的 state–operator correspondence 给出

```math
E_k-E_0 = v_R Delta_k/R.
```

所以低能本征态直接对应 CFT 局域算符；`L^2=ell(ell+1)` 给空间自旋，`SO(5)` 二次 Casimir 给 flavour representation。一个有限多体 Hamiltonian 的谱因此变成一台“算符显微镜”。

本项目复现的是这台显微镜最核心的一步：构造谱、识别 conserved current 与 stress tensor，并恢复论文的低能 operator content。单个 `N_orb=7` 谱本身不能证明 pseudo-criticality；后者还需要多个尺寸和多个 `V/U` 下跟踪最低 singlet `Delta_S` 的漂移。

## 3. 模型

四 flavour fermion 在球面 LLL 上组成 `Sp(2)` fundamental；物理玻色 sector 的全局对称性是 `SO(5)=Sp(2)/Z_2`。实空间相互作用可写成

```math
H = \int d^2r_1 d^2r_2\left[
U(r_{12})n(r_1)n(r_2)-\frac{V(r_{12})}{2}\Delta^\dagger(r_1)\Delta(r_2)
\right],
```

其中 `Delta=Psi^T J Psi`，`J` 是辛形式。取 delta-function 相互作用后只剩相对角动量 `l=0` 的 Haldane pseudopotential。`N=1` 时，半填充条件是

```math
N_e=2N_{orb}.
```

项目中的 `GetDenIntTerms(...,[1.0]) + GetPairIntTerms(...,[-0.8717],Omega)` 正好实现论文的 `+U n n - V Δ†Δ`。因此 CLI 里的 `v0` 是包内部有符号参数：论文的正 `V/U` 对应负 `v0`。

## 4. 安装与运行

### 4.1 安装 Julia

建议安装 Julia 1.10 LTS、1.11 或 1.12。Windows 可使用 Julia 官方安装器或 `juliaup`。确认：

```powershell
julia --version
```

### 4.2 一键运行

在本目录执行：

```powershell
.\run.ps1
```

若 Julia 或 Python 不在 PATH：

```powershell
.\run.ps1 -Julia 'C:\path\to\julia.exe' -Python 'C:\path\to\python.exe'
```

脚本会执行 `Pkg.instantiate()`、跑 ED、写 CSV、生成无额外依赖的 SVG；若 Python 环境有 matplotlib，还会生成 Table-II PNG 比较图。

`-Nm` 取 6–10 时，脚本会自动使用论文逐尺寸 tuned `v0`；也可以显式传入 `-V0`、`-Calibrate current|stress` 和 `-Threads`。只有精确的 `Nm=7, V0=-0.8717, calibrate=current` 组合会生成 Table-II 对照图，避免把其他尺寸误标成 Table-II 复现。

### 4.3 分步运行

```powershell
julia --project=. -e 'using Pkg; Pkg.instantiate()'

julia --threads=4 --project=. .\src\so5_dqcp_spectrum.jl `
  --nm=7 --states=10 --v0=-0.8717 --calibrate=current `
  --out=.\results\so5_nm7_spectrum.csv

python .\scripts\plot_spectrum.py `
  .\results\so5_nm7_spectrum.csv `
  .\results\so5_nm7_spectrum.svg

python .\scripts\extract_table2.py `
  .\results\so5_nm7_spectrum.csv `
  .\results\table2_comparison.csv `
  --plot=.\results\table2_comparison.png
```

官方上手示例采用近似参数 `V/U=0.9` 并强制 stress tensor 为 3。要复现这个口径：

```powershell
julia --threads=4 --project=. .\src\so5_dqcp_spectrum.jl `
  --nm=7 --states=10 --v0=-0.9 --calibrate=stress `
  --out=.\results\so5_nm7_official_quickstart.csv
```

## 5. 代码逐段说明

### 5.1 量子数与 configurations

```julia
qnd = [
    GetNeQNDiag(no),
    GetLz2QNDiag(nm, nf),
    GetFlavQNDiag(nm, nf, Dict(1 => 1, 3 => -1)),
    GetFlavQNDiag(nm, nf, Dict(2 => 1, 4 => -1), 2),
]
cfs = Confs(no, [ne, 0, 0, 0], qnd)
```

这一步把未约束的 bitstring Hilbert space 限制到固定粒子数、`L_z=0` 和两个 `SO(5)` Cartan charges 为零的 sector。实测 `N_orb=7` 仍有 237,884 个 configurations。

### 5.2 离散对称性分块

`qnf` 中五个 `QNOffd` 依次编码 particle-hole `P`、两个 flavour Weyl reflection、交换两对 flavour 的变换，以及球面绕 `y` 轴的 `pi` 旋转 `R_y`。程序扫描 `2×5×2=20` 个合法 sector。最大基底块约 15,040 维，因此稀疏 ED 可以在普通电脑上完成。

`X=0` 不是“本征值为零”，而是 FuzzifiED 中“不施加该投影”的特殊写法；五组 `(Z1,Z2,X)` 也不是随意少算了组合，而是处理不全对易的 flavour transformations 所需的一组合法分块。

### 5.3 Hamiltonian

```julia
omega = [i - j == nf / 2 ? 1 : 0 for i in 1:nf, j in 1:nf]
h_terms = SimplifyTerms(
    GetDenIntTerms(nm, nf, [u0]) +
    GetPairIntTerms(nm, nf, [v0], omega)
)
```

`omega` 只显式保存辛形式的一个三角块；FuzzifiED 的 fermionic antisymmetrization 会补全所需结构。不要直接换成完整 `J` 而不检查系数，否则可能 double count。

### 5.4 ED 与量子数测量

每个 sector 中：

```julia
hmat = OpMat(Operator(basis, h_terms))
energies, states = GetEigensystem(hmat, nstates)
l2mat = OpMat(Operator(basis, GetL2Terms(nm, nf)))
c2mat = OpMat(Operator(basis, GetC2Terms(nm, nf, :Sp)))
```

`GetEigensystem` 通过 Fortran/ARPACK 求低能本征对。代码再计算每个态的 `<L^2>` 和 `<C_2>`，映射为：

| `C_2[Sp(2)]` | `SO(5)` rep |
|---:|---:|
| 0 | 1 |
| 2 | 5 |
| 3 | 10 |
| 5 | 14 |
| 6 | 35 |
| 8 | 35-prime |
| 9 | 30 |
| 14 | 55 |

### 5.5 能标

论文 Table II 的口径是：

1. 取最低 `(ell=1,P=+,C_2=3)` 态为 `SO(5)` current，固定 `Delta_J=2`；
2. 对每个尺寸调 `V/U`，使最低 `(ell=2,P=+,C_2=0)` stress tensor 满足 `Delta=3`。

因此默认值是 `N_orb=7, V/U=0.8717, calibrate=current`。论文明确列出的逐尺寸 tuned values 为：

| `N_orb` | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|
| `V/U` | 0.8617 | 0.8717 | 0.8904 | 0.9150 | 0.9437 |

论文的 OPE 外推窗口还包含 `N_orb=5`，但未列出该尺寸的耦合。本项目通过求解
`Delta_stress(V/U)=3` 重建得到 `N_orb=5, V/U=0.86429`；它属于本地调谐结果，
不会误标为论文表格中的原始参数。

要跑 `N_orb=8` Table-II 点，将参数改为 `--nm=8 --v0=-0.8904`；内存和时间会显著增加。

## 6. 如何解释主要能级

- `phi`：最低 parity-odd `SO(5)` vector，是统一 Néel/VBS 的五分量 order parameter。
- `T`：最低 parity-even `SO(5)` symmetric-traceless rank-2 tensor，是把系统调向 Néel–VBS 相变方向的 relevant perturbation。
- `J`：`SO(5)` conserved current；在 3D CFT 中必须有 `Delta_J=2`。
- stress tensor：空间自旋 2、SO(5) singlet；3D CFT 中必须有 `Delta=3`。
- `S`：最低非平凡 parity-even singlet。论文观察其随尺寸从略 irrelevant 向 relevant 漂移，这是 pseudo-criticality 的核心证据之一。
- `M_6pi`：`Delta≈2.57<3`，在三重旋转对称晶格上可 relevant；论文据此认为该 SO(5) DQCP 不能直接描述 honeycomb Néel–VBS 转变。
- `M_8pi`：`Delta≈3.89>3`，与 square-lattice/C4 情形的稳定性相容。
- `S_minus`：最低 parity-odd singlet，`Delta≈5.37`，高度 irrelevant。

## 7. 复现的边界

本项目准确复现了 `N_orb=7` Table-II 低能谱，但不能单独证明 DQCP 是弱一阶：

- 有限尺寸的共形塔只是近似；论文数据仍与幺正 conformal-bootstrap bounds 存在张力。
- real Hermitian Hamiltonian 没有直接求出 complex fixed points，只看到其在实参数空间的可能“shadow”。
- pseudo-critical 解释很有力，但论文也不能完全排除真实 fixed point 附近多个 irrelevant operators 造成的异常漂移。
- 最大论文规模 `N_orb=10` 的一个大 sector 求 50 态报告约 96.7 GB 内存、7075 s、40 核 CPU；不适合普通电脑。
- 官方脚本只产生 levels，不自动完成所有 primary/descendant tower 的判定。Fitzpatrick–Fardelli–Katz 的 `K` / `K^dagger K` 方法是后续升级方向。

配置数随尺寸增长很快：`N_orb=6,7,8,9,10` 约为 `23,096`、`237,884`、`2,594,212`、`29,549,824`、`348,468,960`。建议先在 `N_orb<=7` 开发和回归，再把 `N_orb>=8` 交给大内存机器。

## 8. 测试

```powershell
julia --compiled-modules=no --project=. .\test\runtests.jl
```

测试覆盖 `L^2→ell`、Casimir→representation 映射，并要求预计算的 12 个 Table-II 能级最大误差小于 `5e-4`。

## 9. 下一步

1. 扫 `N_orb=5,6,7` 与多组 `V/U`，复现最低 singlet `Delta_S` 的 drift；
2. 自动组织 `phi`、`T`、`J` 的 primary/descendant towers，检查近整数间隔；
3. 构造局域 order-parameter density，提取 DQCP OPE 系数；
4. 把 Fitzpatrick–Fardelli–Katz 的 conformal-generator 判据接到 SO(5) 稠密谱中；
5. 另立 `O(5)` Wilson–Fisher 项目，先从 `O(3)` 模型推广 spectrum/OPE，再接 bootstrap 与 conformal perturbation theory 研究 multicriticality。
