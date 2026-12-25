# 朱伟等人创建和发展的 quantum fuzzy-sphere 技术：理论、数值与开源生态

> 调研截止：2026-08-17。本文中的“朱伟”指西湖大学 Wei Zhu（ORCID 0000-0001-5628-686X）。书目以 arXiv 版本史、期刊落地页、DOI 元数据和作者/项目仓库交叉核验；近期预印本的结论应随正式发表继续更新。

## 0. 结论摘要

最准确的历史表述是：**朱伟（Wei Zhu）、Yin-Chen He 及合作者并未发明数学上的 fuzzy sphere；他们在 2022–2023 年创建了“用球面最低 Landau 能级（LLL）作为保持精确旋转对称性的有限 UV 截断，并结合径向量子化，从多体能谱和矩阵元提取 3D CFT 数据”的现代 quantum fuzzy-sphere 技术路线。** 数学前史包括 Haldane 球面量子霍尔几何、Madore 的非交换 fuzzy sphere、Cardy 的圆柱谱与临界指数关系，以及 Ippoliti 等人的 Landau-level 临界点正则化。

这一路线的重要性不只是“又一种算临界指数的方法”。它把有限尺寸量子多体计算直接组织在 CFT 最自然的几何 `S² × R` 上：

- 球面低能态对应局域算符；能隙对应缩放维数；角动量对应 Lorentz spin；
- primary 及其 descendants 在谱中形成近整数间隔的共形塔；
- 局域微观算符的态间矩阵元给出 OPE 系数；还可进一步求四点函数、缺陷/边界 CFT 数据和纠缠 `F`；
- 有限 cutoff 下保持精确 `SO(3)`，避免球面晶格的配位缺陷。

截至调研日，最成熟的开源入口是 [FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl)（Julia、MIT；[文档](https://docs.fuzzified.world/)）。它由 Zheng Zhou 主导，文档致谢 Wei Zhu、Yin-Chen He 的建议和贡献，应称为**作者合作圈/社区的后续通用软件**，而不是朱伟个人仓库或 2023 PRX 的原始源码。未找到创始论文的论文专属公开仓库。

## 1. 原创范围与理论谱系

| 时间 | 理论或技术成分 | 与现代方案的关系 |
|---|---|---|
| 1983 | [Haldane 球面量子霍尔几何](https://doi.org/10.1103/PhysRevLett.51.605) | 球心磁单极、有限简并 Landau 能级、精确 `SO(3)` 和 Haldane pseudopotential |
| 1985 | [Cardy：任意维圆柱几何上的有限尺寸标度](https://doi.org/10.1088/0305-4470/18/13/005) | 奠定 `S^(d-1) × R` 能谱读取缩放维数的基础 |
| 1992 | [Madore, *The fuzzy sphere*](https://doi.org/10.1088/0264-9381/9/1/008) | 用有限维矩阵代替球面坐标/函数代数的非交换几何语言 |
| 2018 | [Ippoliti et al.：Landau-level regularization](https://arxiv.org/abs/1810.00009) | 提出用 Landau 能级态密度正则化 2+1D 临界点，避免空间晶格缺陷 |
| 2022–2023 | [Zhu et al., PRX 13, 021009](https://doi.org/10.1103/PhysRevX.13.021009) | 首次系统结合 LLL fuzzy sphere、3D Ising 临界模型和球面态–算符对应，解析完整共形塔 |

因此，推荐在论文、报告或项目文档中写：

> Zhu–He 等人开创并发展了面向 2+1D 量子临界现象和 3D CFT 的 quantum fuzzy-sphere regularization program。

不建议无修饰地写“朱伟发明了 fuzzy sphere”。Yin-Chen He、朱伟的 2026 作者综述 [*A Fuzzy Sphere Journey in Critical Phenomena*](https://doi.org/10.1146/annurev-conmatphys-031424-020256) 是当前最合适的总览。

## 2. 为什么 LLL 是 fuzzy sphere

在半径 `R` 的球心放磁单极，总磁通为 `4πs`，其中 `2s ∈ Z`。球面单粒子第 `n` 个 Landau 能级的简并度为 `2s + 2n + 1`。只保留 LLL (`n = 0`) 后，有

```math
N_m = 2s+1, \qquad m=-s,-s+1,\ldots,s,
```

这些 monopole-harmonic 轨道整体构成 `SO(3)` 的 spin-`s` 不可约表示。轨道指标 `m` 不是格点位置；每个轨道都是延展在球面上的波函数。

令 `P_LLL` 为 LLL 投影。单位球面坐标投影为有限矩阵 `X^μ=P_LLL x^μ P_LLL`，满足

```math
[X^\mu,X^\nu]=\frac{i}{s+1}\epsilon^{\mu\nu\rho}X_\rho,
\qquad X_\mu X^\mu=\frac{s}{s+1}\mathbf 1.
```

这就是 fuzzy `S²` 的坐标代数。有限 `s` 时坐标不对易，`s→∞` 时对易子消失。等价地，`(2s+1)×(2s+1)` 矩阵函数只含 `0≤ℓ≤2s` 的球谐成分：它是**保持精确旋转对称性的谱截断**，而不是把球面切成有限个空间格点。

一个容易误解的细节是：微观带电费米子的 guiding-center 坐标是 fuzzy 的，但临界 Ising 场由电中性的密度双线性构成；目标 IR 理论仍是普通、局域、交换的 CFT。有限 cutoff 引入的短程非交换性/非局域性应在 `s→∞` 消失。

## 3. 从多体能谱到 CFT 数据

平直欧氏空间经径向量子化映到圆柱 `S^(d-1)×R_τ`。尺度生成元变成圆柱 Hamiltonian。对 3D CFT，局域算符与 `S²` 上的态一一对应：

```math
|\mathcal O\rangle \longleftrightarrow \mathcal O(0),
\qquad E_i-E_0=\frac{v}{R}\Delta_i.
```

由此得到一套直接的数值字典：

| 多体计算量 | CFT 含义 |
|---|---|
| 能隙 `E_i-E_0` | 缩放维数 `Δ_i`，但需去掉非普适的 `v/R` |
| 球面总角动量 `ℓ` | 3D 算符的 Lorentz spin |
| 离散 `Z₂`、particle-hole、parity 等量子数 | 算符的内部对称性和宇称扇区 |
| 同一 primary 上方的整数间距能级 | `P_μ` 产生的 conformal descendants |
| 缺失的守恒流/应力张量后裔 | conformal null-state 检验 |
| 局域微观算符的态间矩阵元 | 归一化后的 OPE 系数 |

微观速度未知。创始工作通常用应力张量 `T_{μν}` 标定：它在任意局域 3D CFT 中都有 `ℓ=2, Δ_T=3`，所以

```math
\Delta_i=3\frac{E_i-E_0}{E_T-E_0}.
```

可靠分析不能只看几个能级是否接近已知 `Δ`。还应同时检查 `SO(3)` multiplet、descendant 的整数间距、守恒算符的 null descendants、所有离散对称扇区是否无遗漏，以及不同系统尺寸的漂移。

## 4. 3D Ising 的显微模型

创始方案在 LLL 中放两种 flavour 的费米子，取整数填充 `N_e=N_m=2s+1`。场算符展开为

```math
\psi_a(\Omega)=\sum_{m=-s}^{s}\Phi_m^*(\Omega)c_{m,a}.
```

相互作用可写成密度通道和横向 flavour polarization：

```math
H=\frac12\!\int\!d\Omega_a d\Omega_b\,U(\Omega_a,\Omega_b)
\big[n^0(\Omega_a)n^0(\Omega_b)-n^z(\Omega_a)n^z(\Omega_b)\big]
-h\!\int\!d\Omega\,n^x(\Omega).
```

短程旋转不变作用用 Haldane pseudopotential 参数化。原始 Ising 实现保留相对角动量 `l=0,1` 的 `V₀,V₁`。小 `h` 为量子霍尔 Ising 铁磁态，大 `h` 为顺磁态，中间是 2+1D Ising 临界点。常见改进参数是 `V₀=4.75, V₁=1, h≈3.16`。

这里有一个重要复现陷阱：不同论文和代码对密度算符、Pauli 轴、球半径以及 pseudopotential 的整体系数约定不完全相同。FuzzifiED 的 ED 教程内部使用 `2 .* [4.75,1]`，DMRG 示例又有基底旋转/轴交换。不要只凭参数数字判断实现相同；至少用一组已知的低能谱、`Δ_T=3` 和 `f_{σσϵ}` 做规范回归测试。

## 5. 朱伟合作线的发展里程碑

以下将“朱伟署名的主线”与更广泛社区扩展分开。

| 阶段 | 代表工作 | 新增能力 |
|---|---|---|
| 2022–2023 奠基 | [3D Ising 态–算符对应](https://arxiv.org/abs/2210.13482) | `N_m≤16` 的低能谱组织为完整共形塔；识别 13 个 parity-even、2 个新 parity-odd primaries |
| 2023 算符代数 | [OPE 系数](https://doi.org/10.1103/PhysRevLett.131.031601) | 由局域算符矩阵元提取 13 个低能 OPE 系数 |
| 2023 相关函数 | [四点函数](https://doi.org/10.1103/PhysRevB.108.235123) | 连续角度/cross-ratio 上计算四点函数并检验 crossing |
| 2023–2024 DQCP | [SO(5) DQCP](https://doi.org/10.1103/PhysRevX.14.021044) | 非 Landau 临界性、近似共形结构和伪临界解释 |
| 2024 缺陷 | [3D Ising 磁性线缺陷](https://doi.org/10.1038/s41467-024-47978-y)；[勘误](https://doi.org/10.1038/s41467-024-52959-2) | defect primaries、displacement operator、bulk–defect OPE |
| 2024 QMC | [sign-free fuzzy-sphere QMC](https://doi.org/10.21468/SciPostPhysCore.7.2.028) | 通过额外 `SU(2)` layer 构造 projector AFQMC |
| 2024 连续对称性 | [`O(3)` Wilson–Fisher bilayer](https://doi.org/10.1103/PhysRevB.110.115113) | 守恒流、应力张量和高阶 `O(3)` 张量算符 |
| 2025 RG/纠缠 | [3D Ising entropic `F`](https://doi.org/10.1103/PhysRevB.111.155151) | 球冠纠缠和 `F`-theorem；得到 `F_Ising=0.0612(5)` |
| 2025–2026 新普适类 | [3D Potts](https://arxiv.org/abs/2501.14320)、[`SO(5)→O(4)` 算符流](https://arxiv.org/abs/2507.01322)、[临界 Majorana](https://arxiv.org/abs/2509.08036)、[superconformal Ising](https://arxiv.org/abs/2512.25054) | 伪临界、拓扑相变、费米算符与超对称方向 |
| 2026 高维 | [fuzzy `S³`](https://arxiv.org/abs/2607.11371) | 从 3D CFT 推广到 3+1D 临界点/4D CFT |

对 `SO(5)` DQCP 必须保留学术谨慎：fuzzy-sphere 数据显示相关 singlet 和高质量近似共形结构，但“邻近复固定点导致的伪临界”与“幺正多临界 fixed point”等 RG 解释截至调研日仍有争论。

## 6. 社区扩展的版图

这套方法已从朱伟合作线扩展成一个社区平台：

- **几何对象**：bulk `S²` → line defect → fuzzy hemisphere/BCFT → crosscap/`RP³` → noncommutative circle → fuzzy `S³`；
- **CFT 数据**：谱 → OPE → 四点函数 → 显式 `P,K` 共形生成元 → crosscap coefficients；
- **普适类**：Ising → `O(N)`/cubic → Potts → Yang–Lee/free scalar → DQCP/WZW → gauge-matter、fermionic 和 superconformal CFT；
- **数值方法**：ED → DMRG/MPS → sign-free AFQMC → conformal perturbation theory 和 multi-target DMRG；2026 年开始出现实时 Kibble–Zurek 动力学。

值得优先阅读的非朱伟主导方法扩展包括：

- [Fardelli–Fitzpatrick–Katz：构造 IR 共形生成元](https://arxiv.org/abs/2409.02998)；
- [Läuchli et al.：ED、MPS 与 conformal perturbation theory](https://arxiv.org/abs/2504.00842)；
- [Hao–Zhu–Qi：multi-target DMRG](https://arxiv.org/abs/2601.18648)；
- [Zhou–Zou：fuzzy hemisphere 上的 3D Ising surface CFT](https://arxiv.org/abs/2407.15914)；
- [Voinea et al.：用 anyons 正则化 3D CFT](https://arxiv.org/abs/2411.15299)。

## 7. 数值路线及能力边界

### 7.1 精确对角化（ED）

两 flavour、半填充时共有 `2N_m` 个 fermion modes，未分块 Hilbert 维数为

```math
\binom{2N_m}{N_m}; \qquad N_m=16 \Rightarrow 601{,}080{,}390.
```

实际流程是：bitstring 基底 → 固定 `N_e, L_z` → 按 particle-hole、flavour `Z₂`、`R_y(π)` 等分块 → 构造稀疏矩阵或 matrix-free `H·v` → ARPACK/Arnoldi 求各块低能态 → 用 `L²` 识别完整 `SO(3)` spin。

ED 的优势是完整低能谱、精确量子数、直接矩阵元和可审计的 primary/descendant 匹配；代价是指数增长。创始工作到 `N_m≤16`。2025 独立复现到 `N_m=18` 时最大块约 `1.13×10^8`，`N_m=20` 约 `1.5×10^9`，并遭遇索引/ARPACK 限制。

### 7.2 DMRG/MPS

将 `2N_m` 个轨道按 `m` 和 flavour 排成一维链，用量子数保存 `N_e,L_z,Z₂`，把长程四费米项转成 MPO。DMRG 可把 ground state、矩阵元、纠缠和部分低激发推进到 `N_m≈24–48`，具体上限依 observable 和目标态而变。multi-target DMRG 已在 `N_m=32`、`D_max=10000`、discarded weight `<10^-8` 的条件下同时求 24 个低能态。

主要瓶颈不是轨道链长度本身，而是球面实空间切口长度及中链纠缠随约 `√N_m` 增长；激发态、投影态和近简并态更困难。必须监控 sweep 后的能量、entropy、discarded weight，改变初态/噪声/投影权重，并在小 `N_m` 与 ED 交叉验证。

### 7.3 projector AFQMC

2024 的 sign-free QMC **不是直接对原始两-flavour Ising Hamiltonian 做无符号采样**。作者增加 `SU(2)` layer，形成四 flavour 模型，通过 particle-hole 与 layer 结构消除符号问题；它与原模型同属 3D Ising universality class，但临界参数和有限尺寸修正不可直接比较。

QMC 通过虚时关联函数的长时指数提取特定量子数扇区中、与所选算符有 overlap 的最低 pole，不能像 ED 一样自动给出完整低能谱。该 fuzzy density 算符非局域，论文估计成本约 `N_m^4`；还需控制 projector length、Trotter 步长、多指数拟合窗、信噪比和 layer 非 singlet gap。基础 [ALF 框架](https://github.com/ALF-QMC/ALF) 开源，但截至调研日未核实论文专用 fuzzy-sphere 四-flavour输入/补丁已公开；FuzzifiED 明确支持的是 ED/DMRG，不是 QMC。

## 8. 从谱到具体观测量

### 缩放维数与共形塔

建议逐扇区从最低未归类态开始，把它作为候选 primary，生成其标量/旋量 descendants 的允许 `(Δ,ℓ,parity)`，与数值谱匹配，再删除整座 tower。守恒流和应力张量应缺失 contracted descendants。近简并和 avoided crossing 时，应以态重叠、量子数和生成元矩阵元追踪身份，不能只按能量排序。

### OPE 系数

若微观 `n_z` 的 leading IR operator 是 `σ`，一个常用标量比值是

```math
f_{\sigma\sigma\epsilon}\simeq
\frac{\langle\sigma|n^z_{00}|\epsilon\rangle}
     {\langle\sigma|n^z_{00}|0\rangle}.
```

leading 污染常来自 `□σ`，因此该比值常有 `R^-2∼N_m^-1` 修正；但不是所有 OPE 都服从简单 `1/N_m`。不同 irrelevant operators 会给 `N_m^{(3-Δ)/2}`，曲率还给 `R^-2` 修正。off-diagonal OPE 的符号会受 eigensolver 任意相位影响，需固定 eigenvector phase 或报告相位不变量组合。

### entropic `F`

3D 的 `F` 是球面自由能/纠缠常数意义的 central-charge analogue，不是 2D Virasoro `c`。LLL 的 real-space cap cut 需要减去整数 QH regulator，并用 leading irrelevant exponent 外推。纯 orbital cut 得到的常数不是 continuum `F`；IQH regulator 外推到 `F=0` 是关键自检。

## 9. 开源代码盘点

| 项目 | 定位 | 许可/状态 | 建议 |
|---|---|---|---|
| [FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl)；[文档](https://docs.fuzzified.world/)；[软件论文](https://arxiv.org/abs/2503.00100) | 通用 Julia ED；通过 ITensor 做 DMRG；大量论文复现例 | MIT；活跃维护；源码 `main` 于调研日为 1.3.0 | **首选入口；本次已实测安装、官方 Ising 教程和最小 ED** |
| [FuzzifiED_Fortran](https://github.com/FuzzifiED/FuzzifiED_Fortran) | 基底、算符和 ARPACK 后端 | MIT | `Pkg.add("FuzzifiED")` 会通过 JLL 自动安装，通常不用单独操作 |
| [FuzzifiED_jll.jl](https://github.com/FuzzifiED/FuzzifiED_jll.jl) | 跨平台二进制包装 | 基础设施 | 不作为独立复现包 |
| [mankai-chow/fuzzy_sphere_dmrg](https://github.com/mankai-chow/fuzzy_sphere_dmrg) | Zheng Zhou 早期 DMRG 原型 | 已归档；无许可证/README | 仅考古参考，不建议新项目依赖 |
| [Rychkov CPT notebook](https://github.com/Slava-Rychkov/conformal-perturbation-theory-for-fuzzy-sphere) | 2025 ED/MPS/CPT 论文的 Mathematica companion | 无许可证 | 复现解析 CPT 推导，不是 Hamiltonian solver |
| [fuzzy-ising-vqe](https://github.com/andstergiou/fuzzy-ising-vqe) | 第三方 PennyLane/OpenFermion VQE/VQD 扩展 | MIT，Python | 适合量子算法，不是通用 fuzzy-sphere 包 |
| [fuzzy-cubic](https://github.com/andstergiou/fuzzy-cubic) | 第三方 cubic CFT 的 ED/DMRG 论文代码 | Julia；仓库许可标注需再确认 | 适合复现 cubic CFT，不作为入门 |
| [ALF](https://github.com/ALF-QMC/ALF) | 通用开源 AFQMC 框架 | 开源 | fuzzy-sphere QMC 模型专用输入尚未核实公开 |

创始 PRX、OPE、四点函数等论文未找到各自的论文专属公开源码。当前公开复现入口是后来的 FuzzifiED 示例。Nature Communications 缺陷论文的 code availability 写明原始代码需向通讯作者索取；FuzzifiED 的 defect 示例是后续公开实现，不是原始 ITensor C++ 代码发布。

本次在 Windows 便携 Julia 1.10.11、4 threads 下固定安装 FuzzifiED 1.3.0/FuzzifiED_jll 1.2.4+0：官方 `tutorial_ising.jl` 约 5 秒完成，得到预期的 `L²=0,6,20` 扇区和 `f_sse=1.0272246026808853`；随附 `N_m=8` quickstart 约 3.8 秒完成，退出码 0，得到 `f_{σσϵ}=1.0117429085006657`。这些只是安装/API smoke test；DMRG 未实跑，论文精度仍需更大尺寸、全扇区和有限尺寸外推。

## 10. FuzzifiED 能复现什么

[官方 examples 对照页](https://docs.fuzzified.world/examples/)明确给出：

| 示例 | 对应结果 |
|---|---|
| `ising_spectrum.jl` | 创始工作 Table I、Fig. 4 的谱/共形塔 |
| `ising_phase_diagram.jl` | 创始工作 Fig. 3 的相图 |
| `ising_ope.jl` | OPE 论文 Fig. 2、Table I |
| `ising_correlator.jl` | 四点函数论文 Figs. 1c、2a |
| `ising_space_entangle.jl` | `F`-function 论文 Fig. 3 |
| `defect_spectrum.jl`、`defect_correlator.jl` | 缺陷谱、关联函数/OPE |

还包括 Ising 共形生成元、表面临界、`O(3)`、`SO(5)`、`Sp(3)`、Potts、Yang–Lee、free scalar/Majorana 等示例。“复现”通常指重算某张图/表背后的谱或矩阵元，不等于一键重建论文全部大规模 DMRG 数据、绘图版式和系统误差分析。

## 11. 推荐学习和复现路径

1. 先读 [2026 作者综述](https://arxiv.org/abs/2607.01310)，建立 LLL、state–operator correspondence 和应用地图。
2. 精读 [PRX 2023 创始论文的最新 arXiv 版本](https://arxiv.org/abs/2210.13482)；v3 修正了早期 Hamiltonian 的 `1/2`、LLL 投影约定和 pseudopotential typo。
3. 安装 FuzzifiED，从 `N_m=8` 的 ED quickstart 开始；再运行官方 `tutorial_ising.jl`。
4. 跑 `ising_spectrum.jl`，确认量子数分块、`L²`、stress tensor 标尺和共形塔。
5. 跑 `ising_ope.jl`，理解局域算符归一化和有限尺寸外推。
6. 需要更大体系或纠缠时再进入 ITensor DMRG；始终先做小尺寸 ED–DMRG 回归。
7. 研究有限尺寸精度时，加入 [ED/MPS/CPT 论文](https://arxiv.org/abs/2504.00842)；研究 primary 自动识别时，再读共形生成元工作。

## 12. 最低限度的数值 QA 清单

- 同一 `ℓ` multiplet 在不同 `L_z` 块简并，且 `<L²>≈ℓ(ℓ+1)`；
- `T`/守恒流的 null descendants 正确缺失；descendant 间距接近整数；
- 所有离散对称扇区均被扫描，没有“只算一个块却声称完整谱”；
- 小 `N_m` 的 ED 和 DMRG 能量、量子数、矩阵元一致；
- 记录 Julia/FuzzifiED/ITensor 版本、`ObsNormRadSq`、`ObsMomIncr`、半径与 pseudopotential 规范；
- DMRG 报告 max bond dimension、discarded weight、energy/entropy sweep 收敛及初态敏感性；
- 临界点和 CFT 数据用多尺寸；同时测试 irrelevant-operator 与 curvature correction，而非机械线性 `1/N_m`；
- avoided crossing 用 overlap/量子数追踪；OPE 固定 eigenvector phase；
- 纠缠 `F` 做 IQH 零常数校验；QMC 做 `β`、`Δτ`、拟合窗和 operator-overlap 检查。

## 13. 精选书目

### 入门与创始

1. Y.-C. He and W. Zhu, [*A Fuzzy Sphere Journey in Critical Phenomena*](https://doi.org/10.1146/annurev-conmatphys-031424-020256), *Annu. Rev. Condens. Matter Phys.* **17**, 1–25 (2026).
2. W. Zhu et al., [*Uncovering Conformal Symmetry in the 3D Ising Transition*](https://doi.org/10.1103/PhysRevX.13.021009), *PRX* **13**, 021009 (2023).

### 方法

3. L. Hu, Y.-C. He, W. Zhu, [OPE coefficients](https://doi.org/10.1103/PhysRevLett.131.031601), *PRL* **131**, 031601 (2023).
4. C. Han et al., [four-point correlators](https://doi.org/10.1103/PhysRevB.108.235123), *PRB* **108**, 235123 (2023).
5. J. S. Hofmann et al., [fuzzy-sphere QMC](https://doi.org/10.21468/SciPostPhysCore.7.2.028), *SciPost Phys. Core* **7**, 028 (2024).
6. L. Hu, W. Zhu, Y.-C. He, [entropic `F`](https://doi.org/10.1103/PhysRevB.111.155151), *PRB* **111**, 155151 (2025).
7. Z. Zhou, [*FuzzifiED: Julia package for numerics on the fuzzy sphere*](https://arxiv.org/abs/2503.00100) (2025).

### 重要扩展

8. Z. Zhou et al., [`SO(5)` DQCP](https://doi.org/10.1103/PhysRevX.14.021044), *PRX* **14**, 021044 (2024).
9. L. Hu, Y.-C. He, W. Zhu, [conformal defects](https://doi.org/10.1038/s41467-024-47978-y), *Nat. Commun.* **15**, 3659 (2024).
10. C. Han, L. Hu, W. Zhu, [`O(3)` Wilson–Fisher](https://doi.org/10.1103/PhysRevB.110.115113), *PRB* **110**, 115113 (2024).
11. A. M. Läuchli et al., [ED, MPS and CPT](https://doi.org/10.21468/SciPostPhys.19.3.076), *SciPost Phys.* **19**, 076 (2025).
12. X. Meng, L. Hu, W. Zhu, [fuzzy three-sphere regularization](https://arxiv.org/abs/2607.11371) (2026).

---

本报告把“事实”（论文、代码和文档明确支持）与“研究判断”（例如对有限尺寸可推广性和 RG 解释的评价）尽量分开。若用于论文引用，建议再次核对相应 DOI 落地页及 arXiv 最新版本。
