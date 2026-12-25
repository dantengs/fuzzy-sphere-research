# 下一阶段：O(5) Wilson–Fisher fuzzy sphere、OPE、bootstrap 与多临界 CPT

## 结论先行

这个项目可行，但不应简单理解为“把 `o3_wf_spectrum.jl` 中的 3 改成 5”。最直接的起点是 Guo、Zhou、Wei、He 的任意 `O(N)` fuzzy-sphere Hamiltonian：

> Wenhan Guo, Zheng Zhou, Tzu-Chieh Wei, Yin-Chen He, “The `O(N)` Free-Scalar and Wilson-Fisher Conformal Field Theories on the Fuzzy Sphere,” *Phys. Rev. B* 114, 065102 (2026). [arXiv:2512.02234](https://arxiv.org/abs/2512.02234)

该论文已数值验证 `N=2,3,4`；`O(5)` 是同一通用模型第一次向 `N=5` 的系统数值推进。FuzzifiED 1.3.0 已有通用 machinery 和 `o2/o3/o4` 示例，但没有开箱即用的 `o5_wf_spectrum.jl`，也没有已调好的 `O(5)` 临界参数。

## 1. 显微模型与代码推广

Guo 等人的构造用 `N+1` 个 fermion flavours：一个 `O(N)` singlet flavour 加 `N` 个 vector flavours；固定每个 LLL 轨道平均一个粒子，即 `N_e=N_orb`。vector operator 为

```math
V_a=c_a^\dagger c_0+c_0^\dagger c_a,
```

Hamiltonian 可概括为

```math
H_1=\int\left[n_{tot}^2-U_1\sum_a V_a\nabla^2V_a+h_1n_{00}\right].
```

从 FuzzifiED 的通用 `o4_wf_spectrum.jl` 推到 `O(5)`：

- `nf=6`：5 个 vector flavours + 1 个 singlet flavour；
- `no=nm*nf`，`ne=nm`；
- Hamiltonian 的三类项不变，只需重新寻找 `U1,h1`；
- `mat_U` 形成 `SO(5)` weight basis，`mat_A` 自动生成 `C(5,2)=10` 个 generators，`mat_Vp/Vm` 生成 5 个 singlet–vector components；
- 对角量子数变为 `Ne,2Lz,Q1,Q2,Z_vector`；
- 扫描 `Q1,Q2`、vector parity 和允许的 Weyl/reflection sectors，再按 `E,L^2,C_2` 去重；
- 不在第一版硬编码一张未经验证的完整 sector 表。

已有调参点：

| 模型 | `U1` | `h1` |
|---|---:|---:|
| O(2) | 0.270 | -0.084 |
| O(3) | 0.264 | -0.096 |
| O(4) | 0.255 | -0.106 |

`O(5)` 可把 `(U1,h1)≈(0.247,-0.116)` 当粗扫 seed，但它不是已知临界点，不能作为结果引用。

## 2. 第一批谱学目标

定标与 QA：

- 用 `(ell=2,O(5) singlet)` stress tensor 固定 `Delta=3`；
- 检查 `(ell=1, antisymmetric rank-2)` current 的 `Delta=2`；
- 检查 primary/descendant 能级差趋近整数；
- `O(5)` Casimir 首轮应识别 singlet `0`、vector `2`、antisymmetric rank-2/current `3`、rank-2 symmetric traceless `5`、rank-4 symmetric traceless `14`；
- Casimir 对高表示可能碰撞，必须结合 Cartan weights、简并度/characters，必要时加入高阶 Casimir。

需要输出的低能 operators：

1. `phi_a`：vector order parameter；
2. `S`：最低 singlet scalar；
3. `T_ab`：rank-2 symmetric-traceless scalar；
4. `J_mu^[ab]`：conserved current；
5. stress tensor；
6. `T4_abcd`：rank-4 symmetric-traceless scalar，决定 `O(3)×O(2)` anisotropy 的稳定性；
7. 上述 operators 的第一、第二层 descendants。

## 3. OPE 计划

FuzzifiED 的 `ising_ope.jl` 已展示核心 API：

- `GetDensityObs` 构造局域 density observable；
- `GetComponent(obs,ell,m)` 取球谐分量；
- observable 乘法与 `GetIntegral` 构造 composites；
- `Operator(basis_in,basis_out,terms; red_q=1)` 做跨 sector 矩阵元。

`O(5)` 的 UV–IR 对应首选：

- `n_Va → phi_a`；
- `n_00 → S`；
- `V_aV_b-delta_ab sum(V^2)/5 → T_ab`；
- 四个 `V` 的对称无迹组合 → `T4_abcd`。

分三步推进：

### OPE-M1：最小闭环

先做 `lambda_phi_phi_S`、`lambda_phi_phi_T`，再做 `lambda_SSS`。必须先在 `O(4)` 已知模型上回归，确认 CG/reduced-matrix-element normalization、eigenvector phase 和简并基处理正确。

### OPE-M2：多临界输入

加入 `lambda_TT_S`、`lambda_TTT`、`lambda_TT_T4`，因为多临界 CPT 需要 relevant scalar sector 的 OPE 闭包。

### OPE-M3：高精度与生成元

使用 Fitzpatrick–Fardelli–Katz 的 `K^dagger K` 在近简并子空间重构 primaries，再外推 OPE；比较裸 energy eigenstate 与 generator-improved primary 的差异。

裸分量的符号受 eigenvector phase 和 degenerate-basis rotation 影响；定量比较必须使用 Wigner–Eckart reduced matrix elements 或 phase-invariant combinations。

## 4. Bootstrap / Monte Carlo benchmark

早期直接 `O(5)` numerical bootstrap 可作宽松回归：Kos–Poland–Simmons-Duffin, [arXiv:1307.6856](https://arxiv.org/abs/1307.6856)。较可靠的 Monte Carlo benchmark 来自 Hasenbusch–Pelissetto–Vicari, [cond-mat/0502327](https://arxiv.org/abs/cond-mat/0502327)：

| 量 | 宽松目标值 |
|---|---:|
| `Delta_phi` | 约 0.5170(5) |
| `Delta_S` | 约 1.716(5) |
| `Delta_T2` | 约 1.17(1) |

旧 bootstrap 的中心值约为 `Delta_phi≈0.5155`、`Delta_S≈1.69`、`Delta_T2≈1.17`，精度和 assumptions 与现代 mixed-correlator islands 不同，不能把旧数字当最终真值。

一般 `O(N)` epsilon/large-N 维数与 OPE 数据可用 Henriksson 的 [ON-model 数据仓库](https://github.com/johhen1/ON-model) 作解析对照；`epsilon=1` 时必须重求和，不能直接把裸截断级数当作 3D bootstrap 数值。

## 5. 多临界相图与 conformal perturbation theory

围绕 `O(5)` fixed point 写

```math
H(R)=H_{O(5)}+g_S\int S+g_2Q_{ab}\int T_{ab}+g_4Q_{abcd}\int T4_{abcd}+\cdots,
```

dimensionless running couplings 为

```math
\hat g_a=g_aR^{y_a}=g_aN_{orb}^{y_a/2},\qquad y_a=3-\Delta_a.
```

对 `O(3)×O(2)` 分解，关键 scalar directions 是：

- singlet mass `S=P_{2,0}`，`y≈1/nu≈1.28–1.31`；
- rank-2 anisotropy `T2=P_{2,2}`，`y≈1.83`；
- rank-4 anisotropy `T4=P_{4,4}`，`y≈0.2`，即 `Delta_T4≈2.8`，弱 relevant。

因此 `O(5)` WF 对 `O(3)×O(2)` quartic anisotropy 不稳定，真实 `O(5)` multicritical point 至少是 codimension 3；只调两个 mass parameters 通常不够。

一阶 CPT 只给能级线性 splitting：

```math
delta\Delta_i=\sum_a\hat g_a M_i^{(a)},
```

且必须在简并 `O(5)` multiplet 内对 mixing matrix 对角化。要讨论流线和相边界，至少还需二阶 beta functions

```math
beta_a=y_ag_a+\sum_{bc}C^a_{bc}g_bg_c+\cdots,
```

所以“从谱的一阶斜率”不能直接推出完整 multicritical phase diagram。

弱 relevant `T4` 很可能提供与 DQCP walking/pseudo-critical window 相似的方法论案例：系统在很长尺度上看似接近 `O(5)`，最终才被 anisotropy 带离 fixed point。

## 6. 实施里程碑

### M0：O(4) 回归

原样运行 `o4_wf_spectrum.jl`，固定版本、参数、Casimir 和输出；用它作为所有推广的单元测试基线。

### M1：O(5) 小系统与代数 QA

`N_orb=5–7`，验证 Hamiltonian 与 `O(5)` generators 对易、Casimir、sector counting、current/stress 和表示简并。

### M2：临界点搜索与谱

二维扫描 `(U1,h1)`；用 current、stress、低能 crossing 与有限尺寸漂移选择 improved point；输出 `phi,S,T2,J,stress,T4` 及 towers。

### M3：第一批 OPE

先在 `O(4)` 回归 `lambda_phi_phi_S`、`lambda_phi_phi_T`，再跑 `O(5)`；与 MC/bootstrap/epsilon expansion 对比。

### M4：rank-2 spurion 与一阶 CPT

加入 vector-flavour chemical-potential split 或 `Q_abV_aV_b`；分析 `O(5)` multiplet 在 `O(3)×O(2)` 下的 linear splitting。

### M5：rank-4 source 与二阶 CPT

实现四个 `V` 的 `T4` source，补齐含 `T4` 的 OPE，研究 beta functions 和 multicritical phase portrait。该阶段很可能需要 DMRG。

## 7. 资源与风险

固定 `N_e=N_orb`、`nf=6` 时，分块前 Hilbert 维数为 `binomial(6N_orb,N_orb)`：

| `N_orb` | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|
| 维数 | 1,947,792 | 26,978,328 | 377,348,994 | 5,317,936,260 |

- ED 现实上先做 `N_orb=5–7`，`8` 需要仔细分块和大内存；
- OPE 要保存多 sector eigenvectors，内存通常比只算能谱更高；
- rank-4 exponent `y4≈0.2` 很小，尺寸信号约 `N_orb^0.1`，在 `6→8` 间只有几个百分点，极难与 irrelevant/curvature corrections 分离；
- 因此精密的 `T4`、multicritical CPT 和 phase diagram 很可能需要 DMRG、conformal-generator 改进和 bootstrap/解析先验共同约束。
