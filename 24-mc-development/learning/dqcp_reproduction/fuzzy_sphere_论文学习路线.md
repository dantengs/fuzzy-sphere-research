# Fuzzy-sphere 论文学习路线：从 3D Ising 到 SO(5) DQCP

这条路线的目标不是按年份罗列论文，而是逐步建立完成 DQCP 复现所需的四种能力：从谱读算符、从矩阵元读 OPE、用相关函数检验共形性、用共形生成元区分 primary 与 descendant。

## 第一层：建立 fuzzy-sphere 与径向量子化字典

### 1. 低能谱与 state–operator correspondence

Wei Zhu, Chao Han, Emilie Huffman, Johannes S. Hofmann, Yin-Chen He, “Uncovering Conformal Symmetry in the 3D Ising Transition: State-Operator Correspondence from a Quantum Fuzzy Sphere Regularization,” *Phys. Rev. X* 13, 021009 (2023). [DOI](https://doi.org/10.1103/PhysRevX.13.021009) · [arXiv](https://arxiv.org/abs/2210.13482)

要掌握：

- 球面 LLL 怎样提供保持精确 `SO(3)` 的有限维 UV regulator；
- 为什么 `S^2 × R` 上能隙对应缩放维数；
- 如何用 `L^2`、离散 symmetry sectors 和近整数能级间隔组织 conformal towers；
- stress tensor/current 如何同时作为能标和共形性检查。

配套代码：FuzzifiED 的 `ising_spectrum.jl`。

## 第二层：从波函数矩阵元获得 CFT 数据

### 2. OPE 系数

Liangdong Hu, Yin-Chen He, Wei Zhu, “Operator Product Expansion Coefficients of the 3D Ising Criticality via Quantum Fuzzy Spheres,” *Phys. Rev. Lett.* 131, 031601 (2023). [DOI](https://doi.org/10.1103/PhysRevLett.131.031601) · [arXiv](https://arxiv.org/abs/2303.08844)

要掌握：显微 density 的球谐分量如何在 IR 中展开为 CFT operators；通过态间矩阵元比值消去非普适归一化，得到三点结构常数。DQCP 论文中的 `f_phi_phi_S`、`f_phi_phi_J` 等沿用同一思想。

配套代码：`ising_ope.jl`。

### 3. 二点、四点函数与 crossing

Chao Han, Liangdong Hu, Wei Zhu, Yin-Chen He, “Conformal Four-Point Correlators of the Three-Dimensional Ising Transition via the Quantum Fuzzy Sphere,” *Phys. Rev. B* 108, 235123 (2023). [DOI](https://doi.org/10.1103/PhysRevB.108.235123) · [arXiv](https://arxiv.org/abs/2306.04681)

要掌握：连续球面位置的局域算符、径向时间演化、四点函数和 crossing。它提供一项独立于“能级差看起来接近整数”的共形检验；对区分真实 CFT 与有限尺度 pseudo-critical window 尤其重要。

配套代码：`ising_correlator.jl`。

## 第三层：缺陷、边界与更一般的 CFT 几何

### 4. 磁性线缺陷

Liangdong Hu, Yin-Chen He, Wei Zhu, “Solving Conformal Defects in 3D Conformal Field Theory Using Fuzzy Sphere Regularization,” *Nature Communications* 15, 3659 (2024). [论文](https://www.nature.com/articles/s41467-024-47978-y) · [arXiv](https://arxiv.org/abs/2308.01903)

要掌握：在径向量子化中把直线缺陷映射为球面南北极的 pinning field；提取 defect primaries、displacement operator、bulk one-point 和 bulk–defect OPE。

概念边界：这篇论文的 conformal line defect 与 DQCP 论文中的 `6π/8π` monopole bulk local operators 不是同一个对象。

配套代码：`defect_spectrum.jl`、`defect_correlator.jl`。

## 第四层：Fitzpatrick–Fardelli–Katz 的共形生成元

### 5. 直接构造 IR conformal generators

Giulia Fardelli, A. Liam Fitzpatrick, Emanuel Katz, “Constructing the Infrared Conformal Generators on the Fuzzy Sphere,” *SciPost Physics* 18, 086 (2025). [DOI](https://doi.org/10.21468/SciPostPhys.18.3.086) · [arXiv](https://arxiv.org/abs/2409.02998)

核心升级是从能量密度构造

```math
\Lambda_A=P_A+K_A\sim\int_{S^2}d\Omega\,x_A T_{00},
```

再按升能/降能矩阵元拆成 `P_A` 和 `K_A`。这样 primary 可由 `K_A|O>≈0` 定义，而不只靠能量排序和整数间隔猜测。高能区中的正确 primary 往往是多个 energy eigenstates 的线性组合。

对 SO(5) DQCP 的价值：

- 在稠密 `SO(5)` 表示谱中降低 conformal-tower 错配；
- 在 avoided crossing 中持续追踪 operator identity；
- 用 conformal algebra、Casimir 和 Ward identity 量化 approximate conformality；
- 观察这些指标随尺寸改善还是恶化，从而界定 pseudo-critical conformal window。

### 6. 用 `K†K` 改善 OPE

Giulia Fardelli, A. Liam Fitzpatrick, Emanuel Katz, “Improving 3d Ising OPE Coefficients with Fuzzy Sphere Conformal Generators” (2026). [arXiv:2602.04958](https://arxiv.org/abs/2602.04958)

要掌握：在近简并子空间对角化 `K†K`；primary 出现在小本征值子空间，与 descendants 保持明显谱隙。该方法同时改善 primary 重构和 OPE 的有限尺寸外推。

## 第五层：精读并复现 SO(5) DQCP

### 7. 主论文

Zheng Zhou, Liangdong Hu, Wei Zhu, Yin-Chen He, “SO(5) Deconfined Phase Transition under the Fuzzy-Sphere Microscope: Approximate Conformal Symmetry, Pseudo-Criticality, and Operator Spectrum,” *Phys. Rev. X* 14, 021044 (2024). [DOI](https://doi.org/10.1103/PhysRevX.14.021044) · [arXiv](https://arxiv.org/abs/2306.16435)

阅读顺序建议：

1. Sec. II A：四 flavour LLL Hamiltonian、`Sp(2)/SO(5)` 与 WZW；
2. Sec. III A：ED symmetry sectors、`L^2` 和 `SO(5)` Casimir；
3. Sec. III C–D：current、stress tensor、primary/descendant towers 和 Table II；
4. Sec. III E：singlet scaling-dimension drift 与 conformal perturbation；
5. Sec. III F：相关函数与 OPE；
6. Appendix A–B：分块细节与完整谱。

核心判断必须准确表述为：有限尺度谱呈现高质量的 approximate conformal symmetry；最低 singlet 的漂移更支持 walking/pseudo-critical 弱一阶图景，但没有严格证明 complex fixed points，也没有彻底排除真实 fixed point 加异常 irrelevant corrections。

### 8. `Sp(N)` 扩展与生成元桥梁

Zheng Zhou, Yin-Chen He, “3D Conformal Field Theories with `Sp(N)` Global Symmetry on a Fuzzy Sphere,” *Phys. Rev. Lett.* 135, 026504 (2025). [DOI](https://doi.org/10.1103/xstj-xvcy) · [arXiv](https://arxiv.org/abs/2410.00087)

它把 SO(5) DQCP 放入更一般的带 WZW 项 `Sp(N)` 模型族，并把 conformal generators 的质量用作共形性诊断，是 Fitzpatrick 方法与 DQCP 类模型之间的直接桥梁。

### 9. 从 SO(5) 到 O(4) 的算符流

Shuai Yang, Liangdong Hu, Chao Han, Wei Zhu, Yan Chen, “Conformal Operator Flows of the Deconfined Quantum Criticality from SO(5) to O(4),” *Phys. Rev. Lett.* 136, 076505 (2026). [DOI](https://doi.org/10.1103/l6vw-6z79) · [arXiv](https://arxiv.org/abs/2507.01322)

要掌握：降低对称性时 `SO(5)` primaries 如何分解和流向 `O(4)` operators；在 avoided crossings 中不能只靠能量顺序追踪算符。

## 总览

Yin-Chen He、Wei Zhu, “A Fuzzy Sphere Journey in Critical Phenomena,” *Annual Review of Condensed Matter Physics* 17 (2026). [DOI](https://doi.org/10.1146/annurev-conmatphys-031424-020256) · [arXiv](https://arxiv.org/abs/2607.01310)

这篇适合在开始时快速建立版图，也适合完成上述路线后回看；具体技术和定量结论仍应以原始论文为准。
