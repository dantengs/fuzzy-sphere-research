# 朱伟等 fuzzy-sphere Ising / SO(5) DQCP 低 (N) 复现清单

> 目的：为低 (N) 精确对角化、谱分类和 OPE 提取提供一份可逐项验收的约定表。本文只记录能够从论文主文、附录、官方勘误或项目内已有结果核验的内容；论文内部不一致处单独标警，不做无依据的“自动修正”。
>
> 版本基准：Ising 谱论文采用已包含 2023-11-30 勘误的 arXiv v3 / PRX 版本；Ising OPE 采用 arXiv:2303.08844；SO(5) DQCP 采用 arXiv:2306.16435 v3 / PRX 14, 021044 (2024)。

## 1. 两类模型不能混用

| 项目 | Ising fuzzy sphere | SO(5) DQCP fuzzy sphere |
|---|---|---|
| 单粒子内部自由度 | 两个 flavor，可视作 Ising 伪自旋 | 四个 flavor，SO(5) spinor |
| 轨道数 | (N_{\rm orb}=2s+1) | (N_{\rm orb}=2s+1) |
| 半填充粒子数 | (N_e=N_{\rm orb}) | (N_e=2N_{\rm orb}) |
| 论文常用尺寸符号 | (N=N_{\rm orb}) | (N_{\rm orb})，总电子数为 (2N_{\rm orb}) |
| 临界标尺 | 应力张量 (T_{\mu\nu}) 固定为 Δ=3 | 先用 SO(5) 电流 (J_\mu) 固定为 Δ=2，再调 (V/U) 令应力张量为 Δ=3 |

项目内 `dqcp_reproduction/o5_run/paper_notes.md` 所讨论的六 flavor 普通 O(5) Wilson–Fisher 构造是另一模型（其中 (N_e=N_{\rm orb})），不能拿它的 Hilbert 空间、耦合符号或粒子数直接检查四 flavor DQCP。

---

## 2. Ising：哈密顿量与参数约定

### 2.1 连续球面和 LLL 投影

经官方勘误后的相互作用写法为

\[
H=\int (2s+1)^2 d\Omega_a d\Omega_b\,U(\Omega_{ab})
\big[n^0(\Omega_a)n^0(\Omega_b)-n^z(\Omega_a)n^z(\Omega_b)\big]
-h\int(2s+1)d\Omega\,n^x(\Omega).
\]

投影到最低 Landau 能级后，论文的二体项含显式 (1/2)：

\[
\begin{aligned}
H_{00}&=\frac12\sum V_{1234}
(c_1^\dagger c_4)(c_2^\dagger c_3),\\
H_{zz}&=-\frac12\sum V_{1234}
(c_1^\dagger\sigma^z c_4)(c_2^\dagger\sigma^z c_3),\\
H_t&=-h\sum_m c_m^\dagger\sigma^x c_m .
\end{aligned}
\]

指标上的角动量守恒 Kronecker delta 和 flavor 求和此处省略。官方勘误明确说明：原 Eq. (14) 两处漏了 (1/2)，附录若干式中的赝势下标也有误；复现时应以修正版为准，而不能照旧 PDF/旧笔记抄写。[Ising-SOC, Eq. (14) 及 Correction][1]

### 2.2 临界参数

- 取 (V_1=1) 为能量单位；改进点为 (V_0=4.75)。
- 临界横场 (h_c\simeq3.16)。
- 粒子数与轨道数：(N_e=N=N_{\rm orb}=2s+1)。
- FuzzifiED 教程中若出现形如 `2 .* [4.75, 1]` 的赝势数组，应同时检查代码的二体 Hamiltonian 是否自带 (1/2)。应以完整矩阵元或低 (N) 谱匹配为准，不能只比较数组中的裸数字。

**已发现的文献约定冲突。** Ising OPE 论文正文写过 (V_1/V_0=4.75, h/V_0=3.16)，这与修正版谱论文的 (V_1=1, V_0=4.75, h=3.16) 不相容。低 (N) 基准应采用修正版 PRX 谱论文的显式 Hamiltonian 和参数，而把 OPE 论文该比值视为排版或约定未交代清楚，不能直接输入程序。[Ising-OPE, model paragraph][2]

---

## 3. Ising：尺寸、临界调谐与速度标定

状态–算符对应给出

\[
E_\alpha-E_0=\frac{v}{R}\Delta_\alpha,
\qquad
\Delta_\alpha=\kappa_N(E_\alpha-E_0).
\]

论文用三维 CFT 应力张量的精确维数 ΔT=3 标定每个尺寸：

\[
\kappa_N=\frac{3}{E_T-E_0},
\qquad
\frac{v}{R}=\frac{E_T-E_0}{3}.
\]

这里 (T) 是最低的 ℤ₂-even、particle-hole-even、(\ell=2) 态。因而表中 (T=3) 是**标定条件**，不是独立数值预测。

论文尺寸范围：

- 精确对角化的主要谱：(N=8\ldots16)。
- DMRG 把部分低能量结果推进到约 (N=24)；OPE 工作对可达通道使用了更大尺寸，最多到 (N=48)。
- OPE 表中外推通常用 (N=13\ldots18) 的 ED/DMRG 数据，并按通道选择可用的更大 (N)。
- 论文附录给出了 (N=4) 全低能谱表，最适合作为实现层的第一道单元测试。

---

## 4. Ising：可直接复现的谱

### 4.1 (N=4) 的最低成本全谱检查

下表来自 Ising 谱论文 Table XI；能量已经用应力张量归一化。每个给定 (\ell) 的完整 SO(3) 多重态应有 (2\ell+1) 个 (m) 分量。

| ℤ₂ | 论文标记 | (\ell) | Δ（(N=4)） | 复现用途 |
|---|---:|---:|---:|---|
| odd | (\sigma) | 0 | 0.530 | 最低 odd scalar |
| odd | (\partial\sigma) | 1 | 1.522 | 一阶后裔，差值应接近 1 |
| odd | (\square\sigma) | 0 | 2.427 | 二阶后裔候选 |
| odd | (\partial\partial\sigma) | 2 | 2.428 | 二阶后裔候选 |
| odd | (\partial^3\sigma) | 3 | 2.847 | 高自旋后裔候选 |
| odd | (\partial\square\sigma) | 1 | 3.291 | 后裔候选 |
| odd | (\sigma_{\mu\nu}) | 2 | 4.241 | odd spin-2 primary |
| odd | (\sigma_{\mu\nu\rho}) | 3 | 4.618 | odd spin-3 primary |
| even | (\epsilon) | 0 | 1.382 | 最低 even scalar |
| even | (\partial\epsilon) | 1 | 2.337 | 一阶后裔 |
| even | (T_{\mu\nu}) | 2 | 3.000 | 标定态 |
| even | (\partial\partial\epsilon) | 2 | 3.126 | 二阶后裔候选 |
| even | (\square\epsilon) | 0 | 3.577 | 二阶后裔候选 |
| even | (\epsilon') | 0 | 4.019 | even scalar primary |
| even | (\partial T) | 3 | 3.663 | 应力张量后裔候选 |
| even, (P=-) | (\epsilon_{\cdots}\partial T) | 2 | 4.054 | parity-odd sector check |
| even | (\partial\partial T) | 4 | 4.856 | spin-4 后裔候选 |

论文称这个 (N=4) 谱中可识别出 6 个 primary。低 (N) 程序首先应复现**所有表列能级、量子数和 (2\ell+1) 简并**，再采用论文的 primary/descendant 标签；不要仅挑最低几个能级。

### 4.2 (N=16) primary 基准

以下为谱论文 Table I 的 (N=16) 数值；未注明者 particle-hole parity (P=+)。

| ℤ₂ | 算符 | (\ell) | (P) | Δ（(N=16)） |
|---|---|---:|:---:|---:|
| odd | (\sigma) | 0 | + | 0.524 |
| odd | (\sigma') | 0 | + | 5.303 |
| odd | (\sigma_{\mu\nu}) | 2 | + | 4.214 |
| odd | (\sigma'_{\mu\nu}) | 2 | + | 7.048 |
| odd | (\sigma_{\mu\nu\rho}) | 3 | + | 4.609 |
| odd | (\sigma_{\mu\nu\rho\lambda}) | 4 | + | 6.069 |
| odd | (\sigma_{P-}) | 0 | − | 11.191 |
| even | (\epsilon) | 0 | + | 1.414 |
| even | (\epsilon') | 0 | + | 3.838 |
| even | (\epsilon'') | 0 | + | 6.908 |
| even | (T_{\mu\nu}) | 2 | + | 3.000 |
| even | (T'_{\mu\nu}) | 2 | + | 5.583 |
| even | (\epsilon_{\ell=4}) | 4 | + | 5.103 |
| even | (\epsilon'_{\ell=4}) | 4 | + | 6.347 |
| even | (\epsilon_{P-}) | 0 | − | 10.014 |

来源与表号：[Ising-SOC, Tables I and XI][1]。

---

## 5. Ising：OPE 提取、归一化与论文数值

### 5.1 标量通道

把显微局域算符展开为 CFT 算符及其后裔：

\[
O(\Omega)=\sum_\alpha c_\alpha\,\phi_\alpha(\Omega).
\]

选 (n_z) 作为 (\sigma) 的显微代表时，比例法消去未知的重叠系数：

\[
f_{\sigma\sigma\epsilon}(N)
\simeq
\frac{\langle\sigma|n_z(\Omega)|\epsilon\rangle}
{\langle\sigma|n_z(\Omega)|0\rangle}
=f_{\sigma\sigma\epsilon}+\frac{c}{N}+O(N^{-2}).
\]

更一般地，

\[
f_{\sigma\phi_1\phi_2}(N)
\simeq
\frac{\langle\phi_1|n_z|\phi_2\rangle}
{\langle\sigma|n_z|0\rangle}.
\]

由于 (R^2\propto N)，(\square\sigma) 等后裔污染首先表现为 (R^{-2}\sim N^{-1})。提取含 (\epsilon) 的通道时可用 (n_x)，论文还使用改进算符

\[
O_\epsilon(\Omega)=H(\Omega)+2h\,n_x(\Omega),
\]

以减小有限尺寸漂移。

### 5.2 spinning 通道示例

在论文的球谐与单位二点函数归一化下，

\[
f_{\sigma\sigma T}\simeq
\sqrt{\frac{15}{8}}
\frac{\langle\sigma|n^z_{2,0}|T,m=0\rangle}
{\langle\sigma|n^z_{0,0}|0\rangle}
+\frac{c}{N}.
\]

(f_{T\epsilon T}) 使用论文单独声明的球面积分约定：

\[
f_{T\epsilon T}=\frac{1}{\sqrt{4\pi}}\int d\Omega\,
\langle T,m=0|\widehat\epsilon(\Omega)|T,m=0\rangle.
\]

实现时必须同时固定：球谐 (Y_{\ell m}) 的相位、态矢相位、Wigner–Eckart 约定，以及二点函数为单位归一化。对符号敏感的 OPE 应通过同一组态相位约定或相位不变量检查。

### 5.3 论文给出的 13 个 OPE 系数

| OPE | 论文值 |
|---|---:|
| (f_{\sigma\sigma\epsilon}) | 1.0539(18) |
| (f_{\epsilon\epsilon\epsilon}) | 1.5441(23) |
| (f_{\sigma\sigma\epsilon'}) | 0.0529(16) |
| (f_{\epsilon\epsilon\epsilon'}) | 1.566(68) |
| (f_{\sigma'\sigma\epsilon}) | 0.0515(42) |
| (f_{\sigma'\sigma\epsilon'}) | 1.294(51) |
| (f_{\sigma'\epsilon\sigma'}) | 2.98(13) |
| (f_{\sigma\sigma T}) | 0.3248(35) |
| (f_{\sigma'\sigma T}) | −0.00007(96) |
| (f_{\epsilon\epsilon T}) | 0.8951(35) |
| (f_{T\epsilon T}) | 0.8658(69) |
| (f_{\sigma\epsilon\sigma_{\mu\nu}}) | 0.400(33) |
| (f_{\sigma\epsilon'\sigma_{\mu\nu}}) | 0.18256(69) |

误差的主要论文估计方式是比较主拟合与次主有限尺寸拟合；它不是对所有算符混合、临界参数误差和截断误差的完整统计建模。来源：[Ising-OPE, Table I and Methods][2]。

---

## 6. SO(5) DQCP：哈密顿量与内部表示

### 6.1 模型

四分量费米场 (\Psi) 位于球面 LLL，论文写作

\[
H_{\rm int}=\int d^2r_1d^2r_2\left[
U(r_{12})n(r_1)n(r_2)
-\frac{V(r_{12})}{2N}\Delta^\dagger(r_1)\Delta(r_2)
\right],
\qquad
\Delta=\Psi^T J\Psi.
\]

本文物理模型取 (N=1)，故 pairing-like 通道前系数为 −V/2。(U,V) 取接触相互作用，因此只保留相对角动量 (l=0) 的 Haldane 赝势。几何上

\[
N_{\rm orb}=2s+1\propto R^2,
\qquad N_e=2N_{\rm orb}.
\]

若代码把吸引通道直接存为赝势矩阵元，常会输入负号（例如 `v0=-V/U`）；论文表中的 (V/U>0) 与代码数组的负元素可能同时正确。验收应比较完整 Hamiltonian 的符号，而不是变量名。

来源：[SO5-DQCP, model section][3]。

### 6.2 需要保存的量子数

论文利用 (L_z)、SO(5) 两个 Cartan 权 (\sigma_1,\sigma_2)、particle-hole parity (P)、(R_y(\pi)) 以及离散变换 (X_1,X_2) 分块。总 SO(3) 自旋由

\[
\mathbf L^2=\ell(\ell+1)
\]

确认；SO(5) 表示应结合二次 Casimir (C_2) 和不同权扇区的重数确认，不能仅凭单个零权扇区中的能级数猜测。

### 6.3 论文 Table IV 的 SO(5) 表示审计表

括号中的权重写成 ((|\sigma_1|,|\sigma_2|))，数字为该权在表示中的重数。

| 表示 | dim | (C_2) | 非零权重数据信息 | 零权 (X_1X_2) 分解 |
|---|---:|---:|---|---|
| α | 1 | 0 | ((0,0):1) | (++:1) |
| vector | 5 | 2 | ((0,0):1,(1,1):1) | (--:1) |
| adjoint | 10 | 3 | ((0,0):2,(1,1):1,(2,0):1) | (+-:1,--:1) |
| rank-2 ST | 14 | 5 | ((0,0):2,(1,1):1,(2,0):1,(2,2):1) | (++:2) |
| 30 | 30 | 9 | ((0,0):2,(1,1):2,(2,0):1,(2,2):1,(3,1):1,(3,3):1) | (-+:2) |
| 35 | 35 | 6 | ((0,0):3,(1,1):3,(2,0):2,(2,2):1,(3,1):1) | (+-:1,-+:1,--:1) |
| (35') | 35 | 8 | ((0,0):3,(1,1):2,(2,0):2,(2,2):1,(3,1):1,(4,0):1) | (++:2,-+:1) |
| 55 | 55 | 14 | ((0,0):3,(1,1):2,(2,0):2,(2,2):2,(3,1):1,(3,3):1,(4,0):1,(4,2):1,(4,4):1) | (++:3) |

完整未分块多重态的最低简并应为

\[
g=\dim(\mathcal R)(2\ell+1),
\]

但在固定 Cartan 权扇区中只能看到该权的表示重数乘以相应 (m) 分量。低 (N) check 应先核对跨权扇区的同能量聚类，再宣称 SO(5) 表示。

---

## 7. SO(5) DQCP：临界调谐、速度标定与尺寸

### 7.1 两步标定

每个 (N_{\rm orb}) 先以守恒 SO(5) 电流 (J_\mu) 的精确维数 ΔJ=2 固定速度：

\[
\kappa_{N_{\rm orb}}=\frac{2}{E_J-E_0},
\qquad
\Delta_\alpha=\kappa(E_\alpha-E_0),
\qquad
\frac{v}{R}=\frac{E_J-E_0}{2}.
\]

然后调 (V/U)，使最低 SO(5)-singlet、(P=+)、(\ell=2) 态满足 Δstress=3。故表中的 (J=2) 和 stress=3 都是**人为标定/调谐约束**，不能作为两项独立的临界性证据。

### 7.2 论文逐尺寸调谐参数

| (N_{\rm orb}) | (N_e) | (V/U) |
|---:|---:|---:|
| 6 | 12 | 0.8617 |
| 7 | 14 | 0.8717 |
| 8 | 16 | 0.8904 |
| 9 | 18 | 0.9150 |
| 10 | 20 | 0.9437 |

论文主谱推进到 (N_{\rm orb}=10)。附录报告该尺寸一个大扇区约需 96.7 GB，40 核求 50 个最低本征态约 7075 s；零权扇区还取了约 500 个态用于谱塔分析。因此低资源复现应先做 (N_{\rm orb}=5,6,7)，并优先保存更多小尺寸态，而不是直接追求 (N_{\rm orb}=10)。

---

## 8. SO(5) DQCP：逐尺寸低能谱基准

以下抄录论文 Table II。标签 (\mathcal R) 是 SO(5) 表示维数；(P) 是 particle-hole parity。

| 态/算符 | ((\ell,P,\mathcal R)) | (N_{\rm orb}=6) | 7 | 8 | 9 | 10 |
|---|---|---:|---:|---:|---:|---:|
| α | ((0,+,1)) | 0 | 0 | 0 | 0 | 0 |
| φ | ((0,-,5)) | 0.586 | 0.583 | 0.583 | 0.584 | 0.585 |
| (T) | ((0,+,14)) | 1.463 | 1.455 | 1.452 | 1.454 | 1.458 |
| (J_\mu) | ((1,+,10)) | 2 | 2 | 2 | 2 | 2 |
| (M_{6\pi}) | ((0,-,30)) | 2.582 | 2.567 | 2.562 | 2.565 | 2.571 |
| (S) | ((0,+,1)) | 2.937 | 2.894 | 2.865 | 2.845 | 2.831 |
| stress | ((2,+,1)) | 3 | 3 | 3 | 3 | 3 |
| 未命名 | ((1,-,35)) | 3.037 | 3.030 | 3.028 | 3.028 | 3.031 |
| 未命名 | ((1,+,10)) | 3.183 | 3.176 | 3.171 | 3.167 | 3.164 |
| 未命名 | ((2,+,14)) | 3.283 | 3.315 | 3.325 | 3.330 | 3.333 |
| (M_{8\pi}) | ((0,+,55)) | 3.908 | 3.887 | 3.881 | 3.885 | 3.895 |
| (S^-) | ((0,-,1)) | 5.372 | 5.373 | 5.366 | 5.354 | 5.338 |

项目内 `dqcp_reproduction/results/table2_comparison.csv` 已有 (N_{\rm orb}=7) 的实现级回归，记录的最大偏差约 (4.9\times10^{-4})。这可作为本项目代码的 smoke test，但论文 Table II 仍是外部基准。

---

## 9. SO(5) DQCP：论文列出的 23 个 primary

下表按附录 Table VI 整理。维数为 (N_{\rm orb}=10, V/U=0.9437) 表头所列值；见第 11 节关于正文叙述与表头不一致的警告。最后一列是完整 SO(3)×SO(5) 多重态的理论简并 (g=\dim(\mathcal R)(2\ell+1))，不是单扇区 Krylov 求解器应一次返回的态数。

| 标签 | (\ell) | (P) | Δ | SO(5) rep | (g) |
|---|---:|:---:|---:|---:|---:|
| (S) | 0 | + | 2.831 | 1 | 1 |
| stress | 2 | + | 3.000 | 1 | 5 |
| (S^-) | 0 | − | 5.338 | 1 | 1 |
| φ | 0 | − | 0.585 | 5 | 5 |
| 未命名 | 2 | − | 3.845 | 5 | 25 |
| 未命名 | 2 | + | 3.986 | 5 | 25 |
| 未命名 | 0 | − | 4.325 | 5 | 5 |
| 未命名 | 1 | − | 4.501 | 5 | 15 |
| (J_\mu) | 1 | + | 2.000 | 10 | 30 |
| 未命名 | 1 | + | 3.164 | 10 | 30 |
| 未命名 | 3 | + | 4.215 | 10 | 70 |
| (T) | 0 | + | 1.458 | 14 | 14 |
| 未命名 | 2 | + | 3.333 | 14 | 70 |
| 未命名 | 0 | + | 4.351 | 14 | 14 |
| 未命名 | 1 | − | 3.031 | 35 | 105 |
| 未命名 | 2 | − | 3.559 | 35 | 175 |
| 未命名 | 3 | − | 4.622 | 35 | 245 |
| 未命名 | 2 | + | 4.692 | (35') | 175 |
| (M_{6\pi}) | 0 | − | 2.571 | 30 | 30 |
| 未命名 | 2 | − | 4.400 | 30 | 150 |
| 未命名 | 1 | + | 4.295 | 81 | 243 |
| (M_{8\pi}) | 0 | + | 3.895 | 55 | 55 |
| 未命名 | 0 | − | 5.406 | 91 | 91 |

这些是论文的谱塔指认，不应被误解为所有低能态都已分类。复现数据库应保留原始能量、全部量子数和“未指认”标签，而不能强行把每个态塞进最近的整数后裔塔。

---

## 10. SO(5) DQCP：OPE 公式、归一化和数值

### 10.1 CFT 归一化

论文将外部 SO(5) vector 归一化为

\[
\langle\phi_i(x)\phi_j(0)\rangle
=\frac{\delta_{ij}}{|x|^{2\Delta_\phi}}.
\]

(T_{ij}) 取对称无迹表示的单位投影归一化，(J_{ij}^\mu) 取反对称表示的单位投影归一化。显微密度球谐分量记为 (n_{\ell m}^{(\sigma_1,\sigma_2)})。令

\[
D=\langle\phi_{00}^{(0,0)}|n_{00}^{(0,0)}|0\rangle,
\]

则附录给出的可编码分量公式为

\[
\begin{aligned}
f_{\phi\phi S}&=
\frac{\langle\phi_{00}^{(0,0)}|n_{00}^{(0,0)}|S\rangle}{D},\\
f_{\phi\phi J}&=\sqrt3\,
\frac{\langle\phi_{00}^{(1,1)}|n_{10}^{(0,0)}|J_{10}^{(1,1)}\rangle}{D},\\
f_{\phi\phi T}&=\sqrt2\,
\frac{\langle\phi_{00}^{(1,1)}|n_{00}^{(0,0)}|T_{00}^{(1,1)}\rangle}{D},\\
f_{\phi\phi\mathcal T}&=\sqrt{\frac{15}{8}}\,
\frac{\langle\phi_{00}^{(0,0)}|n_{20}^{(0,0)}|\mathcal T_{20}^{(0,0)}\rangle}{D}.
\end{aligned}
\]

这里 (\mathcal T) 表示 stress tensor，以免和 SO(5) rank-2 symmetric traceless scalar (T) 混淆。所有比值仍有 (O(R^{-2})=O(N_{\rm orb}^{-1})) 修正。

**必须记录的公式冲突。** 主文用积分态/算符的简写公式时，(f_{\phi\phi J}) 前因子写成 (\sqrt{3/2})，而附录对明确分量的公式是 (\sqrt3)。这是基底和归一化约定不同导致的潜在陷阱；代码比较必须整套采用上面的附录分量定义，不可混用两个 prefactor。[SO5-DQCP, main-text Eq. (5) and Appendix E][3]

### 10.2 论文 OPE 数值

论文用 (N_{\rm orb}=5\ldots9) 的点对 (1/N_{\rm orb}) 作线性外推，得到：

| OPE | 论文值 |
|---|---:|
| (f_{\phi\phi T}) | 1.242(7) |
| (f_{\phi\phi J}) | 0.771(3) |
| (f_{\phi\phi S}) | 0.235(8) |
| (f_{\phi\phi\mathcal T}) | 0.121(8) |

由同一表中的两个量可导出、便于和 bootstrap 比较的归一化不敏感比值

\[
\frac{f_{\phi\phi S}}{f_{\phi\phi T}}
=\frac{0.235(8)}{1.242(7)}
=0.1892(65).
\]

由 Ward identity，论文还报告

\[
C_T=\left(\frac{3\Delta_\phi}{4f_{\phi\phi\mathcal T}}\right)^2
\simeq6.561,
\]

即其所用归一化下约为 (0.8748\times(5\times1.5))。这些外推量不能拿单个 (N_{\rm orb}=5) 或 6 的裸比值直接判定通过/失败；必须使用同样的尺寸窗口和拟合形式。[SO5-DQCP, Table III and Fig. 6][3]

---

## 11. 文献中应显式审计的问题和遗漏

### 11.1 已确认的版本/排版问题

1. **Ising 谱论文官方勘误。** Eq. (14) 的两个二体项原先漏写 (1/2)，附录若干赝势下标有误。旧 PDF、旧笔记和代码注释可能仍保留旧式。[1]
2. **Ising 两篇论文的参数比值冲突。** OPE 论文写的 (V_1/V_0=4.75) 与修正版谱论文的 (V_0=4.75,V_1=1) 相反；应回到显式 Hamiltonian 做低 (N) 谱核验。[1,2]
3. **DQCP primary 数量冲突。** 本地 v3 源文件摘要处仍可见“19 primaries + 82 descendants”，但 arXiv v3 摘要及后文谱表对应“23 primaries + 76 descendants”。复现报告应引用具体表格和标签数，不只引用摘要句子。[3]
4. **DQCP 全谱尺寸叙述冲突。** 附录正文一处把 full spectrum 叙述为 (N_{\rm orb}=8,V/U=0.8904)，Table VI 表头却写 (N_{\rm orb}=10,V/U=0.9437)。表中具名态数值与 Table II 的 (N_{\rm orb}=10) 列吻合，故本清单把表头 (N=10) 当作较可信解释；这是基于数值一致性的推断，复现时仍应保留该歧义。
5. **DQCP 电流 OPE prefactor 有两种写法。** 主文 √(3/2) 与附录明确分量 √3 不能脱离各自态/算符归一化混用。

### 11.2 谱分类尚不充分之处

1. **primary 判据偏谱学。** 两项工作主要依据能量、(\ell)、内部表示和近整数后裔间隔做 greedy 指认，没有逐态验证特殊共形变换 (K_\mu|\mathcal O\rangle=0)。在 avoided crossing 或同量子数强混合处，标签可能交换。
2. **未分类态仍很多。** DQCP Table VI 中有大量空白标签；论文声称的总低能态数并未逐个给出算符身份。重算时应发布“已指认/候选/未指认”三态标签和原始谱。
3. **高维表示审计资料不全。** primary 表出现 81、91 表示，而 Table IV 的 Casimir/权重审计表只列到 55。仅凭表中的维数标签不足以独立复核 81、91 的所有权重重数和 (C_2)。
4. **跨扇区简并没有完整原始表。** 论文展示经过整理的 multiplet，但没有公布足以重建所有表示的逐扇区原始本征值、(\langle L^2\rangle)、(\langle C_2\rangle) 与本征向量。
5. **标定态不能重复计为检验。** Ising 的 stress=3；DQCP 的 current=2 与 stress=3 均由标尺/调参强制。更有判别力的是其他 primary、后裔间隔、跨扇区简并和 OPE。
6. **简单 (1/N) 外推的系统误差有限。** irrelevant operators、同量子数混合、伪临界耦合漂移和拟合窗口依赖尚未被完全量化。至少应比较线性、含 (N^{-2}) 项和 leave-one-size-out 拟合。
7. **DQCP OPE 网络远未完整。** 论文只提取四个 (\phi\times\phi) 通道，未给出类似 Ising 的多算符 OPE 大表，也未发布完整 reduced matrix elements、相位约定测试和原始矩阵元。
8. **伪临界解释不是唯一结论。** 论文讨论 walking/complex fixed point，但也明确指出有限尺寸结果不能完全排除实 fixed point 加 irrelevant corrections；低 (N) 数据本身更不能区分二者。

---

## 12. 建议执行的低 (N) 复现顺序

### A. 每次运行先锁定约定

运行元数据至少保存：

- `model = ising_2flavor | dqcp_so5_4flavor`；
- (s,N_{\rm orb},N_e,n_{\rm flavor})；
- 完整赝势数组、数组的排序、Hamiltonian 总体系数和二体项 (1/2) 是否由库自动加入；
- (U,V,h) 的符号及能量单位；
- 球面积分、单粒子轨道和球谐归一化；
- 所有分块量子数、Hilbert 空间维数和求解器容差；
- 用于速度标定的态、原始 gap 和换算因子 (\kappa)；
- 本征向量、简并子空间中的基底选择和 OPE 相位约定。

### B. Ising 第一阶段：(N=4)

1. 设两 flavor，(N_e=N_{\rm orb}=4)，采用修正版 (V_0=4.75,V_1=1,h=3.16)。
2. 枚举 ℤ₂、particle-hole parity、(L_z) 相关扇区；用 (L^2) 而非能级数确认 (\ell)。
3. 找到最低 even、(P=+)、(\ell=2) stress 态，令其 Δ=3。
4. 逐行复现第 4.1 节 Table XI；相同 (\ell) 检查完整 (2\ell+1) 简并。
5. 建议首轮能量验收阈值：换算后 Δ 与论文三位小数差 (<5\times10^{-3})。若整体偏一常数倍，优先检查漏/重复的 (1/2)。
6. 再推进 (N=8\ldots16)，检查第 4.2 节 primary 和后裔 gap，而非直接从 (N=4) 做 CFT 外推。
7. (N=4,6) 可先验证 OPE 矩阵元管线和选择定则，但不能要求单尺寸结果等于第 5.3 节的无穷尺寸值。

### C. DQCP 第一阶段：(N_{\rm orb}=5,6,7)

1. 设四 flavor，(N_e=2N_{\rm orb})，(U=1)；(N=6,7) 分别用 (V/U=0.8617,0.8717)。
2. 逐扇区核对 Hilbert 空间维数、(L^2)、(C_2)、权重重数、(P,X_1,X_2)；跨扇区聚类后再赋 SO(5) rep。
3. 用 (J_\mu) gap 设 ΔJ=2；记录原始 gap 与 κ。确认 stress=3 是调参结果。
4. 逐项复现第 8 节 (N=6,7) 列。若 Hamiltonian 和表约定完全一致，建议以 Δ 误差 (10^{-3}) 为目标；首先应重现项目中 (N=7) 已达到的约 (4.9\times10^{-4}) 水平。
5. 在赋高能 primary 前，先检查最清楚的后裔结构：同一 SO(5) rep、parity 选择规则以及 Δ 接近 parent+(n) 的多重态。
6. 对 (N_{\rm orb}=5,6,7) 实现第 10.1 节四个 OPE 分量公式，逐项输出**分子、分母、prefactor、比值**，避免只保存最终数。
7. 资源允许后补齐论文使用的 (N_{\rm orb}=5\ldots9)，同时做线性 (1/N)、含 (1/N^2) 和 leave-one-out 拟合，再与 Table III 比较。
8. 所有求出的低能态都保存，即使未能归入论文谱塔；这是重新研究“谱没有分类清楚”的关键数据。

### D. OPE 管线的最小验收

- 真空–primary 选择定则正确：错误 (\ell)、SO(5) 权或 parity 的矩阵元应在数值精度内为零。
- 简并子空间旋转后，物理 reduced matrix element 或平方和不变。
- 改变本征态整体相位只按预期改变有符号矩阵元；论文比较所用的相位约定可复现。
- 同一通道同时保存 (n_{\ell m}) 的原始矩阵元和除以 (D) 后的比值。
- OPE 外推报告尺寸窗口、拟合式、残差和去掉最小/最大尺寸后的漂移。

---

## 13. 来源与定位

### 公开论文（主引用）

1. **[Ising-SOC]** W. Zhu, C. Han, E. Huffman, J. S. Hofmann and Y.-C. He, *Uncovering conformal symmetry in the 3D Ising transition: State-operator correspondence from a fuzzy sphere regularization*, Phys. Rev. X **13**, 021009 (2023), arXiv:2210.13482 v3。使用 Eq. (14)、Tables I/XI、附录谱塔和官方 Correction。  
   - [APS 正式版本及勘误说明](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.13.021009)  
   - [arXiv:2210.13482](https://arxiv.org/abs/2210.13482)

2. **[Ising-OPE]** L. Hu, Y.-C. He and W. Zhu, *Operator Product Expansion Coefficients of the 3D Ising Criticality via Quantum Fuzzy Sphere*, Phys. Rev. Lett. **131**, 031601 (2023), arXiv:2303.08844。使用 Table I、矩阵元比值公式、改进 (O_\epsilon) 和 finite-size extrapolation。  
   - [APS 正式版本](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.131.031601)  
   - [arXiv:2303.08844](https://arxiv.org/abs/2303.08844)

3. **[SO5-DQCP]** Zheng Zhou, L. Hu, W. Zhu and Y.-C. He, *The SO(5) Deconfined Phase Transition under the Fuzzy Sphere Microscope: Approximate Conformal Symmetry, Pseudo-Criticality, and Operator Spectrum*, Phys. Rev. X **14**, 021044 (2024), arXiv:2306.16435 v3。使用模型定义、Tables II–VI、Fig. 6 和 OPE 附录。  
   - [DOI / APS](https://doi.org/10.1103/PhysRevX.14.021044)  
   - [arXiv:2306.16435](https://arxiv.org/abs/2306.16435)

### 本项目交叉核对材料

- `dqcp_reproduction/paper_reader/paper_round_1_0929_clean.tex`：DQCP v3 源文与附录表格。
- `dqcp_reproduction/paper_reader/translation_notes.md`：摘要计数、术语和表格歧义记录。
- `dqcp_reproduction/o5_run/paper_notes.md`：普通 O(5) 六 flavor 模型笔记，用于识别其与四 flavor DQCP 的差别。
- `fuzzy_sphere_技术调研报告.md`：fuzzy sphere 状态–算符对应、赝势与数值路线背景。
- `FuzzifiED_使用指南.md`：代码侧 Hamiltonian、对称性和低 (N) 工作流约定。
- `dqcp_reproduction/results/table2_comparison.csv`、`dqcp_reproduction/results/so5_nm7_spectrum.csv`：本项目 (N_{\rm orb}=7) 回归结果。

---

## 14. 一页式通过条件

- [ ] 明确模型 flavor 数及 (N_e/N_{\rm orb})，未把六 flavor O(5) 与四 flavor DQCP 混用。
- [ ] Ising 二体项采用含 (1/2) 的修正版约定，(N=4) Table XI 全表通过。
- [ ] 每个 (\ell) 的 (2\ell+1) SO(3) 多重态完整，跨扇区同能量一致。
- [ ] DQCP SO(5) rep 由 (C_2)+权重重数确认，不只按能量或维数猜测。
- [ ] 速度标定的原始 gap 与 κ 已保存；标定态未被当作独立预测。
- [ ] DQCP (N_{\rm orb}=6,7) Table II 逐项通过。
- [ ] OPE 保存原始分子/分母和 prefactor；电流通道未混用 √3 与 √(3/2)。
- [ ] 外推至少报告线性、二次/窗口变化和残差；不拿单一低 (N) 点直接对比无穷尺寸值。
- [ ] 未分类态和 avoided crossings 被完整保留，不因论文已有标签而删除。
- [ ] 结果表注明论文内部的尺寸、primary 数量和参数约定歧义。
